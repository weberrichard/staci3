"""Geometry/source-only valve metrics. This module never imports a solver or labels.

Pipe ends retain catalog identities and parallel pipes remain distinct. All
paths are undirected structural proxies; L/D**4.87 assumes common roughness.
"""
from collections import defaultdict,deque
import heapq
import math
import numpy as np
import networkx as nx
from scipy.sparse import eye,csr_matrix
from scipy.sparse.linalg import eigsh,spsolve


class DSU:
    def __init__(self,n):self.parent=list(range(n))
    def root(self,a):
        while self.parent[a]!=a:
            self.parent[a]=self.parent[self.parent[a]];a=self.parent[a]
        return a
    def join(self,a,b):
        a,b=self.root(a),self.root(b)
        if a!=b:self.parent[b]=a


def _positive(value):
    if not isinstance(value,(int,float)) or not math.isfinite(value) or value<=0:raise ValueError('Positive finite geometry required')
    return float(value)


class GraphModel:
    """Strict data boundary: no demand/head/roughness attributes are accepted."""
    def __init__(self,data):
        allowed={'schema_version','status','policy','nodes','pipes','connectors','candidates','hydraulic_solves'}
        if set(data)-allowed or data['schema_version']!=1:raise ValueError('Unsupported graph contract/extra hydraulic attributes')
        if data.get('status','ok')!='ok' or data.get('policy') not in ('all_pipe_ends','junction_ends'):raise ValueError('Invalid graph status or candidate policy')
        if data.get('hydraulic_solves',0)!=0:raise ValueError('Graph export unexpectedly solved hydraulics')
        raw_nodes=data['nodes'];names=[row['id'] for row in raw_nodes]
        if len(set(names))!=len(names) or not names:raise ValueError('Duplicate/empty node identities')
        for row in raw_nodes:
            if set(row)!={'id','source'} or type(row['source']) is not bool:raise ValueError('Node contract permits identity/source flag only')
        raw_index={name:i for i,name in enumerate(names)};collapse=DSU(len(names))
        for e in data.get('connectors',[]):
            if set(e)!={'start','end','type_code','open'} or e['type_code']!=10 or type(e['open']) is not bool or not e['open']:
                raise ValueError('Only open lossless connectors are supported; device behavior needs a separate declared proxy')
            collapse.join(raw_index[e['start']],raw_index[e['end']])
        groups={};self.node_index={}
        for name in names:
            root=collapse.root(raw_index[name]);groups.setdefault(root,len(groups));self.node_index[name]=groups[root]
        self.n=len(groups);self.sources={self.node_index[r['id']] for r in raw_nodes if r['source']}
        if not self.sources:raise ValueError('At least one source is required')
        self.targets=set(range(self.n))-self.sources
        if not self.targets:raise ValueError('At least one non-source node is required')
        self.pipes=[];self.pipe_index={};self.graph=nx.MultiGraph();self.graph.add_nodes_from(range(self.n))
        for row in data['pipes']:
            if set(row)!={'id','start','end','length_m','diameter_m','open'} or type(row['open']) is not bool or not row['open']:raise ValueError('Open physical pipe contract required')
            name=row['id'];a,b=self.node_index[row['start']],self.node_index[row['end']]
            if name in self.pipe_index or a==b:raise ValueError('Duplicate pipe or pipe self-loop not supported')
            length,diameter=_positive(row['length_m']),_positive(row['diameter_m']);i=len(self.pipes)
            self.pipe_index[name]=i;self.pipes.append(dict(id=name,a=a,b=b,length=length,diameter=diameter))
        if not self.pipes:raise ValueError('No pipes')
        log_r=np.array([math.log(p['length'])-4.87*math.log(p['diameter']) for p in self.pipes])
        self.resistance_scale_log=float(np.median(log_r))
        for i,p in enumerate(self.pipes):
            p['resistance']=math.exp(float(log_r[i])-self.resistance_scale_log)
            self.graph.add_edge(p['a'],p['b'],key=i,pipe=i,length=p['length'],resistance=p['resistance'],hops=1.)
        if not nx.is_connected(self.graph):raise ValueError('Nominal graph must be connected')
        self.candidates=data['candidates'];self.ends={};self.candidate_index={}
        for i,c in enumerate(self.candidates):
            if set(c)!={'id','pipe','end','node'} or type(c['id']) is not int or c['id']!=i or c['end'] not in ('start','end'):raise ValueError('Noncanonical candidate contract')
            p=self.pipe_index[c['pipe']];end=0 if c['end']=='start' else 1
            if (p,end) in self.ends:raise ValueError('Duplicate candidate pipe end')
            if self.node_index[c['node']]!=self.pipes[p]['a' if end==0 else 'b']:raise ValueError('Candidate endpoint mismatch')
            self.ends[p,end]=i;self.candidate_index[i]=(p,end)
        self.total_length=math.fsum(p['length'] for p in self.pipes)
        self.total_volume_proxy=math.fsum(p['length']*p['diameter']**2 for p in self.pipes)
        self.expanded_n=self.n+2*len(self.pipes);self.adj=[[] for _ in range(self.expanded_n)]
        self.base_edges=[]
        for i,p in enumerate(self.pipes):
            a,b=self.n+2*i,self.n+2*i+1;self.base_edges.append((a,b))
            self.adj[a].append((b,p['length'],p['resistance']));self.adj[b].append((a,p['length'],p['resistance']))
            for real,helper in ((p['a'],a),(p['b'],b)):
                self.adj[real].append((helper,0.,0.));self.adj[helper].append((real,0.,0.))
        self.nominal_distance={metric:nx.multi_source_dijkstra_path_length(self.graph,self.sources,weight=metric) for metric in ('length','resistance')}
        self.nominal_second=self._second_paths(set(range(self.expanded_n)))

    def selection(self,positions):
        values=list(positions)
        if any(type(p) is not int or p<0 or p>=len(self.candidates) for p in values) or len(set(values))!=len(values):raise ValueError('Unknown/duplicate candidate ID')
        return frozenset(values)

    def segments(self,positions):
        chosen=self.selection(positions);dsu=DSU(self.expanded_n)
        for a,b in self.base_edges:dsu.join(a,b)
        for i,p in enumerate(self.pipes):
            for end,real in enumerate((p['a'],p['b'])):
                if self.ends.get((i,end)) not in chosen:dsu.join(real,self.n+2*i+end)
        roots=[dsu.root(i) for i in range(self.expanded_n)];segments=defaultdict(list)
        for p,(a,b) in enumerate(self.base_edges):segments[roots[a]].append(p)
        return chosen,roots,segments

    def _reachable(self,roots,shut):
        reached=set(s for s in self.sources if roots[s]!=shut);queue=deque(reached)
        while queue:
            for b,_,_ in self.adj[queue.popleft()]:
                if b not in reached and roots[b]!=shut:reached.add(b);queue.append(b)
        return reached

    def _distances(self,reached,metric):
        field=1 if metric=='length' else 2;distance={s:0. for s in self.sources if s in reached};heap=[(0.,s) for s in distance];heapq.heapify(heap)
        while heap:
            value,a=heapq.heappop(heap)
            if value!=distance[a]:continue
            for edge in self.adj[a]:
                b=edge[0]
                if b not in reached:continue
                next_value=value+edge[field]
                if next_value<distance.get(b,math.inf):distance[b]=next_value;heapq.heappush(heap,(next_value,b))
        return distance

    def _second_paths(self,reached):
        # Two parallel super-source links prevent a fake source bridge. A node
        # has two edge-disjoint supply paths iff no bridge separates it from super.
        graph=nx.MultiGraph();graph.add_nodes_from(reached)
        for a in reached:
            for b,_,_ in self.adj[a]:
                if b in reached and a<b:graph.add_edge(a,b)
        super_node=self.expanded_n
        graph.add_node(super_node)
        for s in self.sources & reached:graph.add_edge(super_node,s);graph.add_edge(super_node,s)
        for a,b in list(nx.bridges(graph)):
            key=next(iter(graph[a][b]));graph.remove_edge(a,b,key)
        return set(nx.node_connected_component(graph,super_node))&self.targets

    def layout_metrics(self,positions):
        chosen,roots,segments=self.segments(positions)
        names=('lost_length_fraction','additional_lost_length_fraction','lost_node_fraction','lost_volume_fraction',
               'direct_length_fraction','boundary_valves','length_path_increase','resistance_path_increase','second_path_loss_fraction')
        average={k:0. for k in names};worst={k:0. for k in names}
        for shut,pipes in segments.items():
            length=math.fsum(self.pipes[i]['length'] for i in pipes);weight=length/self.total_length;reached=self._reachable(roots,shut)
            lost=[i for i,(a,b) in enumerate(self.base_edges) if a not in reached or b not in reached]
            lost_length=math.fsum(self.pipes[i]['length'] for i in lost)
            surviving=self.targets & reached
            boundary=sum(roots[self.node_index[self.candidates[i]['node']]]==shut or roots[self.n+2*self.candidate_index[i][0]+self.candidate_index[i][1]]==shut for i in chosen)
            row=dict(lost_length_fraction=lost_length/self.total_length,additional_lost_length_fraction=max(0.,lost_length-length)/self.total_length,
                     lost_node_fraction=len(self.targets-reached)/len(self.targets),
                     lost_volume_fraction=math.fsum(self.pipes[i]['length']*self.pipes[i]['diameter']**2 for i in lost)/self.total_volume_proxy,
                     direct_length_fraction=weight,boundary_valves=boundary)
            for metric in ('length','resistance'):
                distance=self._distances(reached,metric)
                increases=[max(0.,distance[v]/self.nominal_distance[metric][v]-1.) for v in surviving if self.nominal_distance[metric][v]>0]
                row[metric+'_path_increase']=float(np.mean(increases)) if increases else 0.
            if self.nominal_second:
                still_second=self._second_paths(reached)
                row['second_path_loss_fraction']=len((self.nominal_second & surviving)-still_second)/len(self.nominal_second)
            else:row['second_path_loss_fraction']=0.
            for name in names:average[name]+=weight*row[name];worst[name]=max(worst[name],row[name])
        result={f'weighted_{k}':v for k,v in average.items()};result.update({f'worst_{k}':v for k,v in worst.items()})
        result['segment_count']=len(set(roots));result['positive_length_segment_count']=len(segments)
        return result

    def loss_metrics(self,positions):
        """Fast context-dependent proxies for cached single-valve deletions."""
        _,roots,segments=self.segments(positions);length_loss=node_loss=volume_loss=0.
        for shut,pipes in segments.items():
            weight=math.fsum(self.pipes[p]['length'] for p in pipes)/self.total_length;reached=self._reachable(roots,shut)
            lost=[i for i,(a,b) in enumerate(self.base_edges) if a not in reached or b not in reached]
            length_loss+=weight*math.fsum(self.pipes[i]['length'] for i in lost)/self.total_length
            node_loss+=weight*len(self.targets-reached)/len(self.targets)
            volume_loss+=weight*math.fsum(self.pipes[i]['length']*self.pipes[i]['diameter']**2 for i in lost)/self.total_volume_proxy
        return dict(weighted_lost_length_fraction=length_loss,weighted_lost_node_fraction=node_loss,weighted_lost_volume_fraction=volume_loss)

    def rank_valves(self,positions,metric='weighted_lost_length_fraction'):
        """Importance of installed valves in this layout, using graph data only.

        Higher deletion-induced increase means a more important valve. Scores
        are not combined with tuned coefficients and no hydraulic label is read.
        """
        positions=sorted(self.selection(positions));before=self.loss_metrics(positions)
        if metric not in before:raise ValueError('Unknown graph ranking metric')
        result=[]
        for i in positions:
            after=self.loss_metrics([j for j in positions if j!=i]);candidate=self.candidates[i]
            row=dict(candidate_id=i,pipe=candidate['pipe'],end=candidate['end'],node=candidate['node'],parent_valve_count=len(positions))
            row.update({'delta_'+name:after[name]-before[name] for name in before});result.append(row)
        result.sort(key=lambda r:(-r['delta_'+metric],r['candidate_id']))
        for rank,row in enumerate(result,1):row['rank']=rank
        return result

    def candidate_features(self):
        nodes=list(range(self.n));degree=dict(self.graph.degree());node_katz={}
        for mode in ('unweighted','conductance'):
            adjacency=nx.to_scipy_sparse_array(self.graph,nodelist=nodes,weight=None,dtype=float,format='csr')
            if mode=='conductance':
                rows=[];cols=[];values=[]
                for p in self.pipes:
                    rows.extend((p['a'],p['b']));cols.extend((p['b'],p['a']));values.extend((1./p['resistance'],1./p['resistance']))
                adjacency=csr_matrix((values,(rows,cols)),shape=(self.n,self.n))
            radius=float(eigsh(adjacency,k=1,which='LA',return_eigenvectors=False,v0=np.ones(self.n))[0]) if self.n>2 else float(np.linalg.eigvalsh(adjacency.toarray())[-1])
            centrality=spsolve(eye(self.n,format='csr')-(.85/radius)*adjacency,np.ones(self.n))
            centrality/=np.linalg.norm(centrality);node_katz[mode]=centrality
        # NetworkX's undirected subset convention counts half-paths; convert
        # to a fraction of ordered source-to-nonsource target paths.
        betweenness={}
        for metric in ('hops','length','resistance'):
            values=nx.edge_betweenness_centrality_subset(self.graph,list(self.sources),list(self.targets),normalized=False,weight=metric)
            betweenness[metric]={key:2.*value/(len(self.sources)*len(self.targets)) for key,value in values.items()}
        incident=defaultdict(list)
        for i,p in enumerate(self.pipes):incident[p['a']].append(i);incident[p['b']].append(i)
        bridge_pairs={frozenset(pair) for pair in nx.bridges(self.graph)};pipe_features=[]
        for i,p in enumerate(self.pipes):
            a,b=p['a'],p['b'];edge=self.graph[a][b][i].copy();self.graph.remove_edge(a,b,i)
            reachable=set()
            for source in self.sources:reachable.update(nx.node_connected_component(self.graph,source))
            lost_nodes=self.targets-reachable;lost_length=math.fsum(e['length'] for j,e in enumerate(self.pipes) if j==i or e['a'] not in reachable or e['b'] not in reachable)
            row=dict(pipe_length_m=p['length'],diameter_mm=1000*p['diameter'],resistance_proxy=p['resistance'],
                     bridge=int(frozenset((a,b)) in bridge_pairs),source_cut_node_fraction=len(lost_nodes)/len(self.targets),
                     source_cut_additional_length_fraction=max(0.,lost_length-p['length'])/self.total_length)
            for metric in ('hops','length','resistance'):
                try:detour=nx.shortest_path_length(self.graph,a,b,weight=metric)
                except nx.NetworkXNoPath:detour=None
                row['detour_'+metric+'_ratio']=None if detour is None else detour/(1. if metric=='hops' else p[metric])
                key=(a,b,i) if (a,b,i) in betweenness[metric] else (b,a,i)
                row['source_betweenness_'+metric]=betweenness[metric][key]
            row['detour_available']=int(row['detour_length_ratio'] is not None)
            self.graph.add_edge(a,b,key=i,**edge);pipe_features.append(row)
        features=[]
        for c in self.candidates:
            p_id,end=self.candidate_index[c['id']];p=self.pipes[p_id];v=p['a' if end==0 else 'b'];others=[j for j in incident[v] if j!=p_id]
            other_d=[self.pipes[j]['diameter'] for j in others]
            row=dict(candidate_id=c['id'],**pipe_features[p_id],endpoint_degree=degree[v],source_endpoint=int(v in self.sources),
                     endpoint_two_supply_paths=int(v in self.nominal_second or v in self.sources),
                     diameter_ratio_other_max=p['diameter']/max(other_d) if other_d else None,
                     diameter_ratio_other_mean=p['diameter']/float(np.mean(other_d)) if other_d else None,
                     endpoint_katz=node_katz['unweighted'][v],endpoint_conductance_katz=node_katz['conductance'][v])
            for metric in ('length','resistance'):row['source_distance_'+metric]=self.nominal_distance[metric][v]
            for metric in ('hops','length','resistance'):
                def bc(j):
                    q=self.pipes[j];key=(q['a'],q['b'],j)
                    if key not in betweenness[metric]:key=(q['b'],q['a'],j)
                    return betweenness[metric][key]
                row['other_incident_betweenness_'+metric]=math.fsum(bc(j) for j in others)
            features.append(row)
        return features
