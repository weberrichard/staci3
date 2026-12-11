"""Synthetic-only demand weighting, objective isolation and exact continuation."""
import copy,json,math,os,random,subprocess,tempfile,unittest
from pathlib import Path
from graph_metrics import GraphModel
from graph_demands import load_demands,export_demand_vector,demand_score_reference,export_native_demands
from graph_nsga2 import BatchScorer,GraphFitness,run,DEMAND_SCORE,SCORE
from topology_design import export_graph
from test_graph_metrics import fixture
from workflow import digest
from nsga2 import Archive
LIB=os.environ.get('TOPOLOGY_SCORE_LIBRARY');NATIVE=os.environ.get('PLACEMENT_EVALUATOR')

def sidecar(data,graph,q):
    return dict(schema_version=1,kind='graph_base_demands',hydraulic_solves=0,graph_sha256=digest(graph),
        total_demand_m3_s=math.fsum(q),nodes=[dict(id=n['id'],base_demand_m3_s=v) for n,v in zip(data['nodes'],q)])

class ContractTests(unittest.TestCase):
    def test_strict_identity_demands_and_no_calibration_attributes(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);data=fixture([('A','B'),('B','C')]);graph=root/'g.json';graph.write_text(json.dumps(data));model=GraphModel(data)
            valid=sidecar(data,graph,[0,100,1]);path=root/'d.json';path.write_text(json.dumps(valid))
            self.assertEqual(load_demands(path,model,digest(graph)),[0,100,1])
            for change in ('negative','allzero','missing','pressure','hash','wrongtotal'):
                bad=copy.deepcopy(valid)
                if change=='negative':bad['nodes'][1]['base_demand_m3_s']=-1
                if change=='allzero':
                    for row in bad['nodes']:row['base_demand_m3_s']=0
                    bad['total_demand_m3_s']=0
                if change=='missing':bad['nodes'].pop()
                if change=='pressure':bad['pressure']=50
                if change=='hash':bad['graph_sha256']='bad'
                if change=='wrongtotal':bad['total_demand_m3_s']=10
                path.write_text(json.dumps(bad))
                with self.assertRaises(ValueError):load_demands(path,model,digest(graph))

@unittest.skipUnless(LIB,'Set TOPOLOGY_SCORE_LIBRARY')
class DemandScoreTests(unittest.TestCase):
    def test_length_failure_weights_and_zero_length_demand_nodes(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);model=GraphModel(fixture([('A','B'),('B','C')],lengths=[1,9]));geometry=root/'g.txt';export_graph(model,geometry)
            q=[0,100,1];d=root/'d.txt';export_demand_vector(model,q,d)
            with BatchScorer(LIB,geometry,4,demands_file=d) as scorer:
                self.assertAlmostEqual(scorer.score([list(range(4))])[0],.1+.9/101,places=12)
                self.assertEqual(scorer.score([[]])[0],1.)
            with BatchScorer(LIB,geometry,4) as scorer:self.assertAlmostEqual(scorer.score([list(range(4))])[0],.91,places=12)

    def test_native_matches_explicit_scenarios_for_mixed_demands_sources_and_parallel_pipes(self):
        rng=random.Random(741811)
        with tempfile.TemporaryDirectory() as name:
            root=Path(name)
            for case in range(12):
                names=[str(i) for i in range(4+case%4)];edges=[(names[i],names[rng.randrange(i)]) for i in range(1,len(names))]
                edges += [tuple(rng.sample(names,2)) for _ in range(case%4)]
                model=GraphModel(fixture(edges,sources=tuple(names[:1+case%2]),lengths=[rng.uniform(.01,100) for _ in edges]));geometry=root/f'g{case}.txt';export_graph(model,geometry)
                q=[rng.random() if rng.random()>.3 else 0 for _ in range(model.n)];q[-1]+=1
                d=root/'d.txt';export_demand_vector(model,q,d)
                layouts=[sorted(rng.sample(range(len(model.candidates)),rng.randrange(len(model.candidates)+1))) for _ in range(30)]
                expected=[demand_score_reference(model,p,q) for p in layouts];results=[]
                for workers in (1,4):
                    with BatchScorer(LIB,geometry,workers,demands_file=d) as scorer:values=scorer.score(layouts)
                    results.append(values)
                    for a,b in zip(values,expected):self.assertAlmostEqual(a,b,places=11)
                self.assertEqual(results[0],results[1])
                export_demand_vector(model,[v*17 for v in q],d)
                with BatchScorer(LIB,geometry,2,demands_file=d) as scorer:
                    for a,b in zip(scorer.score(layouts),expected):self.assertAlmostEqual(a,b,places=11)

    def test_demand_nsga_resume_and_no_cross_objective_cache(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);data=fixture([('A','B'),('B','C'),('C','A'),('B','D')]);g=root/'g.json';g.write_text(json.dumps(data))
            d=root/'d.json';d.write_text(json.dumps(sidecar(data,g,[0,2,10,1])))
            run(g,LIB,root/'all',4,8,5,(11,),4,demands=d)
            run(g,LIB,root/'part',4,8,2,(11,),1,demands=d)
            result=run(g,LIB,root/'resume',4,8,5,(11,),4,resume_run=root/'part',demands=d)
            filename='searches/nsga2/11/pareto_front.jsonl'
            self.assertEqual((root/'all'/filename).read_text(),(root/'resume'/filename).read_text())
            self.assertEqual(result['hydraulic_solves'],0)
            for line in (root/'all'/filename).read_text().splitlines():
                row=json.loads(line);self.assertIn(DEMAND_SCORE,row);self.assertNotIn(SCORE,row);self.assertNotIn('gamma',row)
            with self.assertRaises(ValueError):Archive(root/'all/searches/nsga2/11/archive.sqlite3',resume=True,score_name=SCORE)
            changed=sidecar(data,g,[0,3,10,1]);d.write_text(json.dumps(changed))
            with self.assertRaises(ValueError):run(g,LIB,root/'badresume',4,8,6,(11,),4,resume_run=root/'part',demands=d)
            geometry=root/'geo.txt';export_graph(GraphModel(data),geometry)
            with BatchScorer(LIB,geometry,1) as scorer:
                c=GraphFitness(scorer,root/'cache.db',SCORE);c.many([[0]],SCORE);c.close()
                with self.assertRaises(ValueError):GraphFitness(scorer,root/'cache.db',DEMAND_SCORE)

@unittest.skipUnless(NATIVE,'Set PLACEMENT_EVALUATOR to demand-capable exporter')
class ExportTests(unittest.TestCase):
    def test_export_is_independent_of_head_elevation_and_roughness(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);exports=[]
            for label,elevation,head,roughness in [('one',0,50,100),('two',200,500,140)]:
                inp=root/f'{label}.inp';graph=root/f'{label}.json';demands=root/f'{label}_demands.json'
                inp.write_text(f'[JUNCTIONS]\nB {elevation} 100\nC {elevation} 1\n[RESERVOIRS]\nA {head}\n[PIPES]\nP A B 100 200 {roughness} 0 OPEN\nQ B C 200 150 {roughness} 0 OPEN\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
                subprocess.run([NATIVE,'--action','graph','--input',str(inp),'--output',str(graph),'--policy','all_pipe_ends'],capture_output=True,check=True,timeout=30)
                export_native_demands(inp,graph,NATIVE,demands);exports.append(json.loads(demands.read_text()))
            self.assertEqual(exports[0],exports[1]);self.assertEqual(exports[0]['hydraulic_solves'],0)
            self.assertAlmostEqual(exports[0]['total_demand_m3_s'],.101)

if __name__=='__main__':unittest.main()
