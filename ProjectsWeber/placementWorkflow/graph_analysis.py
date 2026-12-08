"""Study graph metrics against existing NSGA-II archives; never runs hydraulics.

features: geometry/source JSON only. study: labels from a validated fixed run.
Private IDs, placements, and per-candidate/individual tables stay on the server.
Only aggregate/ contains exportable plots and statistics.
"""
import argparse
from collections import defaultdict
from contextlib import closing
import csv
import hashlib
import json
import math
from pathlib import Path
import resource
import sqlite3
import time
import numpy as np
from scipy.stats import rankdata
import networkx as nx
from graph_metrics import GraphModel
from valve_cost import unit_cost
from workflow import external_output,digest,json_hash,write_json
from cache_store import EvaluationStore


def read(path):return json.loads(Path(path).read_text())
def write_csv(path,rows):
    if not rows:return
    keys=list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=keys);writer.writeheader();writer.writerows(rows)
def encode(positions):return json.dumps(sorted(positions),separators=(',',':'))
def correlation(x,y,controls=None):
    x=np.array([np.nan if v is None else v for v in x],float);y=np.array(y,float)
    valid=np.isfinite(x)&np.isfinite(y)
    if controls is not None:valid &= np.isfinite(np.asarray(controls,float)).all(axis=1)
    if valid.sum()<5:return None
    x,y=rankdata(x[valid]),rankdata(y[valid])
    if controls is not None:
        z=np.asarray(controls,float)[valid];z=np.column_stack([np.ones(len(z))]+[rankdata(z[:,i]) for i in range(z.shape[1])])
        x=x-z@np.linalg.lstsq(z,x,rcond=None)[0];y=y-z@np.linalg.lstsq(z,y,rcond=None)[0]
    if np.std(x)<1e-10 or np.std(y)<1e-10:return None
    return float(np.corrcoef(x,y)[0,1])
def auc(scores,positive):
    scores=np.asarray([np.nan if v is None else v for v in scores],float);positive=np.asarray(positive,bool)
    valid=np.isfinite(scores);scores,positive=scores[valid],positive[valid];a=int(positive.sum());b=len(positive)-a
    if not a or not b:return None
    return float((rankdata(scores)[positive].sum()-a*(a+1)/2)/(a*b))

def topk_overlap(scores,positive,k):
    """Expected overlap fraction, sharing the cutoff fairly across exact ties."""
    scores=np.asarray(scores,float);positive=np.asarray(positive,bool)
    if not 0<k<=len(scores) or not np.isfinite(scores).all():return None
    threshold=np.partition(scores,-k)[-k];above=scores>threshold;equal=scores==threshold
    tp=float(positive[above].sum())+(k-int(above.sum()))*float(positive[equal].mean())
    return tp/k

def average_precision(scores,positive):
    scores=np.asarray(scores,float);positive=np.asarray(positive,bool)
    if not positive.any() or not np.isfinite(scores).all():return None
    order=np.argsort(-scores,kind='stable');scores,positive=scores[order],positive[order];total=positive.sum();tp=seen=0;area=0.;start=0
    while start<len(scores):
        stop=start+1
        while stop<len(scores) and scores[stop]==scores[start]:stop+=1
        added=int(positive[start:stop].sum());tp+=added;seen+=stop-start;area+=(added/total)*(tp/seen);start=stop
    return float(area)


def cohort(run,model,controls_per_elite,max_layouts=3000):
    """Exact best-per-K and cost-front layouts plus nearest-cost same-K controls."""
    records={};elite=[];archives={};counts={}
    def add(seed,positions,gamma,cost,role):
        positions=model.selection(positions);key=encode(positions)
        if key not in records:
            if len(records)>=max_layouts:raise ValueError('Study cohort exceeds --max-layouts; reduce controls or explicitly increase the memory guard')
            records[key]=dict(layout_key=hashlib.sha256(key.encode()).hexdigest(),positions=sorted(positions),k=len(positions),gamma=float(gamma),cost=float(cost),roles=set(),seeds=set())
        row=records[key]
        if abs(row['gamma']-gamma)>1e-12 or abs(row['cost']-cost)>1e-6:raise ValueError('Repeated placement has inconsistent labels')
        row['roles'].add(role);row['seeds'].add(seed);return key
    for path in sorted((run/'searches/nsga2').glob('*/archive.sqlite3')):
        seed=int(path.parent.name);archives[seed]=path
        with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
            db.execute('PRAGMA cache_size=-2048');db.execute('PRAGMA temp_store=FILE')
            counts[seed]=db.execute('SELECT COUNT(*) FROM layouts').fetchone()[0]
            rows=list(db.execute('SELECT k,positions,gamma,valve_cost_eur FROM best ORDER BY k'))
            for k,positions,gamma,cost in rows:
                key=add(seed,json.loads(positions),gamma,cost,'best_per_k');elite.append(dict(seed=seed,key=key,k=k))
                if k==0:continue
                # This is an evaluated archive comparator, not a random-policy
                # hydraulic experiment. No tolerance band or demand threshold.
                for other,g,c in db.execute('SELECT positions,gamma,valve_cost_eur FROM layouts WHERE k=? AND positions!=? ORDER BY ABS(valve_cost_eur-?),positions LIMIT ?',
                                           (k,positions,cost,controls_per_elite)):
                    add(seed,json.loads(other),g,c,'same_k_nearest_cost_control')
            with path.with_name('pareto_front.jsonl').open() as source:
                for line in source:
                    r=json.loads(line);add(seed,r['positions'],r['gamma'],r['valve_cost_eur'],'cost_front')
    if not archives:raise ValueError('No NSGA-II archives')
    return records,elite,archives,counts


def prevalence(elite,records,size,seeds=None):
    chosen=[row for row in elite if row['k']>0 and (seeds is None or row['seed'] in seeds)]
    raw=np.zeros(size);balanced=np.zeros(size)
    for r in chosen:
        for i in records[r['key']]['positions']:raw[i]+=1.;balanced[i]+=1./r['k']
    return raw/max(1,len(chosen)),balanced*size/max(1,len(chosen))


def feature_associations(features,elite,records):
    size=len(features);frequency,enrichment=prevalence(elite,records,size)
    for row,f,e in zip(features,frequency,enrichment):row.update(elite_frequency=float(f),count_balanced_enrichment=float(e))
    names=[k for k in features[0] if k not in ('candidate_id','elite_frequency','count_balanced_enrichment')]
    controls=[[r['unit_cost_eur']] for r in features]
    correlations=[];auc_by_seed={}
    for name in names:
        values=[row[name] for row in features]
        a=[];by_seed=defaultdict(list)
        for r in elite:
            if r['k']==0:continue
            value=auc(values,[i in records[r['key']]['positions'] for i in range(size)])
            if value is not None:a.append(value);by_seed[r['seed']].append(value)
        auc_by_seed[name]={s:float(np.mean(v)) for s,v in by_seed.items()}
        correlations.append(dict(metric=name,spearman_enrichment=correlation(values,enrichment),
                                 partial_spearman_controlling_unit_cost=correlation(values,enrichment,controls),
                                 finite_candidate_count=sum(v is not None and math.isfinite(v) for v in values),
                                 mean_membership_auc=float(np.mean(a)) if a else None))
    folds=[];seeds={r['seed'] for r in elite}
    for held_out in sorted(seeds):
        candidates=[]
        for name in names:
            if name=='unit_cost_eur':continue
            if any(row[name] is None or not math.isfinite(row[name]) for row in features):continue
            values=[a for s,a in auc_by_seed[name].items() if s!=held_out]
            if values:
                train_auc=float(np.mean(values));candidates.append((max(train_auc,1-train_auc),name,1 if train_auc>=.5 else -1))
        if not candidates or len(seeds)<2:continue
        _,name,sign=max(candidates);score=[None if r[name] is None else sign*r[name] for r in features]
        train_cost=float(np.mean([a for s,a in auc_by_seed['unit_cost_eur'].items() if s!=held_out]));cost_direction=1 if train_cost>=.5 else -1
        held=[r for r in elite if r['seed']==held_out and r['k']>0]
        graph_auc=[];cost_auc=[];graph_overlap=[];cost_overlap=[];graph_ap=[];cost_ap=[]
        for r in held:
            mask=[i in records[r['key']]['positions'] for i in range(size)]
            a=auc(score,mask)
            if a is not None:graph_auc.append(a)
            cost_score=[cost_direction*f['unit_cost_eur'] for f in features]
            cost_auc.append(auc(cost_score,mask));graph_overlap.append(topk_overlap(score,mask,r['k']));cost_overlap.append(topk_overlap(cost_score,mask,r['k']))
            graph_ap.append(average_precision(score,mask));cost_ap.append(average_precision(cost_score,mask))
        folds.append(dict(held_out_seed=held_out,selected_graph_metric=name,direction=sign,
                          graph_mean_auc=float(np.mean(graph_auc)),cost_only_mean_auc=float(np.mean(cost_auc)),cost_direction=cost_direction,
                          graph_top_k_overlap=float(np.mean(graph_overlap)),cost_top_k_overlap=float(np.mean(cost_overlap)),
                          graph_average_precision=float(np.mean(graph_ap)),cost_average_precision=float(np.mean(cost_ap))))
    return correlations,folds


def layout_associations(records,metrics):
    rows=list(records.values());y=[r['gamma'] for r in rows];controls=[[r['k'],r['cost']] for r in rows];result=[]
    for name in metrics:
        x=[r[name] for r in rows]
        by_k=[]
        for k in sorted({r['k'] for r in rows}):
            subset=[r for r in rows if r['k']==k];rho=correlation([r[name] for r in subset],[r['gamma'] for r in subset])
            if rho is not None:by_k.append(rho)
        result.append(dict(metric=name,spearman_gamma=correlation(x,y),partial_spearman_controlling_k_and_cost=correlation(x,y,controls),
                           mean_within_k_spearman=float(np.mean(by_k)) if by_k else None,informative_k_groups=len(by_k)))
    return result


def cached_marginals(run,model,records,elite,features,max_pairs=5000,optimized_only=False):
    """Actual criticality labels from cached deletions only; absence is not zero."""
    context=read(run/'manifest.json')['context_sha256'];anchors={r['key'] for r in elite if r['k']>0}
    if optimized_only:anchors={key for key,row in records.items() if row['k']>0}
    for p in ([] if optimized_only else (run/'placements').glob('criticality_11_*.json')):
        positions=read(p)['positions']
        if positions:anchors.add(encode(positions))
    pairs=[];queries=0;nsga_queries=nsga_found=0;loss_cache={};elite_keys=set(records) if optimized_only else {r['key'] for r in elite}
    def losses(positions):
        key=encode(positions)
        if key not in loss_cache:loss_cache[key]=model.loss_metrics(positions)
        return loss_cache[key]
    with EvaluationStore(run,readonly=True) as cache:
        for key in sorted(anchors):
            positions=json.loads(key);parent=cache.get(json_hash(dict(context=context,layout=positions)))
            if parent is None or parent.get('status')!='ok':continue
            is_nsga=key in elite_keys
            for removed in positions:
                trial=[i for i in positions if i!=removed];queries+=1;nsga_queries+=is_nsga
                child=cache.get(json_hash(dict(context=context,layout=trial)))
                if child is None or child.get('status')!='ok':continue
                if len(pairs)>=max_pairs:raise ValueError('Cached deletion cohort exceeds --max-cached-deletions; explicitly increase the memory guard')
                nsga_found+=is_nsga
                before,after=losses(positions),losses(trial)
                row=dict(candidate_id=removed,k=len(positions),delta_gamma=child['gamma']-parent['gamma'],nsga_anchor=is_nsga,
                         parent_layout_key=hashlib.sha256(key.encode()).hexdigest(),parent_positions=key)
                for metric in before:row['delta_'+metric]=after[metric]-before[metric]
                for name,value in features[removed].items():
                    if name not in ('candidate_id','elite_frequency','count_balanced_enrichment'):row[name]=value
                pairs.append(row)
    associations=[]
    if pairs:
        for name in pairs[0]:
            if name in ('candidate_id','k','delta_gamma','nsga_anchor','parent_layout_key','parent_positions'):continue
            associations.append(dict(metric=name,spearman_delta_gamma=correlation([p[name] for p in pairs],[p['delta_gamma'] for p in pairs]),
                                     partial_spearman_controlling_k=correlation([p[name] for p in pairs],[p['delta_gamma'] for p in pairs],[[p['k']] for p in pairs])))
    return pairs,associations,dict(attempted_deletions=queries,cached_deletions=len(pairs),nsga_attempted=nsga_queries,nsga_cached=nsga_found,
                                  new_hydraulic_calls=0,unique_valves=len({p['candidate_id'] for p in pairs}))


def plot_results(output,features,records,feature_assoc,folds,layout_assoc,pairs,marginal_assoc,nsga_marginal_assoc=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    aggregate=output/'aggregate';aggregate.mkdir(exist_ok=True)
    def save(fig,name):
        fig.tight_layout()
        for ext in ('png','svg','pdf'):fig.savefig(aggregate/(name+'.'+ext),dpi=220,bbox_inches='tight')
        plt.close(fig)
    def label(name):return name.replace('weighted_','').replace('fraction','frac.').replace('_',' ')
    best_features=sorted([r for r in feature_assoc if r['spearman_enrichment'] is not None],key=lambda r:abs(r['spearman_enrichment']),reverse=True)[:12]
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    y=np.arange(len(best_features));axes[0].barh(y-.18,[r['spearman_enrichment'] for r in best_features],height=.35,label='Raw Spearman')
    axes[0].barh(y+.18,[np.nan if r['partial_spearman_controlling_unit_cost'] is None else r['partial_spearman_controlling_unit_cost'] for r in best_features],height=.35,label='Controlling valve unit cost')
    for i,r in enumerate(best_features):
        if r['partial_spearman_controlling_unit_cost'] is None:axes[0].text(0,i+.18,'n/a',fontsize=7,va='center')
    axes[0].set_yticks(y,[label(r['metric']) for r in best_features]);axes[0].invert_yaxis();axes[0].axvline(0,color='black',lw=.8)
    axes[0].set(xlabel='Association with count-balanced NSGA-II inclusion',title='Candidate-end metrics (exploratory)');axes[0].legend(fontsize=8)
    if folds:
        x=np.arange(len(folds));axes[1].bar(x-.18,[r['graph_mean_auc'] for r in folds],width=.35,label='Graph metric selected on other seeds')
        axes[1].bar(x+.18,[r['cost_only_mean_auc'] for r in folds],width=.35,label='Unit cost only (direction fitted on training seeds)')
        axes[1].set_xticks(x,[str(r['held_out_seed']) for r in folds]);axes[1].axhline(.5,color='black',ls='--',lw=1)
        axes[1].set(xlabel='Held-out optimizer seed',ylabel='Mean membership ROC AUC',ylim=(0,1),title='Seed stability; same physical network');axes[1].legend(fontsize=7)
    save(fig,'candidate_metric_associations')
    if folds:
        fig,axes=plt.subplots(1,2,figsize=(10,4.5));x=np.arange(len(folds))
        for ax,graph_key,cost_key,title in [(axes[0],'graph_top_k_overlap','cost_top_k_overlap','Top-K overlap with NSGA-II chosen valves'),
                                           (axes[1],'graph_average_precision','cost_average_precision','Average precision (rare selected positions)')]:
            ax.bar(x-.18,[r[graph_key] for r in folds],width=.35,label='Graph metric')
            ax.bar(x+.18,[r[cost_key] for r in folds],width=.35,label='Unit cost only')
            ax.set_xticks(x,[str(r['held_out_seed']) for r in folds]);ax.set(xlabel='Held-out optimizer seed',ylabel='Mean score across valve counts',title=title,ylim=(0,1));ax.legend(fontsize=8);ax.grid(axis='y',alpha=.2)
        save(fig,'candidate_selection_precision')
    best_layout=sorted([r for r in layout_assoc if r['partial_spearman_controlling_k_and_cost'] is not None],key=lambda r:abs(r['partial_spearman_controlling_k_and_cost']),reverse=True)[:10]
    fig,axes=plt.subplots(1,2,figsize=(12,5));y=np.arange(len(best_layout))
    axes[0].barh(y,[r['partial_spearman_controlling_k_and_cost'] for r in best_layout]);axes[0].set_yticks(y,[label(r['metric']) for r in best_layout]);axes[0].invert_yaxis()
    axes[0].set(xlabel='Partial rank correlation with hydraulic γ\n(controlling count and equipment cost)',title='Whole-layout metrics')
    rows=list(records.values());metric='weighted_lost_length_fraction'
    scatter=axes[1].scatter([r[metric] for r in rows],[r['gamma'] for r in rows],c=[r['k'] for r in rows],cmap='viridis',s=14,alpha=.7)
    fig.colorbar(scatter,ax=axes[1],label='Valve count K');axes[1].set(xlabel='Length-weighted disconnected pipe-length fraction',ylabel='Archived full hydraulic vulnerability γ',title='Unique evaluated layouts',xlim=(0,None),ylim=(0,None))
    save(fig,'layout_metric_validation')
    for name,pairs_subset,associations in [('cached_valve_criticality',pairs,marginal_assoc),
                                          ('nsga_cached_valve_criticality',[p for p in pairs if p['nsga_anchor']],nsga_marginal_assoc or [])]:
        if not pairs_subset:continue
        fig,axes=plt.subplots(1,2,figsize=(11,4.7));metric='delta_weighted_lost_length_fraction'
        scatter=axes[0].scatter([r[metric] for r in pairs_subset],[r['delta_gamma'] for r in pairs_subset],c=[r['k'] for r in pairs_subset],s=15,cmap='viridis',alpha=.7)
        title=f'NSGA-II cached removals (n={len(pairs_subset)})' if name.startswith('nsga_') else f'All cached removals (n={len(pairs_subset)})'
        fig.colorbar(scatter,ax=axes[0],label='Parent valve count');axes[0].set(xlabel='Graph-only change in disconnected length score',ylabel='Cached hydraulic change Δγ after deletion',title=title)
        best=sorted([r for r in associations if r['partial_spearman_controlling_k'] is not None],key=lambda r:abs(r['partial_spearman_controlling_k']),reverse=True)[:10]
        y=np.arange(len(best));axes[1].barh(y,[r['partial_spearman_controlling_k'] for r in best]);axes[1].set_yticks(y,[label(r['metric']) for r in best]);axes[1].invert_yaxis();axes[1].set(xlabel='Partial rank correlation with Δγ (controlling K)',title='Contextual versus static importance')
        save(fig,name)
    front=[r for r in rows if 'cost_front' in r['roles']]
    fig,axes=plt.subplots(1,2,figsize=(11,4.7))
    for ax,metric in zip(axes,('weighted_lost_length_fraction','weighted_resistance_path_increase')):
        values=[r[metric] for r in front];colour_options={'vmin':0,'vmax':1} if min(values)==max(values)==0 else {}
        scatter=ax.scatter([r['cost']/1000 for r in front],[r['gamma'] for r in front],c=values,cmap='viridis',s=25,**colour_options)
        fig.colorbar(scatter,ax=ax,label=label(metric));ax.set(xlabel='Valve equipment cost [thousand EUR]',ylabel='Archived hydraulic γ',title='NSGA-II fronts coloured by graph metric',xlim=(0,None),ylim=(0,None));ax.grid(alpha=.2)
    save(fig,'pareto_graph_patterns')


def study(graph,run,output,controls_per_elite=3,max_layouts=3000,max_cached_deletions=5000,optimized_only=False):
    started=time.perf_counter();data=read(graph);model=GraphModel(data);run=Path(run).resolve();output=external_output(output);output.mkdir(parents=True,exist_ok=False)
    if not read(run/'analysis_status.json').get('report_valid'):raise ValueError('Validated completed NSGA-II run required')
    manifest=read(run/'manifest.json');catalog=read(run/'catalog.json')
    actual=[(c['id'],c['pipe'],c['end'],c['node']) for c in model.candidates]
    expected=[(c['id'],c['pipe'],c['end'],c['node']) for c in catalog['candidates']]
    if actual!=expected:raise ValueError('Graph/candidate catalog mismatch')
    for pipe in data['pipes']:
        old=next(p for p in catalog['pipes'] if p['name']==pipe['id'])
        if old['start']!=pipe['start'] or old['end']!=pipe['end'] or not math.isclose(old['length'],pipe['length_m'],rel_tol=1e-12):raise ValueError('Graph geometry mismatch')
    timings={};tick=time.perf_counter();features=model.candidate_features()
    for row in features:row['unit_cost_eur']=unit_cost(row['diameter_mm'])
    timings['candidate_features_s']=time.perf_counter()-tick
    if optimized_only:controls_per_elite=0
    records,elite,archives,archive_counts=cohort(run,model,controls_per_elite,max_layouts)
    print(f'Cohort: {len(records)} unique layouts; {len(elite)} best-per-K seed records',flush=True)
    tick=time.perf_counter();feature_assoc,folds=feature_associations(features,elite,records)
    timings['feature_associations_s']=time.perf_counter()-tick
    tick=time.perf_counter();metric_names=None
    for i,(key,row) in enumerate(records.items()):
        metrics=model.layout_metrics(row['positions']);row.update(metrics);metric_names=list(metrics)
        if (i+1)%50==0:print(f'Graph layout metrics: {i+1}/{len(records)}',flush=True)
    timings['layout_metrics_s']=time.perf_counter()-tick
    layout_assoc=layout_associations(records,metric_names)
    tick=time.perf_counter();pairs,marginal_assoc,marginal_coverage=cached_marginals(run,model,records,elite,features,max_cached_deletions,optimized_only)
    timings['cached_marginals_s']=time.perf_counter()-tick
    nsga_pairs=[p for p in pairs if p['nsga_anchor']]
    nsga_marginal_assoc=[]
    if nsga_pairs:
        for row in marginal_assoc:
            name=row['metric'];nsga_marginal_assoc.append(dict(metric=name,spearman_delta_gamma=correlation([p[name] for p in nsga_pairs],[p['delta_gamma'] for p in nsga_pairs]),
                partial_spearman_controlling_k=correlation([p[name] for p in nsga_pairs],[p['delta_gamma'] for p in nsga_pairs],[[p['k']] for p in nsga_pairs])))
    label_diagnostics=[]
    with EvaluationStore(run,readonly=True) as cache:
        for row in records.values():
            value=cache.get(json_hash(dict(context=manifest['context_sha256'],layout=row['positions'])))
            if value and value.get('status')=='ok':label_diagnostics.append((value['gamma']-value['gamma_approx'],value['nominal_shortfall']))
    write_csv(output/'candidate_features_and_importance.csv',features)
    private_rows=[dict(row,roles=';'.join(sorted(row['roles'])),seeds=';'.join(str(s) for s in sorted(row['seeds'])),positions=encode(row['positions'])) for row in records.values()]
    write_csv(output/'layout_metrics.csv',private_rows);write_csv(output/'cached_marginal_pairs.csv',pairs)
    ranking=sorted(features,key=lambda r:r['count_balanced_enrichment'],reverse=True)
    write_csv(output/'nsga_preferred_valves.csv',[dict(rank=rank,pipe=model.candidates[r['candidate_id']]['pipe'],end=model.candidates[r['candidate_id']]['end'],
               node=model.candidates[r['candidate_id']]['node'],**r) for rank,r in enumerate(ranking,1)])
    tick=time.perf_counter();plot_results(output,features,records,feature_assoc,folds,layout_assoc,pairs,marginal_assoc,nsga_marginal_assoc)
    timings['plots_s']=time.perf_counter()-tick
    aggregate=output/'aggregate';write_csv(aggregate/'candidate_associations.csv',feature_assoc);write_csv(aggregate/'layout_associations.csv',layout_assoc)
    write_csv(aggregate/'marginal_associations.csv',marginal_assoc);write_csv(aggregate/'seed_validation.csv',folds)
    write_csv(aggregate/'nsga_only_marginal_associations.csv',nsga_marginal_assoc)
    top=lambda rows,key:sorted([r for r in rows if r[key] is not None],key=lambda r:abs(r[key]),reverse=True)[:8]
    report=dict(prediction_inputs=['pipe topology','pipe length','pipe diameter','source locations'],new_hydraulic_solves=0,
                graph_nodes=model.n,physical_pipes=len(model.pipes),candidate_positions=len(features),sources=len(model.sources),
                cycle_rank=len(model.pipes)-model.n+1,source_two_path_nodes=len(model.nominal_second),
                archive_layouts_by_seed=archive_counts,unique_study_layouts=len(records),best_per_k_seed_records=len(elite),
                optimized_only=optimized_only,
                controls='none; NSGA-II best-per-count and cost-front only' if optimized_only else 'nearest archived equipment cost at identical K, within each seed; no arbitrary matching tolerance',
                controls_per_elite=controls_per_elite,marginal_coverage=marginal_coverage,
                memory_guards=dict(max_layouts=max_layouts,max_cached_deletions=max_cached_deletions),
                top_candidate_associations=top(feature_assoc,'spearman_enrichment'),
                top_layout_associations=top(layout_assoc,'partial_spearman_controlling_k_and_cost'),
                top_marginal_associations=top(marginal_assoc,'partial_spearman_controlling_k'),seed_validation=folds,
                top_nsga_only_marginal_associations=top(nsga_marginal_assoc,'partial_spearman_controlling_k'),
                constant_candidate_metrics=[name for name in features[0] if name not in ('candidate_id','elite_frequency','count_balanced_enrichment') and len({r[name] for r in features if r[name] is not None})<=1],
                constant_layout_metrics=[name for name in metric_names if len({r[name] for r in records.values()})<=1],
                hydraulic_label_diagnostics=dict(available_labels=len(label_diagnostics),
                    max_full_minus_demand_connectivity_gamma=max(abs(a) for a,b in label_diagnostics) if label_diagnostics else None,
                    max_nominal_shortfall=max(b for a,b in label_diagnostics) if label_diagnostics else None,
                    note='Diagnostics of stored labels only; actual demands never enter graph feature calculation'),
                katz_attenuation_fraction_of_inverse_spectral_radius=.85,
                timings=timings,total_elapsed_s=time.perf_counter()-started,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                versions=dict(networkx=nx.__version__,numpy=np.__version__),
                limitations=['Within-network evidence; seed holdout is not unseen-network validation',
                             'NSGA-II inclusion is optimizer preference, not causal valve importance',
                             'Marginal labels are conditional on the parent layout; missing cached deletions are not imputed',
                             'Undirected paths and common-roughness L/D^4.87 are structural proxies, not pressure/flow predictions',
                             'No actual nodal demands, elevations, roughness, pressures or hydraulic state are used in graph features'])
    write_json(aggregate/'report.json',report)
    write_json(output/'manifest.json',dict(graph_sha256=digest(graph),catalog_sha256=digest(run/'catalog.json'),input_sha256=manifest['input_sha256'],
               source_hashes={p.name:digest(p) for p in (Path(__file__),Path(__file__).with_name('graph_metrics.py'))},run=str(run),report_valid=True))
    print(json.dumps(report),flush=True);return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('command',choices=('features','rank','study'));parser.add_argument('--graph',required=True)
    parser.add_argument('--output',required=True);parser.add_argument('--run');parser.add_argument('--selection');parser.add_argument('--controls-per-elite',type=int,default=3)
    parser.add_argument('--ranking-metric',choices=('weighted_lost_length_fraction','weighted_lost_node_fraction','weighted_lost_volume_fraction'),default='weighted_lost_length_fraction')
    parser.add_argument('--max-layouts',type=int,default=3000);parser.add_argument('--max-cached-deletions',type=int,default=5000)
    parser.add_argument('--optimized-only',action='store_true',help='Only NSGA-II best-per-count and cost-front parent layouts; no controls or greedy parents')
    args=parser.parse_args()
    if not 0<=args.controls_per_elite<=20:parser.error('Controls must be between 0 and 20')
    if args.max_layouts<1 or args.max_cached_deletions<1:parser.error('Memory guards must be positive')
    if args.command=='features':
        out=external_output(args.output);out.mkdir(parents=True,exist_ok=False);write_csv(out/'candidate_features.csv',GraphModel(read(args.graph)).candidate_features())
    elif args.command=='rank':
        if not args.selection:parser.error('rank requires --selection (one canonical candidate ID per line)')
        positions=[int(value) for value in Path(args.selection).read_text().split()];model=GraphModel(read(args.graph))
        out=external_output(args.output);out.mkdir(parents=True,exist_ok=False)
        write_csv(out/'graph_valve_ranking.csv',model.rank_valves(positions,args.ranking_metric))
        write_json(out/'manifest.json',dict(graph_sha256=digest(args.graph),selection_sha256=digest(args.selection),ranking_metric=args.ranking_metric,new_hydraulic_solves=0))
    else:
        if not args.run:parser.error('study requires --run')
        study(Path(args.graph),Path(args.run),Path(args.output),args.controls_per_elite,args.max_layouts,args.max_cached_deletions,args.optimized_only)

if __name__=='__main__':main()
