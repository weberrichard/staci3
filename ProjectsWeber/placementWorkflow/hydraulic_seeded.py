#!/usr/bin/env python3
"""Private hydraulic NSGA-II warm start from independently evaluated designs."""
import argparse
from contextlib import ExitStack,closing
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import json
import math
import os
from pathlib import Path
import random
import shutil
import sqlite3
import subprocess
import sys
import time
from types import SimpleNamespace

from cache_store import EvaluationStore
from nsga2 import CONVERGENCE_DEFAULTS,nsga2_placements,settings
from valve_cost import MODEL,total_cost,unit_cost
from workflow import Evaluator,EvaluationFailed,digest,external_output,json_hash,prepare,validate,write_json

HERE=Path(__file__).resolve().parent
SOURCES=('hydraulic_seeded.py','workflow.py','methods.py','nsga2.py','valve_cost.py',
         'cache_store.py','compare.py','campaign.py')

def read(path):return json.loads(Path(path).read_text())
def state(root,status,**details):
    write_json(root/'status.json',dict(status=status,artifacts=artifact_paths(root),**details))
def artifact_paths(root):
    return sorted(str(p.relative_to(root)) for p in (root/'figures').glob('*')
                  if p.suffix in ('.png','.svg','.pdf','.csv','.txt'))
def physical_match(other,base):
    for key in ('input_sha256','catalog_sha256','evaluator_sha256'):
        if other[key]!=base[key]:raise ValueError('Incompatible physical identity: '+key)
    physics=other.get('physics',other.get('config',{}).get('physics'))
    if physics!=base['config']['physics']:raise ValueError('Incompatible hydraulic parameters')

def validate_data(data,positions,cost):
    if data is None or data.get('status')!='ok' or data.get('failed_solves',0)!=0:
        raise ValueError('Missing/failed full hydraulic evaluation')
    for key in ('gamma','sigma_gamma','gamma_approx','sigma_gamma_approx'):
        if type(data.get(key)) not in (int,float) or not math.isfinite(data[key]):
            raise ValueError('Missing/nonfinite full hydraulic metric')
    if not 0<=data['gamma']<=1 or data.get('actual_valves')!=len(positions):
        raise ValueError('Hydraulic gamma/count mismatch')
    diameters=data.get('valve_diameters_mm')
    if not isinstance(diameters,list) or len(diameters)!=len(positions):raise ValueError('Missing hydraulic valve diameters')
    if not math.isclose(total_cost(diameters)[0],cost,rel_tol=1e-12,abs_tol=1e-5):
        raise ValueError('Hydraulic equipment cost mismatch')

def hydraulic_rows(run,base):
    """Stream only archive minima and the full cost front, not all past layouts."""
    manifest=read(run/'manifest.json');physical_match(manifest,base)
    if manifest['valve_cost_model']!=MODEL:raise ValueError('Valve cost model changed')
    for path in sorted((run/'searches/nsga2').glob('*/archive.sqlite3')):
        with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
            has=db.execute("SELECT 1 FROM sqlite_master WHERE name='objective_metadata'").fetchone()
            if has:
                typed=db.execute("SELECT value FROM objective_metadata WHERE name='score_objective'").fetchone()
                if typed is None or typed[0]!='gamma':raise ValueError('Hydraulic archive objective mismatch')
            for p,g,c in db.execute('SELECT positions,gamma,valve_cost_eur FROM best ORDER BY k'):
                yield json.loads(p),g,c,run,manifest['context_sha256']
            best=math.inf
            for p,g,c in db.execute('SELECT positions,gamma,valve_cost_eur FROM layouts ORDER BY valve_cost_eur,gamma,positions'):
                if g<best:
                    best=g;yield json.loads(p),g,c,run,manifest['context_sha256']

def graph_rows(run,base):
    report=read(run/'aggregate/hydraulic_report.json');physical_match(report,base)
    if report['status']!='complete' or report['counts']['failures'] or report['selection_uses_hydraulics']:
        raise ValueError('Graph hydraulic assessment is not valid/complete')
    frozen_path=run/'frozen_placements.json';frozen_sha=digest(frozen_path)
    if frozen_sha!=report['frozen_placements_sha256']:raise ValueError('Frozen graph placements changed')
    frozen=read(frozen_path);evaluated=read(run/'hydraulic_results.json')
    if frozen['selection_uses_hydraulics'] or len(evaluated)!=report['layouts']:raise ValueError('Graph selection contract mismatch')
    lookup={r['layout_key']:r for r in evaluated}
    if len(lookup)!=len(evaluated) or set(lookup)!={r['layout_key'] for r in frozen['layouts']}:
        raise ValueError('Graph hydraulic cohort mismatch')
    context=json_hash(dict(input_sha256=base['input_sha256'],evaluator_sha256=base['evaluator_sha256'],
        policy=base['config']['candidate_policy'],physics=base['config']['physics'],frozen_placements_sha256=frozen_sha))
    for row in frozen['layouts']:
        p=row['positions'];r=lookup[row['layout_key']]
        if row['layout_key']!=json_hash(p) or r['n_valves']!=len(p):raise ValueError('Graph placement identity mismatch')
        if not math.isclose(row['valve_cost_eur'],r['valve_cost_eur'],rel_tol=1e-12,abs_tol=1e-5):raise ValueError('Graph assessment cost mismatch')
        yield p,r['gamma'],r['valve_cost_eur'],run/'hydraulic',context

def pareto(records):
    result=[];best=math.inf
    for r in sorted(records,key=lambda r:(r['valve_cost_eur'],r['score'],r['positions'])):
        if r['score']<best:result.append(r);best=r['score']
    return result
def spread(rows,limit):
    if len(rows)<=limit:return rows
    if limit<=0:return []
    if limit==1:return rows[:1]
    return [rows[round(i*(len(rows)-1)/(limit-1))] for i in range(limit)]
def population(records,size):
    # Reserve 10% for random exploration. Archive retains every imported point.
    capacity=size-max(1,size//10);front=pareto(records)
    chosen=spread(front,max(2,int(capacity*.85)));seen={tuple(r['positions']) for r in chosen}
    best={}
    for r in sorted(records,key=lambda r:(r['score'],r['valve_cost_eur'],r['positions'])):
        best.setdefault(len(r['positions']),r)
    rest=[best[k] for k in sorted(best) if tuple(best[k]['positions']) not in seen]
    chosen+=spread(rest,capacity-len(chosen));seen={tuple(r['positions']) for r in chosen}
    rest=[r for r in front if tuple(r['positions']) not in seen]
    chosen+=spread(rest,capacity-len(chosen))
    return [r['positions'] for r in chosen[:capacity]]

def config_for(job,base):
    return validate(dict(schema_version=1,input=base['config']['input'],evaluator=base['config']['evaluator'],
        candidate_policy=base['config']['candidate_policy'],physics=base['config']['physics'],
        budgets=base['resolved_budgets'],seeds=[job['seed']],evaluation_workers=job['workers'],
        evaluation_timeout_s=base['config'].get('evaluation_timeout_s',30),
        max_objective_evaluations=job['population']*job['generations'],
        methods=[dict(id='nsga2',strategy='nsga2',investment_objective='valve_cost_eur',
            population_size=job['population'],generations=job['generations'],max_time_s=job['max_hours']*3600,
            relocation_probability=.5,convergence=None if job['no_convergence'] else CONVERGENCE_DEFAULTS,
            resume_from=str(Path(job['resume_root'])/'runs'/job['name']/'searches/nsga2') if job['resume_root'] else None)]))

def build_run(root,job):
    base=read(Path(job['baseline'])/'manifest.json');run=root/'runs'/job['name'];run.mkdir(parents=True,exist_ok=False)
    config=config_for(job,base);write_json(run/'config.json',config)
    evaluator,catalog,manifest=prepare(config,run)
    try:
        physical_match(manifest,base)
        costs=[unit_cost(c['diameter_mm']) for c in catalog['candidates']];budgets=manifest['resolved_budgets'];records={}
        cache_count=0;slots=0;source_counts={}
        sources=[(Path(job['baseline']),False),*[(Path(p),False) for p in job['hydraulic_runs']],
                 *[(Path(p),True) for p in job['graph_runs']]]
        if job['resume_root']:sources.append((Path(job['resume_root'])/'runs'/job['name'],False))
        with ExitStack() as stack:
            stores={}
            for source,graph in sources:
                origin=str(source);source_counts[origin]=0
                for p,g,c,cache_run,context in (graph_rows(source,base) if graph else hydraulic_rows(source,base)):
                    if (not isinstance(p,list) or p!=sorted(set(p)) or len(p) not in budgets
                        or any(type(i) is not int or not 0<=i<len(costs) for i in p)):
                        raise ValueError('Source chromosome/candidate mismatch')
                    expected=math.fsum(costs[i] for i in p)
                    if not math.isclose(c,expected,rel_tol=1e-12,abs_tol=1e-5):raise ValueError('Source valve cost model mismatch')
                    if cache_run not in stores:stores[cache_run]=stack.enter_context(EvaluationStore(cache_run,readonly=True))
                    store=stores[cache_run];key=json_hash(dict(context=context,layout=p));data=store.get(key)
                    if store.selection(key)!=p:raise ValueError('Cached source placement mismatch')
                    validate_data(data,p,expected)
                    if not math.isclose(data['gamma'],g,rel_tol=1e-12,abs_tol=1e-14):raise ValueError('Source hydraulic score mismatch')
                    token=tuple(p);previous=records.get(token)
                    if previous is not None:
                        if not math.isclose(previous['score'],g,rel_tol=1e-12,abs_tol=1e-14):raise ValueError('Conflicting full hydraulic results')
                        continue
                    slots+=len(p)
                    if len(records)>=10000 or slots>2000000:raise ValueError('Warm archive exceeds bounded import size')
                    records[token]=dict(positions=p,score=g,valve_cost_eur=expected,score_objective='gamma')
                    evaluator.cache.put(json_hash(dict(context=manifest['context_sha256'],layout=p)),p,data,commit=False)
                    cache_count+=1;source_counts[origin]+=1
                    if cache_count%128==0:evaluator.cache.db.commit()
            evaluator.cache.db.commit()
        records=list(records.values())
        if {len(r['positions']) for r in records}!=set(budgets):raise ValueError('Warm archive must cover every requested count')
        initial=population(records,job['population']);front=pareto(records)
        write_json(run/'warm_archive.json',records);write_json(run/'initial_population.json',initial)
        report=dict(status='prepared',unique_cached_layouts=cache_count,initial_population=len(initial),
            random_population_slots=job['population']-len(initial),initial_pareto_points=len(front),
            sources=source_counts,selection_objective='full hydraulic gamma and equipment cost',
            new_hydraulic_solves=0,warm_archive_sha256=digest(run/'warm_archive.json'),
            population_sha256=digest(run/'initial_population.json'))
        write_json(run/'warm_start_report.json',report)
        return evaluator,catalog,manifest,config,records,initial,report
    except BaseException:
        evaluator.close();raise

def export_results(root,run,seed):
    out=root/'figures';out.mkdir(exist_ok=True)
    archive=run/f'searches/nsga2/{seed}/archive.sqlite3'
    from nsga2 import Archive
    with closing(Archive(archive,resume=True)) as a:
        front=list(a.front('valve_cost_eur'))
        counts=[dict(n_valves=k,gamma=g,valve_cost_eur=c) for k,g,c in a.db.execute('SELECT k,gamma,valve_cost_eur FROM best ORDER BY k')]
    with (out/'pareto_front.csv').open('w',newline='') as f:
        keys=('n_valves','gamma','valve_cost_eur');w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(front)
    with (out/'best_by_count.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(counts)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    initial=pareto(read(run/'warm_archive.json'))
    for scale in ('linear','logy','loglog'):
        fig,ax=plt.subplots(figsize=(9,5.6))
        for rs,y,label,color,marker,ls in [(initial,'score','Starting front','#777777','s','--'),
            (front,'gamma','Hydraulic NSGA-II','#0072B2','o','-')]:
            ax.plot([r['valve_cost_eur']/1000 for r in rs],[r[y] for r in rs],label=label,color=color,marker=marker,
                markerfacecolor='white',markersize=4,markevery=max(1,len(rs)//22),ls=ls,lw=1.5)
        ax.set(title='Pareto front',xlabel='Valve equipment cost [thousand EUR]',ylabel=r'Vulnerability, $\gamma$ [-]',ylim=(.02,.1))
        if scale!='linear':ax.set_yscale('log',nonpositive='mask')
        if scale=='loglog':ax.set_xscale('log',nonpositive='mask')
        else:ax.set_xlim(left=0)
        ax.grid(alpha=.22,which='both');ax.legend();fig.tight_layout()
        for ext in ('png','svg','pdf'):fig.savefig(out/f'pareto_front_{scale}.{ext}',dpi=250)
        plt.close(fig)

def worker(root,prepare_only=False):
    root=external_output(root);job=read(root/'job.json')
    with (root/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        for name,value in job['source_hashes'].items():
            if digest(HERE/name)!=value:raise ValueError('Frozen source changed: '+name)
        state(root,'preparing')
        evaluator=None
        try:
            evaluator,catalog,manifest,config,records,initial,report=build_run(root,job)
            if prepare_only:
                state(root,'prepared',warm_start=report);return
            run=root/'runs'/job['name'];method=config['methods'][0]
            def fitness_many(layouts,objective):
                if objective!='gamma':raise ValueError('Full hydraulic objective required')
                keys=list(dict.fromkeys(tuple(p) for p in layouts))
                def score(p):
                    try:return evaluator.evaluate(list(p),'full')[0]['gamma']
                    except EvaluationFailed:return math.inf
                with ThreadPoolExecutor(max_workers=job['workers']) as pool:values=list(pool.map(score,keys))
                by_key=dict(zip(keys,values));return [by_key[tuple(p)] for p in layouts]
            context=SimpleNamespace(seed=job['seed'],rng=random.Random(job['seed']),catalog=catalog,budgets=manifest['resolved_budgets'],
                max_objective_evaluations=config['max_objective_evaluations'],valve_unit_costs=[unit_cost(c['diameter_mm']) for c in catalog['candidates']],
                score_objective='gamma',fitness_many=fitness_many,evaluation_workers=job['workers'],evaluation_batch_size=job['workers'],
                search_directory=run/f"searches/nsga2/{job['seed']}",initial_population=initial,initial_evaluations=records,
                input_hash=manifest['input_sha256'],catalog_hash=manifest['catalog_sha256'],evaluator_hash=manifest['evaluator_sha256'],
                valve_cost_model=MODEL,physics=config['physics'])
            state(root,'running',warm_start=report)
            list(nsga2_placements(context,method));evaluator.verify_context()
            write_json(run/'hydraulic_counts.json',evaluator.counts)
            export_results(root,run,job['seed'])
            status=read(context.search_directory/'optimizer_status.json')
            (root/'figures/report.txt').write_text(json.dumps(dict(optimizer=status,new_hydraulic_counts=evaluator.counts,warm_start=report),indent=2)+'\n')
            state(root,'complete',optimizer=status,new_hydraulic_counts=evaluator.counts)
        except BaseException as e:
            state(root,'failed',error=repr(e));raise
        finally:
            if evaluator is not None:evaluator.close()

def launch(args,prepare_only=False):
    root=external_output(args.output)
    if root.exists():raise ValueError('Choose a new output directory')
    if not math.isfinite(args.max_hours) or args.max_hours<=0:raise ValueError('Positive finite MaxHours required')
    if args.seed<0 or not 1<=args.workers<=8:raise ValueError('Invalid seed/workers')
    base=read(Path(args.baseline)/'manifest.json')
    settings(dict(population_size=args.population,generations=args.generations,max_time_s=args.max_hours*3600,
        convergence=None if args.no_convergence else CONVERGENCE_DEFAULTS),base['resolved_budgets'],
        len(read(Path(args.baseline)/'catalog.json')['candidates']),args.population*args.generations)
    if base['valve_cost_model']!=MODEL:raise ValueError('Valve cost model changed')
    for key,field in [('input_sha256','input'),('evaluator_sha256','evaluator')]:
        if digest(base['config'][field])!=base[key]:raise ValueError('Baseline input/evaluator changed')
    for p in args.hydraulic_run:physical_match(read(Path(p)/'manifest.json'),base)
    for p in args.graph_run:physical_match(read(Path(p)/'aggregate/hydraulic_report.json'),base)
    hashes={n:digest(HERE/n) for n in SOURCES}
    if args.resume_root:
        old=read(Path(args.resume_root)/'job.json')
        if old['source_hashes']!=hashes or old['seed']!=args.seed or old['population']!=args.population:
            raise ValueError('Exact resume source/seed/population contract changed')
        if old['baseline']!=str(Path(args.baseline).resolve()) or old['graph_runs']!=[str(Path(p).resolve()) for p in args.graph_run]:
            raise ValueError('Resume starting-source contract changed')
        # A live run must not be copied as a completed checkpoint source.
        with (Path(args.resume_root)/'worker.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if read(Path(args.resume_root)/'status.json')['status'] not in ('complete','failed'):
            raise ValueError('Resume source has not stopped')
    root.mkdir(parents=True);snapshot=root/'code';snapshot.mkdir()
    for name in SOURCES:shutil.copy2(HERE/name,snapshot/name)
    job=dict(baseline=str(Path(args.baseline).resolve()),graph_runs=[str(Path(p).resolve()) for p in args.graph_run],
        hydraulic_runs=[str(Path(p).resolve()) for p in args.hydraulic_run],resume_root=str(Path(args.resume_root).resolve()) if args.resume_root else None,
        name='network50',seed=args.seed,workers=args.workers,population=args.population,generations=args.generations,
        max_hours=args.max_hours,no_convergence=args.no_convergence,source_hashes=hashes)
    write_json(root/'job.json',job);state(root,'starting')
    if prepare_only:worker(root,True);print(json.dumps(read(root/'status.json')));return
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    with (root/'worker.log').open('ab') as log:
        process=subprocess.Popen([sys.executable,str(snapshot/'hydraulic_seeded.py'),'worker','--output',str(root)],
            stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,close_fds=True,cwd=root,env=env)
    write_json(root/'process.json',dict(pid=process.pid,started=time.time()))
    print(json.dumps(dict(output=str(root),pid=process.pid,log=str(root/'worker.log'))),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('command',choices=('launch','plan','worker','status'))
    p.add_argument('--output',required=True);p.add_argument('--baseline')
    p.add_argument('--graph-run',action='append',default=[]);p.add_argument('--hydraulic-run',action='append',default=[])
    p.add_argument('--resume-root');p.add_argument('--seed',type=int,default=11);p.add_argument('--workers',type=int,default=4)
    p.add_argument('--population',type=int,default=512);p.add_argument('--generations',type=int,default=100000)
    p.add_argument('--max-hours',type=float,default=8.);p.add_argument('--no-convergence',action='store_true')
    a=p.parse_args()
    if a.command in ('launch','plan'):
        if not a.baseline:p.error('--baseline required')
        launch(a,a.command=='plan')
    elif a.command=='worker':worker(a.output)
    else:
        from campaign import status
        status(a.output)

if __name__=='__main__':main()
