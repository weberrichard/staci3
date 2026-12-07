#!/usr/bin/env python3
"""Detached, sequential NSGA-II refinement of validated private baseline runs."""
import argparse
import csv
import errno
import fcntl
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import sqlite3
import gzip
from contextlib import closing

from workflow import digest, external_output, json_hash, prepare, validate, write_json
from nsga2 import CONVERGENCE_DEFAULTS
from cache_store import EvaluationStore

HERE=Path(__file__).resolve().parent
SOURCE_FILES=('workflow.py','methods.py','nsga2.py','valve_cost.py','analyze.py','compare.py','campaign.py','cache_store.py','snapshot.py')


def read(path):
    return json.loads(Path(path).read_text())


def label(path):
    return Path(path).name.split('-')[0]


def latest_resume(baseline,root):
    """Select the newest compatible stopped generation, never a live run."""
    baseline=Path(baseline); identity=read(baseline/'manifest.json')
    best=baseline; best_generation=-1; best_time=0.
    for candidate in [baseline,*Path(root).glob('*/runs/'+label(baseline))]:
        try:
            with (candidate/'run.lock').open('rb') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                other=read(candidate/'manifest.json')
                if any(other[k]!=identity[k] for k in ('input_sha256','evaluator_sha256','catalog_sha256','valve_cost_model')): continue
                if other['config']['physics']!=identity['config']['physics']: continue
                generation=0; modified=0.
                for archive in (candidate/'searches/nsga2').glob('*/archive.sqlite3'):
                    with closing(sqlite3.connect(archive.resolve().as_uri()+'?mode=ro',uri=True)) as db:
                        if db.execute("SELECT 1 FROM sqlite_master WHERE name='checkpoint'").fetchone():
                            saved=db.execute('SELECT payload FROM checkpoint WHERE id=1').fetchone()
                            if saved: generation=max(generation,json.loads(gzip.decompress(saved[0]))['generation'])
                    progress=archive.with_name('progress.jsonl')
                    if progress.exists():
                        with progress.open() as source:
                            for line in source:
                                try: generation=max(generation,json.loads(line)['generation'])
                                except json.JSONDecodeError: pass
                    modified=max(modified,archive.stat().st_mtime)
                if (generation,modified)>(best_generation,best_time):
                    best,best_generation,best_time=candidate,generation,modified
        except (FileNotFoundError,BlockingIOError,sqlite3.DatabaseError,KeyError): continue
    return str(best.resolve())


def prepare_refinement(baseline,output,settings):
    """Use evaluated warm points and a frozen, single greedy reference path."""
    baseline=Path(baseline).resolve(); output=external_output(output)
    if not read(baseline/'analysis_status.json').get('report_valid'):
        raise ValueError('Baseline analysis is not validated')
    old=read(baseline/'manifest.json'); catalog=read(baseline/'catalog.json')
    recovery=Path(settings.get('resume_runs',{}).get(label(baseline),str(baseline))).resolve()
    previous=read(recovery/'manifest.json')
    if (previous['input_sha256']!=old['input_sha256'] or previous['evaluator_sha256']!=old['evaluator_sha256']
        or read(recovery/'catalog.json')!=catalog or previous['config']['physics']!=old['config']['physics']):
        raise ValueError('Resume run is physically incompatible with the baseline')
    if digest(old['config']['input'])!=old['input_sha256'] or digest(old['config']['evaluator'])!=old['evaluator_sha256']:
        raise ValueError('Baseline input or evaluator has changed')
    budgets=old['resolved_budgets']; seeds=settings['seeds']
    with (baseline/'results.csv').open() as source: rows=list(csv.DictReader(source))
    greedy_rows=[r for r in rows if r['method']=='criticality']
    greedy_seed=min(int(r['seed']) for r in greedy_rows)
    warm=[]; reference=[]
    recovered={}
    for path in (recovery/'searches/nsga2').glob('*/archive.sqlite3'):
        with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
            for k,gamma,positions,cost in db.execute('SELECT k,gamma,positions,valve_cost_eur FROM best'):
                if k not in recovered or gamma<recovered[k][0]: recovered[k]=(gamma,json.loads(positions),cost)
    for k in budgets:
        choices=[r for r in rows if r['method'] in ('nsga2','criticality') and int(r['n_valves'])==k]
        best=min(choices,key=lambda r:(float(r['gamma']),float(r['valve_cost_eur']),r['method'],int(r['seed'])))
        def positions(row):
            return read(baseline/'placements'/f"{row['method']}_{row['seed']}_{k}.json")['positions']
        chosen=positions(best)
        if k in recovered and recovered[k][0]<=float(best['gamma']): chosen=recovered[k][1]
        frozen=positions(next(r for r in greedy_rows if int(r['seed'])==greedy_seed and int(r['n_valves'])==k))
        for seed in seeds:
            warm.append(dict(seed=seed,n_valves=k,positions=chosen))
            reference.append(dict(seed=seed,n_valves=k,positions=frozen))
    output.mkdir(parents=True,exist_ok=False)
    contract=dict(schema_version=1,input_sha256=old['input_sha256'],catalog_sha256=digest(baseline/'catalog.json'))
    write_json(output/'warm.json',dict(**contract,placements=warm))
    write_json(output/'greedy-reference.json',dict(**contract,placements=reference))
    population=max(256,2**math.ceil(math.log2(max(budgets)+1)))
    config=dict(schema_version=1,input=old['config']['input'],evaluator=old['config']['evaluator'],
                candidate_policy=old['config']['candidate_policy'],physics=old['config']['physics'],
                budgets=budgets,seeds=seeds,evaluation_workers=settings['workers'],
                max_objective_evaluations=population*settings['generations'],evaluation_timeout_s=30,
                title=f'{label(baseline)}: count convergence refinement',
                methods=[dict(id='nsga2',strategy='nsga2',investment_objective='valve_cost_eur',
                              population_size=population,generations=settings['generations'],
                              max_time_s=settings['max_hours_per_seed']*3600,
                              convergence=settings['convergence'],relocation_probability=.5,
                              resume_from=str(recovery/'searches/nsga2'),
                              placements=str(output/'warm.json')),
                         dict(id='criticality',strategy='external',objective='gamma',
                              placements=str(output/'greedy-reference.json'))])
    config=validate(config); write_json(output/'config.json',config)
    evaluator,new_catalog,new=prepare(config,output)
    evaluator.close()
    if new_catalog!=catalog or new['input_sha256']!=old['input_sha256'] or new['evaluator_sha256']!=old['evaluator_sha256']:
        raise ValueError('Physical cache identity changed')
    if config['physics']!=old['config']['physics']: raise ValueError('Physics changed')
    seen=set(); started=time.monotonic()
    sources=list(dict.fromkeys((baseline,recovery)))
    with EvaluationStore(output) as target:
        for origin in sources:
            identity=read(origin/'manifest.json')
            with EvaluationStore(origin) as cache,(origin/'evaluation_trace.jsonl').open() as trace:
                for line in trace:
                    try: row=json.loads(line)
                    except json.JSONDecodeError: continue
                    key=row['layout_sha256']; token=(identity['context_sha256'],key)
                    if row['status']!='ok' or row['fidelity']!='full' or token in seen: continue
                    ids=cache.selection(key)
                    if key!=json_hash(dict(context=identity['context_sha256'],layout=ids)):
                        raise ValueError('Source cache hash mismatch')
                    data=cache.get(key)
                    if data is None or data.get('status')!='ok' or not math.isfinite(data['gamma']):
                        raise ValueError('Missing/invalid source cache result')
                    destination=json_hash(dict(context=new['context_sha256'],layout=ids))
                    present=target.get(destination)
                    if present is not None and not math.isclose(present['gamma'],data['gamma'],rel_tol=1e-12,abs_tol=1e-14):
                        raise ValueError('Conflicting physical results')
                    if present is None: target.put(destination,ids,data,commit=False)
                    seen.add(token)
                    if len(seen)%1000==0: target.db.commit()
        target.db.commit()
    write_json(output/'baseline_reuse.json',dict(baseline=str(baseline),context=old['context_sha256'],
               successful_cached_layouts=len(seen),cache_import_s=time.monotonic()-started,
               greedy_seed=greedy_seed,greedy_is_frozen_reference=True,
               recovery_run=str(recovery),
               warm_start='Best evaluated gamma per K from baseline NSGA-II and greedy'))
    return config


def report(run):
    summary=read(run/'analysis_summary.json'); searches=read(run/'searches.json')
    lines=[run.name+' — NSGA-II count convergence refinement',
           'Warm start: best baseline NSGA-II/greedy gamma per K; earlier effort is additional.',
           'Greedy is a frozen earlier path, repeated as a common reference; these are not independent greedy repeats.',
           f"Candidates: {summary['candidate_positions']}; counts 0..{summary['n_rule_count']}; seeds: {summary['seeds']}.",
           'Time limit finishes the active generation; count convergence requires stable best gamma at every K and tolerant monotonicity.',
           'Maximum time and generation-limit exits are not convergence claims. No curve smoothing or artificial points.',
           'Equipment costs only. A heuristic stopping test does not prove a global optimum.']
    for seed,values in summary['convergence'].items():
        status=values['optimizer_status']; search=searches[f'nsga2:{seed}']
        lines += [f"Seed {seed}: {status['termination']}; generations={status['generations_completed']}; wall_s={status['wall_s']:.3f}; new_native={search['executed']}",
                  f"Resume: {status.get('resume_kind')}; previous generation={status.get('resumed_from_generation',0)}; earlier evaluations={status.get('historical_evaluations',0)}",
                  'Settings: '+json.dumps(status.get('convergence_settings')),
                  'Diagnostics: '+json.dumps(status.get('count_convergence'))]
    for ref in summary['reference_benchmarks']:
        if ref['reference']=='original':
            for key in ('reference_gamma','reference_cost_eur','best_nsga2_within_cost','cheapest_nsga2_no_worse_gamma'):
                value=ref[key]
                if isinstance(value,dict): value={k:v for k,v in value.items() if k in ('n_valves','gamma','valve_cost_eur','seed')}
                lines.append(key+': '+json.dumps(value))
            break
    (run/'report.txt').write_text('\n'.join(lines)+'\n')


def artifacts(root):
    # Explicit aggregate-only whitelist. Never expose catalogs or raw results.
    paths=[]
    for path in (root/'figures').glob('*'):
        if path.suffix in ('.png','.svg'): paths.append(str(path.relative_to(root)))
    for run in (root/'runs').glob('*'):
        analysis=run/'analysis_status.json'
        if not analysis.exists() or not read(analysis).get('report_valid'): continue
        for name in ('vulnerability_vs_cost','vulnerability_vs_valves','nsga2_convergence'):
            for ext in ('.png','.svg'):
                path=run/(name+ext)
                if path.exists(): paths.append(str(path.relative_to(root)))
        if (run/'report.txt').exists(): paths.append(str((run/'report.txt').relative_to(root)))
    return sorted(paths)


def worker(root):
    root=external_output(root); job=read(root/'job.json')
    state=dict(status='running',pid=os.getpid(),networks={},artifacts=[],
               accepted_without_rerun={label(p):'accepted as converged by owner' for p in job['accepted_baselines']})
    write_json(root/'status.json',state)
    with (root/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            for baseline in job['baselines']:
                name=label(baseline); run=root/'runs'/name
                state['networks'][name]={'status':'preparing'}; write_json(root/'status.json',state)
                prepare_refinement(baseline,run,job['settings'])
                state['networks'][name]['status']='running'; write_json(root/'status.json',state)
                env=os.environ.copy(); env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
                with (run/'workflow.log').open('w') as log:
                    subprocess.run([sys.executable,str(HERE/'workflow.py'),'run','--config',str(run/'config.json'),'--output',str(run)],
                                   check=True,stdout=log,stderr=subprocess.STDOUT,env=env)
                with (run/'analysis.log').open('w') as log:
                    subprocess.run([sys.executable,str(HERE/'analyze.py'),'--run',str(run)],check=True,
                                   stdout=log,stderr=subprocess.STDOUT,env=env)
                report(run)
                state['networks'][name]['status']='complete'
                summary=read(run/'analysis_summary.json')
                state['networks'][name]['termination_by_seed']={seed:value['optimizer_status']['termination']
                                                              for seed,value in summary['convergence'].items()}
                state['artifacts']=artifacts(root); write_json(root/'status.json',state)
            from compare import compare
            runs={label(p):Path(p) for p in job['accepted_baselines']}
            runs.update({label(p):root/'runs'/label(p) for p in job['baselines']})
            order=sorted(runs,key=lambda name:(int(name[7:]) if name.startswith('network') and name[7:].isdigit() else 0,name))
            output=root/'figures'; output.mkdir()
            for scale in ('linear','logy','loglog'): compare([runs[name] for name in order],output,scale)
            state['status']='complete'
        except Exception as error:
            state.update(status='failed',error=str(error))
            raise
        finally:
            state['artifacts']=artifacts(root); write_json(root/'status.json',state)


def launch(args):
    root=external_output(args.output)
    if root.exists(): raise ValueError('Choose a new campaign directory')
    if len(set(args.seeds))!=len(args.seeds) or not args.seeds or any(s<0 for s in args.seeds):
        raise ValueError('Seeds must be unique nonnegative integers')
    if not math.isfinite(args.max_hours_per_seed) or args.max_hours_per_seed<=0: raise ValueError('Time must be positive')
    baselines=[str(Path(p).resolve()) for p in args.baseline]
    accepted=[str(Path(p).resolve()) for p in args.accepted_baseline]
    if len({label(p) for p in baselines+accepted})!=len(baselines+accepted): raise ValueError('Duplicate network labels')
    for path in baselines+accepted:
        if not read(Path(path)/'analysis_status.json').get('report_valid'): raise ValueError('Baseline is not validated')
    options={key:getattr(args,key) for key in CONVERGENCE_DEFAULTS}
    # Fail before detaching for invalid optimizer parameters.
    from nsga2 import settings as validate_settings
    validate_settings(dict(generations=args.generations,convergence=options,max_time_s=args.max_hours_per_seed*3600))
    root.mkdir(parents=True); snapshot=root/'code'; snapshot.mkdir()
    for name in SOURCE_FILES: shutil.copy2(HERE/name,snapshot/name)
    revision=subprocess.run(['git','-C',str(HERE),'rev-parse','HEAD'],capture_output=True,text=True)
    if revision.returncode==0: (snapshot/'SOURCE_REVISION').write_text(revision.stdout.strip()+'\n')
    hours=args.max_hours_per_seed
    if args.max_hours_per_network is not None:
        if not math.isfinite(args.max_hours_per_network) or args.max_hours_per_network<=0: raise ValueError('Network time must be positive')
        hours=args.max_hours_per_network/len(args.seeds)
    recoveries={label(p):str(Path(p).resolve()) for p in args.resume_run}
    if args.resume_latest_root:
        for baseline in baselines: recoveries[label(baseline)]=latest_resume(baseline,args.resume_latest_root)
    if set(recoveries)-{label(p) for p in baselines}: raise ValueError('Resume run has no matching network baseline')
    settings=dict(seeds=args.seeds,workers=args.workers,generations=args.generations,
                  max_hours_per_seed=hours,convergence=options,resume_runs=recoveries)
    write_json(root/'job.json',dict(baselines=baselines,accepted_baselines=accepted,settings=settings,
               source_hashes={name:digest(snapshot/name) for name in SOURCE_FILES}))
    write_json(root/'status.json',dict(status='starting',networks={},artifacts=[]))
    with (root/'campaign.log').open('ab') as log:
        process=subprocess.Popen([sys.executable,str(snapshot/'campaign.py'),'worker','--output',str(root)],
                                 stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,
                                 start_new_session=True,close_fds=True,cwd=root)
    write_json(root/'process.json',dict(pid=process.pid,started=time.time()))
    print(json.dumps(dict(output=str(root),pid=process.pid,log=str(root/'campaign.log'),resume_sources=recoveries)),flush=True)


def status(root):
    root=external_output(root); state=read(root/'status.json')
    state['progress']={}
    for run in (root/'runs').glob('*'):
        for path in (run/'searches/nsga2').glob('*/progress.jsonl'):
            last=None
            with path.open() as source:
                for line in source:
                    try: last=json.loads(line)
                    except json.JSONDecodeError: pass  # writer may be appending the last line
            if last:
                state['progress'][run.name+':'+path.parent.name]={key:last.get(key) for key in
                    ('generation','evaluations','elapsed_s','count_convergence')}
    print(json.dumps(state),flush=True)


def stop(root):
    root=external_output(root)
    pid=read(root/'process.json')['pid']
    command=Path(f'/proc/{pid}/cmdline')
    if not command.exists(): raise ValueError('Campaign process has already exited')
    argv=command.read_bytes().decode().split('\0')
    if str(root/'code/campaign.py') not in argv or 'worker' not in argv or os.getpgid(pid)!=pid:
        raise ValueError('PID no longer identifies this campaign process group')
    os.killpg(pid,signal.SIGTERM)
    state=read(root/'status.json'); state.update(status='stopped',artifacts=artifacts(root))
    write_json(root/'status.json',state)
    print(json.dumps(dict(status='stopped',pid=pid)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=('launch','worker','status','stop'))
    parser.add_argument('--output',required=True)
    parser.add_argument('--baseline',action='append',default=[])
    parser.add_argument('--resume-run',action='append',default=[])
    parser.add_argument('--resume-latest-root')
    parser.add_argument('--accepted-baseline',action='append',default=[])
    parser.add_argument('--seeds',type=int,nargs='+',default=[11,23,37])
    parser.add_argument('--max-hours-per-seed',type=float,default=6.)
    parser.add_argument('--max-hours-per-network',type=float)
    parser.add_argument('--workers',type=int,choices=range(1,9),default=8)
    parser.add_argument('--generations',type=int,default=100000)
    for name,value in CONVERGENCE_DEFAULTS.items():
        parser.add_argument('--'+name.replace('_','-'),type=type(value),default=value)
    args=parser.parse_args()
    if args.command=='launch':
        if not args.baseline: parser.error('launch requires --baseline')
        launch(args)
    elif args.command=='worker': worker(args.output)
    elif args.command=='status': status(args.output)
    else: stop(args.output)


if __name__=='__main__': main()
