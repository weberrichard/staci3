"""Geometry-only NSGA-II: G_L and equipment cost. No hydraulic evaluator accepted."""
import argparse
import ctypes as ct
import csv
import json
import importlib.metadata
import math
import platform
from pathlib import Path
import random
import resource
import sqlite3
import time
from types import SimpleNamespace
import numpy as np
from graph_metrics import GraphModel
from topology_design import export_graph
from graph_demands import load_demands,export_demand_vector
from nsga2 import nsga2_placements
from valve_cost import MODEL,unit_cost
from workflow import digest,external_output,json_hash,write_json

SCORE='graph_length_score'
DEMAND_SCORE='graph_demand_score'

class BatchScorer:
    """One immutable native graph; per-layout native scratch is thread-local."""
    def __init__(self,library,geometry,workers=1,demands_file=None):
        if type(workers) is not int or not 1<=workers<=32:raise ValueError('Workers must be 1..32')
        self.workers=workers;self.handle=None;self.lib=ct.CDLL(str(Path(library).resolve(strict=True)))
        self.lib.topology_score_api_version.restype=ct.c_int
        if self.lib.topology_score_api_version()!=1:raise ValueError('Unsupported native score ABI')
        self.lib.topology_graph_open.argtypes=[ct.c_char_p,ct.c_char_p,ct.c_size_t];self.lib.topology_graph_open.restype=ct.c_void_p
        self.lib.topology_graph_close.argtypes=[ct.c_void_p];self.lib.topology_graph_close.restype=None
        self.lib.topology_graph_score_batch.argtypes=[ct.c_void_p,ct.POINTER(ct.c_int),ct.POINTER(ct.c_int64),ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_char_p,ct.c_size_t]
        self.lib.topology_graph_score_batch.restype=ct.c_int
        error=ct.create_string_buffer(512);geometry_path=str(Path(geometry).resolve(strict=True)).encode()
        if demands_file:
            if not hasattr(self.lib,'topology_graph_open_with_demands'):raise ValueError('Native library lacks demand objective support')
            self.lib.topology_graph_open_with_demands.argtypes=[ct.c_char_p,ct.c_char_p,ct.c_char_p,ct.c_size_t];self.lib.topology_graph_open_with_demands.restype=ct.c_void_p
            self.handle=self.lib.topology_graph_open_with_demands(geometry_path,str(Path(demands_file).resolve(strict=True)).encode(),error,len(error))
        else:self.handle=self.lib.topology_graph_open(geometry_path,error,len(error))
        if not self.handle:raise ValueError(error.value.decode())

    def score(self,layouts):
        if not self.handle:raise RuntimeError('Scorer is closed')
        if not layouts:return []
        if len(layouts)>4096:raise ValueError('Batch exceeds bounded size')
        if sum(map(len,layouts))>2000000:raise ValueError('Batch exceeds bounded candidate storage')
        if any(any(type(i) is not int or i<0 or i>2**31-1 for i in p) for p in layouts):raise ValueError('Canonical integer candidates required')
        offsets=np.zeros(len(layouts)+1,dtype=np.int64);offsets[1:]=np.cumsum([len(p) for p in layouts])
        positions=np.array([i for p in layouts for i in p],dtype=np.int32);result=np.empty(len(layouts),dtype=np.float64)
        error=ct.create_string_buffer(512)
        code=self.lib.topology_graph_score_batch(self.handle,positions.ctypes.data_as(ct.POINTER(ct.c_int)),offsets.ctypes.data_as(ct.POINTER(ct.c_int64)),
            len(layouts),self.workers,result.ctypes.data_as(ct.POINTER(ct.c_double)),error,len(error))
        if code or not np.isfinite(result).all():raise ValueError(error.value.decode() or 'Nonfinite graph score')
        return result.tolist()

    def close(self):
        if getattr(self,'handle',None):self.lib.topology_graph_close(self.handle);self.handle=None
    def __enter__(self):return self
    def __exit__(self,*args):self.close()
    def __del__(self):self.close()

class GraphFitness:
    """Main-thread SQLite cache, with bounded native batches and no RAM history."""
    def __init__(self,scorer,path,objective=SCORE,context_hash=None):
        if objective not in (SCORE,DEMAND_SCORE):raise ValueError('Unknown graph objective')
        self.scorer=scorer;self.objective=objective;self.db=sqlite3.connect(path)
        self.db.execute('PRAGMA cache_size=-2048');self.db.execute('PRAGMA temp_store=FILE')
        self.db.execute('CREATE TABLE IF NOT EXISTS scores(positions TEXT PRIMARY KEY,score REAL)')
        self.db.execute('CREATE TABLE IF NOT EXISTS score_context(id INTEGER PRIMARY KEY,payload TEXT)')
        binding=json.dumps(dict(objective=objective,context=context_hash),sort_keys=True)
        old=self.db.execute('SELECT payload FROM score_context WHERE id=1').fetchone()
        if (old and old[0]!=binding) or (not old and self.db.execute('SELECT COUNT(*) FROM scores').fetchone()[0]):
            self.db.close();raise ValueError('Graph score cache context mismatch')
        self.db.execute('INSERT OR REPLACE INTO score_context VALUES(1,?)',(binding,));self.db.commit()
        self.requests=self.cache_hits=self.executed=0;self.native_s=0.
    def many(self,layouts,objective):
        if objective!=self.objective:raise ValueError('Graph fitness objective mismatch')
        keys=[json.dumps(p,separators=(',',':')) for p in layouts];values={};missing={}
        self.requests+=len(layouts)
        for key,p in zip(keys,layouts):
            if key in values:self.cache_hits+=1;continue
            if key in missing:self.cache_hits+=1;continue
            row=self.db.execute('SELECT score FROM scores WHERE positions=?',(key,)).fetchone()
            if row is not None:values[key]=row[0];self.cache_hits+=1
            else:missing[key]=p
        if missing:
            tick=time.perf_counter();scores=self.scorer.score(list(missing.values()));self.native_s+=time.perf_counter()-tick
            for key,score in zip(missing,scores):values[key]=score
            self.db.executemany('INSERT INTO scores VALUES(?,?)',[(key,values[key]) for key in missing]);self.db.commit();self.executed+=len(missing)
        return [values[key] for key in keys]
    def close(self):self.db.close()

def run(graph,library,output,max_valves,population=512,generations=20,seeds=(11,),workers=4,max_seconds=None,resume_run=None,demands=None):
    started=time.perf_counter();graph=Path(graph).resolve(strict=True);library=Path(library).resolve(strict=True);output=external_output(output)
    if type(max_valves) is not int or max_valves<1:raise ValueError('Positive maximum valve count required')
    if type(generations) is not int or generations<1 or type(population) is not int or not max(4,max_valves+1)<=population<=1000:raise ValueError('Population must cover every requested count and be <=1000')
    if not seeds or any(type(s) is not int or s<0 for s in seeds) or len(set(seeds))!=len(seeds):raise ValueError('Unique nonnegative integer seeds required')
    if max_seconds is not None and (not math.isfinite(max_seconds) or max_seconds<=0):raise ValueError('Positive finite time limit required')
    model=GraphModel(json.loads(graph.read_text()));size=len(model.candidates)
    demand_values=load_demands(demands,model,digest(graph)) if demands else None
    objective=DEMAND_SCORE if demands else SCORE
    if max_valves>size or population*size>2000000:raise ValueError('Count range or bounded population memory limit exceeded')
    options=dict(objective=objective,investment_objective='valve_cost_eur',population_size=population,generations=generations,
        relocation_probability=.5,max_time_s=max_seconds)
    contract=dict(population_size=population,relocation_probability=.5,crossover_probability=.9,mutation_probability=None,max_valves=max_valves)
    manifest=dict(schema_version=1,score_objective=objective,input_sha256=digest(graph),demands_sha256=digest(demands) if demands else None,catalog_sha256=json_hash(json.loads(graph.read_text())['candidates']),
        evaluator_sha256=digest(library),valve_cost_model=MODEL,config=dict(physics=dict(graph_objective=objective,demands_sha256=digest(demands) if demands else None)),algorithm_contract=contract,
        versions=dict(python=platform.python_version(),numpy=np.__version__,pymoo=importlib.metadata.version('pymoo')),
        selection_inputs=['topology','pipe length','diameter for cost only','source locations']+(['base nodal demands'] if demands else []),hydraulic_solves=0,
        source_hashes={p.name:digest(p) for p in (Path(__file__),*[Path(__file__).with_name(n) for n in ('nsga2.py','topologyScore.cpp','topologyGreedy.cpp','graph_metrics.py','graph_demands.py','topology_design.py','valve_cost.py')])})
    if resume_run:
        resume_run=Path(resume_run).resolve(strict=True);old=json.loads((resume_run/'manifest.json').read_text())
        for key in ('score_objective','input_sha256','demands_sha256','catalog_sha256','evaluator_sha256','valve_cost_model','algorithm_contract','source_hashes','versions'):
            if old.get(key)!=manifest[key]:raise ValueError('Graph resume contract changed: '+key)
        for seed in seeds:
            if not (resume_run/f'searches/nsga2/{seed}/archive.sqlite3').exists():raise ValueError('Missing resume seed')
        options['resume_from']=str(resume_run/'searches/nsga2')
    output.mkdir(parents=True,exist_ok=False);manifest.update(options=options,seeds=list(seeds),workers=workers,resume_run=str(resume_run) if resume_run else None)
    write_json(output/'manifest.json',manifest);geometry=output/'geometry_graph.txt';export_graph(model,geometry)
    demand_vector=output/'demand_vector.txt' if demands else None
    if demands:export_demand_vector(model,demand_values,demand_vector)
    costs=[unit_cost(model.pipes[model.candidate_index[i][0]]['diameter']*1000) for i in range(size)];selected=[];statuses=[]
    with BatchScorer(library,geometry,workers,demands_file=demand_vector) as scorer:
        fitness=GraphFitness(scorer,output/'score_cache.sqlite3',objective,context_hash=json_hash(manifest))
        try:
            for seed in seeds:
                directory=output/f'searches/nsga2/{seed}'
                context=SimpleNamespace(budgets=list(range(max_valves+1)),catalog=dict(candidates=model.candidates),seed=seed,rng=random.Random(seed),
                    valve_unit_costs=costs,max_objective_evaluations=population*generations,search_directory=directory,
                    score_objective=objective,evaluation_workers=workers,evaluation_batch_size=population,fitness_many=fitness.many,
                    input_hash=manifest['input_sha256'],catalog_hash=manifest['catalog_sha256'],evaluator_hash=manifest['evaluator_sha256'],
                    valve_cost_model=MODEL,physics=manifest['config']['physics'])
                for k,positions in nsga2_placements(context,options):selected.append(dict(seed=seed,n_valves=k,positions=positions))
                status=json.loads((directory/'optimizer_status.json').read_text());statuses.append(dict(seed=seed,**status))
            counts=dict(requests=fitness.requests,cache_hits=fitness.cache_hits,executed=fitness.executed,native_s=fitness.native_s)
        finally:fitness.close()
    write_json(output/'selected_layouts.json',selected)
    report=dict(status='complete',score_objective=objective,hydraulic_solves=0,workers=workers,counts=counts,seeds=statuses,
        elapsed_s=time.perf_counter()-started,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    write_json(output/'report.json',report)
    # Explicit graph labels in exported fronts. The shared optimizer's legacy
    # SQLite column `gamma` is an internal generic score, typed by objective_metadata.
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--graph',required=True);p.add_argument('--library',required=True);p.add_argument('--output',required=True)
    p.add_argument('--max-valves',type=int,required=True);p.add_argument('--population',type=int,default=512);p.add_argument('--generations',type=int,default=20)
    p.add_argument('--seeds',type=int,nargs='+',default=[11]);p.add_argument('--workers',type=int,default=4);p.add_argument('--max-seconds',type=float);p.add_argument('--resume-run');p.add_argument('--demands')
    a=p.parse_args();print(json.dumps(run(a.graph,a.library,a.output,a.max_valves,a.population,a.generations,a.seeds,a.workers,a.max_seconds,a.resume_run,a.demands),indent=2))
