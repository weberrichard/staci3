"""Bounded geometry-only throughput benchmark; no optimizer or hydraulics."""
import argparse,json,math,resource,statistics,time
from pathlib import Path
import numpy as np
from graph_nsga2 import BatchScorer
from graph_metrics import GraphModel
from topology_design import export_graph
from workflow import digest,external_output,write_json

def benchmark(graph,library,output,max_valves,samples=2048,workers=(1,2,4,8),repeats=3):
    if not 16<=samples<=8192 or not 1<=repeats<=5:raise ValueError('Bounded samples 16..8192, repeats 1..5 required')
    model=GraphModel(json.loads(Path(graph).read_text()));size=len(model.candidates)
    if not 1<=max_valves<=size:raise ValueError('Invalid count limit')
    out=external_output(output);out.mkdir(parents=True,exist_ok=False);geometry=out/'geometry_graph.txt';export_graph(model,geometry)
    rng=np.random.default_rng(741921)
    layouts=[sorted(rng.choice(size,size=i%(max_valves+1),replace=False).tolist()) for i in range(samples)]
    timings=[];reference=None
    for w in workers:
        measured=[]
        with BatchScorer(library,geometry,w) as scorer:
            scorer.score(layouts[:32])
            for repeat in range(repeats):
                tick=time.perf_counter();scores=[]
                for start in range(0,samples,512):scores.extend(scorer.score(layouts[start:start+512]))
                measured.append(time.perf_counter()-tick)
                if reference is None:reference=scores
                if scores!=reference:raise ValueError('Parallel score mismatch')
        seconds=statistics.median(measured);timings.append(dict(workers=w,samples=samples,median_s=seconds,evaluations_per_s=samples/seconds,
            per_repeat_s=measured,relative_to_one_thread=timings[0]['median_s']/seconds if timings else 1.))
    report=dict(hydraulic_solves=0,graph_sha256=digest(graph),library_sha256=digest(library),max_valves=max_valves,samples=samples,
        bounded_batch=512,measurement='Native batches with Python packing; no cache, NSGA/archive/checkpoint overhead excluded',results=timings,
        peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    write_json(out/'report.json',report);return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--graph',required=True);p.add_argument('--library',required=True);p.add_argument('--output',required=True)
    p.add_argument('--max-valves',type=int,required=True);p.add_argument('--samples',type=int,default=2048);p.add_argument('--workers',nargs='+',type=int,default=[1,2,4,8]);p.add_argument('--repeats',type=int,default=3)
    a=p.parse_args();print(json.dumps(benchmark(a.graph,a.library,a.output,a.max_valves,a.samples,a.workers,a.repeats),indent=2))
