"""Strict demand sidecar for graph design, without pressures/flows/roughness."""
import argparse,json,math,subprocess,tempfile
from pathlib import Path
from workflow import digest,external_output,write_json
from graph_metrics import GraphModel

def load_demands(path,model,graph_sha256):
    data=json.loads(Path(path).read_text())
    allowed={'schema_version','kind','hydraulic_solves','total_demand_m3_s','nodes','graph_sha256'}
    if set(data)!=allowed or data['schema_version']!=1 or data['kind']!='graph_base_demands' or data['hydraulic_solves']!=0:
        raise ValueError('Strict graph demand contract required')
    if data['graph_sha256']!=graph_sha256:raise ValueError('Demand/graph identity mismatch')
    values=[0.]*model.n;seen=set()
    for row in data['nodes']:
        if set(row)!={'id','base_demand_m3_s'} or row['id'] not in model.node_index or row['id'] in seen:raise ValueError('Unknown/duplicate demand node')
        q=row['base_demand_m3_s']
        if type(q) not in (int,float) or not math.isfinite(q) or q<0:raise ValueError('Nonnegative finite base demand required')
        values[model.node_index[row['id']]]+=q;seen.add(row['id'])
    if seen!=set(model.node_index):raise ValueError('Every raw graph node needs an explicit demand, including zeros')
    total=math.fsum(values)
    declared=data['total_demand_m3_s']
    if type(declared) not in (int,float) or not math.isfinite(declared) or not total>0 or not math.isclose(total,declared,rel_tol=1e-12,abs_tol=0.):
        raise ValueError('Positive demand total mismatch')
    return values

def export_native_demands(inp,graph,evaluator,output):
    graph=Path(graph).resolve(strict=True);output=external_output(output)
    if output.exists():raise ValueError('Demand output already exists')
    with tempfile.TemporaryDirectory(prefix='staci-demand-export-') as name:
        root=Path(name)
        for action in ('graph','demands'):
            with (root/f'{action}.log').open('w') as stream:
                subprocess.run([str(Path(evaluator).resolve(strict=True)),'--action',action,'--input',str(Path(inp).resolve(strict=True)),
                    '--policy','all_pipe_ends','--output',str(root/f'{action}.json')],stdout=stream,stderr=subprocess.STDOUT,check=True,timeout=60)
        if json.loads((root/'graph.json').read_text())!=json.loads(graph.read_text()):raise ValueError('Input geometry does not match the fixed graph')
        data=json.loads((root/'demands.json').read_text());data['graph_sha256']=digest(graph)
        write_json(root/'bound.json',data);load_demands(root/'bound.json',GraphModel(json.loads(graph.read_text())),digest(graph))
        write_json(output,data)
    return output

def export_demand_vector(model,demands,path):
    if len(demands)!=model.n:raise ValueError('Logical demand size mismatch')
    with Path(path).open('w') as stream:
        stream.write(f'{model.n+len(model.pipes)}\n')
        for q in demands:stream.write(f'{q:.17g}\n')
        for _ in model.pipes:stream.write('0\n')

def demand_score_reference(model,positions,demands):
    """Independent explicit failure-scenario definition for testing."""
    _,roots,segments=model.segments(positions);total=math.fsum(demands);score=0.
    for shut,pipes in segments.items():
        failure_weight=math.fsum(model.pipes[i]['length'] for i in pipes)/model.total_length
        reached=model._reachable(roots,shut)
        score+=failure_weight*math.fsum(q for i,q in enumerate(demands) if i not in reached)/total
    return score

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--graph',required=True)
    p.add_argument('--evaluator',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    export_native_demands(a.input,a.graph,a.evaluator,a.output)
