"""Select fixed-count layouts using topology and pipe length, without hydraulics."""
import argparse
import json
from pathlib import Path
import subprocess
from graph_metrics import GraphModel
from workflow import digest,external_output,write_json

def export_graph(model,path):
    if len(model.ends)!=2*len(model.pipes):raise ValueError('Every pipe end must be eligible')
    n=model.n+len(model.pipes)
    with Path(path).open('w') as stream:
        stream.write(f'{n} {len(model.candidates)}\n')
        for i in range(model.n):stream.write(f'0 {int(i in model.sources)}\n')
        for p in model.pipes:stream.write(f'{p["length"]:.17g} 0\n')
        for c in model.candidates:
            pipe,_=model.candidate_index[c['id']]
            stream.write(f'{c["id"]} {model.node_index[c["node"]]} {model.n+pipe}\n')

def design(graph,binary,output,budgets):
    graph=Path(graph).resolve(strict=True);binary=Path(binary).resolve(strict=True)
    output=external_output(output);output.mkdir(parents=True,exist_ok=False)
    budgets=sorted(set(budgets));model=GraphModel(json.loads(graph.read_text()))
    if not budgets or any(type(k) is not int or not 0<=k<=len(model.candidates) for k in budgets):raise ValueError('Invalid budgets')
    native=output/'geometry_graph.txt';export_graph(model,native)
    with (output/'design.log').open('w') as log:
        subprocess.run([str(binary),'design',str(native),str(output/'selections'),*map(str,budgets)],stdout=log,stderr=subprocess.STDOUT,check=True)
    for k in budgets:
        row=json.loads((output/f'selections/layout_{k}.json').read_text());selection=model.selection(row['positions'])
        if len(selection)!=k:raise ValueError('Wrong design count')
        # Independent implementation, only for the selected delivery layouts.
        expected=model.loss_metrics(selection)['weighted_lost_length_fraction']
        if abs(expected-row['graph_length_score'])>2e-11:raise ValueError('Native/Python graph-score mismatch')
    status=json.loads((output/'selections/status.json').read_text())
    write_json(output/'manifest.json',dict(schema_version=1,graph_sha256=digest(graph),binary_sha256=digest(binary),
        source_hashes={p.name:digest(p) for p in (Path(__file__),Path(__file__).with_name('topologyGreedy.cpp'))},
        objective='length-weighted source-disconnected pipe-length fraction',start='all_pipe_ends',budgets=budgets,
        selection_inputs=['topology','pipe length','source locations'],hydraulic_solves=0,
        tie_rule='first canonical candidate within absolute 1e-14 of the current lower bound',status=status))
    return output

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--graph',required=True);p.add_argument('--binary',required=True)
    p.add_argument('--output',required=True);p.add_argument('--budgets',nargs='+',type=int,required=True);args=p.parse_args()
    design(args.graph,args.binary,args.output,args.budgets)
