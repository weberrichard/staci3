#!/usr/bin/env python3
"""Read-only plots from an interrupted archive. Never evaluates a layout."""
import argparse
import csv
import json
import math
from pathlib import Path
import sqlite3
from contextlib import closing
from analyze import read_generation_progress
from workflow import external_output


def snapshot(run,baseline,output,seed=11):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    manifest=json.loads((run/'manifest.json').read_text())
    old=json.loads((baseline/'manifest.json').read_text())
    if any(manifest[k]!=old[k] for k in ('input_sha256','evaluator_sha256','catalog_sha256')):
        raise ValueError('Snapshot and baseline physical identities differ')
    search=run/f'searches/nsga2/{seed}'
    with closing(sqlite3.connect((search/'archive.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as db:
        if db.execute('PRAGMA quick_check').fetchone()[0]!='ok': raise ValueError('Archive integrity check failed')
        best=list(db.execute('SELECT k,gamma,valve_cost_eur FROM best ORDER BY k'))
        count=db.execute('SELECT COUNT(*) FROM layouts').fetchone()[0]
        front=[]; lowest=math.inf
        for k,g,c in db.execute('SELECT k,gamma,valve_cost_eur FROM layouts ORDER BY valve_cost_eur,gamma,positions'):
            if g<lowest: front.append((k,g,c)); lowest=g
    with (baseline/'results.csv').open() as source: rows=list(csv.DictReader(source))
    greedy=[(int(r['n_valves']),float(r['gamma']),float(r['valve_cost_eur'])) for r in rows
            if r['method']=='criticality' and int(r['seed'])==seed]
    if not greedy:
        reference_seed=min(int(r['seed']) for r in rows if r['method']=='criticality')
        greedy=[(int(r['n_valves']),float(r['gamma']),float(r['valve_cost_eur'])) for r in rows
                if r['method']=='criticality' and int(r['seed'])==reference_seed]
    greedy.sort()
    progress,details=read_generation_progress(search/'progress.jsonl')
    generation=progress[-1]['generation']
    title=f'Network 6 — interrupted run, generation {generation} (not converged)'
    for metric in ('count','cost'):
        for scale in ('linear','logy','loglog'):
            fig,axis=plt.subplots(figsize=(8,5.5))
            def x(point): return point[0] if metric=='count' else point[2]/1000
            points=best if metric=='count' else front
            axis.plot([x(p) for p in points],[p[1] for p in points],color='#0072B2',label='NSGA-II archived results')
            axis.plot([x(p) for p in greedy],[p[1] for p in greedy],color='#D55E00',label='Earlier complete greedy path')
            for name,marker,color,label in [('original','*','black','Original network'),('N','s','#666666','N rule'),('N_minus_one','^','#CC79A7','N−1 rule')]:
                members=[r for r in rows if r['method']==name]
                axis.scatter([int(r['n_valves']) if metric=='count' else float(r['valve_cost_eur'])/1000 for r in members],
                             [float(r['gamma']) for r in members],color=color,marker=marker,s=65,label=label,zorder=5)
            axis.set(title=title,xlabel='Number of isolation valves' if metric=='count' else 'Valve equipment cost [thousand EUR]',ylabel='Relative demand shortfall, γ')
            if scale=='linear': axis.set(xlim=(0,None),ylim=(0,1.05))
            else:
                axis.set_yscale('log',nonpositive='mask')
                positive=[p[1] for p in best+greedy+front if p[1]>0]
                axis.set_ylim(10.**math.floor(math.log10(min(positive))),1.05)
                if scale=='loglog': axis.set_xscale('log',nonpositive='mask')
                else: axis.set_xlim(left=0)
            axis.grid(alpha=.22,which='both'); axis.legend(fontsize=8)
            fig.text(.5,.005,'Snapshot only; earlier work retained. Equipment costs only. Zero coordinates omitted on logarithmic axes.',ha='center',fontsize=6)
            fig.tight_layout(rect=(0,.025,1,1))
            for ext in ('png','svg'): fig.savefig(output/f'network6_{metric}_{scale}.{ext}',dpi=300)
            plt.close(fig)
    fig,axis=plt.subplots(figsize=(8,4.5))
    axis.plot([r['generation'] for r in progress],[r['normalized_hypervolume'] for r in progress])
    axis.set(title=title,xlabel='Completed generation',ylabel='Normalized archive hypervolume',xlim=(0,None),ylim=(0,None))
    axis.grid(alpha=.2); fig.tight_layout()
    for ext in ('png','svg'): fig.savefig(output/f'network6_convergence.{ext}',dpi=300)
    plt.close(fig)
    original=next(r for r in rows if r['method']=='original')
    within=[p for p in front if p[2]<=float(original['valve_cost_eur'])]
    cheaper=[p for p in front if p[1]<=float(original['gamma'])]
    summary=dict(status='interrupted_snapshot_not_converged',completed_generation=generation,
                 archived_layouts=count,count_coverage=len(best),pareto_points=len(front),
                 original=dict(k=int(original['n_valves']),gamma=float(original['gamma']),cost=float(original['valve_cost_eur'])),
                 best_within_original_cost=min(within,key=lambda p:p[1]) if within else None,
                 cheapest_no_worse_gamma=min(cheaper,key=lambda p:p[2]) if cheaper else None)
    (output/'report.txt').write_text('6. hálózat — megszakadt futás, nem konvergált.\n'+json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(summary),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--run',required=True); p.add_argument('--baseline',required=True); p.add_argument('--output',required=True)
    args=p.parse_args(); output=external_output(args.output); output.mkdir(parents=True,exist_ok=True)
    snapshot(Path(args.run),Path(args.baseline),output)
