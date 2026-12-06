#!/usr/bin/env python3
"""Publication plots of validated private analyses; no topology is read."""
import argparse
import csv
import json
import math
from pathlib import Path
import textwrap

from workflow import external_output


def load(path, limit=None):
    with path.open(newline="", encoding="utf-8") as source:
        rows=[]
        for row in csv.DictReader(source):
            rows.append(row)
            if limit is not None and len(rows)>2*limit:
                rows=rows[::2]
        return rows


def compare(runs, output, scale="linear"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    ncols = 2 if len(runs)>1 else 1
    nrows = math.ceil(len(runs)/ncols)
    if scale not in ("linear", "logy", "loglog"):
        raise ValueError("Unknown comparison scale")
    positive_gamma=[]
    if scale!="linear":
        for run in runs:
            for row in load(run/"comparison_by_count.csv"):
                positive_gamma.extend(float(value) for key,value in row.items()
                                      if "_gamma_" in key and math.isfinite(float(value)) and float(value)>0)
            for row in load(run/"results.csv"):
                if math.isfinite(float(row["gamma"])) and float(row["gamma"])>0:
                    positive_gamma.append(float(row["gamma"]))
            for row in load(run/"pooled_cost_front.csv",limit=10000):
                if math.isfinite(float(row["gamma"])) and float(row["gamma"])>0:
                    positive_gamma.append(float(row["gamma"]))
        if not positive_gamma:
            raise ValueError("Logarithmic plots need a positive vulnerability value")
        lower_gamma=10.**math.floor(math.log10(min(positive_gamma)))
    colors = {"nsga2":"#0072B2", "criticality":"#D55E00",
              "N":"#666666", "N_minus_one":"#CC79A7", "original":"#000000"}
    labels = {"nsga2":"NSGA-II cost–vulnerability", "criticality":"Greedy vulnerability",
              "N":"N rule", "N_minus_one":"N−1 rule", "original":"Original network"}
    for metric in ("cost","count"):
        fig, axes = plt.subplots(nrows,ncols,figsize=(8,5.5) if len(runs)==1 else (6*ncols,4.2*nrows),squeeze=False)
        for axis, run in zip(axes.flat,runs):
            state=json.loads((run/"analysis_status.json").read_text())
            if state.get("status")!="complete" or not state.get("report_valid"):
                raise ValueError(f"Analysis is not validated: {run}")
            report=json.loads((run/"analysis_summary.json").read_text())
            table=load(run/"comparison_by_count.csv")
            if metric=="cost":
                front=load(run/"pooled_cost_front.csv",limit=10000)
                axis.plot([float(r["valve_cost_eur"])/1000 for r in front],
                          [float(r["gamma"]) for r in front],"o-",markersize=3,linewidth=1.5,
                          color=colors["nsga2"],label=labels["nsga2"])
                axis.plot([float(r["criticality_valve_cost_eur_mean"])/1000 for r in table],
                          [float(r["criticality_gamma_mean"]) for r in table],"o-",markersize=2,linewidth=1.2,
                          color=colors["criticality"],label=labels["criticality"]+" (seed mean)")
            else:
                x=[int(r["n_valves"]) for r in table]
                for method in ("nsga2","criticality"):
                    axis.plot(x,[float(r[method+"_gamma_mean"]) for r in table],
                              marker="o",markersize=3,linewidth=1.5,
                              color=colors[method],label=labels[method]+" (best/K mean)")
                    axis.fill_between(x,[float(r[method+"_gamma_min"]) for r in table],
                                      [float(r[method+"_gamma_max"]) for r in table],color=colors[method],alpha=.12)
                axis.xaxis.set_major_locator(MaxNLocator(integer=True))
            references=[r for r in load(run/"results.csv") if r["kind"]=="reference"]
            for method in ("original","N","N_minus_one"):
                members=[r for r in references if r["method"]==method]
                x=[float(r["valve_cost_eur"])/1000 if metric=="cost" else int(r["n_valves"]) for r in members]
                axis.scatter(x,[float(r["gamma"]) for r in members],color=colors[method],
                             marker={"original":"*","N":"s","N_minus_one":"^"}[method],
                             s=75 if method=="original" else 35,label=labels[method],zorder=5)
            label=run.name.split('-')[0].replace("network","Network ")
            repeats=len(report["seeds"])
            policy="all pipe ends" if report["candidate_policy"]=="all_pipe_ends" else "junction ends"
            axis.set(title=f"{label} — {repeats} seed(s)\n{report['candidate_positions']} candidate positions ({policy})",
                     xlabel="Valve equipment cost [thousand EUR]" if metric=="cost" else "Number of isolation valves",
                     ylabel="Relative demand shortfall, γ")
            if scale=="linear":
                axis.set_xlim(left=0); axis.set_ylim(0,1.05)
            else:
                axis.set_yscale("log",nonpositive="mask")
                axis.set_ylim(lower_gamma,1.05)
                if scale=="loglog":
                    axis.set_xscale("log",nonpositive="mask")
                else:
                    axis.set_xlim(left=0)
            axis.grid(alpha=.22,which="both" if scale!="linear" else "major")
        for axis in list(axes.flat)[len(runs):]:
            axis.set_visible(False)
        handles,names=axes[0,0].get_legend_handles_labels()
        fig.legend(handles,names,loc="lower center",ncol=3,fontsize=8,bbox_to_anchor=(.5,.055))
        note=("NSGA-II: nondominated evaluated cost–γ front; greedy: complete removal path. Equipment costs only."
              if metric=="cost" else "NSGA-II: best archived γ at each count, although search optimized cost; bands: observed seed min–max.")
        if scale!="linear":
            note+=(" Both axes logarithmic; zero coordinates omitted." if scale=="loglog"
                   else " γ axis logarithmic; nonpositive γ omitted.")
        fig.text(.5,.005,textwrap.fill(note,width=85 if ncols==1 else 180),ha="center",fontsize=7,va="bottom")
        fig.tight_layout(rect=(0,.22 if nrows==1 else .14,1,1))
        for extension in ("png","svg"):
            suffix="" if scale=="linear" else "_"+scale
            fig.savefig(output/f"comparison_{metric}_all_networks{suffix}.{extension}",dpi=300)
        plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",action="append",required=True)
    parser.add_argument("--output",required=True)
    parser.add_argument("--scale",choices=("linear","logy","loglog"),default="linear")
    args=parser.parse_args()
    output=external_output(args.output); output.mkdir(parents=True,exist_ok=True)
    compare([Path(p).resolve(strict=True) for p in args.run],output,args.scale)
