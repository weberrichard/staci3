"""Synthetic-only tests for hydraulic warm starts, cache provenance and resume."""
import copy
import json
import math
import os
from pathlib import Path
import random
import sqlite3
import tempfile
from types import SimpleNamespace
import unittest

from hydraulic_seeded import pareto,population,physical_match,validate_data,build_run,launch,read
from nsga2 import Archive,nsga2_placements
from valve_cost import MODEL,unit_cost
from workflow import prepare,validate,write_json,digest,json_hash

NATIVE=os.environ.get('PLACEMENT_EVALUATOR')

class SeedTests(unittest.TestCase):
    def test_population_spans_cost_front_and_reserves_random_slots(self):
        records=[dict(positions=list(range(k)),score=1/(k+1),valve_cost_eur=100*k) for k in range(100)]
        selected=population(records,24)
        self.assertEqual(len(selected),22)
        self.assertIn([],selected);self.assertIn(list(range(99)),selected)
        self.assertEqual(len(selected),len({tuple(p) for p in selected}))
        self.assertEqual(pareto(records),records)

    def test_hydraulic_provenance_rejects_mismatches(self):
        base=dict(input_sha256='a',catalog_sha256='b',evaluator_sha256='c',config=dict(physics={'p':1}))
        report=dict(input_sha256='a',catalog_sha256='b',evaluator_sha256='c',physics={'p':1})
        physical_match(report,base)
        for key in ('input_sha256','catalog_sha256','evaluator_sha256','physics'):
            other={**report,key:'wrong'}
            with self.assertRaises(ValueError):physical_match(other,base)
        data=dict(status='ok',failed_solves=0,gamma=.2,sigma_gamma=.1,gamma_approx=.19,sigma_gamma_approx=.1,
            actual_valves=1,valve_diameters_mm=[100.])
        validate_data(data,[0],unit_cost(100.))
        for field,value in [('gamma',math.nan),('status','failed'),('actual_valves',2),('failed_solves',1),('valve_diameters_mm',[200.])]:
            with self.assertRaises(ValueError):validate_data({**data,field:value},[0],unit_cost(100.))

    def context(self,path):
        records=[dict(positions=list(range(k)),score=1.-k/4,valve_cost_eur=100*k,score_objective='gamma') for k in range(5)]
        calls=[]
        def fitness(p,o):
            self.assertEqual(o,'gamma');calls.append(tuple(p));return 1.-len(p)/4
        return SimpleNamespace(catalog={'candidates':list(range(4))},budgets=list(range(5)),seed=11,rng=random.Random(11),
            valve_unit_costs=[100.]*4,max_objective_evaluations=100,search_directory=path,
            initial_population=[[0,1],[0,2],[0]],initial_evaluations=records,fitness=fitness),calls

    def test_seed_population_is_used_and_entire_imported_front_survives(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);ctx,calls=self.context(root)
            list(nsga2_placements(ctx,dict(population_size=8,generations=1,investment_objective='valve_cost_eur')))
            self.assertEqual(calls[:3],[(0,1),(0,2),(0,)])
            a=Archive(root/'archive.sqlite3',resume=True)
            try:
                self.assertEqual(len(list(a.front('valve_cost_eur'))),5)
                self.assertEqual(len(list(a.selected(ctx.budgets))),5)
            finally:a.close()
            status=read(root/'optimizer_status.json')
            self.assertEqual(status['warm_population_count'],3);self.assertEqual(status['initial_archive_layouts'],5)

    def test_graph_scores_duplicate_and_malformed_seeds_are_rejected(self):
        with tempfile.TemporaryDirectory() as name:
            for mode in ('objective','cost','ids','duplicate'):
                ctx,_=self.context(Path(name)/mode)
                if mode=='objective':ctx.initial_evaluations[0]['score_objective']='graph_demand_score'
                if mode=='cost':ctx.initial_evaluations[0]['valve_cost_eur']=1.
                if mode=='ids':ctx.initial_population[0]=[0,4]
                if mode=='duplicate':ctx.initial_population.append([0])
                with self.assertRaises(ValueError):list(nsga2_placements(ctx,dict(population_size=8,generations=1)))

@unittest.skipUnless(NATIVE,'Set PLACEMENT_EVALUATOR')
class IntegrationTests(unittest.TestCase):
    def test_prepare_cache_reuse_hydraulic_run_and_exact_resume(self):
        from test_workflow import BRANCH
        from hydraulic_seeded import worker
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);inp=root/'s.inp';inp.write_text(BRANCH);base=root/'baseline';base.mkdir()
            config=validate(dict(schema_version=1,input=str(inp),evaluator=NATIVE,candidate_policy='all_pipe_ends',
                budgets=list(range(5)),seeds=[11],evaluation_workers=2,max_objective_evaluations=100,
                methods=[dict(id='nsga2',strategy='nsga2',population_size=12,generations=2,investment_objective='valve_cost_eur')]))
            ev,catalog,manifest=prepare(config,base)
            costs=[unit_cost(c['diameter_mm']) for c in catalog['candidates']]
            archived=base/'searches/nsga2/11';archived.mkdir(parents=True)
            a=Archive(archived/'archive.sqlite3')
            try:
                for k in range(5):
                    p=list(range(k));data=ev.evaluate(p,'full')[0];a.add(p,data['gamma'],sum(costs[i] for i in p))
                a.finish_generation()
            finally:a.close();ev.close()
            # A complete fake graph cohort contains genuine synthetic hydraulic labels/cache.
            graph=root/'graph';(graph/'aggregate').mkdir(parents=True);(graph/'hydraulic').mkdir()
            from cache_store import EvaluationStore
            data_rows=[];layouts=[]
            for k in range(5):
                p=list(range(k));key=json_hash(p)
                with EvaluationStore(base,readonly=True) as store:data=store.get(json_hash(dict(context=manifest['context_sha256'],layout=p)))
                layouts.append(dict(layout_key=key,positions=p,valve_cost_eur=sum(costs[i] for i in p)))
                data_rows.append(dict(layout_key=key,n_valves=k,gamma=data['gamma'],valve_cost_eur=sum(costs[i] for i in p)))
            write_json(graph/'frozen_placements.json',dict(selection_uses_hydraulics=False,layouts=layouts))
            sha=digest(graph/'frozen_placements.json')
            context=json_hash(dict(input_sha256=manifest['input_sha256'],evaluator_sha256=manifest['evaluator_sha256'],
                policy=config['candidate_policy'],physics=config['physics'],frozen_placements_sha256=sha))
            with EvaluationStore(base,readonly=True) as src,EvaluationStore(graph/'hydraulic') as dst:
                for row in layouts:
                    p=row['positions'];data=src.get(json_hash(dict(context=manifest['context_sha256'],layout=p)))
                    dst.put(json_hash(dict(context=context,layout=p)),p,data)
            write_json(graph/'hydraulic_results.json',data_rows)
            report={k:manifest[k] for k in ('input_sha256','catalog_sha256','evaluator_sha256')}
            report.update(status='complete',physics=config['physics'],counts={'failures':0},layouts=5,
                selection_uses_hydraulics=False,frozen_placements_sha256=sha)
            write_json(graph/'aggregate/hydraulic_report.json',report)
            def args(output,generations=2,resume=None):
                return SimpleNamespace(output=str(output),baseline=str(base),graph_run=[str(graph)],hydraulic_run=[],
                    seed=11,workers=2,population=12,generations=generations,max_hours=.01,no_convergence=True,resume_root=str(resume) if resume else None)
            planned=root/'planned';launch(args(planned),True)
            self.assertEqual(read(planned/'status.json')['status'],'prepared')
            warm=read(planned/'runs/network50/warm_start_report.json')
            self.assertEqual(warm['unique_cached_layouts'],5);self.assertEqual(warm['new_hydraulic_solves'],0)
            # Synchronous tests only: use prepare's job file, never launch a long job.
            first=root/'first';first.mkdir();job=read(planned/'job.json');job['generations']=2;write_json(first/'job.json',job)
            worker(first)
            self.assertEqual(read(first/'status.json')['status'],'complete')
            resumed=root/'resumed';resumed.mkdir();job2={**job,'generations':4,'resume_root':str(first)};write_json(resumed/'job.json',job2)
            worker(resumed)
            full=root/'full';full.mkdir();write_json(full/'job.json',{**job,'generations':4});worker(full)
            s=read(resumed/'runs/network50/searches/nsga2/11/optimizer_status.json')
            self.assertEqual(s['resume_kind'],'exact_population_and_rng')
            self.assertEqual((resumed/'runs/network50/searches/nsga2/11/pareto_front.jsonl').read_text(),
                (full/'runs/network50/searches/nsga2/11/pareto_front.jsonl').read_text())
            self.assertTrue((full/'figures/pareto_front_logy.png').exists())
            # Tampering with private selection data invalidates the signed cohort.
            frozen=read(graph/'frozen_placements.json');frozen['layouts'][0]['positions']=[0]
            write_json(graph/'frozen_placements.json',frozen)
            broken=root/'broken';broken.mkdir();write_json(broken/'job.json',job)
            with self.assertRaises(ValueError):worker(broken)

if __name__=='__main__':unittest.main()
