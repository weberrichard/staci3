"""Synthetic-only tests for topology/source metrics and archive comparisons."""
import copy
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
import os
import subprocess
import numpy as np
from graph_metrics import GraphModel
from graph_analysis import auc,correlation,cohort,feature_associations,topk_overlap,average_precision


def fixture(edges,sources=('A',),lengths=None,diameters=None):
    names=sorted({n for edge in edges for n in edge});lengths=lengths or [1.]*len(edges);diameters=diameters or [.1]*len(edges)
    pipes=[dict(id=f'P{i}',start=a,end=b,length_m=lengths[i],diameter_m=diameters[i],open=True) for i,(a,b) in enumerate(edges)]
    candidates=[]
    for pipe in pipes:
        for end in ('start','end'):candidates.append(dict(id=len(candidates),pipe=pipe['id'],end=end,node=pipe[end]))
    return dict(schema_version=1,status='ok',policy='all_pipe_ends',hydraulic_solves=0,
                nodes=[dict(id=n,source=n in sources) for n in names],pipes=pipes,connectors=[],candidates=candidates)


class GraphMetricTests(unittest.TestCase):
    def test_source_betweenness_normalization_and_endpoint_features(self):
        model=GraphModel(fixture([('A','B'),('B','C')]))
        features=model.candidate_features()
        self.assertAlmostEqual(features[0]['source_betweenness_hops'],1.)
        self.assertAlmostEqual(features[2]['source_betweenness_hops'],.5)
        self.assertEqual(features[0]['endpoint_degree'],1)
        self.assertEqual(features[1]['endpoint_degree'],2)
        self.assertEqual(features[0]['source_endpoint'],1)
        self.assertEqual(features[1]['source_endpoint'],0)
        self.assertEqual(features[0]['detour_available'],0)

    def test_parallel_pipes_are_not_bridges_and_share_path_load(self):
        model=GraphModel(fixture([('A','B'),('A','B')]))
        features=model.candidate_features()
        for row in features:
            self.assertEqual(row['bridge'],0);self.assertEqual(row['detour_hops_ratio'],1.)
            self.assertAlmostEqual(row['source_betweenness_hops'],.5)
        self.assertEqual(model.nominal_second,{model.node_index['B']})
        metrics=model.layout_metrics(range(4))
        self.assertAlmostEqual(metrics['weighted_lost_length_fraction'],.5)
        self.assertEqual(metrics['weighted_lost_node_fraction'],0.)
        self.assertAlmostEqual(metrics['weighted_second_path_loss_fraction'],1.)

    def test_bridge_with_sources_on_both_sides_has_no_supply_loss(self):
        features=GraphModel(fixture([('A','B'),('B','C')],sources=('A','C'))).candidate_features()
        for row in features:
            self.assertEqual(row['bridge'],1);self.assertEqual(row['source_cut_node_fraction'],0.)

    def test_failure_weights_and_zero_valves(self):
        model=GraphModel(fixture([('A','B'),('B','C')]))
        zero=model.layout_metrics([]);full=model.layout_metrics(range(4))
        self.assertEqual(zero['weighted_lost_length_fraction'],1.)
        self.assertEqual(zero['weighted_lost_node_fraction'],1.)
        self.assertAlmostEqual(full['weighted_lost_length_fraction'],.75)
        self.assertAlmostEqual(full['weighted_lost_node_fraction'],.75)
        fast=model.loss_metrics(range(4))
        for name,value in fast.items():self.assertAlmostEqual(value,full[name])

    def test_lossless_connectors_preserve_candidate_identity(self):
        data=fixture([('A','B'),('C','D')]);data['connectors']=[dict(start='B',end='C',type_code=10,open=True)]
        model=GraphModel(data)
        self.assertEqual(model.n,3);self.assertEqual(model.node_index['B'],model.node_index['C'])
        self.assertEqual(len(model.candidates),4)

    def test_no_hydraulic_attributes_or_silent_device_model(self):
        for edit in ('demand','roughness','head'):
            data=fixture([('A','B')]);data['nodes'][0][edit]=1
            with self.assertRaises(ValueError):GraphModel(data)
        data=fixture([('A','B')]);data['connectors']=[dict(start='A',end='B',type_code=2,open=True)]
        with self.assertRaises(ValueError):GraphModel(data)

    def test_invalid_selection(self):
        model=GraphModel(fixture([('A','B')]))
        for selection in ([0,0],[-1],[2],[True]):
            with self.assertRaises(ValueError):model.layout_metrics(selection)

    def test_graph_only_importance_is_exact_single_deletion_difference(self):
        model=GraphModel(fixture([('A','B'),('B','C')]))
        selection=[0,1,2,3];before=model.loss_metrics(selection);ranking=model.rank_valves(selection)
        self.assertEqual(len(ranking),4);self.assertEqual([r['rank'] for r in ranking],[1,2,3,4])
        for row in ranking:
            after=model.loss_metrics([i for i in selection if i!=row['candidate_id']])
            self.assertAlmostEqual(row['delta_weighted_lost_length_fraction'],after['weighted_lost_length_fraction']-before['weighted_lost_length_fraction'])
        scores=[r['delta_weighted_lost_length_fraction'] for r in ranking];self.assertEqual(scores,sorted(scores,reverse=True))

    def test_features_do_not_mutate_network(self):
        model=GraphModel(fixture([('A','B'),('B','C'),('C','A')]))
        before=model.layout_metrics([0,2,4]);edges=set(model.graph.edges(keys=True));model.candidate_features()
        self.assertEqual(edges,set(model.graph.edges(keys=True)))
        after=model.layout_metrics([0,2,4]);self.assertEqual(before,after)

    def test_rank_statistics_constant_features_and_ties(self):
        self.assertEqual(auc([1,1,1,1],[True,True,False,False]),.5)
        self.assertIsNone(correlation([1]*6,list(range(6))))
        self.assertIsNone(correlation(range(6),range(6),[[i] for i in range(6)]))
        self.assertAlmostEqual(correlation(range(6),range(6)),1.)
        self.assertAlmostEqual(topk_overlap([1,1,1,1],[True,True,False,False],2),.5)
        self.assertAlmostEqual(average_precision([1,1,1,1],[True,True,False,False]),.5)
        self.assertAlmostEqual(average_precision([4,3,2,1],[True,True,False,False]),1.)

    def test_archive_controls_are_same_count_and_nearest_cost(self):
        model=GraphModel(fixture([('A','B'),('B','C')]))
        with tempfile.TemporaryDirectory() as name:
            run=Path(name);search=run/'searches/nsga2/11';search.mkdir(parents=True)
            with closing(sqlite3.connect(search/'archive.sqlite3')) as db:
                db.execute('CREATE TABLE layouts(positions TEXT PRIMARY KEY,k INTEGER,gamma REAL,valve_cost_eur REAL)')
                db.execute('CREATE TABLE best(k INTEGER PRIMARY KEY,positions TEXT,gamma REAL,valve_cost_eur REAL)')
                db.executemany('INSERT INTO layouts VALUES(?,?,?,?)',[('[0]',1,.2,100.),('[1]',1,.3,101.),('[2]',1,.4,500.),('[0,1]',2,.1,100.)])
                db.execute("INSERT INTO best VALUES(1,'[0]',.2,100.)")
                db.commit()
            (search/'pareto_front.jsonl').write_text(json.dumps(dict(positions=[0],gamma=.2,valve_cost_eur=100))+'\n')
            records,elite,archives,counts=cohort(run,model,1)
            controls=[r for r in records.values() if 'same_k_nearest_cost_control' in r['roles']]
            self.assertEqual([r['positions'] for r in controls],[[1]])
            self.assertEqual(counts[11],4)
            optimized,_,_,_=cohort(run,model,0)
            self.assertFalse(any('same_k_nearest_cost_control' in r['roles'] for r in optimized.values()))
            self.assertEqual([r['positions'] for r in optimized.values()],[[0]])

    def test_seed_validation_learns_cost_direction_without_test_labels(self):
        features=[dict(candidate_id=i,endpoint_degree=i,unit_cost_eur=float(i+1)) for i in range(4)]
        records={'[3]':dict(positions=[3])};elite=[dict(seed=s,key='[3]',k=1) for s in (11,23)]
        associations,folds=feature_associations(features,elite,records)
        self.assertEqual(len(folds),2)
        for fold in folds:
            self.assertEqual(fold['cost_direction'],1)
            self.assertEqual(fold['graph_mean_auc'],1.)
            self.assertEqual(fold['cost_only_mean_auc'],1.)


@unittest.skipUnless(os.environ.get('PLACEMENT_EVALUATOR'),'Set PLACEMENT_EVALUATOR for the native graph exporter test')
class ExportContractTests(unittest.TestCase):
    def test_graph_export_is_independent_of_calibration_attributes(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);exports=[]
            for label,demand,elevation,head,roughness in [('one',1,0,50,100),('two',20,200,500,140)]:
                inp=root/(label+'.inp');out=root/(label+'.json')
                inp.write_text(f'[JUNCTIONS]\nB {elevation} {demand}\nC {elevation} {demand}\n[RESERVOIRS]\nA {head}\n[PIPES]\nP A B 100 200 {roughness} 0 OPEN\nQ B C 200 150 {roughness} 0 OPEN\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n')
                result=subprocess.run([os.environ['PLACEMENT_EVALUATOR'],'--action','graph','--input',str(inp),'--output',str(out),'--policy','all_pipe_ends'],capture_output=True,text=True,timeout=30)
                self.assertEqual(result.returncode,0,result.stderr);exports.append(json.loads(out.read_text()))
            self.assertEqual(exports[0],exports[1]);self.assertEqual(exports[0]['hydraulic_solves'],0)
            self.assertEqual(GraphModel(exports[0]).n,3)

if __name__=='__main__':unittest.main()
