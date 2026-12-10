"""Synthetic-only graph objective, thread determinism, exact continuation and score isolation."""
import json,os,random,sqlite3,tempfile,unittest
from pathlib import Path
from graph_nsga2 import BatchScorer,GraphFitness,run,SCORE
from graph_metrics import GraphModel
from topology_design import export_graph
from test_graph_metrics import fixture
from nsga2 import Archive

LIB=os.environ.get('TOPOLOGY_SCORE_LIBRARY')

class GraphArchiveTests(unittest.TestCase):
    def test_incremental_front_matches_full_archive_and_survives_resume(self):
        rng=random.Random(741)
        with tempfile.TemporaryDirectory() as name:
            path=Path(name)/'archive.sqlite3';archive=Archive(path,score_name=SCORE)
            for i in range(300):archive.add([i],rng.randrange(20)/20,rng.randrange(30))
            archive.finish_generation()
            def brute():
                expected=[];best=float('inf')
                for k,g,p,c in archive.db.execute('SELECT k,gamma,positions,valve_cost_eur FROM layouts ORDER BY valve_cost_eur,gamma,positions'):
                    if g<best:expected.append(dict(n_valves=k,graph_length_score=g,positions=json.loads(p),valve_cost_eur=c));best=g
                return expected
            self.assertEqual(list(archive.front('valve_cost_eur')),brute())
            archive.add([999],0.,0.);archive.add([888],0.,0.);archive.finish_generation();expected=brute()
            self.assertEqual(list(archive.front('valve_cost_eur')),expected);archive.close()
            archive=Archive(path,resume=True,score_name=SCORE)
            self.assertEqual(list(archive.front('valve_cost_eur')),expected);archive.close()

@unittest.skipUnless(LIB,'Set TOPOLOGY_SCORE_LIBRARY to the OpenMP shared library')
class GraphNsgaTests(unittest.TestCase):
    def test_batch_matches_python_including_parallel_pipes_and_multiple_sources(self):
        rng=random.Random(1491)
        with tempfile.TemporaryDirectory() as name:
            root=Path(name)
            for case in range(8):
                nodes=[str(i) for i in range(4+case%3)];edges=[(nodes[i],nodes[rng.randrange(i)]) for i in range(1,len(nodes))]
                edges += [tuple(rng.sample(nodes,2)) for _ in range(case%4)]
                model=GraphModel(fixture(edges,sources=tuple(nodes[:1+case%2]),lengths=[rng.uniform(.1,50) for _ in edges]));geometry=root/f'g{case}.txt';export_graph(model,geometry)
                layouts=[sorted(rng.sample(range(len(model.candidates)),rng.randrange(len(model.candidates)+1))) for _ in range(30)]
                expected=[model.loss_metrics(p)['weighted_lost_length_fraction'] for p in layouts]
                actual=[]
                for workers in (1,4):
                    with BatchScorer(LIB,geometry,workers) as scorer:
                        values=scorer.score(layouts);actual.append(values)
                        for a,b in zip(values,expected):self.assertAlmostEqual(a,b,places=11)
                        with self.assertRaises(ValueError):scorer.score([[999999]])
                        with self.assertRaises(ValueError):scorer.score([[0,0]])
                    with self.assertRaises(RuntimeError):scorer.score([[]])
                self.assertEqual(actual[0],actual[1])

    def test_cache_bounded_duplicates_and_objective_guard(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);geometry=root/'g.txt';export_graph(GraphModel(fixture([('A','B'),('B','C')])),geometry)
            with BatchScorer(LIB,geometry,2) as scorer:
                fitness=GraphFitness(scorer,root/'scores.sqlite3')
                try:
                    a=fitness.many([[0],[0],[]],SCORE);b=fitness.many([[0],[]],SCORE)
                    self.assertEqual(a[:1]+a[2:],b);self.assertEqual(fitness.executed,2)
                    self.assertEqual(fitness.requests,fitness.executed+fitness.cache_hits)
                    with self.assertRaises(ValueError):fitness.many([[0]],'gamma')
                finally:fitness.close()

    def test_nsga_threads_exact_resume_and_export_labels(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);graph=root/'g.json'
            graph.write_text(json.dumps(fixture([('A','B'),('B','C'),('C','A'),('B','D'),('D','E'),('E','C')],sources=('A','E'),lengths=[1,3,7,2,5,4])))
            serial=root/'serial';parallel=root/'parallel';partial=root/'partial';resumed=root/'resumed'
            one=run(graph,LIB,serial,6,12,4,(11,23),1)
            four=run(graph,LIB,parallel,6,12,4,(11,23),4)
            for seed in (11,23):
                p=f'searches/nsga2/{seed}/pareto_front.jsonl'
                self.assertEqual((serial/p).read_text(),(parallel/p).read_text())
                for line in (parallel/p).read_text().splitlines():
                    self.assertIn(SCORE,json.loads(line));self.assertNotIn('gamma',json.loads(line))
            run(graph,LIB,partial,6,12,2,(11,),2)
            continued=run(graph,LIB,resumed,6,12,4,(11,),4,resume_run=partial)
            p='searches/nsga2/11/pareto_front.jsonl'
            self.assertEqual((serial/p).read_text(),(resumed/p).read_text())
            self.assertEqual(continued['seeds'][0]['resume_kind'],'exact_population_and_rng')
            self.assertEqual(continued['seeds'][0]['resumed_from_generation'],2)
            self.assertEqual(one['hydraulic_solves'],0);self.assertEqual(four['hydraulic_solves'],0)
            with self.assertRaises(ValueError):run(graph,LIB,root/'badresume',6,16,5,(11,),2,resume_run=partial)
            with self.assertRaises(ValueError):Archive(parallel/'searches/nsga2/11/archive.sqlite3',resume=True,score_name='gamma')

    def test_time_limit_finishes_one_generation(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);graph=root/'g.json';graph.write_text(json.dumps(fixture([('A','B'),('B','C'),('C','A')])))
            report=run(graph,LIB,root/'limited',3,8,100,(11,),2,max_seconds=1e-9)
            self.assertEqual(report['seeds'][0]['termination'],'time_limit')
            self.assertEqual(report['seeds'][0]['generations_completed'],1)

if __name__=='__main__':unittest.main()
