"""Synthetic tests: multigraphs, multiple sources, exact greedy decisions and input errors."""
import json,os,random,subprocess,tempfile,unittest
from pathlib import Path
from graph_metrics import GraphModel
from topology_design import export_graph
from test_graph_metrics import fixture
from compare import cost_front,topology_overlay
from valve_cost import MODEL

class OverlayTests(unittest.TestCase):
    def test_cost_front_excludes_dominated_and_tied_points(self):
        rows=[dict(valve_cost_eur=c,gamma=g) for c,g in [(20,.5),(10,.6),(20,.4),(30,.4),(40,.3)]]
        self.assertEqual([(r['valve_cost_eur'],r['gamma']) for r in cost_front(rows)],[(10,.6),(20,.4),(40,.3)])

    def test_overlay_requires_matching_physics_and_finite_values(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);run=root/'run';run.mkdir();design=root/'design';aggregate=design/'aggregate';aggregate.mkdir(parents=True)
            manifest=dict(input_sha256='input',catalog_sha256='catalog',evaluator_sha256='binary',valve_cost_model=MODEL,config=dict(physics=dict(desired_pressure=10)))
            (run/'manifest.json').write_text(json.dumps(manifest))
            report=dict(input_sha256='input',catalog_sha256='catalog',evaluator_sha256='binary',cost_model=MODEL,
                        physics=dict(desired_pressure=10),status='complete',selection_uses_hydraulics=False,hydraulic_counts=dict(failures=0),layouts=1,network=4)
            path=aggregate/'report.json';path.write_text(json.dumps(report))
            table=aggregate/'topology_results.csv';table.write_text('network,n_valves,gamma,valve_cost_eur\n4,2,0.2,100\n')
            self.assertEqual(len(topology_overlay(run,[design])),1)
            report['physics']['desired_pressure']=20;path.write_text(json.dumps(report))
            with self.assertRaises(ValueError):topology_overlay(run,[design])
            report['physics']['desired_pressure']=10;path.write_text(json.dumps(report))
            table.write_text('network,n_valves,gamma,valve_cost_eur\n4,2,nan,100\n')
            with self.assertRaises(ValueError):topology_overlay(run,[design])

@unittest.skipUnless(os.environ.get('TOPOLOGY_GREEDY'),'Set TOPOLOGY_GREEDY to the native binary')
class TopologyDesignTests(unittest.TestCase):
    def run_native(self,*args,ok=True):
        result=subprocess.run([os.environ['TOPOLOGY_GREEDY'],*map(str,args)],capture_output=True,text=True,timeout=60)
        if ok:self.assertEqual(result.returncode,0,result.stderr)
        else:self.assertNotEqual(result.returncode,0)
        return result

    def test_scores_and_all_greedy_steps_against_independent_graph_scenarios(self):
        rng=random.Random(74192)
        with tempfile.TemporaryDirectory() as name:
            root=Path(name)
            for case in range(12):
                nodes=[str(i) for i in range(3+case%4)]
                edges=[(nodes[i],nodes[rng.randrange(i)]) for i in range(1,len(nodes))]
                edges += [tuple(rng.sample(nodes,2)) for _ in range(case%4)]
                data=fixture(edges,sources=tuple(nodes[:1+case%2]),lengths=[rng.uniform(.01,100) for e in edges])
                model=GraphModel(data);graph=root/f'graph{case}.txt';export_graph(model,graph)
                m=len(model.candidates)
                for sample in range(8):
                    positions=rng.sample(range(m),rng.randrange(m+1));selection=root/'selection.ids';selection.write_text(''.join(f'{v}\n' for v in positions))
                    score=json.loads(self.run_native('score',graph,selection).stdout)['graph_length_score']
                    self.assertAlmostEqual(score,model.loss_metrics(positions)['weighted_lost_length_fraction'],places=11)
                output=root/f'case{case}';self.run_native('design',graph,output,*range(m+1))
                previous=None
                for k in range(m,-1,-1):
                    row=json.loads((output/f'layout_{k}.json').read_text());positions=row['positions']
                    self.assertEqual(len(positions),k)
                    score=model.loss_metrics(positions)['weighted_lost_length_fraction']
                    self.assertAlmostEqual(row['graph_length_score'],score,places=11)
                    if previous is not None:
                        self.assertTrue(set(positions)<set(previous))
                        best=min(model.loss_metrics([j for j in previous if j!=v])['weighted_lost_length_fraction'] for v in previous)
                        self.assertAlmostEqual(score,best,places=11)
                    previous=positions
                self.assertEqual(json.loads((output/'status.json').read_text())['hydraulic_solves'],0)

    def test_invalid_selection_and_disconnected_graph_fail(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name);graph=root/'g.txt';export_graph(GraphModel(fixture([('A','B'),('B','C')])),graph)
            selection=root/'selection.ids'
            for text in ('0\n0\n','99999\n','garbage\n'):
                selection.write_text(text);self.run_native('score',graph,selection,ok=False)
            graph.write_text('3 1\n0 1\n1 0\n1 0\n0 0 1\n');selection.write_text('0\n')
            self.run_native('score',graph,selection,ok=False)

if __name__=='__main__':unittest.main()
