"""Detached launch and cache reuse tests use a synthetic network only."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest

from campaign import stop
from test_workflow import BRANCH,EVALUATOR
from workflow import digest

HERE=Path(__file__).resolve().parent


class StopSafetyTests(unittest.TestCase):
    def test_long_diagnostic_log_is_streamed_with_exact_tail(self):
        from analyze import read_generation_progress
        with tempfile.TemporaryDirectory() as name:
            path=Path(name)/'progress.jsonl'
            with path.open('w') as target:
                for g in range(1,2051):
                    target.write(json.dumps(dict(generation=g,evaluations=g*12,rss_bytes=g,
                        population_size=12,normalized_hypervolume=g/10000,history_snapshots=0,
                        count_convergence=dict(nonmonotonic_counts=list(range(344)))))+'\n')
            samples,details=read_generation_progress(path,limit=50)
            self.assertLessEqual(len(samples),101)
            self.assertEqual(samples[-1]['generation'],2050)
            self.assertEqual(details['generations'],2050)
            self.assertEqual(details['tail'],[g/10000 for g in range(2000,2051)])
            self.assertEqual(details['peak_rss'],2050)
            self.assertNotIn('count_convergence',samples[-1])

    def test_unrelated_pid_cannot_be_stopped(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name)
            (root/'process.json').write_text(json.dumps(dict(pid=os.getpid())))
            with self.assertRaisesRegex(ValueError,'PID no longer identifies'):
                stop(root)


@unittest.skipUnless(EVALUATOR,'Set PLACEMENT_EVALUATOR')
class DetachedCampaignTests(unittest.TestCase):
    def test_detached_campaign_reuses_physics_and_frozen_greedy(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name); model=root/'synthetic.inp'; model.write_text(BRANCH)
            baseline=root/'network6-baseline'; config=root/'baseline.json'
            config.write_text(json.dumps(dict(schema_version=1,input=str(model),evaluator=EVALUATOR,
                candidate_policy='all_pipe_ends',budgets=list(range(5)),seeds=[11],evaluation_workers=2,
                max_objective_evaluations=100,methods=[dict(id='criticality',strategy='greedy_removal',objective='gamma'),
                dict(id='nsga2',strategy='nsga2',investment_objective='valve_cost_eur',population_size=12,generations=4)])))
            def invoke(script,*args):
                result=subprocess.run([sys.executable,str(HERE/script),*args],capture_output=True,text=True,timeout=240)
                self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                return result.stdout
            invoke('workflow.py','run','--config',str(config),'--output',str(baseline))
            invoke('analyze.py','--run',str(baseline))
            job=root/'detached'
            launched=json.loads(invoke('campaign.py','launch','--baseline',str(baseline),'--output',str(job),
                                      '--seeds','11','23','--max-hours-per-seed','0.000001','--workers','2',
                                      '--window-generations','1','--min-generations','2'))
            try:
                deadline=time.monotonic()+240
                while time.monotonic()<deadline:
                    state=json.loads((job/'status.json').read_text())
                    if state['status'] in ('complete','failed'): break
                    time.sleep(.1)
                self.assertEqual(state['status'],'complete',(job/'campaign.log').read_text())
                run=job/'runs/network6'
                self.assertTrue(json.loads((run/'analysis_status.json').read_text())['report_valid'])
                reuse=json.loads((run/'baseline_reuse.json').read_text())
                self.assertGreater(reuse['successful_cached_layouts'],0)
                searches=json.loads((run/'searches.json').read_text())
                for seed in (11,23):
                    self.assertEqual(searches[f'criticality:{seed}']['executed'],0)
                    status=json.loads((run/f'searches/nsga2/{seed}/optimizer_status.json').read_text())
                    self.assertEqual(status['termination'],'time_limit')
                    if seed==11:
                        previous=json.loads((baseline/'searches/nsga2/11/optimizer_status.json').read_text())
                        self.assertEqual(status['resume_kind'],'exact_population_and_rng')
                        self.assertEqual(status['resumed_from_generation'],previous['generations_completed'])
                        self.assertGreater(status['generations_completed'],previous['generations_completed'])
                    else:
                        self.assertIsNone(status['resume_kind'])
                        self.assertEqual(status['resumed_from_generation'],0)
                        self.assertEqual(status['generations_completed'],1)
                    self.assertEqual(status['time_limit_policy'],'finish_current_generation')
                summary=json.loads((run/'analysis_summary.json').read_text())
                self.assertEqual(summary['greedy_validated_steps'],8)
                self.assertEqual(len(state['artifacts']),19)
                for relative in state['artifacts']:
                    self.assertIn(Path(relative).suffix,('.png','.svg','.txt'))
                for filename,checksum in json.loads((job/'job.json').read_text())['source_hashes'].items():
                    self.assertEqual(digest(job/'code'/filename),checksum)
                progress=json.loads(invoke('campaign.py','status','--output',str(job)))
                self.assertEqual(len(progress['progress']),2)
            finally:
                try: os.killpg(launched['pid'],signal.SIGTERM)
                except ProcessLookupError: pass


if __name__=='__main__': unittest.main()
