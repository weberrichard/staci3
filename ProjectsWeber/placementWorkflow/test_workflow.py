"""Synthetic tests only. Real inputs/placements must never be committed."""
import csv
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from methods import canonical, n_minus_one, external_placements
from workflow import external_output, Evaluator, EvaluationFailed, digest
from valve_cost import total_cost, unit_cost

HERE = Path(__file__).resolve().parent
EVALUATOR = os.environ.get("PLACEMENT_EVALUATOR")
BRANCH = """[JUNCTIONS]
A 0 0
B 0 1
C 0 1
D 0 1
[RESERVOIRS]
R 50
[PIPES]
P R A 100 200 100 0 OPEN
Q A B 100 200 100 0 OPEN
S A C 100 200 100 0 OPEN
T A D 100 200 100 0 OPEN
[OPTIONS]
UNITS LPS
HEADLOSS H-W
[END]
"""


class ContractTests(unittest.TestCase):
    def test_duplicates_and_noninteger_ids_rejected(self):
        for values in ([1, 1], [True, 2], [-1, 1], [1, 8]):
            with self.assertRaises(ValueError):
                canonical(values, 2, 4)

    def test_n_minus_one_omits_once_per_design_junction(self):
        candidates = [{"id":i,"node":str(i//3),"junction":True} for i in range(6)]
        catalog = {"candidates": candidates}
        first = n_minus_one(catalog, random.Random(7))
        self.assertEqual(first, n_minus_one(catalog, random.Random(7)))
        self.assertEqual(len(first), 4)
        self.assertEqual(sum(i < 3 for i in first), 2)

    def test_external_catalog_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as name:
            path = Path(name)/"external.json"
            path.write_text(json.dumps({"schema_version":1,"catalog_sha256":"wrong","placements":[]}))
            context = SimpleNamespace(catalog_hash="right", seed=7, budgets=[1])
            with self.assertRaises(ValueError):
                list(external_placements(context, {"placements":str(path)}))

    def test_git_and_symlink_outputs_rejected(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name); repository = root/"repo"; repository.mkdir(); (repository/".git").mkdir()
            with self.assertRaises(ValueError): external_output(repository/"output")
            (root/"link").symlink_to(repository, target_is_directory=True)
            with self.assertRaises(ValueError): external_output(root/"link"/"output")

    def test_bad_exit_cannot_turn_into_cached_success(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name); model=root/"input.inp"; model.write_text("dummy")
            binary=root/"failing.py"
            binary.write_text(f"#!{sys.executable}\nimport sys,json\np=sys.argv[sys.argv.index('--output')+1]\nopen(p,'w').write(json.dumps({{'status':'ok'}}))\nsys.exit(7)\n")
            binary.chmod(0o755)
            config={"input":str(model),"evaluator":str(binary),"candidate_policy":"junction_ends",
                    "physics":{"desired_pressure":10,"min_pressure":0,"pd_exponent":2.5},"evaluation_timeout_s":10}
            evaluator=Evaluator(config,root,"context",digest(model),digest(binary))
            for _ in range(2):
                with self.assertRaises(EvaluationFailed):evaluator.evaluate([0])
            self.assertEqual(evaluator.counts["executed"],1)
            self.assertEqual(evaluator.counts["cache_hits"],1)


@unittest.skipUnless(EVALUATOR, "Set PLACEMENT_EVALUATOR to run compiled integration tests")
class IntegrationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name); self.input = self.root/"synthetic.inp"; self.input.write_text(BRANCH)

    def cpp(self, action, filename, positions=None, input_path=None, expect=True, policy=None):
        output = self.root/filename
        command = [EVALUATOR, "--action", action, "--input", str(input_path or self.input), "--output", str(output)]
        if policy is not None:
            command += ["--policy", policy]
        if positions is not None:
            selection = self.root/(filename+".ids"); selection.write_text("".join(f"{i}\n" for i in positions))
            command += ["--selection", str(selection)]
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode == 0, expect, result.stderr)
        return json.loads(output.read_text()) if output.exists() else None

    def smoke(self, output):
        result = subprocess.run([sys.executable, str(HERE/"workflow.py"), "smoke", "--input", str(self.input),
                                 "--evaluator", EVALUATOR, "--output", str(output)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        return json.loads((output/"run_status.json").read_text())

    def test_exact_cardinality_and_failure_are_explicit(self):
        catalog = self.cpp("describe", "catalog.json")
        self.assertEqual(len(catalog["candidates"]), 4)
        empty = self.cpp("evaluate", "empty.json", [])
        self.assertEqual(empty["actual_valves"], 0)
        self.assertEqual(empty["valve_diameters_mm"], [])
        self.assertAlmostEqual(empty["gamma"], 1.)
        pair = self.cpp("evaluate", "pair.json", [0, 1])
        self.assertEqual(len(pair["valve_diameters_mm"]), 2)
        for diameter in pair["valve_diameters_mm"]:
            self.assertAlmostEqual(diameter, 200., places=10)
        self.assertAlmostEqual(total_cost(pair["valve_diameters_mm"])[0], 2*unit_cost(200.))
        failed = self.cpp("evaluate", "duplicate.json", [0,0], expect=False)
        self.assertEqual(failed["status"], "failed")
        self.assertNotIn("gamma", failed)

    def test_normalization_preserves_unequal_elevation_consumers(self):
        path = self.root/"elevations.inp"
        path.write_text("[JUNCTIONS]\nA 0 1\nB 5 1\n[RESERVOIRS]\nR 8\n[PIPES]\nP R A 100 200 100 0 OPEN\n[VALVES]\nV A B 200 ISO 0 0\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n")
        original = self.cpp("original", "original.json", input_path=path)
        normalized = self.cpp("evaluate", "normalized.json", [], input_path=path)
        self.assertEqual(original["actual_valves"], 1)
        self.assertEqual(normalized["actual_valves"], 0)
        self.assertEqual(original["hydraulic_node_count"], normalized["hydraulic_node_count"])
        self.assertEqual(original["total_demand"], normalized["total_demand"])
        self.assertGreater(original["nominal_shortfall"], .05)
        self.assertAlmostEqual(original["nominal_shortfall"], normalized["nominal_shortfall"], places=10)

    def test_every_small_all_pipe_end_layout_has_finite_hydraulics(self):
        catalog=self.cpp("describe","all-ends-catalog.json",policy="all_pipe_ends")
        self.assertEqual(len(catalog["candidates"]),8)
        # Exhaust all 256 subsets, including both ends of a single pipe,
        # source-adjacent valves, and zero-length connector-only segments.
        for mask in range(256):
            positions=[i for i in range(8) if mask & (1<<i)]
            data=self.cpp("evaluate",f"layout-{mask}.json",positions,policy="all_pipe_ends")
            self.assertEqual(data["actual_valves"],len(positions))
            self.assertGreaterEqual(data["gamma"],-1e-8)
            self.assertLessEqual(data["gamma"],1.+1e-8)

    def test_complete_reproducible_workflow_and_external_adapter(self):
        output = self.root/"smoke"
        first = self.smoke(output)
        self.assertEqual(first["rows"], 22)
        self.assertTrue(first["figure_valid"])
        self.assertTrue((output/"vulnerability_vs_valves.png").stat().st_size > 1000)
        self.assertTrue((output/"vulnerability_vs_cost.png").stat().st_size > 1000)
        summary = (output/"summary.csv").read_text()
        with (output/"results.csv").open() as source:
            rows = list(csv.DictReader(source))
        reference = next(row for row in rows if row["method"] == "N")
        self.assertAlmostEqual(float(reference["gamma"]), .5, places=8)
        second = self.smoke(output)
        self.assertEqual(second["counts"]["executed"], 0)
        self.assertEqual(summary, (output/"summary.csv").read_text())
        records = [json.loads(p.read_text()) for p in (output/"placements").glob("random_*.json")]
        exported = self.root/"external.json"
        manifest=json.loads((output/"manifest.json").read_text())
        exported.write_text(json.dumps({"schema_version":1,"catalog_sha256":records[0]["catalog_sha256"],
                                        "input_sha256":manifest["input_sha256"],"placements":records}))
        config = json.loads((output/"config.json").read_text())
        config["methods"] = [{"id":"external_test", "strategy":"external", "placements":str(exported)}]
        config_path = self.root/"external-config.json"; config_path.write_text(json.dumps(config))
        external = self.root/"external-run"
        process = subprocess.run([sys.executable,str(HERE/"workflow.py"),"run","--config",str(config_path),"--output",str(external)],capture_output=True,text=True)
        self.assertEqual(process.returncode, 0, process.stderr)
        baseline = {(r["seed"],r["n_valves"]):float(r["gamma"]) for r in rows if r["method"]=="random"}
        with (external/"results.csv").open() as source:
            for row in csv.DictReader(source):
                if row["method"]=="external_test":self.assertEqual(float(row["gamma"]),baseline[row["seed"],row["n_valves"]])
        config["physics"]["desired_pressure"] = 20
        changed = self.root/"changed.json"; changed.write_text(json.dumps(config))
        failure = subprocess.run([sys.executable,str(HERE/"workflow.py"),"run","--config",str(changed),"--output",str(external)],capture_output=True,text=True)
        self.assertNotEqual(failure.returncode,0)
        self.assertFalse(json.loads((external/"run_status.json").read_text())["figure_valid"])

    def test_cpp_refuses_git_outputs(self):
        repository = self.root/"repo"; repository.mkdir(); (repository/".git").mkdir()
        self.assertIsNone(self.cpp("describe", "repo/private.json", expect=False))

    def test_nsga2_cpp_pipeline_replays_without_new_hydraulic_calls(self):
        config = {"schema_version": 1, "input": str(self.input), "evaluator": EVALUATOR,
                  "candidate_policy":"all_pipe_ends",
                  "budgets": [0, 2, 4], "seeds": [11], "max_objective_evaluations": 24,
                  "methods": [{"id": "nsga2", "strategy": "nsga2", "investment_objective": "valve_cost_eur", "population_size": 8, "generations": 3}]}
        path = self.root/"nsga-config.json"; path.write_text(json.dumps(config))
        output = self.root/"nsga-run"
        command = [sys.executable, str(HERE/"workflow.py"), "run", "--config", str(path), "--output", str(output)]
        first = subprocess.run(command, capture_output=True, text=True, timeout=60)
        self.assertEqual(first.returncode, 0, first.stderr)
        summary = (output/"summary.csv").read_text()
        with (output/"results.csv").open() as source:
            rows = [r for r in csv.DictReader(source) if r["method"] == "nsga2"]
        self.assertEqual([int(r["n_valves"]) for r in rows], [0, 2, 4])
        for row in rows:
            self.assertAlmostEqual(float(row["valve_cost_eur"]), int(row["n_valves"])*unit_cost(200.))
        second = subprocess.run(command, capture_output=True, text=True, timeout=60)
        self.assertEqual(second.returncode, 0, second.stderr)
        self.assertEqual(summary, (output/"summary.csv").read_text())
        self.assertEqual(json.loads((output/"run_status.json").read_text())["counts"]["executed"], 0)
        self.assertTrue(json.loads((output/"searches.json").read_text())["nsga2:11"]["replayed_completed_search"])
        config["evaluation_workers"] = 2
        path.write_text(json.dumps(config))
        parallel = self.root/"nsga-parallel"
        process = subprocess.run([sys.executable,str(HERE/"workflow.py"),"run","--config",str(path),"--output",str(parallel)],
                                 capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        self.assertEqual(summary,(parallel/"summary.csv").read_text())
        warm=self.root/"warm.json"
        manifest=json.loads((output/"manifest.json").read_text())
        records=[json.loads(p.read_text()) for p in (output/"placements").glob("nsga2_*.json")]
        warm.write_text(json.dumps({"schema_version":1,"catalog_sha256":manifest["catalog_sha256"],
                                    "input_sha256":manifest["input_sha256"],"placements":records}))
        config["methods"][0].update(placements=str(warm),relocation_probability=.5)
        path.write_text(json.dumps(config))
        seeded=self.root/"nsga-warm"
        process=subprocess.run([sys.executable,str(HERE/"workflow.py"),"run","--config",str(path),"--output",str(seeded)],
                               capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        optimizer=json.loads((seeded/"searches"/"nsga2"/"11"/"optimizer_status.json").read_text())
        self.assertEqual(optimizer["warm_start_count"],3)

    def test_complete_analysis_validates_greedy_steps_and_exact_cost_front(self):
        config = {"schema_version":1, "input":str(self.input), "evaluator":EVALUATOR,
                  "budgets":list(range(5)), "seeds":[11,23], "max_objective_evaluations":48, "evaluation_workers":2,
                  "methods":[{"id":"criticality", "strategy":"greedy_removal", "objective":"gamma"},
                             {"id":"nsga2", "strategy":"nsga2", "investment_objective":"valve_cost_eur",
                              "population_size":12, "generations":4}]}
        path=self.root/"analysis-config.json"; path.write_text(json.dumps(config))
        output=self.root/"analysis-run"
        process=subprocess.run([sys.executable,str(HERE/"workflow.py"),"run","--config",str(path),"--output",str(output)],
                               capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        command=[sys.executable,str(HERE/"analyze.py"),"--run",str(output)]
        process=subprocess.run(command,capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        report=json.loads((output/"analysis_summary.json").read_text())
        self.assertEqual(report["greedy_validated_steps"],8)
        for checkpoint in (output/"searches"/"criticality").glob("*/greedy_progress.jsonl"):
            steps=[json.loads(line) for line in checkpoint.read_text().splitlines()]
            self.assertEqual([r["n_valves"] for r in steps],[4,3,2,1,0])
            self.assertTrue(all(len(r["positions"])==r["n_valves"] for r in steps))
        self.assertEqual(report["candidate_positions"],4)
        self.assertEqual(report["greedy_selected_points"],10)
        self.assertLessEqual(report["greedy_points_dominated_by_nsga2"],10)
        original=next(r for r in report["reference_benchmarks"] if r["reference"]=="original")
        self.assertEqual(original["cheapest_greedy_no_worse_gamma"]["valve_cost_eur"],0.)
        self.assertGreater(report["pooled_front_points"],1)
        self.assertTrue((output/"nsga2_convergence.png").stat().st_size>1000)
        combined=self.root/"combined-figures"
        process=subprocess.run([sys.executable,str(HERE/"compare.py"),"--run",str(output),"--output",str(combined)],
                               capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        self.assertTrue((combined/"comparison_cost_all_networks.svg").stat().st_size>1000)
        front=next((output/"searches"/"nsga2").glob("*/pareto_front.jsonl"))
        records=[json.loads(line) for line in front.read_text().splitlines()]
        records[0]["gamma"]+=.1
        front.write_text("".join(json.dumps(r)+"\n" for r in records))
        process=subprocess.run(command,capture_output=True,text=True,timeout=60)
        self.assertNotEqual(process.returncode,0)
        self.assertEqual(json.loads((output/"analysis_status.json").read_text())["status"],"failed")

    def test_completed_time_limited_search_is_frozen_on_replay(self):
        config={"schema_version":1,"input":str(self.input),"evaluator":EVALUATOR,
                "candidate_policy":"all_pipe_ends","budgets":[0,2,4],"seeds":[11],
                "evaluation_workers":2,"max_objective_evaluations":8000,
                "methods":[{"id":"nsga2","strategy":"nsga2","investment_objective":"valve_cost_eur",
                            "population_size":8,"generations":1000,"max_time_s":1.0}]}
        path=self.root/"time-config.json"; path.write_text(json.dumps(config))
        output=self.root/"time-run"
        command=[sys.executable,str(HERE/"workflow.py"),"run","--config",str(path),"--output",str(output)]
        process=subprocess.run(command,capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        status_path=output/"searches"/"nsga2"/"11"/"optimizer_status.json"
        first_status=status_path.read_text()
        self.assertEqual(json.loads(first_status)["termination"],"time_limit")
        summary=(output/"summary.csv").read_text()
        front=(status_path.parent/"pareto_front.jsonl").read_text()
        process=subprocess.run(command,capture_output=True,text=True,timeout=60)
        self.assertEqual(process.returncode,0,process.stderr)
        self.assertEqual(first_status,status_path.read_text())
        self.assertEqual(summary,(output/"summary.csv").read_text())
        self.assertEqual(front,(status_path.parent/"pareto_front.jsonl").read_text())
        self.assertEqual(json.loads((output/"run_status.json").read_text())["counts"]["executed"],0)
        self.assertTrue(json.loads((output/"searches.json").read_text())["nsga2:11"]["replayed_completed_search"])
        self.assertGreater(json.loads((output/"first_completion.json").read_text())["run_status"]["counts"]["executed"],0)

    def test_existing_closed_valve_is_not_silently_removed(self):
        path=self.root/"closed.inp"
        path.write_text("[JUNCTIONS]\nA 0 0\nB 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R A 100 200 100 0 OPEN\n[VALVES]\nV A B 200 ISO 0 0\n[STATUS]\nV CLOSED\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n")
        failed=self.cpp("describe","closed-result.json",input_path=path,expect=False)
        self.assertIn("open and lossless",failed["error"])


if __name__ == "__main__":
    unittest.main()
