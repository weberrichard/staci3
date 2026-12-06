"""Synthetic optimizer tests; no private topology is stored in this repository."""
import importlib.util
import itertools
import json
import math
from pathlib import Path
import random
import sqlite3
import tempfile
from unittest.mock import patch
from types import SimpleNamespace
import unittest

from nsga2 import Archive, nsga2_placements, settings
from valve_cost import total_cost, unit_cost


class SettingsTests(unittest.TestCase):
    def test_equipment_cost_units_and_extrapolation(self):
        self.assertAlmostEqual(unit_cost(100), 685.79458, places=5)
        self.assertAlmostEqual(unit_cost(50), 394.31933, places=5)
        self.assertEqual(total_cost([]), (0., 0))
        cost, count = total_cost([25, 100, 900])
        self.assertAlmostEqual(cost, sum(unit_cost(d) for d in (25, 100, 900)))
        self.assertEqual(count, 2)
        for value in (0, -1, True, math.nan, math.inf):
            with self.assertRaises(ValueError): unit_cost(value)

    def test_explicit_bounds_and_full_objective(self):
        bad = [{"population_size": True}, {"generations": 0}, {"population_size": 1001},
               {"mutation_probability": math.nan}, {"crossover_probability": -1},
               {"objective": "gamma_approx"}]
        for value in bad:
            with self.subTest(value=value), self.assertRaises(ValueError):
                settings(value)
        for kwargs in ({"budgets": [1]}, {"budgets": list(range(25))},
                       {"candidate_count": 100000}, {"cap": 239}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                settings({}, **kwargs)

    def test_archive_ignores_failures_and_streams_correct_front(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            archive = Archive(root / "archive.sqlite3")
            try:
                for positions, gamma in [([], 1.), ([0], .6), ([1], .7), ([0, 1], .6),
                                         ([0, 1, 2], .3), ([2], math.inf)]:
                    archive.add(positions, gamma)
                archive.finish_generation()
                self.assertEqual(list(archive.selected([0, 1, 2, 3])),
                                 [(0, []), (1, [0]), (2, [0, 1]), (3, [0, 1, 2])])
                archive.export_front(root / "front.jsonl")
                front = [json.loads(line) for line in (root / "front.jsonl").read_text().splitlines()]
                self.assertEqual([r["n_valves"] for r in front], [0, 1, 3])
                with self.assertRaises(RuntimeError): list(archive.selected([4]))
            finally:
                archive.close()

    def test_cost_front_keeps_tradeoffs_at_the_same_valve_count(self):
        with tempfile.TemporaryDirectory() as name:
            archive = Archive(Path(name)/"archive.sqlite3")
            try:
                for positions, gamma, cost in [([0], .2, 100.), ([1], .4, 10.),
                                               ([2, 3], .3, 50.), ([4, 5], .5, 80.)]:
                    archive.add(positions, gamma, cost)
                front = list(archive.front("valve_cost_eur"))
                self.assertEqual([r["positions"] for r in front], [[1], [2, 3], [0]])
                self.assertEqual([r["n_valves"] for r in front], [1, 2, 1])
                self.assertAlmostEqual(archive.hypervolume("valve_cost_eur", 100.), .6775)
                self.assertEqual(list(archive.selected([1]))[0][1], [0])
            finally:
                archive.close()


@unittest.skipUnless(importlib.util.find_spec("pymoo"), "Install requirements.txt for optimizer tests")
class OptimizerTests(unittest.TestCase):
    def run_search(self, directory, seed=7, size=6, budgets=None, failed=False, generations=4,
                   investment="n_valves", max_time_s=None, relocation=0., warm=None):
        budgets = list(range(size+1)) if budgets is None else budgets
        calls = []

        def fitness(positions, objective):
            self.assertEqual(objective, "gamma")
            self.assertEqual(positions, sorted(set(positions)))
            self.assertIn(len(positions), budgets)
            self.assertTrue(all(0 <= i < size for i in positions))
            # Position-dependent gamma catches first-individual/tiling errors.
            score = 1. - sum(i+1 for i in positions) / (size*(size+1)/2)
            calls.append((tuple(positions), score))
            return math.inf if failed else score

        context = SimpleNamespace(catalog={"candidates": list(range(size))}, budgets=budgets,
                                  valve_unit_costs=[100.*(i+1) for i in range(size)],
                                  initial_layouts=warm or [],
                                  seed=seed, rng=random.Random(seed), fitness=fitness,
                                  search_directory=directory, max_objective_evaluations=12*generations)
        selected = list(nsga2_placements(context, {"population_size": 12, "generations": generations,
                                                  "investment_objective": investment, "max_time_s": max_time_s,
                                                  "relocation_probability": relocation}))
        self.assertLessEqual(len(calls), 12*generations)
        return selected, calls

    def test_each_individual_is_scored_and_exact_counts_are_archived(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            selected, calls = self.run_search(root / "first")
            self.assertEqual([k for k, _ in selected], list(range(7)))
            self.assertGreater(len({score for _, score in calls}), 3)
            with sqlite3.connect(root / "first" / "archive.sqlite3") as db:
                for k, positions in selected:
                    expected = min(score for layout, score in calls if len(layout) == k)
                    actual = db.execute("SELECT gamma FROM best WHERE k=?", (k,)).fetchone()[0]
                    self.assertEqual(actual, expected)
                    cost = db.execute("SELECT valve_cost_eur FROM best WHERE k=?", (k,)).fetchone()[0]
                    self.assertEqual(cost, sum(100.*(i+1) for i in positions))
                    self.assertTrue(any(tuple(positions) == layout and score == expected for layout, score in calls))
                rows = db.execute("SELECT positions,gamma FROM layouts").fetchall()
            self.assertEqual(len(rows), len({layout for layout, _ in calls}))
            again, again_calls = self.run_search(root / "second")
            self.assertEqual(selected, again)
            self.assertEqual(calls, again_calls)
            # Replay rebuilds the disk archive; it never appends stale state.
            replay, replay_calls = self.run_search(root / "first")
            self.assertEqual((selected, calls), (replay, replay_calls))

    def test_exhausted_tiny_universe_terminates_without_duplicate_fitness(self):
        with tempfile.TemporaryDirectory() as name:
            selected, calls = self.run_search(Path(name), size=1, budgets=[0, 1])
            self.assertEqual(selected, [(0, []), (1, [0])])
            self.assertEqual(len(calls), 2)

    def test_failed_hydraulics_cannot_be_selected(self):
        with tempfile.TemporaryDirectory() as name:
            with self.assertRaisesRegex(RuntimeError, "no successful full hydraulic evaluation"):
                self.run_search(Path(name), failed=True)
            # The finally block must release the DB even after failed selection.
            archive = Archive(Path(name) / "archive.sqlite3")
            archive.close()

    def test_pymoo_receives_cost_not_count_as_second_objective(self):
        import numpy as np
        from pymoo.optimize import minimize
        def checked_minimize(*args, **kwargs):
            result = minimize(*args, **kwargs)
            for ind in result.algorithm.pop:
                positions = np.flatnonzero(ind.X)
                expected = sum(100.*(i+1) for i in positions)
                self.assertAlmostEqual(ind.F[1], expected)
            return result
        with tempfile.TemporaryDirectory() as name, patch("pymoo.optimize.minimize", side_effect=checked_minimize):
            root = Path(name)
            self.run_search(root, investment="valve_cost_eur")
            progress = [json.loads(line) for line in (root/"progress.jsonl").read_text().splitlines()]
            volumes = [r["normalized_hypervolume"] for r in progress]
            self.assertTrue(all(b >= a-1e-14 for a, b in zip(volumes, volumes[1:])))
            self.assertEqual(json.loads((root/"optimizer_status.json").read_text())["investment_objective"], "valve_cost_eur")

    def test_time_limit_preserves_successful_archive_and_outputs(self):
        with tempfile.TemporaryDirectory() as name, patch("nsga2.time.monotonic", side_effect=itertools.count()):
            root = Path(name)
            selected, calls = self.run_search(root, generations=20, investment="valve_cost_eur", max_time_s=20)
            self.assertEqual(len(selected), 7)
            self.assertLess(len(calls), 24)
            self.assertEqual(json.loads((root/"optimizer_status.json").read_text())["termination"], "time_limit")
            status=json.loads((root/"optimizer_status.json").read_text())
            self.assertEqual(status["evaluations"],len(calls))
            last=json.loads((root/"progress.jsonl").read_text().splitlines()[-1])
            self.assertGreaterEqual(status["final_normalized_hypervolume"],last["normalized_hypervolume"]-1e-12)

    def test_warm_layouts_and_relocation_keep_valid_individual_scores(self):
        warm=[(k,list(range(k))) for k in range(7)]
        with tempfile.TemporaryDirectory() as name:
            root=Path(name)
            selected,calls=self.run_search(root,investment="valve_cost_eur",warm=warm,relocation=1.)
            self.assertEqual([layout for layout,_ in calls[:7]],[tuple(p) for _,p in warm])
            self.assertEqual([k for k,_ in selected],list(range(7)))
            status=json.loads((root/"optimizer_status.json").read_text())
            self.assertEqual(status["warm_start_count"],7)
            self.assertEqual(status["relocation_probability"],1.)


if __name__ == "__main__":
    unittest.main()
