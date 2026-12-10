"""Budget precedence, exact accounting and partial results for all optimizers."""

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.ga import EvolutionSettings, GeneticSearch
from src.inversion import Gene, PARAMETERS, SearchSpace
from src.nga import NichingGeneticSearch
from src.pso import ParticleSwarmSearch, SwarmSettings


class FitnessBudgetTest(unittest.TestCase):
    def setUp(self):
        config = json.loads((ROOT / 'configs/colline_bounds.json').read_text())
        self.space = SearchSpace(tuple(Gene(name, **config['bounds'][name]) for name in PARAMETERS),
                                 config['forward_settings'])

    def run_search(self, algorithm, budget, steps=100, **kwargs):
        search_type = {'ga': GeneticSearch, 'nga': NichingGeneticSearch,
                       'pso': ParticleSwarmSearch}[algorithm]
        search = search_type(self.space, (), 2, 333)
        if algorithm == 'pso':
            settings = SwarmSettings(4, steps, max_fitness_evaluations=budget, **kwargs)
            options = {}
        else:
            settings = EvolutionSettings(4, steps, 2, max_fitness_evaluations=budget, **kwargs)
            options = {'demes': 2, 'radius': .085} if algorithm == 'nga' else {}
        # Every fresh computation is better, including the final one in a partial batch.
        residuals = iter(range(10000, 0, -1))
        output = StringIO()
        history = []
        with patch('src.inversion.evaluate_forward_model',
                   side_effect=lambda *a, **k: SimpleNamespace(residual=next(residuals))) as forward:
            with redirect_stdout(output):
                result = search.run(settings, progress=lambda *args: history.append(args), **options)
            calls = forward.call_count
        best = result.residual if algorithm == 'pso' else min(p[0].residual for p in result)
        self.assertEqual(best, min(search.cache.values()))
        self.assertEqual(search.fitness_evaluations, calls)
        return search, output.getvalue(), history

    def test_exact_budget_during_initialization_and_partial_steps(self):
        for algorithm in ('ga', 'nga', 'pso'):
            for budget in (1, 3, 4, 5, 7, 8, 9, 17):
                with self.subTest(algorithm=algorithm, budget=budget):
                    search, output, _ = self.run_search(algorithm, budget)
                    self.assertEqual(search.fitness_evaluations, budget)
                    self.assertEqual(search.stop_reason, 'max_fitness_evaluations')
                    self.assertIn('not all requested 100', output)
                    self.assertLess(search.completed_steps, 100)
                    self.assertEqual(search.initialization_complete, budget >= (8 if algorithm == 'nga' else 4))

    def test_budget_extends_beyond_requested_steps(self):
        for algorithm in ('ga', 'nga', 'pso'):
            for steps in (0, 1):
                with self.subTest(algorithm=algorithm, steps=steps):
                    search, output, history = self.run_search(algorithm, 40, steps)
                    self.assertEqual(search.fitness_evaluations, 40)
                    self.assertGreater(search.started_steps, steps)
                    self.assertIn(f'more than the requested {steps}', output)
                    self.assertEqual(output.count('takes precedence'), 1)
                    self.assertGreater(history[-1][0], steps)

    def test_none_retains_step_limit(self):
        for algorithm in ('ga', 'nga', 'pso'):
            with self.subTest(algorithm=algorithm):
                search, output, history = self.run_search(algorithm, None, steps=3)
                self.assertEqual(search.completed_steps, 3)
                self.assertEqual(search.started_steps, 3)
                self.assertEqual(history[-1][0], 3)
                self.assertEqual(search.stop_reason, 'iterations' if algorithm == 'pso' else 'generations')
                self.assertEqual(output, '')

    def test_cache_hits_do_not_consume_budget(self):
        search = GeneticSearch(self.space, (), 2, 333)
        search._begin_run(1)
        genome = (0,) * len(PARAMETERS)
        with patch('src.inversion.evaluate_forward_model', return_value=SimpleNamespace(residual=1)) as forward:
            self.assertEqual(search.evaluate(genome), search.evaluate(genome))
            self.assertEqual(forward.call_count, 1)
            with self.assertRaises(RuntimeError):
                search.evaluate((1,) * len(PARAMETERS))
        self.assertEqual(search.fitness_evaluations, 1)

    def test_invalid_fitness_is_counted(self):
        search = GeneticSearch(self.space, (), 2, 333)
        with patch('src.inversion.evaluate_forward_model', side_effect=ValueError('invalid model')) as forward:
            with redirect_stdout(StringIO()):
                result = search.run(EvolutionSettings(4, 2, 2, max_fitness_evaluations=1))
        self.assertEqual(forward.call_count, 1)
        self.assertEqual(search.fitness_evaluations, 1)
        self.assertEqual(result[0][0].residual, float('inf'))

    def test_restart_respects_budget(self):
        search = GeneticSearch(self.space, (), 2, 333)
        with patch('src.inversion.evaluate_forward_model', return_value=SimpleNamespace(residual=1)):
            with patch.object(search, '_restart', wraps=search._restart) as restart:
                with redirect_stdout(StringIO()):
                    result = search.run(EvolutionSettings(4, 20, 2, restart_after=1,
                                                         max_fitness_evaluations=7))
        self.assertTrue(restart.called)
        self.assertEqual(search.fitness_evaluations, 7)
        self.assertTrue(result[0])

    def test_cached_swarm_cannot_loop_forever(self):
        search, output, _ = self.run_search('pso', 20, steps=1,
                                           inertia_weight=0, cognitive_weight=0, social_weight=0)
        self.assertEqual(search.fitness_evaluations, 4)
        self.assertEqual(search.completed_steps, 100)
        self.assertEqual(search.stop_reason, 'no_new_fitness_evaluations')
        self.assertIn('no new fitness evaluations', output)

    def test_invalid_budgets_are_rejected(self):
        for budget in (0, -1, True, 2.5, '10'):
            with self.subTest(budget=budget):
                with self.assertRaises(ValueError):
                    EvolutionSettings(4, 1, 2, max_fitness_evaluations=budget)
                with self.assertRaises(ValueError):
                    SwarmSettings(4, 1, max_fitness_evaluations=budget)


if __name__ == '__main__':
    unittest.main()
