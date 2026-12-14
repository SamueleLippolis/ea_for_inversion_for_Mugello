"""Numerical definitions, run scope and iteration snapshots of search metrics."""

from contextlib import redirect_stdout
from io import StringIO
import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.ga import EvolutionSettings, GeneticSearch
from src.inversion import Gene, Individual, PARAMETERS, SearchSpace, population_diversity
from src.nga import NichingGeneticSearch
from src.pso import ParticleSwarmSearch, SwarmSettings


class MetricsTest(unittest.TestCase):
    def setUp(self):
        self.space = SearchSpace(
            (Gene(PARAMETERS[0], -10, 10, 2), Gene(PARAMETERS[1], 100, 500, 100))
            + tuple(Gene(name, 0.5, 0.5, 1) for name in PARAMETERS[2:]),
            {'samples': 512, 'sampling_interval': 0.05})

    def genome(self, x, y=0):
        return (x, y) + (0,) * 10

    def test_normalization_and_euclidean_diversity(self):
        points = [self.space.normalize(self.genome(0)),
                  self.space.normalize(self.genome(10, 4))]
        self.assertEqual(points[0], (0,) * 12)
        self.assertEqual(points[1], (1, 1) + (0,) * 10)
        self.assertAlmostEqual(population_diversity(points), math.sqrt(2) / 2)
        self.assertEqual(population_diversity([points[1]]), 0)
        self.assertEqual(population_diversity([points[1]] * 4), 0)

    def test_deme_metrics_have_separate_centroids(self):
        search = NichingGeneticSearch(self.space, (), 2, 333)
        search._begin_run(None)
        demes = [(Individual(self.genome(0, y), 0), Individual(self.genome(10, y), 0))
                 for y in (0, 4)]
        search._record_deme_metrics(demes)
        self.assertEqual(search.deme_diversities, (0.5, 0.5))
        self.assertEqual(search.population_metrics['inter_deme_diversity'], 1)
        self.assertAlmostEqual(search.population_metrics['population_diversity'], math.sqrt(.5))
        search._record_deme_metrics(demes[:1])
        self.assertEqual(search.population_metrics['inter_deme_diversity'], 0)
        # Three pairs with distances .5, 1 and .5, each counted once.
        search._record_deme_metrics([(Individual(self.genome(x), 0),) for x in (0, 5, 10)])
        self.assertAlmostEqual(search.population_metrics['inter_deme_diversity'], 2 / 3)
        # A partial deme has one member; its zero diversity gets weight 1, not 2.
        search._record_deme_metrics([demes[0], demes[1][:1]])
        self.assertEqual(search.deme_sizes, (2, 1))
        self.assertAlmostEqual(search.mean_intra_deme_diversity, 1 / 3)

    def test_quality_threshold_deduplication_invalid_values_and_run_scope(self):
        search = GeneticSearch(self.space, (), 2, 333)
        search._begin_run(None, 65, 5)
        residuals = [65, 70, 70.001, math.inf, math.nan]
        with patch('src.inversion.evaluate_forward_model',
                   side_effect=[SimpleNamespace(residual=r) for r in residuals]) as forward:
            for x in range(5):
                search.evaluate(self.genome(x))
            search.evaluate(self.genome(1))
            self.assertEqual(forward.call_count, 5)
            self.assertEqual(search.high_quality_solutions,
                             {self.genome(0): 65, self.genome(1): 70})
            self.assertEqual(search.distinct_high_quality_solutions, 2)
            self.assertEqual(search.best_residual_so_far, 65)
            search._begin_run(None, 69, 1)
            self.assertEqual(search.distinct_high_quality_solutions, 0)
            self.assertEqual(search.best_residual_so_far, math.inf)
            search.evaluate(self.genome(1))
            self.assertEqual(search.best_residual_so_far, 70)
            self.assertEqual(search.distinct_high_quality_solutions, 1)
            self.assertEqual(search.fitness_evaluations, 0)
            self.assertEqual(forward.call_count, 5)
            search._begin_run(None, 60, 0)
            search.evaluate(self.genome(1))
            self.assertEqual(search.distinct_high_quality_solutions, 0)

    def test_invalid_quality_settings(self):
        for reference, tolerance in ((math.inf, 5), (math.nan, 5), (65, -1),
                                     (65, math.inf), (65, math.nan), (1e308, 1e308)):
            for settings, args in ((EvolutionSettings, (4, 1, 2)), (SwarmSettings, (4, 1))):
                with self.subTest(settings=settings, reference=reference, tolerance=tolerance):
                    with self.assertRaises(ValueError):
                        settings(*args, quality_reference=reference, quality_tolerance=tolerance)

    def test_swarm_diversity_uses_current_continuous_positions(self):
        search = ParticleSwarmSearch(self.space, (), 2, 333)
        # Both particles round to the same evaluated genome, but have distinct positions.
        positions = [list(self.genome(1.1)), list(self.genome(1.4))]
        draws = [value for position in positions for value in position + [0.] * 12]
        with patch.object(search.rng, 'uniform', side_effect=draws), \
                patch('src.inversion.evaluate_forward_model', return_value=SimpleNamespace(residual=70)):
            search.run(SwarmSettings(2, 1, inertia_weight=0, cognitive_weight=0, social_weight=0))
        self.assertAlmostEqual(search.population_metrics['population_diversity'], .015)
        self.assertEqual(search.distinct_high_quality_solutions, 1)

    def test_snapshots_and_timing_for_complete_and_budget_limited_runs(self):
        for search_type in (GeneticSearch, NichingGeneticSearch, ParticleSwarmSearch):
            for budget in (None, 1, 9):
                with self.subTest(algorithm=search_type.__name__, budget=budget):
                    search = search_type(self.space, (), 2, 333)
                    history = []

                    def progress(*args):
                        history.append((args, dict(search.population_metrics), search.deme_diversities))

                    if search_type is ParticleSwarmSearch:
                        settings = SwarmSettings(4, 2, max_fitness_evaluations=budget)
                        options = {}
                    else:
                        settings = EvolutionSettings(4, 2, 2, max_fitness_evaluations=budget)
                        options = {'demes': 2} if search_type is NichingGeneticSearch else {}
                    with patch('src.inversion.evaluate_forward_model',
                               return_value=SimpleNamespace(residual=70)), \
                            patch('src.inversion.perf_counter', side_effect=range(10000)), \
                            redirect_stdout(StringIO()):
                        result = search.run(settings, progress=progress, **options)
                    elapsed = [metrics['elapsed_seconds'] for _, metrics, _ in history]
                    self.assertEqual(elapsed, sorted(elapsed))
                    self.assertGreater(elapsed[0], 0)
                    self.assertGreater(search.elapsed_seconds, elapsed[-1])
                    self.assertEqual(search.distinct_high_quality_solutions, len(search.cache))
                    if search_type is not ParticleSwarmSearch:
                        points = [self.space.normalize(ind.genome) for deme in result for ind in deme]
                        self.assertAlmostEqual(history[-1][1]['population_diversity'],
                                               population_diversity(points))
                    if search_type is NichingGeneticSearch:
                        total = sum(len(deme) for deme in result)
                        weighted = sum(len(deme) * population_diversity(
                            [self.space.normalize(ind.genome) for ind in deme]) for deme in result) / total
                        self.assertAlmostEqual(search.mean_intra_deme_diversity, weighted)
                        for generation in {args[0] for args, _, _ in history}:
                            snapshots = [(metrics, intra) for args, metrics, intra in history
                                         if args[0] == generation]
                            self.assertTrue(all(snapshot == snapshots[0] for snapshot in snapshots))
                    if budget is None:
                        self.assertEqual(history[-1][0][0], 2)


if __name__ == '__main__':
    unittest.main()
