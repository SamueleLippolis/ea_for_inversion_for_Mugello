"""Exercise dataset selection, standalone runners and reproducible run storage."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from io import StringIO
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))

from _inversion_cli import config_path, main, parse_args, save_experiment


class InversionCliTest(unittest.TestCase):
    def test_budget_config_override_and_report(self):
        for algorithm in ('ga', 'nga', 'pso'):
            with self.subTest(algorithm=algorithm), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                (root / 'configs').mkdir()
                plot_config = {'generate_plot': False, 'orientation_plot': 'vertical'}
                (root / 'configs/plot.json').write_text(json.dumps(plot_config))
                config = json.loads((ROOT / f'configs/{algorithm}.json').read_text())
                config['max_fitness_evaluations'] = 1
                config['quality_reference'] = 65.0
                config['quality_tolerance'] = 5.0
                (root / f'configs/{algorithm}.json').write_text(json.dumps(config))
                bounds = json.loads((ROOT / 'configs/colline_bounds.json').read_text())
                bounds_path = root / 'configs/colline_bounds.json'
                bounds_path.write_text(json.dumps(bounds))
                with patch('_inversion_cli.ROOT', root), \
                        patch('_inversion_cli.load_intensity_observations', return_value=()), \
                        patch('src.inversion.evaluate_forward_model', return_value=SimpleNamespace(residual=1)), \
                        patch('src.inversion.perf_counter', side_effect=(i * .123456789 for i in range(1000))), \
                        patch('_inversion_cli.save_run_plots') as plot:
                    for override, expected in (([], 1), (['--max-fitness-evaluations', '2'], 2),
                                               (['--max-fitness-evaluations', 'None'], None)):
                        steps = ['--iterations', '0'] if algorithm == 'pso' else ['--generations', '0']
                        with redirect_stdout(StringIO()):
                            path = main(algorithm, ['--config', str(bounds_path), *steps, *override,
                                                    '--name', 'nome_run_di_sam'])
                        report = json.loads(path.read_text())
                        self.assertEqual(report['name'], 'nome_run_di_sam')
                        self.assertTrue(path.parent.name.startswith(f'{algorithm}_nome_run_di_sam_'))
                        saved = json.loads((path.parent / f'{algorithm}.json').read_text())
                        self.assertEqual(report['max_fitness_evaluations'], expected)
                        self.assertEqual(report['settings']['max_fitness_evaluations'], expected)
                        self.assertEqual(saved['max_fitness_evaluations'], expected)
                        self.assertTrue({'algorithm_config', 'bounds_config', 'plot_config',
                                         'seed', 'data_file'}.isdisjoint(report))
                        self.assertEqual(json.loads((path.parent / 'plot.json').read_text()), plot_config)
                        self.assertFalse(list(path.parent.glob('*.png')))
                        plot.assert_not_called()
                        self.assertEqual(saved['quality_reference'], 65.0)
                        self.assertEqual(saved['quality_tolerance'], 5.0)
                        elapsed = [entry['elapsed_seconds'] for entry in report['history']]
                        self.assertEqual(elapsed, sorted(elapsed))
                        self.assertGreaterEqual(elapsed[0], 0)
                        evaluations = [entry['fitness_evaluations'] for entry in report['history']]
                        self.assertEqual(evaluations, sorted(evaluations))
                        self.assertEqual(evaluations[-1], report['fitness_evaluations'])
                        for entry in report['history']:
                            self.assertGreaterEqual(entry['population_diversity'], 0)
                            self.assertEqual(entry['elapsed_seconds'], round(entry['elapsed_seconds'], 2))
                            self.assertEqual(entry['best_residual_so_far'], 1)
                            for key, value in entry.items():
                                if 'diversity' in key:
                                    self.assertEqual(value, round(value, 4))
                            if algorithm == 'nga':
                                self.assertEqual(list(entry)[-4:], ['population_diversity',
                                    'inter_deme_diversity', 'intra_deme_diversity', 'elapsed_seconds'])
                                self.assertGreaterEqual(entry['intra_deme_diversity'], 0)
                                self.assertGreaterEqual(entry['inter_deme_diversity'], 0)
                        for result in report[algorithm]:
                            self.assertEqual(set(result['model']), set(bounds['bounds']))
                            self.assertEqual(list(result)[1:4], ['residual',
                                'distinct_high_quality_solutions', 'population_diversity'])
                            self.assertEqual(result['population_diversity'],
                                             report['history'][-1]['population_diversity'])
                            self.assertEqual(result['distinct_high_quality_solutions'],
                                             report['fitness_evaluations'])
                            self.assertGreaterEqual(result['total_elapsed_seconds'], elapsed[-1])
                            self.assertEqual(result['total_elapsed_seconds'],
                                             round(result['total_elapsed_seconds'], 2))
                            if algorithm == 'nga':
                                last = next(entry for entry in reversed(report['history'])
                                            if entry['deme'] == result['deme'])
                                self.assertEqual(result['intra_deme_diversity'],
                                                 last['intra_deme_diversity'])
                                self.assertEqual(result['inter_deme_diversity'],
                                                 last['inter_deme_diversity'])
                        self.assertEqual(path.parent.parent, root / 'results/colline' / algorithm)
                        if expected is not None:
                            self.assertEqual(report['fitness_evaluations'], expected)
                            self.assertEqual(report['unique_forward_evaluations'], expected)
                            self.assertEqual(report['stop_reason'], 'max_fitness_evaluations')
                            self.assertFalse(report['initialization_complete'])
                        else:
                            self.assertTrue(report['initialization_complete'])
                self.assertEqual(len(list((root / 'results/colline' / algorithm).iterdir())), 3)

    def test_dataset_selection_spellings_and_defaults(self):
        for algorithm in ('ga', 'nga', 'pso'):
            self.assertEqual(parse_args(algorithm, [])[1].config, 'whittier_bounds')
            for arguments in (['--config/colline_bounds'], ['--config', 'colline_bounds'],
                              ['--config', 'configs/colline_bounds.json']):
                args = parse_args(algorithm, arguments)[1]
                self.assertEqual(config_path(args.config), ROOT / 'configs/colline_bounds.json')
        with self.assertRaises(ValueError):
            config_path('/missing/path/colline_bounds.json')

    def test_atomic_collision_retry_preserves_previous_run(self):
        bounds = {'dataset': 'whittier'}
        with tempfile.TemporaryDirectory() as directory:
            parent = Path(directory)
            with patch('_inversion_cli.datetime') as clock:
                clock.now.return_value.strftime.side_effect = ['first_timestamp', 'first_timestamp',
                                                               'second_timestamp']
                first = save_experiment(parent, 'ga', {'seed': 1}, bounds, {'run': 1})
                # The second request first collides with the existing directory.
                second = save_experiment(parent, 'ga', {'seed': 2}, bounds, {'run': 2})
            self.assertEqual(first.parent.name, 'ga_first_timestamp')
            self.assertEqual(second.parent.name, 'ga_second_timestamp')
            self.assertNotEqual(first, second)
            self.assertEqual(json.loads(first.read_text()), {'run': 1})
            self.assertEqual(json.loads(second.read_text()), {'run': 2})
            self.assertEqual(json.loads((first.parent / 'ga.json').read_text()), {'seed': 1})

    def test_all_runners_on_both_datasets_and_repeated_runs(self):
        for dataset, selector in (('whittier', []), ('colline', ['--config/colline_bounds'])):
            bounds = json.loads((ROOT / f'configs/{dataset}_bounds.json').read_text())
            if not (ROOT / bounds['data_file']).exists():
                self.skipTest('Observation files are not distributed in Git')
            for algorithm in ('ga', 'nga', 'pso'):
                with self.subTest(dataset=dataset, algorithm=algorithm), tempfile.TemporaryDirectory() as directory:
                    overrides = (['--swarm-size', '4', '--iterations', '1'] if algorithm == 'pso'
                                 else ['--population', '4', '--generations', '1'])
                    if algorithm == 'nga':
                        overrides += ['--demes', '2']
                    command = [sys.executable, str(ROOT / f'scripts/run_{algorithm}.py'),
                               *selector, *overrides, '--seed', '17', '--output', directory]
                    command += ['--max-fitness-evaluations', 'null']
                    # Run from outside the repository to check path resolution.
                    for _ in range(2):
                        result = subprocess.run(command, cwd=directory, capture_output=True,
                                                text=True, timeout=60)
                        self.assertEqual(result.returncode, 0, result.stderr)
                    reports = sorted(Path(directory).glob('*/report.json'))
                    self.assertEqual(len(reports), 2)
                    snapshots = []
                    for path in reports:
                        report = json.loads(path.read_text())
                        self.assertEqual(report['dataset'], dataset)
                        self.assertEqual(report['algorithm'], algorithm)
                        self.assertTrue({'algorithm_config', 'bounds_config', 'plot_config',
                                         'seed', 'data_file'}.isdisjoint(report))
                        for result in report[algorithm]:
                            self.assertEqual(set(result['model']), set(bounds['bounds']))
                        config = json.loads((path.parent / f'{algorithm}.json').read_text())
                        self.assertEqual(config['seed'], 17)
                        self.assertEqual(config['swarm_size' if algorithm == 'pso' else 'population_size'], 4)
                        self.assertEqual(json.loads((path.parent / f'{dataset}_bounds.json').read_text()), bounds)
                        self.assertEqual(json.loads((path.parent / 'plot.json').read_text()),
                                         json.loads((ROOT / 'configs/plot.json').read_text()))
                        self.assertEqual({entry['stage'] for entry in report['history']}, {algorithm.upper()})
                        self.assertTrue(report['unique_forward_evaluations'] > 0)
                        expected_plots = {'algorithm_dynamics.png'}
                        if algorithm == 'nga':
                            expected_plots.add('nga_diversity_dynamics.png')
                        self.assertEqual({p.name for p in path.parent.glob('*.png')}, expected_plots)
                        for filename in expected_plots:
                            self.assertEqual((path.parent / filename).read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
                        # Wall-clock timings vary; all numerical search results must match.
                        for entry in report['history']:
                            entry.pop('elapsed_seconds')
                        for entry in report[algorithm]:
                            entry.pop('total_elapsed_seconds')
                        snapshots.append(report)
                    self.assertEqual(snapshots[0], snapshots[1])


if __name__ == '__main__':
    unittest.main()
