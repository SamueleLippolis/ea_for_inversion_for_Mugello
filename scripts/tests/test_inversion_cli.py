"""Exercise dataset selection, standalone runners and reproducible run storage."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))

from _inversion_cli import config_path, parse_args, save_experiment


class InversionCliTest(unittest.TestCase):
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
            with patch('_inversion_cli.datetime') as clock, patch('_inversion_cli.uuid4') as uuid:
                clock.now.return_value.strftime.return_value = 'fixed_timestamp'
                uuid.return_value.hex = 'aaaaaaaa'
                first = save_experiment(parent, 'ga', {'seed': 1}, bounds, {'run': 1})
                # The second request first collides with the existing directory.
                uuid.side_effect = [type('ID', (), {'hex': value})()
                                    for value in ('aaaaaaaa', 'bbbbbbbb')]
                second = save_experiment(parent, 'ga', {'seed': 2}, bounds, {'run': 2})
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
                        self.assertEqual(report['seed'], 17)
                        self.assertEqual(report['bounds_config'], bounds)
                        self.assertEqual(report['data_file'], str(ROOT / bounds['data_file']))
                        config = json.loads((path.parent / f'{algorithm}.json').read_text())
                        self.assertEqual(config, report['algorithm_config'])
                        self.assertEqual(config['seed'], 17)
                        self.assertEqual(config['swarm_size' if algorithm == 'pso' else 'population_size'], 4)
                        self.assertEqual(json.loads((path.parent / f'{dataset}_bounds.json').read_text()), bounds)
                        self.assertEqual({entry['stage'] for entry in report['history']}, {algorithm.upper()})
                        self.assertTrue(report['unique_forward_evaluations'] > 0)
                        snapshots.append(report)
                    self.assertEqual(snapshots[0], snapshots[1])


if __name__ == '__main__':
    unittest.main()
