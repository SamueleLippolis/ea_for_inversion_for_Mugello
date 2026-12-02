"""Check Whittier conventions and parameter-space compatibility."""
import json
from pathlib import Path
import sys
import unittest
from dataclasses import replace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from earthquake_forward_model import SourceModelParameters, load_intensity_observations, evaluate_forward_model
from earthquake_forward_model.inversion import Gene, PARAMETERS, SearchSpace


class WhittierConfigurationTest(unittest.TestCase):
    def test_bounds_decode_at_both_extremes(self):
        config = json.loads((ROOT / 'configs/whittier_narrow/ga_nga.json').read_text())
        pso = json.loads((ROOT / 'configs/whittier_narrow/pso.json').read_text())
        self.assertEqual(config['bounds'], pso['bounds'])
        space = SearchSpace(tuple(Gene(name, **config['bounds'][name]) for name in PARAMETERS),
                            {'samples': 256, 'sampling_interval': .05})
        lower = space.decode(tuple(0 for _ in space.genes))
        upper = space.decode(tuple(g.maximum_index for g in space.genes))
        self.assertEqual(lower.seismic_moment, 1e25)
        self.assertEqual(upper.seismic_moment, 6.4e25)
        self.assertEqual(lower.length_minus, .1)
        self.assertEqual(upper.mach_minus, -.64)

    def test_reference_source_and_legacy_conventions(self):
        config = json.loads((ROOT / 'configs/whittier_narrow/forward_model.json').read_text())
        path = ROOT / config['data_file']
        if not path.exists():
            self.skipTest('Whittier observations are not distributed in Git')
        observations = load_intensity_observations(path)
        model = SourceModelParameters(**config['model'])
        self.assertEqual(len(observations), 186)
        self.assertEqual(evaluate_forward_model(model, observations).residual, 67)
        legacy = replace(model, intensity_rounding='nearest', near_field_geometry='legacy_longitude')
        self.assertEqual(evaluate_forward_model(legacy, observations).residual, 235)
        self.assertEqual(evaluate_forward_model(replace(model, samples=512), observations).residual, 67)

    def test_rejects_unknown_numerical_conventions(self):
        config = json.loads((ROOT / 'configs/whittier_narrow/forward_model.json').read_text())
        for field in ('intensity_rounding', 'near_field_geometry'):
            with self.assertRaises(ValueError):
                SourceModelParameters(**(config['model'] | {field: 'invalid'}))
