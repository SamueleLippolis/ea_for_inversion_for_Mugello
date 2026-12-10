"""Check Whittier conventions and parameter-space compatibility."""
import json
from pathlib import Path
import sys
import unittest
from dataclasses import replace

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src import SourceModelParameters, load_intensity_observations, evaluate_forward_model
from src.inversion import Gene, PARAMETERS, SearchSpace


class WhittierConfigurationTest(unittest.TestCase):
    def test_bounds_decode_at_both_extremes(self):
        config = json.loads((ROOT / 'configs/whittier_bounds.json').read_text())
        space = SearchSpace(tuple(Gene(name, **config['bounds'][name]) for name in PARAMETERS),
                            {'samples': 256, 'sampling_interval': .05})
        lower = space.decode(tuple(0 for _ in space.genes))
        upper = space.decode(tuple(g.maximum_index for g in space.genes))
        self.assertEqual(lower.seismic_moment, 1e25)
        self.assertEqual(upper.seismic_moment, 6.4e25)
        self.assertEqual(lower.length_minus, .1)
        self.assertEqual(upper.mach_minus, -.64)

    def test_reference_source_and_legacy_conventions(self):
        config = json.loads((ROOT / 'configs/whittier_sources.json').read_text())
        path = ROOT / config['data_file']
        if not path.exists():
            self.skipTest('Whittier observations are not distributed in Git')
        observations = load_intensity_observations(path)
        # Historical reference source, formerly in the removed forward_model.json.
        model = SourceModelParameters(
            34.03, -118.11, 263, 100, 43, 16.5, 3.3, 13.1, .72, -.7, 3.21, 2.15e25,
            samples=256, sampling_interval=.05, intensity_rounding='truncate',
            near_field_geometry='latitude')
        self.assertEqual(len(observations), 186)
        self.assertEqual(evaluate_forward_model(model, observations).residual, 67)
        legacy = replace(model, intensity_rounding='nearest', near_field_geometry='legacy_longitude')
        self.assertEqual(evaluate_forward_model(legacy, observations).residual, 235)
        self.assertEqual(evaluate_forward_model(replace(model, samples=512), observations).residual, 67)

    def test_rejects_unknown_numerical_conventions(self):
        config = json.loads((ROOT / 'configs/whittier_sources.json').read_text())
        for field in ('intensity_rounding', 'near_field_geometry'):
            with self.assertRaises(ValueError):
                SourceModelParameters(**((config['models'][0]['model'] | config['forward_settings']) | {field: 'invalid'}))
