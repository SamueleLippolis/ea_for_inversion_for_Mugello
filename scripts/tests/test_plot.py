"""Verify plot data, layouts and single-run NGA aggregation."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.plot import (ALGORITHM_COLORS, algorithm_dynamics_figure, dynamics_history,
                      load_plot_config, nga_diversity_figure, save_run_plots)


def example_report(algorithm):
    step_key = 'iteration' if algorithm == 'pso' else 'generation'
    history = []
    # Last generation has no new evaluations; it must still be plotted.
    for step, evaluations, residual, diversity, elapsed in (
            (0, 7, 100, .6, .25), (1, 10, 80, .3, .50), (2, 10, 80, .2, .75)):
        row = {step_key: step, 'fitness_evaluations': evaluations,
               'best_residual': residual + 5, 'best_residual_so_far': residual,
               'population_diversity': diversity, 'elapsed_seconds': elapsed}
        if algorithm == 'nga':
            # Weighted mean includes a deme absent from partial-generation rows.
            row.update(mean_intra_deme_diversity=.25, inter_deme_diversity=.4)
            for deme in range(1, 3 if step < 2 else 2):
                history.append({**row, 'deme': deme, 'intra_deme_diversity': .1 * deme})
        else:
            history.append(row)
    return {'algorithm': algorithm, 'dataset': 'whittier', 'history': history}


class PlotTest(unittest.TestCase):
    def test_algorithm_panels_use_real_evaluations_and_one_algorithm(self):
        for algorithm in ('ga', 'nga', 'pso'):
            for layout in ('vertical', 'horizontal'):
                with self.subTest(algorithm=algorithm, layout=layout):
                    figure = algorithm_dynamics_figure(example_report(algorithm), layout)
                    self.addCleanup(figure.clear)
                    self.assertEqual(len(figure.axes), 3)
                    self.assertEqual(len(figure.legends), 1)
                    self.assertEqual([t.get_text() for t in figure.legends[0].get_texts()],
                                     [algorithm.upper()])
                    for axis, values in zip(figure.axes, ([100, 80, 80], [.6, .3, .2], [.25, .5, .75])):
                        self.assertEqual(len(axis.lines), 1)
                        line = axis.lines[0]
                        self.assertEqual(list(line.get_xdata()), [7, 10, 10])
                        self.assertEqual(list(line.get_ydata()), values)
                        self.assertEqual(line.get_color(), ALGORITHM_COLORS[algorithm])
                        self.assertIsNone(axis.get_legend())
                        self.assertEqual(axis.get_xlim(), (0, 10))
                        spec = axis.get_subplotspec().get_gridspec()
                        self.assertEqual((spec.nrows, spec.ncols),
                                         (3, 1) if layout == 'vertical' else (1, 3))
                    self.assertTrue(figure.axes[0].get_shared_x_axes().joined(*figure.axes[:2]))
                    self.assertFalse(figure.axes[0].get_shared_y_axes().joined(*figure.axes[:2]))

    def test_nga_uses_recorded_weighted_mean_for_partial_generations(self):
        report = example_report('nga')
        self.assertEqual(len(dynamics_history(report)), 3)
        figure = nga_diversity_figure(report)
        self.addCleanup(figure.clear)
        self.assertEqual(len(figure.axes), 1)
        lines = figure.axes[0].lines
        self.assertEqual(len(lines), 3)
        for line, values in zip(lines, ([.6, .3, .2], [.25] * 3, [.4] * 3)):
            self.assertEqual(list(line.get_xdata()), [7, 10, 10])
            self.assertEqual(list(line.get_ydata()), values)

    def test_pngs_saved_without_subdirectories(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = save_run_plots(example_report('nga'), root, layout='horizontal')
            self.assertEqual({p.name for p in paths},
                             {'algorithm_dynamics.png', 'nga_diversity_dynamics.png'})
            self.assertEqual(set(root.iterdir()), set(paths))
            for path in paths:
                self.assertEqual(path.read_bytes()[:8], b'\x89PNG\r\n\x1a\n')

    def test_config_validation_and_horizontal_alias(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'plot.json'
            for generate in (True, False):
                for layout in ('vertical', 'horizontal', 'horyzontal'):
                    path.write_text(json.dumps({'generate_plot': generate, 'orientation_plot': layout}))
                    config = load_plot_config(path)
                    self.assertEqual(config['generate_plot'], generate)
                    self.assertEqual(config['orientation_plot'],
                                     'horizontal' if layout == 'horyzontal' else layout)
            for config in ({'generate_plot': 'false', 'orientation_plot': 'vertical'},
                           {'generate_plot': True, 'orientation_plot': 'diagonal'}):
                path.write_text(json.dumps(config))
                with self.assertRaises(ValueError):
                    load_plot_config(path)

    def test_old_reports_cannot_invent_evaluation_counts(self):
        report = example_report('pso')
        del report['history'][0]['fitness_evaluations']
        with self.assertRaisesRegex(ValueError, 'missing fitness_evaluations'):
            algorithm_dynamics_figure(report)
        with self.assertRaisesRegex(ValueError, 'NGA report'):
            nga_diversity_figure(example_report('ga'))
        with self.assertRaises(ValueError):
            algorithm_dynamics_figure(example_report('ga'), 'diagonal')


if __name__ == '__main__':
    unittest.main()
