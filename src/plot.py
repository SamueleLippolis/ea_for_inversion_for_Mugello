"""Figures for a single inversion run, rendered without a graphical display."""

from __future__ import annotations

import json
from pathlib import Path


ALGORITHM_COLORS = {'ga': '#0072B2', 'nga': '#D55E00', 'pso': '#009E73'}


def normalize_layout(layout: str) -> str:
    # Accept the spelling used in the original configuration request as well.
    if layout == 'horyzontal':
        layout = 'horizontal'
    if layout not in ('vertical', 'horizontal'):
        raise ValueError('orientation_plot/layout must be vertical or horizontal')
    return layout


def load_plot_config(path: Path) -> dict:
    config = json.loads(path.read_text())
    if type(config['generate_plot']) is not bool:
        raise ValueError('generate_plot must be true or false')
    return {'generate_plot': config['generate_plot'],
            'orientation_plot': normalize_layout(config['orientation_plot'])}


def dynamics_history(report: dict) -> list[dict]:
    """One global snapshot per iteration, retaining steps with only cache hits.

    NGA repeats the same global metrics in each deme row. Its weighted mean is
    computed during optimization, so it includes unchanged demes in partial steps.
    """
    if report['algorithm'] not in ALGORITHM_COLORS:
        raise ValueError('unknown algorithm in report')
    step_key = 'iteration' if report['algorithm'] == 'pso' else 'generation'
    required = ('fitness_evaluations', 'best_residual_so_far',
                'population_diversity', 'elapsed_seconds')
    if report['algorithm'] == 'nga':
        required += ('mean_intra_deme_diversity', 'inter_deme_diversity')
    snapshots = []
    seen = set()
    for row in report['history']:
        for key in (step_key, *required):
            if key not in row:
                raise ValueError(f'history is missing {key}; generate a new report with the current runner')
        step = row[step_key]
        if step not in seen:
            snapshots.append(row)
            seen.add(step)
    if not snapshots:
        raise ValueError('cannot plot an empty history')
    return snapshots


def _figure(figsize: tuple[float, float]):
    # Lazy imports keep runs with generate_plot=false independent of Matplotlib.
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=figsize)
    FigureCanvasAgg(figure)
    return figure


def _style_axis(axis, evaluations: list[int]) -> None:
    from matplotlib.ticker import MaxNLocator

    axis.set_xlim(0, max(1, max(evaluations)))
    axis.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    axis.ticklabel_format(axis='x', style='plain', useOffset=False)
    axis.grid(True, alpha=0.25)
    axis.spines[['top', 'right']].set_visible(False)


def algorithm_dynamics_figure(report: dict, layout: str = 'vertical'):
    """Three panels for this run only, with shared X scale and independent Y axes."""
    layout = normalize_layout(layout)
    history = dynamics_history(report)
    algorithm = report['algorithm']
    evaluations = [row['fitness_evaluations'] for row in history]
    vertical = layout == 'vertical'
    figure = _figure((8, 9) if vertical else (15, 4.8))
    axes = figure.subplots(3, 1, sharex=True) if vertical else figure.subplots(1, 3, sharex=True)
    metrics = (('best_residual_so_far', 'Best fitness so far'),
               ('population_diversity', 'Population diversity'),
               ('elapsed_seconds', 'Elapsed time (s)'))
    for axis, (key, label) in zip(axes, metrics):
        axis.plot(evaluations, [row[key] for row in history],
                  color=ALGORITHM_COLORS[algorithm], label=algorithm.upper(),
                  linewidth=2, marker='.', markersize=5)
        axis.set_ylabel(label)
        _style_axis(axis, evaluations)
        if key != 'best_residual_so_far':
            axis.set_ylim(bottom=0)
        if not vertical or axis is axes[-1]:
            axis.set_xlabel('Cumulative fitness evaluations')
    figure.suptitle(f"{algorithm.upper()} · {report['dataset']} · Algorithm dynamics", y=0.98)
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.94), frameon=False)
    figure.tight_layout(rect=(0, 0, 1, 0.88))
    return figure


def nga_diversity_figure(report: dict):
    """Global, size-weighted intra-deme and inter-deme diversity for one NGA run."""
    if report['algorithm'] != 'nga':
        raise ValueError('NGA diversity requires an NGA report')
    history = dynamics_history(report)
    evaluations = [row['fitness_evaluations'] for row in history]
    figure = _figure((9, 5.5))
    axis = figure.subplots()
    metrics = (('population_diversity', 'Population', '#0072B2'),
               ('mean_intra_deme_diversity', 'Intra-deme (size-weighted mean)', '#E69F00'),
               ('inter_deme_diversity', 'Inter-deme', '#009E73'))
    for key, label, color in metrics:
        axis.plot(evaluations, [row[key] for row in history], label=label, color=color,
                  linewidth=2, marker='.', markersize=5)
    axis.set_xlabel('Cumulative fitness evaluations')
    axis.set_ylabel('Diversity (normalized distance)')
    axis.set_ylim(bottom=0)
    axis.set_title(f"NGA · {report['dataset']} · Diversity dynamics", pad=15)
    _style_axis(axis, evaluations)
    axis.legend(frameon=False)
    figure.tight_layout()
    return figure


def save_run_plots(report: dict, directory: Path, layout: str = 'vertical') -> list[Path]:
    """Save PNGs directly beside report.json; return the generated file paths."""
    paths = []
    builders = [('algorithm_dynamics.png', lambda: algorithm_dynamics_figure(report, layout))]
    if report['algorithm'] == 'nga':
        builders.append(('nga_diversity_dynamics.png', lambda: nga_diversity_figure(report)))
    for filename, build in builders:
        figure = build()
        path = directory / filename
        try:
            figure.savefig(path, dpi=180)
        finally:
            figure.clear()
        paths.append(path)
    return paths
