"""Configuration, command-line options and experiment storage for inversions."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import load_intensity_observations
from src.ga import EvolutionSettings, GeneticSearch
from src.inversion import Gene, PARAMETERS, SearchSpace, validate_evaluation_budget
from src.nga import NichingGeneticSearch
from src.pso import ParticleSwarmSearch, SwarmSettings
from src.plot import load_plot_config, save_run_plots


def config_path(value: str) -> Path:
    """Accept a config name, a repository path, or an external JSON path."""
    path = Path(value)
    if not path.suffix:
        path = path.with_suffix('.json')
    candidates = (path, ROOT / path)
    if len(path.parts) == 1:
        candidates += (ROOT / 'configs' / path,)
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    raise ValueError(f'configuration not found: {value}')


def run_name(value: str) -> str:
    if (not value.strip() or '/' in value or '\\' in value
            or not value.isprintable() or len(value.encode('utf-8')) > 200):
        raise argparse.ArgumentTypeError(
            'name must be nonempty, at most 200 UTF-8 bytes, without path separators or control characters')
    return value


def parse_args(algorithm: str, argv: list[str] | None = None):
    parser = argparse.ArgumentParser(description=f'Run {algorithm.upper()} inversion.')
    parser.add_argument('--config', default='whittier_bounds',
                        help='dataset and bounds JSON (default: whittier_bounds)')
    parser.add_argument('--output', type=Path,
                        help='parent directory for unique experiment folders')
    parser.add_argument('--name', type=run_name,
                        help='optional run name placed between the algorithm and timestamp')
    parser.add_argument('--seed', type=int, help='override the random seed')
    parser.add_argument('--max-fitness-evaluations', default=argparse.SUPPRESS,
                        help='positive evaluation budget, or null to use generations/iterations')
    if algorithm == 'pso':
        parser.add_argument('--swarm-size', type=int)
        parser.add_argument('--iterations', type=int)
    else:
        parser.add_argument('--population', type=int)
        parser.add_argument('--generations', type=int)
        if algorithm == 'nga':
            parser.add_argument('--demes', type=int)
    normalized = []
    for argument in sys.argv[1:] if argv is None else argv:
        if argument.startswith('--config/'):
            normalized.extend(('--config', argument[len('--config/'):]))
        else:
            normalized.append(argument)
    return parser, parser.parse_args(normalized)


def save_experiment(parent: Path, algorithm: str, config: dict,
                    bounds: dict, report: dict, name: str | None = None,
                    *, plot_config: dict | None = None) -> Path:
    """Reserve a unique folder, then save the report and effective configs."""
    payloads = {
        'report.json': json.dumps(report, indent=2, allow_nan=False) + '\n',
        f'{algorithm}.json': json.dumps(config, indent=2, allow_nan=False) + '\n',
        f'{bounds["dataset"]}_bounds.json': json.dumps(bounds, indent=2, allow_nan=False) + '\n',
    }
    if plot_config is not None:
        payloads['plot.json'] = json.dumps(plot_config, indent=2, allow_nan=False) + '\n'
    parent.mkdir(parents=True, exist_ok=True)
    while True:
        timestamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
        suffix = f'_{name}' if name is not None else ''
        destination = parent / f'{algorithm}{suffix}_{timestamp}'
        try:
            destination.mkdir()
            break
        except FileExistsError:
            continue
    for filename, contents in payloads.items():
        (destination / filename).write_text(contents)
    return destination / 'report.json'


def main(algorithm: str, argv: list[str] | None = None) -> Path:
    parser, args = parse_args(algorithm, argv)
    algorithm_path = ROOT / 'configs' / f'{algorithm}.json'
    try:
        bounds_path = config_path(args.config)
        config = json.loads(algorithm_path.read_text())
        plot_config = load_plot_config(ROOT / 'configs' / 'plot.json')
        config.setdefault('max_fitness_evaluations', None)
        config.setdefault('quality_reference', 65.0)
        config.setdefault('quality_tolerance', 5.0)
        if hasattr(args, 'max_fitness_evaluations'):
            value = args.max_fitness_evaluations
            config['max_fitness_evaluations'] = None if value.lower() in ('null', 'none') else int(value)
        validate_evaluation_budget(config['max_fitness_evaluations'])
        bounds = json.loads(bounds_path.read_text())
        if bounds['dataset'] not in ('colline', 'whittier'):
            raise ValueError('dataset must be colline or whittier')
        overrides = {'seed': args.seed}
        if algorithm == 'pso':
            overrides.update(swarm_size=args.swarm_size, iterations=args.iterations)
        else:
            overrides.update(population_size=args.population, generations=args.generations)
            if algorithm == 'nga':
                overrides['demes'] = args.demes
        config.update({key: value for key, value in overrides.items() if value is not None})
        space = SearchSpace(
            tuple(Gene(name, **bounds['bounds'][name]) for name in PARAMETERS),
            bounds['forward_settings'])
        if algorithm == 'pso':
            settings = SwarmSettings(**{key: config[key] for key in (
                'swarm_size', 'iterations', 'inertia_weight', 'cognitive_weight',
                'social_weight', 'maximum_velocity_fraction', 'max_fitness_evaluations',
                'quality_reference', 'quality_tolerance')})
        else:
            settings = EvolutionSettings(
                config['population_size'], config['generations'],
                max(2, round(config['population_size'] * config['replacement_fraction'])),
                config['crossover_probability'], config['mutation_probability'],
                config['restart_after'], config['max_fitness_evaluations'],
                config['quality_reference'], config['quality_tolerance'])
            if algorithm == 'nga' and (config['demes'] < 1 or not 0 <= config['niche_radius'] <= 1):
                raise ValueError('demes must be positive and niche_radius must be in [0, 1]')
        data_path = Path(bounds['data_file'])
        if not data_path.is_absolute():
            data_path = ROOT / data_path
        observations = load_intensity_observations(data_path)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))

    search_type = {'ga': GeneticSearch, 'nga': NichingGeneticSearch,
                   'pso': ParticleSwarmSearch}[algorithm]
    search = search_type(space, observations, bounds['intensity_law'], config['seed'])
    history = []

    def model_parameters(genome: tuple[int, ...]) -> dict:
        model = space.decode(genome)
        return {name: getattr(model, name) for name in PARAMETERS}

    def progress_metrics(deme: int | None = None) -> dict:
        metrics = {'fitness_evaluations': search.fitness_evaluations,
                   'best_residual_so_far': search.best_residual_so_far}
        if algorithm == 'nga':
            metrics['deme_size'] = search.deme_sizes[deme - 1]
            metrics['mean_intra_deme_diversity'] = round(search.mean_intra_deme_diversity, 4)
        metrics['population_diversity'] = round(search.population_metrics['population_diversity'], 4)
        if algorithm == 'nga':
            metrics['inter_deme_diversity'] = round(search.population_metrics['inter_deme_diversity'], 4)
            metrics['intra_deme_diversity'] = round(search.deme_diversities[deme - 1], 4)
        metrics['elapsed_seconds'] = round(search.population_metrics['elapsed_seconds'], 2)
        return metrics

    def evolution_progress(generation: int, deme: int, residual: float) -> None:
        history.append({'stage': algorithm.upper(), 'generation': generation,
                        'deme': deme, 'best_residual': residual, **progress_metrics(deme)})
        print(f'{algorithm.upper()} generation {generation}, deme {deme}: '
              f'residual {residual:.0f}', flush=True)

    def swarm_progress(iteration: int, residual: float) -> None:
        history.append({'stage': 'PSO', 'iteration': iteration, 'best_residual': residual,
                        **progress_metrics()})
        print(f'PSO iteration {iteration}: residual {residual:.0f}', flush=True)

    if algorithm == 'pso':
        best = search.run(settings, progress=swarm_progress)
        summary = [{'run': 1, 'residual': best.residual,
                    'distinct_high_quality_solutions': search.distinct_high_quality_solutions,
                    'population_diversity': round(search.population_metrics['population_diversity'], 4),
                    'total_elapsed_seconds': round(search.elapsed_seconds, 2),
                    'model': model_parameters(best.genome)}]
    else:
        options = {'demes': config['demes'], 'radius': config['niche_radius']} if algorithm == 'nga' else {}
        populations = search.run(settings, progress=evolution_progress, **options)
        summary = [{'deme': index, 'residual': population[0].residual,
                    'distinct_high_quality_solutions': search.distinct_high_quality_solutions,
                    'population_diversity': round(search.population_metrics['population_diversity'], 4),
                    **({'inter_deme_diversity': round(search.population_metrics['inter_deme_diversity'], 4),
                        'intra_deme_diversity': round(search.deme_diversities[index - 1], 4)}
                       if algorithm == 'nga' else {}),
                    'total_elapsed_seconds': round(search.elapsed_seconds, 2),
                    'model': model_parameters(population[0].genome)}
                   for index, population in enumerate(populations, 1)]
    report = {
        'algorithm': algorithm, 'dataset': bounds['dataset'],
        'name': args.name,
        'configuration': str(algorithm_path), 'bounds_configuration': str(bounds_path),
        'settings': vars(settings),
        'max_fitness_evaluations': settings.max_fitness_evaluations,
        'fitness_evaluations': search.fitness_evaluations,
        'stop_reason': search.stop_reason,
        'initialization_complete': search.initialization_complete,
        'unique_forward_evaluations': len(search.cache),
        algorithm: summary, 'history': history,
    }
    unit = 'iterations' if algorithm == 'pso' else 'generations'
    report[f'completed_{unit}'] = search.completed_steps
    report[f'started_{unit}'] = search.started_steps
    parent = args.output if args.output is not None else ROOT / 'results' / bounds['dataset'] / algorithm
    report_path = save_experiment(parent, algorithm, config, bounds, report,
                                  name=args.name, plot_config=plot_config)
    print(f'report: {report_path}')
    if plot_config['generate_plot']:
        for path in save_run_plots(report, report_path.parent, layout=plot_config['orientation_plot']):
            print(f'plot: {path}')
    return report_path
