"""Configuration, command-line options and experiment storage for inversions."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from uuid import uuid4

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import load_intensity_observations
from src.ga import EvolutionSettings, GeneticSearch
from src.inversion import Gene, PARAMETERS, SearchSpace
from src.nga import NichingGeneticSearch
from src.pso import ParticleSwarmSearch, SwarmSettings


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


def parse_args(algorithm: str, argv: list[str] | None = None):
    parser = argparse.ArgumentParser(description=f'Run {algorithm.upper()} inversion.')
    parser.add_argument('--config', default='whittier_bounds',
                        help='dataset and bounds JSON (default: whittier_bounds)')
    parser.add_argument('--output', type=Path,
                        help='parent directory for unique experiment folders')
    parser.add_argument('--seed', type=int, help='override the random seed')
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
                    bounds: dict, report: dict) -> Path:
    """Reserve a unique folder, then save the report and effective configs."""
    payloads = {
        'report.json': json.dumps(report, indent=2, allow_nan=False) + '\n',
        f'{algorithm}.json': json.dumps(config, indent=2, allow_nan=False) + '\n',
        f'{bounds["dataset"]}_bounds.json': json.dumps(bounds, indent=2, allow_nan=False) + '\n',
    }
    parent.mkdir(parents=True, exist_ok=True)
    while True:
        timestamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
        destination = parent / f'{timestamp}_{uuid4().hex[:8]}_{algorithm}'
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
                'social_weight', 'maximum_velocity_fraction')})
        else:
            settings = EvolutionSettings(
                config['population_size'], config['generations'],
                max(2, round(config['population_size'] * config['replacement_fraction'])),
                config['crossover_probability'], config['mutation_probability'],
                config['restart_after'])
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

    def evolution_progress(generation: int, deme: int, residual: float) -> None:
        history.append({'stage': algorithm.upper(), 'generation': generation,
                        'deme': deme, 'best_residual': residual})
        print(f'{algorithm.upper()} generation {generation}, deme {deme}: '
              f'residual {residual:.0f}', flush=True)

    def swarm_progress(iteration: int, residual: float) -> None:
        history.append({'stage': 'PSO', 'iteration': iteration, 'best_residual': residual})
        print(f'PSO iteration {iteration}: residual {residual:.0f}', flush=True)

    if algorithm == 'pso':
        best = search.run(settings, progress=swarm_progress)
        summary = [{'run': 1, 'residual': best.residual,
                    'model': vars(space.decode(best.genome))}]
    else:
        options = {'demes': config['demes'], 'radius': config['niche_radius']} if algorithm == 'nga' else {}
        populations = search.run(settings, progress=evolution_progress, **options)
        summary = [{'deme': index, 'residual': population[0].residual,
                    'model': vars(space.decode(population[0].genome))}
                   for index, population in enumerate(populations, 1)]
    report = {
        'algorithm': algorithm, 'dataset': bounds['dataset'],
        'configuration': str(algorithm_path), 'bounds_configuration': str(bounds_path),
        'data_file': str(data_path), 'seed': config['seed'],
        'settings': vars(settings),
        'algorithm_config': config, 'bounds_config': bounds,
        'unique_forward_evaluations': len(search.cache),
        algorithm: summary, 'history': history,
    }
    parent = args.output if args.output is not None else ROOT / 'results' / bounds['dataset'] / algorithm
    report_path = save_experiment(parent, algorithm, config, bounds, report)
    print(f'report: {report_path}')
    return report_path
