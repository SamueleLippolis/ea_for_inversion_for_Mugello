"""Search space, source decoding and cached fitness shared by all inversions."""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
import math
import random
from time import perf_counter
from typing import Sequence

from .forward_model import IntensityObservation, SourceModelParameters, evaluate_forward_model


PARAMETERS = (
    "latitude", "longitude", "strike", "rake", "dip", "depth",
    "length_plus", "length_minus", "mach_plus", "mach_minus",
    "s_velocity", "seismic_moment",
)
Genome = tuple[int, ...]


def validate_quality_threshold(reference: float, tolerance: float) -> None:
    if not math.isfinite(reference) or not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("quality_reference must be finite and quality_tolerance finite and nonnegative")
    if not math.isfinite(reference + tolerance):
        raise ValueError("quality_reference + quality_tolerance must be finite")


def centroid(points: Sequence[Sequence[float]]) -> tuple[float, ...]:
    return tuple(sum(values) / len(points) for values in zip(*points))


def population_diversity(points: Sequence[Sequence[float]]) -> float:
    """Mean Euclidean distance to the centroid of normalized points."""
    center = centroid(points)
    return sum(math.dist(point, center) for point in points) / len(points)


def validate_evaluation_budget(value: int | None) -> None:
    if value is not None and (type(value) is not int or value < 1):
        raise ValueError("max_fitness_evaluations must be a positive integer or null")


@dataclass(frozen=True)
class Gene:
    name: str
    lower: float
    upper: float
    step: float

    def __post_init__(self) -> None:
        lo, hi, step = map(lambda x: Decimal(str(x)),
                           (self.lower, self.upper, self.step))
        if step <= 0 or hi < lo or (hi - lo) % step != 0:
            raise ValueError(f"{self.name}: bounds must contain whole positive steps")

    @property
    def maximum_index(self) -> int:
        return int((Decimal(str(self.upper)) - Decimal(str(self.lower))) /
                   Decimal(str(self.step)))

    def decode(self, index: int) -> float:
        if not 0 <= index <= self.maximum_index:
            raise ValueError(f"{self.name}: gene index out of bounds: {index}")
        return float(Decimal(str(self.lower)) + index * Decimal(str(self.step)))


@dataclass(frozen=True)
class SearchSpace:
    genes: tuple[Gene, ...]
    fixed: dict

    def __post_init__(self) -> None:
        names = tuple(gene.name for gene in self.genes)
        if names != PARAMETERS:
            raise ValueError(f"genes must be ordered as {PARAMETERS}")
        if "samples" not in self.fixed or "sampling_interval" not in self.fixed:
            raise ValueError("fixed values must include samples and sampling_interval")

    def decode(self, genome: Genome) -> SourceModelParameters:
        if len(genome) != len(self.genes):
            raise ValueError("genome length does not match search space")
        values = {gene.name: gene.decode(index)
                  for gene, index in zip(self.genes, genome)}
        return SourceModelParameters(**values, **self.fixed)

    def random_genome(self, rng: random.Random) -> Genome:
        return tuple(rng.randint(0, gene.maximum_index) for gene in self.genes)

    def distance(self, left: Genome, right: Genome) -> float:
        """Mean absolute gene distance normalized by each explored range."""
        terms = [abs(a - b) / gene.maximum_index
                 for a, b, gene in zip(left, right, self.genes)
                 if gene.maximum_index]
        return sum(terms) / len(self.genes)

    def normalize(self, position: Sequence[float]) -> tuple[float, ...]:
        """Normalize grid coordinates, equivalent to (x - lower) / (upper - lower).

        Fixed parameters contribute zero, including for continuous PSO positions.
        """
        return tuple(value / gene.maximum_index if gene.maximum_index else 0.0
                     for value, gene in zip(position, self.genes))


@dataclass(frozen=True)
class Individual:
    genome: Genome
    residual: float


class InversionSearch:
    def __init__(self, space: SearchSpace,
                 observations: tuple[IntensityObservation, ...],
                 intensity_law: int, seed: int):
        self.space = space
        self.observations = observations
        self.intensity_law = intensity_law
        self.rng = random.Random(seed)
        self.cache: dict[Genome, float] = {}
        self.max_fitness_evaluations: int | None = None
        self._initial_evaluations = 0
        self.quality_threshold = 70.0
        self.high_quality_solutions: dict[Genome, float] = {}
        self.best_residual_so_far = math.inf

    @property
    def distinct_high_quality_solutions(self) -> int:
        return len(self.high_quality_solutions)

    @property
    def fitness_evaluations(self) -> int:
        """New fitness computations in this run; cache hits do not count."""
        return len(self.cache) - self._initial_evaluations

    @property
    def budget_reached(self) -> bool:
        return (self.max_fitness_evaluations is not None
                and self.fitness_evaluations >= self.max_fitness_evaluations)

    def _begin_run(self, budget: int | None, quality_reference: float = 65.0,
                   quality_tolerance: float = 5.0) -> None:
        validate_evaluation_budget(budget)
        validate_quality_threshold(quality_reference, quality_tolerance)
        self._started_at = perf_counter()
        self.elapsed_seconds = 0.0
        self.population_metrics: dict[str, float] = {}
        self.deme_diversities: tuple[float, ...] = ()
        self.deme_sizes: tuple[int, ...] = ()
        self.mean_intra_deme_diversity = 0.0
        self.best_residual_so_far = math.inf
        self.quality_threshold = quality_reference + quality_tolerance
        self.high_quality_solutions = {}
        self.max_fitness_evaluations = budget
        self._initial_evaluations = len(self.cache)
        self.completed_steps = 0
        self.started_steps = 0
        self.initialization_complete = False
        self.stop_reason = None

    def _record_population_metrics(self, positions: Sequence[Sequence[float]]) -> None:
        self.population_metrics = {
            'population_diversity': population_diversity(
                [self.space.normalize(position) for position in positions]),
        }
        self.population_metrics['elapsed_seconds'] = perf_counter() - self._started_at

    def _record_deme_metrics(self, populations: Sequence[Sequence[Individual]]) -> None:
        demes = [[self.space.normalize(individual.genome) for individual in population]
                 for population in populations]
        centers = [centroid(deme) for deme in demes]
        distances = [math.dist(left, right) for i, left in enumerate(centers)
                     for right in centers[i + 1:]]
        self.deme_diversities = tuple(population_diversity(deme) for deme in demes)
        self.deme_sizes = tuple(len(deme) for deme in demes)
        self.mean_intra_deme_diversity = sum(
            size * diversity for size, diversity in zip(self.deme_sizes, self.deme_diversities)
        ) / sum(self.deme_sizes)
        self.population_metrics = {
            'population_diversity': population_diversity(
                [point for deme in demes for point in deme]),
            'inter_deme_diversity': sum(distances) / len(distances) if distances else 0.0,
            'elapsed_seconds': perf_counter() - self._started_at,
        }

    def _steps(self, requested: int, unit: str):
        """Use the evaluation budget in preference to the requested step count."""
        stalled_steps = 0
        while not self.budget_reached:
            if self.max_fitness_evaluations is None and self.completed_steps >= requested:
                break
            if self.max_fitness_evaluations is not None and self.completed_steps == requested:
                print(f"Warning: max_fitness_evaluations takes precedence; more than the "
                      f"requested {requested} {unit} will be performed.", flush=True)
            before = self.fitness_evaluations
            self.started_steps = self.completed_steps + 1
            yield self.started_steps
            self.completed_steps += 1
            # With caching, convergence can prevent any further evaluations.
            # Do not let a budget-driven run loop forever on cached candidates.
            stalled_steps = stalled_steps + 1 if self.fitness_evaluations == before else 0
            if self.max_fitness_evaluations is not None and stalled_steps >= 100:
                self.stop_reason = 'no_new_fitness_evaluations'
                print(f"Warning: no new fitness evaluations in 100 consecutive {unit}; "
                      "stopping before max_fitness_evaluations can be reached.", flush=True)
                break

    def _finish_run(self, requested: int, unit: str) -> None:
        if self.budget_reached:
            self.stop_reason = 'max_fitness_evaluations'
            if self.completed_steps < requested:
                print(f"Warning: max_fitness_evaluations has been reached; not all "
                      f"requested {requested} {unit} will be completed "
                      f"({self.completed_steps} completed).", flush=True)
        elif self.stop_reason is None:
            self.stop_reason = unit
        self.elapsed_seconds = perf_counter() - self._started_at

    def evaluate(self, genome: Genome) -> Individual:
        if genome not in self.cache:
            if self.budget_reached:
                raise RuntimeError("max_fitness_evaluations has already been reached")
            try:
                model = self.space.decode(genome)
                residual = evaluate_forward_model(
                    model, self.observations, intensity_law=self.intensity_law).residual
            except ValueError:
                residual = math.inf
            self.cache[genome] = residual
        residual = self.cache[genome]
        if residual < self.best_residual_so_far:
            self.best_residual_so_far = residual
        if math.isfinite(residual) and residual <= self.quality_threshold:
            self.high_quality_solutions[genome] = residual
        return Individual(genome, self.cache[genome])

