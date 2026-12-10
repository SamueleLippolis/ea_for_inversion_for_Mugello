"""Search space, source decoding and cached fitness shared by all inversions."""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
import math
import random

from .forward_model import IntensityObservation, SourceModelParameters, evaluate_forward_model


PARAMETERS = (
    "latitude", "longitude", "strike", "rake", "dip", "depth",
    "length_plus", "length_minus", "mach_plus", "mach_minus",
    "s_velocity", "seismic_moment",
)
Genome = tuple[int, ...]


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

    @property
    def fitness_evaluations(self) -> int:
        """New fitness computations in this run; cache hits do not count."""
        return len(self.cache) - self._initial_evaluations

    @property
    def budget_reached(self) -> bool:
        return (self.max_fitness_evaluations is not None
                and self.fitness_evaluations >= self.max_fitness_evaluations)

    def _begin_run(self, budget: int | None) -> None:
        validate_evaluation_budget(budget)
        self.max_fitness_evaluations = budget
        self._initial_evaluations = len(self.cache)
        self.completed_steps = 0
        self.started_steps = 0
        self.initialization_complete = False
        self.stop_reason = None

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
        return Individual(genome, self.cache[genome])

