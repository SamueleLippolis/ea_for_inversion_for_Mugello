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

    def evaluate(self, genome: Genome) -> Individual:
        if genome not in self.cache:
            model = self.space.decode(genome)
            try:
                residual = evaluate_forward_model(
                    model, self.observations, intensity_law=self.intensity_law).residual
            except ValueError:
                residual = math.inf
            self.cache[genome] = residual
        return Individual(genome, self.cache[genome])

