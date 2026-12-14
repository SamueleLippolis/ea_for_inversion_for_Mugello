"""Integer-coded genetic algorithm and genetic operators used by NGA.

The evolutionary steps follow ``pgakfdeme9.f``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

from .inversion import (Genome, Individual, InversionSearch, validate_evaluation_budget,
                        validate_quality_threshold)


@dataclass(frozen=True)
class EvolutionSettings:
    population_size: int
    generations: int
    replacement_count: int
    crossover_probability: float = 0.9
    mutation_probability: float = 0.06
    restart_after: int = 10
    max_fitness_evaluations: int | None = None
    quality_reference: float = 65.0
    quality_tolerance: float = 5.0

    def __post_init__(self) -> None:
        validate_evaluation_budget(self.max_fitness_evaluations)
        validate_quality_threshold(self.quality_reference, self.quality_tolerance)
        if self.population_size < 4 or self.generations < 0:
            raise ValueError("population_size must be >= 4 and generations >= 0")
        if not 2 <= self.replacement_count <= self.population_size - 1:
            raise ValueError("replacement_count must be between 2 and population_size - 1")
        if not 0 <= self.crossover_probability <= 1 or not 0 <= self.mutation_probability <= 1:
            raise ValueError("crossover and mutation probabilities must be in [0, 1]")
        if self.restart_after < 0:
            raise ValueError("restart_after must be nonnegative")


class GeneticSearch(InversionSearch):
    def _unique(self, genome: Genome, used: set[Genome],
                other_demes: tuple[tuple[Individual, ...], ...],
                radius: float) -> bool:
        if genome in used:
            return False
        return True

    def _repair(self, genome: Genome, used: set[Genome],
                other_demes: tuple[tuple[Individual, ...], ...],
                radius: float) -> Genome:
        if self._unique(genome, used, other_demes, radius):
            return genome
        # The Fortran code resets a randomly chosen allele when it encounters
        # duplicates or a competing deme. Bound attempts make an impossible
        # separation fail explicitly instead of looping forever.
        for _ in range(100):
            i = self.rng.randrange(len(genome))
            changed = list(genome)
            changed[i] = self.rng.randint(0, self.space.genes[i].maximum_index)
            genome = tuple(changed)
            if self._unique(genome, used, other_demes, radius):
                return genome
        for _ in range(1000):
            genome = self.space.random_genome(self.rng)
            if self._unique(genome, used, other_demes, radius):
                return genome
        raise ValueError("cannot fill distinct demes at this distance; reduce the radius")

    def _population(self, size: int, other_demes: tuple[tuple[Individual, ...], ...],
                    radius: float) -> tuple[Individual, ...]:
        used: set[Genome] = set()
        genomes = []
        for _ in range(size):
            genome = self._repair(self.space.random_genome(self.rng),
                                  used, other_demes, radius)
            used.add(genome)
            genomes.append(genome)
        return self._rank(genomes)

    def _rank(self, genomes: list[Genome]) -> tuple[Individual, ...]:
        evaluated = []
        for genome in genomes:
            if self.budget_reached:
                break
            evaluated.append(self.evaluate(genome))
        self._last_batch_complete = len(evaluated) == len(genomes)
        return tuple(sorted(evaluated,
                            key=lambda individual: (individual.residual, individual.genome)))

    def _parent(self, population: tuple[Individual, ...]) -> Genome:
        # PGAPack's default selection is a tournament between two candidates.
        first, second = self.rng.sample(population, 2)
        return min((first, second), key=lambda item: item.residual).genome

    def _mutate(self, genome: Genome, probability: float) -> Genome:
        if self.rng.random() >= probability:
            return genome
        i = self.rng.randrange(len(genome))
        changed = list(genome)
        changed[i] = self.rng.randint(0, self.space.genes[i].maximum_index)
        return tuple(changed)

    def _restart(self, population: tuple[Individual, ...],
                 other_demes: tuple[tuple[Individual, ...], ...],
                 radius: float) -> tuple[Individual, ...]:
        best = self._repair(population[0].genome, set(), other_demes, radius)
        genomes = [best]
        used = {best}
        for _ in population[1:]:
            changed = list(best)
            for i, gene in enumerate(self.space.genes):
                if self.rng.random() < 0.5 and gene.maximum_index:
                    changed[i] = min(gene.maximum_index, max(0,
                                     changed[i] + self.rng.choice((-1, 1))))
            genome = self._repair(tuple(changed), used, other_demes, radius)
            used.add(genome)
            genomes.append(genome)
        return self._rank(genomes)

    def _next_generation(self, population: tuple[Individual, ...],
                         settings: EvolutionSettings,
                         other_demes: tuple[tuple[Individual, ...], ...],
                         radius: float) -> tuple[Individual, ...]:
        keep = settings.population_size - settings.replacement_count
        genomes: list[Genome] = []
        used: set[Genome] = set()
        for individual in population[:keep]:
            genome = self._repair(individual.genome, used, other_demes, radius)
            used.add(genome)
            genomes.append(genome)
        while len(genomes) < settings.population_size:
            first, second = self._parent(population), self._parent(population)
            if self.rng.random() < settings.crossover_probability:
                left, right = sorted(self.rng.sample(range(1, len(first)), 2))
                children = (first[:left] + second[left:right] + first[right:],
                            second[:left] + first[left:right] + second[right:])
            else:
                children = (first, second)
            for child in children:
                if len(genomes) == settings.population_size:
                    break
                child = self._mutate(child, settings.mutation_probability)
                child = self._repair(child, used, other_demes, radius)
                used.add(child)
                genomes.append(child)
        return self._rank(genomes)

    def run(self, settings: EvolutionSettings,
            progress: Callable[[int, int, float], None] | None = None
            ) -> tuple[tuple[Individual, ...], ...]:
        self._begin_run(settings.max_fitness_evaluations,
                        settings.quality_reference, settings.quality_tolerance)
        population = self._population(settings.population_size, (), 0.0)
        self.initialization_complete = self._last_batch_complete
        best_seen = population[0].residual
        stagnant = 0
        self._record_population_metrics([individual.genome for individual in population])
        if progress:
            progress(0, 1, population[0].residual)
        for generation in self._steps(settings.generations, 'generations'):
            population = self._next_generation(population, settings, (), 0.0)
            if population[0].residual < best_seen:
                best_seen = population[0].residual
                stagnant = 0
            else:
                stagnant += 1
            if (not self.budget_reached and settings.restart_after
                    and stagnant >= settings.restart_after):
                population = self._restart(population, (), 0.0)
                stagnant = 0
            self._record_population_metrics([individual.genome for individual in population])
            if progress:
                progress(generation, 1, population[0].residual)
            if not self._last_batch_complete:
                break
        self._finish_run(settings.generations, 'generations')
        return (population,)
