"""Distance niching GA with separate, sequentially evolved demes."""

from __future__ import annotations

from typing import Callable

from .ga import EvolutionSettings, GeneticSearch
from .inversion import Genome, Individual


class NichingGeneticSearch(GeneticSearch):
    def _unique(self, genome: Genome, used: set[Genome],
                other_demes: tuple[tuple[Individual, ...], ...],
                radius: float) -> bool:
        return (super()._unique(genome, used, other_demes, radius)
                and all(self.space.distance(genome, individual.genome) >= radius
                        for deme in other_demes for individual in deme))

    def run(self, settings: EvolutionSettings, demes: int = 1,
            radius: float = 0.0,
            progress: Callable[[int, int, float], None] | None = None
            ) -> tuple[tuple[Individual, ...], ...]:
        if demes < 1 or radius < 0 or radius > 1:
            raise ValueError("demes must be positive and radius must be in [0, 1]")
        self._begin_run(settings.max_fitness_evaluations)
        populations: list[tuple[Individual, ...]] = []
        best_seen: list[float] = []
        stagnant: list[int] = []
        for deme in range(demes):
            population = self._population(settings.population_size,
                                          tuple(populations), radius)
            populations.append(population)
            best_seen.append(population[0].residual)
            stagnant.append(0)
            if progress:
                progress(0, deme + 1, population[0].residual)
            if self.budget_reached:
                break
        self.initialization_complete = len(populations) == demes and self._last_batch_complete
        for generation in self._steps(settings.generations, 'generations'):
            complete = True
            for deme in range(demes):
                population = self._next_generation(
                    populations[deme], settings, tuple(populations[:deme]), radius)
                if population[0].residual < best_seen[deme]:
                    best_seen[deme] = population[0].residual
                    stagnant[deme] = 0
                else:
                    stagnant[deme] += 1
                if (not self.budget_reached and settings.restart_after
                        and stagnant[deme] >= settings.restart_after):
                    population = self._restart(population, tuple(populations[:deme]), radius)
                    stagnant[deme] = 0
                populations[deme] = population
                if progress:
                    progress(generation, deme + 1, population[0].residual)
                if self.budget_reached:
                    complete = self._last_batch_complete and deme == demes - 1
                    break
            if not complete:
                break
        self._finish_run(settings.generations, 'generations')
        return tuple(populations)
