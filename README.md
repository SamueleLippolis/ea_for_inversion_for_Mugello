# Project description 
This project models the macroseismic intensities of  earthquakes.

Mathematically, an earthquake that can be described by a vector of values $\bold x$ produces some intensities $\bold y$. A  forward model $f$ receives one proposed
earthquake-source model $\bold x$ and calculates the intensity expected at every
observation site, getting a vector $\bold {\hat{y}}$.
To assess the prediction, we compute the sum-of-squared differences between the predicted $\bold {\hat{y}}$ and observed intensities $\bold {y^{obs}}$.

So, we have $f$ and $\bold{y^{obs}}$ and we want to get $\bold x$, so we do 
$$
\min_{x}  \sum_{y^{obs}} (f(x) - y^{obs} )^2
$$
This is an optimization problem that we perform using a genetic algorithm (GA), a niching genetic algorithm (NGA), or a particle swarm optimizer (PSO).

# Repo description and how to use  

## Notation (read me!)
If you want to read rapidly the README to run your experiment, you will simply need to see, configure and repeat the instructions or the files in the "dot lists" that appear though the README.

## Compare Python and Fortran forward models

To reproduce the results of the paper, we took the code of the authors. However, the code is in Fortran, so the python translation has to be done carefully. \
We have a original forward implemented in Fortran form authors $f_{fo}$ and the python forward I wrote $f_{py}$. \
We defined many sources $\bold x$, we apply both $f_{py}$ and $f_{fo}$ on them and we check the differences.

How to use:
- Run `python3 scripts/compare_forward_py_vs_fo.py`

It evaluates the 14 Whittier
source models in `configs/whittier_sources.json` with
both implementations at the same 186 observation sites. The script writes
the results to `results/comparison_forward_py_vs_fo.json`.

## Run an inversion

Firstly, you have to choose the dataset you want to use and the inversion algorithm. \
The possible dataset are data/colline_pisane OR data/whittier_narrow. \
The possibile inversion algorithm are GA, NGA, and PSO.

Let assume you want to use NGA on Colline Pisane. Then, set 
- configs/colline_bounds: you can define the intervals of the research space 
- configs/nga: you can set the parameters of the algorithm NGA 
- configs/nga: set "quality_reference" with the estimated error you want to get and "quality_tolerance" as your tolerance. These two parameters define the metric "quality-diversity" that measures the number of high-quality and diverse solutions you get. 
- configs/plot: set features of the plots 

At this point you can run 
- python3 scripts/run_nga.py --config colline_bounds --name samuele_run

Each script loads its algorithm settings from `configs/ga.json`, `configs/nga.json`,
or `configs/pso.json`. Without `--config`, all three use `configs/whittier_bounds.json`
and the Whittier Narrow observations. `--config colline_bounds` and
`--config/colline_bounds` are equivalent. 

Each run creates a unique experiment folder within `results/colline_pisane/nga/TIMESTAMP_nga_samuele_run`.

