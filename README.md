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
This is an optimization problem that we perform using a genetic algorithm (GA) followed by a niching genetic algorithm (NGA), and a particle swarm optimizer (PSO). 

# Repo description and how to use  

## Compare Python and Fortran forward models

To reproduce the results of the paper, we took the code of the authors. However, the code is in Fortran, so the python translation has to be done carefully. \
We have a original forward implemented in Fortran form authors $f_{fo}$ and the python forward I wrote $f_{py}$. \
We defined many sources $\bold x$, we apply both $f_{py}$ and $f_{fo}$ on them and we check the differences.

How to use:
- Run `python3 scripts/compare_forward_py_vs_fo.py`

It evaluates the 14 Whittier
source models in `configs/compare_forward_py_vs_fo/whittier_sources.json` with
both implementations at the same 186 observation sites. The script writes
the results to `results/comparison_forward_py_vs_fo.json`.

## ...