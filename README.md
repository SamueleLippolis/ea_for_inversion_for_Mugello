# Earthquake inversion using EAs 

## Project description 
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

## Folder description 