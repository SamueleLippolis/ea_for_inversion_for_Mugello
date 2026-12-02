# Earthquake forward model for the 1846 Colline Pisane event

This project models the macroseismic intensities of the 14 August 1846
Colline Pisane earthquake, whose strongest effects occurred around Orciano
Pisano, between Pisa and Livorno.

The Python code is a deterministic translation of the calculation kernel in
`fortran_code/pqu7v2.f`. It is a **forward model**: it receives one proposed
earthquake-source model and calculates the intensity expected at every
observation site. It then calculates the sum-of-squared differences between
the predicted and observed intensities.

The Python implementation also includes a genetic algorithm (GA) followed by
a niching genetic algorithm (NGA), and a particle swarm optimizer (PSO). They
repeatedly evaluate the forward model to find source parameters with smaller
intensity residuals.

## What the inversion can tell us

The dataset contains observed intensities at 108 sites, but no known true
earthquake-source parameters. For a proposed source `x`, the forward model
predicts an intensity `F_i(x)` at site `i`. The site residual is
`F_i(x) - y_i`, where `y_i` is the observed intensity. The objective reported
by the optimizers is the sum of squared site residuals:

```text
SSE(x) = sum_i (F_i(x) - y_i)^2
```

Smaller SSE means a better fit to these observations. The root mean squared
error in intensity units is `sqrt(SSE / 108)`; for example, SSE 108 means an
RMSE of one intensity unit. The midpoint source in the forward-model config is
an example, not ground truth. A low SSE does not prove that the recovered
source is unique or historically correct.

To assess the search algorithms, compare repeated runs with different random
seeds and similar numbers of forward-model evaluations. Record the spread of
final SSE values and source parameters, not only the best run. A synthetic
recovery test can assess source-parameter accuracy: choose a known source,
generate observations with the forward model, then invert them. The real
Colline Pisane data cannot directly measure source-parameter error because
their true source is unknown.

## Project structure

- `src/earthquake_forward_model/`: Python forward-model package.
- `configs/`: source-model parameters and input-file selection.
- `data/`: observed macroseismic intensities and original parameter ranges.
- `scripts/`: commands for running the model and comparing Python with Fortran.
- `tests/`: automated checks for the Python implementation.
- `results/`: forward-model CSV and inversion JSON reports.
- `fortran_code/`: original Fortran model and genetic-algorithm code.
- `fortran_results/`: results produced by the original Fortran workflow.
- `papers/`: scientific reference papers.

The `configs/`, `data/`, and `results/` directories are organized by event:
`colline_pisane/` contains the existing experiment, while `whittier_narrow/`
is reserved for the new dataset and its configurations and results. The
comparison sources are also specific to Colline Pisane. Dataset files remain
ignored by Git; `.gitkeep` files preserve the data directories.

The commands below default to Colline Pisane. Paths stored in configuration
files (`data_file` and `forward_config`) are relative to the project root,
including the event subdirectory. To run another event, supply its configuration
with `--config` and explicitly select its results path with `--output`.
Comparison commands likewise accept explicit input and output paths.

## Run the forward model

The included configuration uses the midpoint of the parameter ranges in
`data/colline_pisane/set17.txt`:

```bash
python3 scripts/run_forward_model.py
```

The command reads `configs/colline_pisane/colline_pisane_forward_model.json` and writes
`results/colline_pisane/colline_pisane_forward_model.csv`. Pass another JSON file with
`--config`, or another output location with `--output`, when needed.

Each output row contains the location, observed intensity, predicted intensity,
station distance, and calculated peak kinematic value.

## Run the GA-NGA inversion

```bash
python3 scripts/run_ga_nga.py
```

The command runs a conventional GA, then an independent NGA search with two
demes. It prints the best residual in each generation and writes the best
model for the GA and each NGA deme, plus the full best-residual history, to
`results/colline_pisane/colline_pisane_ga_nga.json`. The random seed and search settings are
in `configs/colline_pisane/colline_pisane_ga_nga.json`. For a quick check, use:

```bash
python3 scripts/run_ga_nga.py --population 8 --generations 2 --output /tmp/ga_nga_check.json
```

The implementation uses integer genes on the specified parameter steps,
two-candidate tournament selection, two-point crossover, random allele
replacement, elitism, restart after ten stagnant generations, duplicate repair,
and the Fortran normalized distance rule to keep later demes away from earlier
ones. The algorithm is described in `papers/BSSA-1737.pdf` and implemented in
the original `fortran_code/pgakfdeme9.f`. The Python version uses the 12
independently bounded parameters in
`data/colline_pisane/set17.txt`, with explicit steps in the JSON configuration. The original
`pgakfdeme9.f` uses 11 genes and derives rupture lengths from seismic moment
for a different earthquake; the Python search does not impose that coupling.
The default population and generation counts are small enough for a local run;
they are a starting search budget, not evidence of convergence. Increase them
in the JSON file for a scientific inversion and compare repeated seeds.

## Run the PSO inversion

```bash
python3 scripts/run_pso.py
```

This uses the same 12 parameter ranges and forward model as GA-NGA. The
settings are in `configs/colline_pisane/colline_pisane_pso.json`; the best source and
best-residual history are written to `results/colline_pisane/colline_pisane_pso.json`.
The default search budget is a starting point, not a convergence test.

## Compare GA-NGA and PSO

After both inversions have produced reports, run:

```bash
python3 scripts/compare_ga_nga_pso.py
```

The script checks the observation file and search settings, recomputes each
reported source's SSE, ranks the GA, NGA, and PSO solutions, and writes
`results/colline_pisane/colline_pisane_optimizer_comparison.json`. It also reports the number
of distinct forward evaluations used by each search. Use `--ga-nga`, `--pso`,
and `--output` to select different report files. A single run of each method
cannot establish which algorithm is generally more reliable.

### Check inversion sources with Fortran

After running the Python inversion, run the original Fortran **forward kernel**
on its reported best sources:

```bash
python3 scripts/compare_inversion_fortran.py
```

This compiles the Fortran kernel with `gfortran` and writes
`results/colline_pisane/colline_pisane_ga_nga_fortran_comparison.json`. The report contains
Fortran and Python residuals, predictions, distances, and KF values at every
site for each reported GA/NGA source. Use `--input` to compare a different
inversion report and `--output` to choose another report location. The command
finishes normally when comparisons are recorded, even if KF values differ;
pass `--strict` to return a failure status on any full-parity mismatch.

This is a forward-model check of the Python inversion's source models. It is
not an independent run of the original Fortran GA. That program requires
PGAPack and its supplied configuration is for a different earthquake and an
11-gene source encoding. The saved `fortran_results/AG.txt` contains results
for 1934 Bihar datasets, so its residuals cannot be compared directly with
the Colline Pisane inversion.

## Run the tests

The test suite has no external Python dependencies:

```bash
python3 -m unittest discover -s tests -v
```

## Compare Python with the original Fortran

If `gfortran` is installed, run:

```bash
python3 scripts/compare_fortran_python.py
```

The script compiles the original Fortran calculation kernel once in a temporary
directory, then compares five source models across all 108 observation sites:
the configured midpoint and four variations drawn from the bounds in
`data/colline_pisane/set17.txt`. The variations are listed in
`configs/colline_pisane/forward_comparison_sources.json`. Each entry has a name and the model
parameters that override the configured source. To use another set, pass
`--sources path/to/sources.json`; an empty list compares only the configured
source.

For each source, the report shows the residual, predicted-intensity mismatch
count, kinematic-value (KF) mismatch count, and largest station-distance
difference. Mismatched site numbers and values are printed. The script exits
with a nonzero status if any source exceeds the comparison tolerances.
It also saves the comparison to
`results/colline_pisane/colline_pisane_fortran_python_comparison.json`, including the model,
residuals, mismatch sites, and Python and Fortran values at every observation
site. Pass `--output path/to/report.json` to choose another location. The JSON
report is written even when the parity check fails.

With the current five sources, all 540 predicted intensities and all five
residuals agree. The Python model now stops combining rupture samples when the
second rupture ends, matching the Fortran end marker. This resolves the KF
differences for mixed bounds A. Ten KF values across upper bounds and mixed
bounds B still exceed the default relative tolerance of `2e-4`; the largest
remaining relative difference is about 0.24%. The overall parity check
therefore still fails. A diagnostic check found that using Fortran's station
distance and azimuth in Python removes seven of these ten differences. For the
other three, Python agrees with a double-precision Fortran build when both use
the same geometry. The remaining differences are consistent with sensitivity
to Fortran single-precision rounding; the default check keeps its original
tolerance and still reports them. The original `fortran_code/` directory is not
modified.

## Important Python names

- `SourceModelParameters`: parameters describing one proposed earthquake source.
- `IntensityObservation`: one observed intensity and its geographic location.
- `evaluate_forward_model()`: predicts intensities for one source model.
- `ForwardModelResult`: predicted values, distances, and total misfit.
- `load_intensity_observations()`: reads the observation data file.

## Whittier Narrows: inputs, choices, and execution

The Whittier files are in `configs/whittier_narrow/`. Run the following
commands from the project root. Python uses only the standard library;
Fortran comparisons additionally require `gfortran` and the local original
`fortran_code/pqu7v2.f`.

- `forward_model.json`: the NGA deme 1 source in Gentile et al. (2004),
  Table 1, p. 1742, used as a reference evaluation, not as ground truth or
  an initial population for the optimizers.
- `forward_comparison_sources.json`: the other three GA/NGA sources from
  that table. The configured baseline supplies NGA deme 1.
- `ga_nga.json`: a short exploratory budget (24 individuals, 20 generations,
  four NGA demes).
- `ga_nga_paper_budget.json`: GA with 20,000 individuals and 500 generations;
  NGA with 2,000 individuals per deme, four demes, and 2,000 generations.
  This matches the reported sizes, not the complete historical algorithm.
- `pso.json`: 24 particles, 20 iterations, using the same bounds and numerical
  conventions. PSO is an additional experiment, not part of these papers.
- `provenance.json`: sources, explicit deviations, input checksum, and
  reference residuals. The data are local and remain ignored by Git.

The bounds and increments come from Gentile et al. (2004), Table 2, p. 1743
(`papers/BSSA-1737.pdf`). Longitude bounds are ordered from -118.40 to
-117.80. Negative Mach values describe the antistrike branch, while both
lengths are positive magnitudes. Moment is converted from units of 10^18 N m
in the table to dyne cm: bounds 1e25 to 6.4e25, increment 1e23.
The sole bounds deviation is a 0.1 km minimum for each branch instead of
zero: both current kernels divide by branch length. This excludes exactly
unilateral sources; it is not an implementation of a zero-length branch.

The intensity law is 2, using the precise coefficients in Fortran. The
2003 paper (`papers/BSSA-WiNa.pdf`, Eq. 2 and text on p. 48) specifies
truncation to integer intensities, so Whittier sets `intensity_rounding` to
`truncate` (Fortran `iround` mode 2). The supplied `pgakf9.conf` selects mode
1 for another event; it does not override the Whittier paper. Whittier uses
`near_field_geometry: latitude`, following `pgakfdeme9.f`'s `kf2int`.
The other original, `pqu7v2.f`, uses longitude there. Comparison scripts
therefore change that single expression in a temporary copy of its kernel
and pass the selected rounding mode to the reference driver. The saved
report labels the geometry adaptation. Original Fortran files are untouched;
this is not a full execution or port of the PGAPack program.

Sampling uses 256 samples from the supplied `pgakf9.conf`, and a 0.05
normalized sampling interval from `pgakfdeme9.f`'s `funcval`. These are fallback
choices from the available code, not documented Whittier settings. The
Python and reference-driver defaults for Colline Pisane retain their previous
nearest-integer rounding and longitude-based near-field geometry.

Crossover 0.9, mutation 0.06 and restart after 10 stagnant generations follow
the existing Python interpretation of `pgakfdeme9.f`; replacement fraction
0.2, seed 333 and niche radius 0.085 come from its supplied configuration,
which is for a different earthquake. The paper says to tune niche separation
but does not supply this value. The PSO coefficients are the existing project
choices. `--seed` on either inversion script supports repeated runs.

### Pipeline

1. Check the implementation and evaluate the published reference source:

```bash
python3 -m unittest discover -s tests -v
python3 scripts/run_forward_model.py --config configs/whittier_narrow/forward_model.json --output results/whittier_narrow/forward_model.csv
python3 scripts/compare_fortran_python.py --config configs/whittier_narrow/forward_model.json --sources configs/whittier_narrow/forward_comparison_sources.json --output results/whittier_narrow/reference_fortran_python.json
```

The last command currently returns status 1 because nine KF comparisons
exceed the original tolerance. All 744 predicted intensities and the four
SSE values agree between Python and the adapted Fortran reference. Inspect
its JSON report; do not treat this as a completely passing parity check.
Run the experiment commands separately after reviewing that result.

2. Run the short exploration and compare its solutions:

```bash
python3 scripts/run_ga_nga.py --config configs/whittier_narrow/ga_nga.json --output results/whittier_narrow/ga_nga.json
python3 scripts/run_pso.py --config configs/whittier_narrow/pso.json --output results/whittier_narrow/pso.json
python3 scripts/compare_ga_nga_pso.py --ga-nga results/whittier_narrow/ga_nga.json --pso results/whittier_narrow/pso.json --output results/whittier_narrow/optimizer_comparison.json
python3 scripts/compare_inversion_fortran.py --input results/whittier_narrow/ga_nga.json --output results/whittier_narrow/ga_nga_fortran_comparison.json
python3 scripts/compare_inversion_fortran.py --input results/whittier_narrow/pso.json --output results/whittier_narrow/pso_fortran_comparison.json
```

The last two commands record mismatches without failing by default; use
`--strict` to require full parity. They currently support intensity law 2.

3. For the much larger GA/NGA search, replace the short GA/NGA command with:

```bash
python3 scripts/run_ga_nga.py --config configs/whittier_narrow/ga_nga_paper_budget.json --output results/whittier_narrow/ga_nga_paper_budget.json
```

Use that output path as `--ga-nga` / `--input` in subsequent comparisons and
choose distinct output filenames. The large profile is computationally
expensive in pure Python, especially because niche checks compare populations.
It has not been run as part of setup. `--population` and `--generations`
override both stages for a quick check. Effective per-stage settings are in
`stage_settings` in the output; the older top-level fields describe shared
settings before the stage overrides.

For repeated experiments, supply `--seed 334` (then 335, etc.) and a distinct
`--output` for each run. Increase PSO's `--swarm-size` and `--iterations` for
longer searches. Compare similar numbers of actual forward evaluations and
multiple seeds before claiming one optimizer performs better; equal iteration
counts and the supplied short budgets do not guarantee equal work.

### Remaining scientific and implementation questions

| Published source (2004 Table 1) | Paper SSE | Python / adapted Fortran SSE |
| --- | ---: | ---: |
| GA solution 1 | 63 | 61 |
| GA solution 2 | 61 | 62 |
| NGA deme 1 | 60 | 67 |
| NGA deme 2 | 64 | 70 |

Truncation and the latitude-based near-field geometry reduce NGA deme 1's
SSE from the legacy 235 to 67, but do not reproduce the published 60.
The available Fortran files are different variants and their accompanying
configuration is for another event. Agreement with the adapted kernel does
not establish that it is the exact executable used for the paper.

The uploaded file has 186 integer observations, matching the published count,
but contains no metadata proving the exact selection, intensity scale or
version. Published source parameters may also be rounded. Dataset identity,
the authors' exact kernel version and numerical conventions remain possible
explanations of the residual discrepancy; none has been established as its
cause. Switching the NGA deme 1 reference from 256 to 512 samples leaves
its SSE at 67, which does not establish sampling convergence for every source.

The 0.1 km length floor excludes a paper boundary. The NGA radius is inherited
from another event and needs sensitivity checks. The paper's stability-based
stopping criterion is not implemented: the large profile uses fixed generation
counts. The Python genetic algorithm is an implementation inspired by the
Fortran logic, with a different RNG and independent 12-parameter encoding;
it is not an exact reproduction of PGAPack's trajectory or the supplied
11-gene moment/length coupling. Bootstrap uncertainties, tessellation-weighted
inversion and the paper's grid search are not part of this pipeline.

The current nine KF discrepancies occur for GA solution 2 (largest relative
error about 0.13%) without changing integer predictions. We retain the strict
2e-4 relative tolerance and report the failure rather than relaxing it.
Finally, the published source is an inversion result, not a known true source:
a lower SSE alone does not demonstrate more accurate earthquake parameters.
