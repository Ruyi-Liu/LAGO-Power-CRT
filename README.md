# LAGO-Power-CRT

Simulation code for *Design considerations for Learn-As-you-GO cluster randomized
trials: stagewise sample size allocation and power*.

The scripts reproduce the power and sample size results in the main text. Each one
simulates complete multi-stage LAGO trials, including the re-optimization step and
the shrinkage rule, and applies the test once to the pooled data at the end of the
final stage.

## Contents

```
R/
  power_functions.R                     empirical_power_multistage(), the simulator
  LAGO_rand_effect/LAGO-R-Package-rand/ LAGO optimization package (see below)
  scripts/
    01_required_sample_size.R           required sample size by allocation (Figure 2)
    02_first_stage_share.R              power against the first-stage share (Figure 3)
    03_number_of_stages.R               power against the number of stages (Figure 4)
```

Results and figures are written to `results/`, which is created on the first run.

## Running

Set the working directory to the repository root and source a script. All paths are
relative to that root.

```r
setwd("path/to/LAGO-Power-CRT")
source("R/scripts/02_first_stage_share.R")
```

The planning parameters are set at the top of each script: a baseline event rate of
0.5, per-unit odds ratios of (1.05, 1.07), an intracluster correlation of 0.05,
implementation variability CV = 1, an outcome goal of 0.70, and component bounds of
(0, 0) to (5, 10). All results use the two-proportion test with the design effect
correction at the two-sided 5% level.

Each script runs in parallel. Set `n_cores` near the top to suit the machine.

## Requirements

R with `lme4`, `dplyr`, `openxlsx`, `statmod`, `rje`, `NlcOptim` and `parallel`.

## The bundled LAGO package

`R/LAGO_rand_effect/LAGO-R-Package-rand/` is a modified version of the LAGO
optimization package. It is included so that the simulations run without a separate installation. The
modification fits a logistic mixed model with a random cluster effect in place of a
pooled logistic regression, and evaluates the outcome goal constraint on the
cluster-averaged scale by integrating the fitted cluster-specific probability over
the estimated random effect distribution with Gauss-Hermite quadrature.
