# Provenance

Where every bundled number comes from, and how it was checked.

## Parameters (`inst/extdata/params/`)

The 166 parameter sets were extracted from the fitted `sitar` objects of the analysis by
[`data-raw/extract_parameters.R`](../data-raw/extract_parameters.R), using the package's
own `as_model()`. The fitted objects embed the child-level study data and are not in the
repository; the script is included so that the extraction can be audited and re-run by
anyone with access to them.

Checks made for every model and recorded in
[`extraction_checks.csv`](../inst/extdata/params/extraction_checks.csv):

| Check | Result over the 166 models |
|---|---|
| mean curve from the JSON parameters vs the fitted values stored in the original object, at every fitted record | largest relative error 1.6 × 10⁻⁷ |
| percentage of variance explained vs the value reported in the paper's tables | largest difference 0.005 points (rounding of the reported value) |
| mean curve vs the curve files used for the paper's figures | largest relative difference 1.6 × 10⁻⁷ |
| velocity vs the velocity files used for the paper's figures | largest difference 0.03 cm/month and 8 g/month (see below) |
| velocity-outlier counts from `screen_outliers()` vs the paper's table | identical for all 18 threshold and rule combinations |

The age axis of each model was identified from the fitted spline itself: the stored
boundary knots give the range of the fitted age variable, and the candidate axis that
reproduces the stored fitted values was taken. File names and labels were not trusted for
this (see `KNOWN_ISSUES.md` #2).

Velocity in the paper's figures was a finite difference of the mean curve between
consecutive observed ages. The package differentiates the curve directly. The two agree
to a median of 0.0002 g/month, and differ only where observed ages are sparse.

## How the published models were chosen

The published model of each stratum and outcome was chosen from converged candidate fits
by plausibility of the mean and velocity curves, closeness to the observed age-specific
means, information criteria and visual review. The candidates were produced over several
fitting rounds as the analysis grew from the first strata to all 83, with outlier
trimming, the log outcome scale and larger iteration budgets added along the way, so not
every stratum was fitted with every specification. The package expresses the search as one
factorial grid, `candidate_grid()`, that contains every specification tried in any round
and applies it identically to every stratum. Every published specification is a point on
this grid (tested in `tests/testthat/test-grid-inputs.R`). Running the full grid on the
study data would therefore fit candidates that were never fitted in the original
analysis, and could surface candidates that were not available when the published models
were chosen.

The iteration budget and tolerance recorded in each model's `spec` are those of the fit
that produced it: a tolerance of 10⁻⁵ for the earliest models and 10⁻³ later, and a budget
of 50 or 200 iterations. `candidate_grid()` defaults to 50 iterations and 10⁻³.

## Aggregate data (`inst/extdata/data/`)

Written by the same extraction script from the analysis outputs: cohort characteristics,
attrition, z-score means, sensitivity analyses and covariate-model results are copied or
recomputed as aggregate tables, and the observed visit means are computed from the records
each published model was fitted to, with cells below 10 children suppressed (the smallest
bundled cell has 42 children). Details per table are in the
[data README](../inst/extdata/data/README.md).

## Intervals

The analytic interval of each model is from `analytic_varexp_ci()` applied to the original
fit. The bootstrap interval is from 100 child-level resamples (200 for nine models) refitted
with the model's own specification in the software environment in which a refit of the
original data reproduced the stored fit (recorded as `uncertainty$bootstrap$environment`).

## Software

Fits were made with R 4.4.2 or 4.5.3, `sitar` 1.4.0 and `nlme` 3.1-166 or 3.1-169. The
package versions used to build and test this repository are pinned in `renv.lock`.
