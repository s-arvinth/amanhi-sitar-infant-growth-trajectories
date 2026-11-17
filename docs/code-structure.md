# Code structure

The package has one file per responsibility. Nothing outside `paper.R` knows about the
paper, and nothing outside `figures.R` draws.

| File | Contents |
|---|---|
| `amanhisitar-package.R` | package documentation and constants (`DAYS_PER_MONTH`, `TERM_PMA_DAYS`, `OUTCOME_UNITS`, `VISIT_MONTHS`) |
| `model.R` | `age_to_axis()`, `spline_basis()`, `linear_predictor()`, `mean_curve()`, `velocity_curve()`, `curve_table()`, `timing_in_days()` |
| `parameters.R` | `model_index()`, `load_model()`, `load_models()`, `write_model()`, `params_table()`, `set_params()`, `random_covariance()` |
| `strata.R` | `STRATUM_FACTORS`, `stratum()`, `as_stratum()`, `strata()`, `compare_by()`, `in_stratum()`, `stratum_definitions()` |
| `inputs.R` | `validate_growth_data()`, `seed_for()`, `simulate_cohort()` |
| `grid.R` | the `GRID_*` constants, `spec()`, `spec_label()`, `candidate_grid()` |
| `fit.R` | `screen_outliers()`, `fit_sitar()`, `as_model()`, `fit_grid()`, `cache_dir()` |
| `metrics.R` | `random_effects_summary()`, `plausibility()`, `fit_rmse()`, `rank_candidates()` |
| `projection.R` | `project()` and its `summary`, `plot`, `print` methods, `differences()` |
| `observed.R` | `observed_means()`, `summary_table()`, `fit_check()` |
| `uncertainty.R` | `varexp_ci()`, `analytic_varexp_ci()`, `bootstrap_varexp()` |
| `figures.R` | `STYLE`, the device, `draw_panel()`, `grid_figure()`, `plot_comparison()`, `plot_fit()`, `sitar_diagram()` |
| `paper.R` | `paper_table2()`, `paper_inventory()`, `paper_tables()`, `paper_figures()`, `paper_check()` |
| `cli.R` | `cli_main()` and argument parsing |

Every function, exported or internal, has a roxygen2 block giving the unit of each
argument and of the return value. `man/` and `NAMESPACE` are generated
(`Rscript -e 'roxygen2::roxygenise()'`).

## Design

* **A model is data.** A `sitar_model` is a plain list (specification, spline, fixed
  effects, random-effect covariance, residual SD, fit statistics, intervals) stored as
  JSON at full precision. Curves are computed from it with base R (`splines::ns`), so
  evaluating a model needs neither the study data nor a fitted object.
* **Fitting returns the same object.** `fit_sitar()` converts a `sitar::sitar()` fit with
  `as_model()`, the function that also built the bundled parameters, so your fits and the
  published ones are interchangeable everywhere.
* **One grid for every stratum.** `candidate_grid()` is a factorial grid of `spec()`
  objects and `fit_grid()` applies it unchanged to any stratum and outcome.
* **Seeds by content.** `seed_for()` hashes a description of the run.
* **Caching.** `fit_sitar()` keys its cache on the data, stratum, specification and package
  versions.

## Extending

| To add | Change |
|---|---|
| a stratum of the existing factors | nothing: `fit_sitar(data, outcome, spec, stratum = stratum(site = "pakistan", bw = "lbw"))` |
| a stratification factor or level | `STRATUM_FACTORS`, `LEVEL_LABELS` and `stratum_definitions()` in `strata.R` |
| an age axis | `GRID_AGE_AXES` in `grid.R`, `age_to_axis()` in `model.R`, `axis_constants()` in `fit.R` |
| spline df, thresholds, scales | arguments of `candidate_grid()` |
| a random-effect structure | `spec(random = "a+c")`; `as_model()` records absent effects with SD 0 |
| an outcome (e.g. head circumference) | `OUTCOME_UNITS`, `axis_title()` and the limits in `plausibility()` |
| a plausibility rule | `plausibility()` in `metrics.R`; `rank_candidates()` uses its `plausible` column |
| a figure | compose panels with `grid_figure()`; put paper-specific ones in `paper.R` |

## Tests

`tests/testthat/` holds fast tests (parameters, strata, exact reproduction of the
reference curves, the paper check, the grid, seeds, figures; a few seconds) and slow tests
that fit models, the grid and the bootstrap on simulated cohorts (about a minute):

```bash
Rscript -e 'testthat::test_local()'                          # fast
AMANHISITAR_SLOW=true Rscript -e 'testthat::test_local()'    # fast + slow
```
