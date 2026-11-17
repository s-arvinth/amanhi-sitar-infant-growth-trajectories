# Fitted parameters

| File | Content |
|---|---|
| `models/<stratum>__<outcome>.json` | one fitted model (166 files) |
| `models.csv` | index: one row per model with its specification and headline statistics |
| `extraction_checks.csv` | how exactly each parameter set reproduces the original fit ([provenance](../../../docs/provenance.md)) |

Numbers are stored at full double precision. Do not edit these files; use `set_params()`
or `write_model()` to work with modified copies.

## Fields of a model file

| Field | Meaning | Unit |
|---|---|---|
| `id`, `stratum` (`key`, `label`, `filters`), `outcome`, `unit` | identity of the model | – |
| `spec.age_axis`, `spec.age_center`, `spec.age_scale` | age axis: `x = (g(PMA) - center) / scale` | days, or log units for the log axes |
| `spec.df` | spline degrees of freedom | count |
| `spec.outcome_scale` | `raw` or `log` | – |
| `spec.outlier_rule`, `spec.outlier_threshold_sd` | velocity-outlier trimming applied before the fit | –, SD |
| `spec.random`, `spec.max_iter`, `spec.tolerance` | random effects and fitting control | –, count, – |
| `spline.knots`, `spline.boundary_knots` | knots of the natural cubic spline, on the centred age axis | axis units |
| `spline.xoffset` | centring of the age axis inside the spline | axis units |
| `spline.coef` | spline coefficients `s1 … sk` | cm, g, or log units |
| `fixed.a`, `fixed.b`, `fixed.c` | fixed effects: size, timing, intensity | outcome units, axis units, – |
| `random.sd.a`, `.b`, `.c` | between-child SDs of size, timing, intensity | outcome units, axis units, – |
| `random.corr` | 3 × 3 correlation matrix of the effects (row-major) | – |
| `random.boundary` | an SD below 10⁻⁴ or a correlation beyond ±0.99 | logical |
| `residual_sd` | within-child residual SD | cm, g, or log units |
| `fit.n_children`, `fit.n_obs` | sample | counts |
| `fit.pma_range_days` | youngest and oldest fitted age | days |
| `fit.loglik`, `fit.aic`, `fit.bic` | likelihood statistics | – |
| `fit.spline_only_sd` | residual SD of the spline without random effects | as `residual_sd` |
| `fit.varexp_pct` | percentage of variance explained | % |
| `fit.iterations`, `fit.reached_max_iter` | iterations used, and whether the budget was reached | count, logical |
| `uncertainty.analytic` (`lo`, `hi`, `se_log_ratio`) | analytic 95% interval of `varexp_pct` | % |
| `uncertainty.bootstrap` (`B`, `success`, `lo`, `hi`, `quality`, `environment`) | child-level bootstrap interval | counts, % |

"Outcome units" are cm or g for `raw` models and log units for `log` models.
