# Usage

## Data format

Long format, one row per child and measurement:

| Column | Meaning | Unit |
|---|---|---|
| `id` | child identifier | – |
| `pma_days` | post-menstrual age at measurement | days |
| `length`, `weight` | the outcomes (either or both) | cm, g |
| `site`, `sex`, `ga`, `sga`, `bw`, `medu` | optional stratification columns with the levels of `STRATUM_FACTORS` | – |

`validate_growth_data()` checks a data frame. `simulate_cohort(model, n)` produces data in
this format from any fitted model.

## Command line

`amanhisitar help` lists the commands. Strata are given as keys (`amanhisitar strata`).

```bash
amanhisitar strata [--outcome length]
amanhisitar params <stratum> <outcome>
amanhisitar fit <stratum> <outcome> [--plot fit.png]
amanhisitar run <stratum…> [--outcome length|weight] [--by factor] [--within factor=level …]
                 [--set name=value …] [--ages 0 3 6 …] [--plot f.png] [--out curves.csv]
amanhisitar simulate <stratum> <outcome> [--n 500] --out cohort.csv
amanhisitar grid <data.csv> <outcome> [--stratum key] [--axes …] [--df …] [--scales raw log]
                 [--no-trim] [--workers n] [--out candidates.csv]
amanhisitar paper tables|figures|check|all [--dir outputs/paper]
```

## R

```r
library(amanhisitar)
strata()                                   # every stratum with its sample sizes
m <- load_model("pakistan-female", "weight")
params_table(m)                            # every parameter with unit and meaning
curve_table(m, by_days = 7)                # weekly mean and velocity
fit_check(m)                               # fitted vs observed visit means
varexp_ci(m)                               # variance explained, analytic and bootstrap intervals

p <- project(compare_by("sga", within = list(site = "tanzania")), "length")
summary(p, postnatal_months = c(0, 6, 12, 24)); differences(p)
```

### Changing parameters

`set_params()` returns a modified copy and never alters the bundled files. Names and units
are those of `params_table()`.

```r
m2 <- set_params(m, c = m$fixed$c + 0.05, sd_a = 0)     # 5% faster growth, no size variation
project(models = list(m, m2))
project("pooled", "length", changes = list(a = 1))      # the same change to every model
```

To keep a modified or newly fitted model, `write_model(m2, "my_model.json")` and read it
back with `load_model(file = "my_model.json")`.

### Fitting

```r
d   <- simulate_cohort(load_model("pooled", "weight"), 400)      # or your own data
one <- fit_sitar(d, "weight", spec("weeks", df = 3))
one$model                                                         # a sitar_model like the bundled ones

g   <- candidate_grid(age_axes = c("weeks", "standardised"), df = 3:4, outcome_scales = "raw")
gf  <- fit_grid(d, "weight", grid = g, workers = 4)
rank_candidates(gf)                                               # plausible, then RMSE, then BIC
```

`candidate_grid()` with no arguments is the full 980-candidate grid. Any argument can be
widened beyond the paper's values (`df = 2:10`), and `spec()` accepts other random-effect
structures (`random = "a+c"`). Fits are cached in `cache_dir()`: a repeated call returns
at once, and any change to the data, the stratum, the specification or the `sitar`/`nlme`
versions triggers a refit. Seeds for simulation and bootstrap come from `seed_for()`,
which hashes what is being run, so results do not depend on run order.

### Uncertainty

```r
bootstrap_varexp(d, "weight", spec("weeks", 3), B = 100, workers = 4)$summary
fit <- fit_sitar(d, "weight", spec("weeks", 3), keep_fit = TRUE)
analytic_varexp_ci(fit$fit, id = d$id[order(d$id, d$pma_days)])
```

## Plots

All figures are drawn by one routine (`draw_panel()` inside `grid_figure()`) on one device
(`ragg::agg_png`, 300 dpi) with the bundled TeX Gyre Heros typeface: grey header strips,
boxed panels without titles of their own, inward ticks, the Okabe-Ito palette with the
pooled reference curve in grey.

| Function | Draws |
|---|---|
| `plot(projection, file)` · `plot_comparison(strata, outcome, file)` | mean and velocity curves, one row per outcome |
| `plot_fit(model, file)` | mean curve with observed visit means, and velocity |
| `grid_figure(panels, col_titles, row_titles, file)` | any grid of panels in the same layout |
| `paper_figures(dir)` | the paper's figures |

Each takes `width_in` (inches). With `file = NULL` the figure is drawn on the current
device.

### No background

Pass `transparent = TRUE` to any of the functions above to write a PNG without a
background, for slides or coloured pages:

```r
plot_comparison(compare_by("sex"), file = "sex.png", transparent = TRUE)
paper_figures("outputs/paper/figures_transparent", transparent = TRUE)
```
