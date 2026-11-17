# The model

## SITAR

SITAR (SuperImposition by Translation And Rotation; Cole, Donaldson and Ben-Shlomo 2010) is
a non-linear mixed-effects model in which every child's growth curve is a shifted and
rescaled copy of one population mean curve. For child *i* at post-menstrual age *t*:

    y_it = a + alpha_i + h( (x(t) - xoffset - b - beta_i) * exp(c + gamma_i) ) + e_it

| Term | Meaning | Unit |
|---|---|---|
| `y_it` | length or weight, or its logarithm in log-scale models | cm, g, or log units |
| `x(t)` | age on the model's age axis (below) | axis units |
| `h` | natural cubic spline with `df` coefficients `s1 … sk`, interior knots at quantiles of the age axis | cm or g |
| `a`, `b`, `c` | fixed effects: intercept, shift, and log-scaling of the mean curve | cm or g, axis units, – |
| `alpha_i` | size: moves the child's curve up or down | cm, g, or log units |
| `beta_i` | timing: moves the curve along the age axis; positive is later | axis units |
| `gamma_i` | intensity: `exp(gamma_i)` is the child's velocity relative to the mean; 0.10 is about 10% faster | – |
| `e_it` | residual, normal with SD `sigma` | cm, g, or log units |

`(alpha_i, beta_i, gamma_i)` are trivariate normal with mean zero and an unstructured
covariance matrix. The mean curve is the curve with all three at zero
(`mean_curve(model, pma_days)`), and the velocity is its derivative with respect to age,
reported per month of 30.4375 days (`velocity_curve()`).

The timing effect is a shift of the postnatal growth curve along the post-menstrual-age
axis. It is distinct from gestational age, which enters only through post-menstrual age
and through the stratification.

## Age

Age is **post-menstrual age (PMA) in days**: gestational age at birth plus postnatal age.
A term birth is 280 days. Postnatal ages quoted in summaries ("12 months") are PMA of
280 days plus the age, so they are exact for a child born at 40 weeks.

### Age axes

Each model is fitted on one of seven age axes, all of the form
`x = (g(PMA) - center) / scale`:

| Axis | `g` | center, scale |
|---|---|---|
| `days`, `weeks`, `months` | PMA | 0 and 1, 7 or 30.4375 days |
| `standardised` | PMA | mean and SD of PMA in the fitted data |
| `standardised_log_days`, `_weeks`, `_months` | log(PMA / unit + 1), unit 1, 7 or 30.4375 days | mean and SD of `g` in the fitted data |

Rescaling the axis does not change what the model can represent, but it changes the
numerical conditioning of the fit and where the spline's quantile knots fall, which is why
the axis is part of the candidate grid. The three log axes differ from each other because
of the `+ 1` inside the logarithm.

## Outcome scale

Length is modelled in cm and weight in g. On the `log` scale the model is fitted to the
logarithm of the outcome, so child effects act proportionally, and curves are transformed
back to cm or g for output.

## The candidate grid

Every stratum and outcome is fitted with the same grid of specifications
(`candidate_grid()`): 7 age axes × spline df 2 to 8 × 2 outcome scales × 10 outlier
settings (no trimming, and three velocity-outlier thresholds of 2, 3 and 4 SD crossed with
three flagging rules), 980 candidates in all, each with size, timing and intensity random
effects. One model per stratum and outcome is then chosen: plausible mean and velocity
curves first, then closeness to the observed age-specific means, then the information
criteria, with visual review of the candidates (`rank_candidates()` applies the objective
part).

## Fit statistics

The **percentage of variance explained** is `100 * (1 - sigma^2 / sigma_spline^2)`, where
`sigma_spline` is the residual SD of the same spline fitted without random effects. It
measures how much of the variation around the mean curve the three child effects remove.

Two intervals are bundled with each model (`varexp_ci()`): an analytic 95% interval (delta
method on the log variance ratio with child-level, cluster-robust variances) and a
child-level bootstrap percentile interval with its number of successful refits.

## Identifiability

With six scheduled measurements per child, a vertical shift, a horizontal shift and a
rescaling of the age axis produce very similar individual curves, and the data cannot
always separate them. The fit then places a variance at zero or a correlation at ±1. Such
models are flagged (`model$random$boundary`, † in [`parameters.md`](parameters.md)): 115 of
the 166 models have a boundary estimate under the package's rule (an SD below 10⁻⁴ or a
correlation beyond ±0.99). The mean curve and the variance explained do not depend on how
the between-child variance is divided, so they are unaffected, but the random-effect SDs
and correlations of flagged models should not be interpreted individually. The same
property makes three-effect refits of resampled or simulated data fail to converge fairly
often; reduced structures such as `spec(…, random = "a+c")` fit reliably.
