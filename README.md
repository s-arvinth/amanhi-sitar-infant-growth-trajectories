# SITAR Growth Models — AMANHI-ACT Cohorts

SITAR growth-curve models of **length and weight from birth to 24 months** in the
AMANHI-ACT birth cohorts of **Bangladesh, Pakistan and Tanzania**: one fitted model for the
pooled cohort and one for each of **82 strata** defined by site, sex, size at birth,
gestational age and maternal education. The package evaluates and compares the fitted mean
and velocity curves, lets you change any parameter, simulates cohorts from the fitted
models, and fits the same candidate-model grid to data of your own.

```bash
amanhisitar run --by site --plot site.png
```

| | |
|---|---|
| **Model** | SITAR (SuperImposition by Translation And Rotation): a natural cubic spline mean curve with child-specific size, timing and intensity effects |
| **Strata** | pooled cohort + 82 strata, each for length (cm) and weight (g): 166 fitted models with their own parameters |
| **Outputs** | mean curve, growth velocity, differences between strata, variance explained with 95% intervals, simulated cohorts |
| **Candidate grid** | 7 age axes × spline df 2 to 8 × 2 outcome scales × 10 outlier settings = 980 specifications, applied identically to every stratum |
| **Uncertainty** | analytic cluster-robust intervals for every model and a child-level bootstrap |
| **Figures** | drawn as in the paper: same layout, palette and type, from one drawing routine |

---

## Contents

- [The model](#the-model)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Working with the model](#working-with-the-model)
- [Repository structure](#repository-structure)
- [Code architecture](#code-architecture)
- [Data and parameters](#data-and-parameters)
- [Reproducing the paper](#reproducing-the-paper)
- [Documentation](#documentation)
- [Citation and licence](#citation-and-licence)

---

## The model

### The SITAR curve

<p align="center">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/sitar_model_dark.png">
  <img src="docs/images/sitar_model_light.png" alt="How size, timing and intensity move a child's curve away from the mean curve" width="100%">
</picture>
</p>

**Figure 1.** The three child-specific effects of SITAR, drawn from the fitted pooled
length model. Each panel shows the mean curve (solid) and the curves of two children who
differ from it by 1.5 SD in one effect only (dashed).

Every child's growth curve is treated as a shifted and rescaled copy of one population
mean curve. For child <i>i</i> measured at post-menstrual age <i>t</i>,

<p align="center"><i>y</i><sub><i>it</i></sub> = <i>α</i><sub><i>i</i></sub> + <i>h</i>( (<i>t</i> − <i>β</i><sub><i>i</i></sub>) · exp(−<i>γ</i><sub><i>i</i></sub>) ) + <i>ε</i><sub><i>it</i></sub></p>

where <i>h</i> is a natural cubic spline, <i>α</i><sub><i>i</i></sub> shifts the curve up or
down (**size**), <i>β</i><sub><i>i</i></sub> shifts it along the age axis (**timing**) and
<i>γ</i><sub><i>i</i></sub> stretches or compresses the age axis (**intensity**), so that
exp(<i>γ</i><sub><i>i</i></sub>) is the child's growth velocity relative to the mean. Age is
post-menstrual age (gestational age at birth plus postnatal age), which aligns children
born at different gestations.

### Parameters

| Symbol | Meaning | Unit |
|:---:|---|---|
| <i>s</i><sub>1</sub> … <i>s</i><sub><i>k</i></sub> | spline coefficients of the mean curve <i>h</i> (<i>k</i> = spline df, 2 to 8) | cm or g |
| <i>a</i>, <i>b</i>, <i>c</i> | fixed effects: intercept, shift and log-scaling of the mean curve | cm or g, age-axis units, – |
| SD(<i>α</i>), SD(<i>β</i>), SD(<i>γ</i>) | between-child SDs of size, timing and intensity | cm or g, age-axis units, – |
| corr | correlations between the three effects | – |
| <i>σ</i> | within-child residual SD | cm or g |

Log-scale models carry the size and residual terms in log units. Equations, units and
identifiability are in [`docs/model.md`](docs/model.md), and the fitted values of every
model in [`docs/parameters.md`](docs/parameters.md).

### Strata

| Factor | Levels |
|---|---|
| Site | Bangladesh, Pakistan, Tanzania |
| Sex | male, female |
| Gestational age | preterm (under 37 weeks), term |
| Size for gestational age | SGA (below the 10th INTERGROWTH-21st centile), AGA |
| Birth weight | low (under 2,500 g), normal, macrosomia (4,000 g or more) |
| Maternal schooling | none, up to 10 years, over 10 years |

A stratum is any modelled combination of these, written as a key such as `pooled`,
`tanzania`, `pakistan-female` or `male-term-sga`. `amanhisitar strata` lists all 83.

---

## Installation

R ≥ 4.2.

```bash
git clone https://github.com/s-arvinth/amanhi-sitar-infant-growth-trajectories.git
cd amanhi-sitar-infant-growth-trajectories
R CMD INSTALL .
```

or, with the exact package versions used for the paper:

```r
install.packages("renv"); renv::restore()   # reads renv.lock
```

To use the command line, put the launcher on your `PATH` once:

```bash
ln -s "$(Rscript -e 'cat(system.file("bin/amanhisitar", package = "amanhisitar"))')" /usr/local/bin/amanhisitar
```

---

## Quick start

### Command line

```bash
amanhisitar strata                               # the 83 modelled strata
amanhisitar params pooled length                 # fitted parameters, with meanings and units
amanhisitar fit tanzania weight --plot fit.png   # fitted mean curve vs observed visit means
amanhisitar run pooled                           # mean and velocity at birth, 3, 6, 12, 18, 24 months
amanhisitar run --by site --plot site.png        # compare the three sites with the pooled cohort
amanhisitar run --by sga --within site=tanzania --outcome length
amanhisitar run pooled --outcome length --set c=-0.28 --out curves.csv
amanhisitar simulate pooled weight --n 500 --out cohort.csv
amanhisitar grid cohort.csv weight --axes weeks standardised --df 3 4 --no-trim
```

```text
$ amanhisitar run --by site --outcome length --ages 0 12 24
    stratum outcome n_children varexp_pct mean_0 mean_12 mean_24 velocity_0 velocity_12 velocity_24
     pooled  length       3776     69.160 49.355  71.159  80.448     3.6753     0.66329     1.00105
 bangladesh  length        938     77.049 48.271  71.252  80.460     4.0658     0.67000     0.75929
   pakistan  length       1035     79.925 48.613  71.023  80.116     4.0094     0.90356     0.72362
   tanzania  length       1642     60.014 49.229  70.745  80.869     3.7781     0.73460     1.11794
```

### R

```r
library(amanhisitar)

p <- project(compare_by("site"))        # pooled cohort + the three sites, length and weight
summary(p)                              # fitted mean and velocity at the scheduled visits
differences(p, reference = "pooled")    # each site minus the pooled cohort
p$table                                 # daily curves: mean (cm, g) and velocity (per month)
plot(p, "site.png")                     # Figure 2

m <- load_model("pooled", "length")     # one model: parameters, fit statistics, intervals
mean_curve(m, TERM_PMA_DAYS + 12 * DAYS_PER_MONTH)   # fitted mean length at 12 months, cm
```

<p align="center">
  <img src="docs/images/site_comparison.png" alt="Fitted mean and velocity curves of length and weight by site" width="100%">
</p>

**Figure 2.** Fitted mean curves (left) and mean velocity curves (right) of length (top)
and weight (bottom) from the site-specific models for Bangladesh, Pakistan and Tanzania,
with the pooled-cohort curve for reference (`plot(project(compare_by("site")))`, the
paper's Fig 4). Age is post-menstrual age in months, where a term birth is 9.2 months.

Every figure, `plot()`, `plot_comparison()`, `plot_fit()` and the paper's figures, is drawn
by the same routine in the paper's style ([`docs/usage.md`](docs/usage.md#plots)).

---

## Working with the model

| Task | How |
|---|---|
| Curves of one stratum | `amanhisitar run <stratum>` · `project("<stratum>")` |
| Compare the levels of a factor | `run --by sex` · `project(compare_by("sex"))` |
| Compare within a sub-population | `run --by sga --within site=pakistan` · `compare_by("sga", list(site = "pakistan"))` |
| Values at other ages | `--ages 1 2 9` · `summary(p, postnatal_months = c(1, 2, 9))` |
| Change parameters | `--set c=-0.28 s1=50` · `project(…, changes = list(c = -0.28))` · `set_params()` |
| A child's curve | `mean_curve(m, pma, alpha = 2, beta = 0.1, gamma = -0.05)` |
| Check a model against the observed means | `amanhisitar fit <stratum> <outcome>` · `fit_check(m)` · `plot_fit(m)` |
| Variance explained and its intervals | `varexp_ci(m)` |
| Simulate a cohort from a model | `amanhisitar simulate …` · `simulate_cohort(m, 500)` |
| Fit one specification to your data | `fit_sitar(data, "length", spec("standardised", 3))` |
| Fit and rank the candidate grid | `amanhisitar grid data.csv length` · `rank_candidates(fit_grid(…))` |
| Try specifications beyond the paper | `candidate_grid(df = 2:10)` · `spec(…, random = "a+c")` |
| Bootstrap the variance explained | `bootstrap_varexp(data, "length", spec, B = 100)` |

Worked, runnable examples are in [`examples/`](examples/) and the full guide is
[`docs/usage.md`](docs/usage.md).

---

## Repository structure

```text
amanhi-sitar-infant-growth-trajectories/
├── R/                      the package (see "Code architecture")
├── inst/extdata/params/    fitted parameters: one JSON per model (166), the model index,
│                           and the checks that they reproduce the original fits
├── inst/extdata/data/      aggregate summaries of the study data: observed visit means,
│                           cohort tables, z-scores, sensitivity and covariate results
├── inst/fonts/             TeX Gyre Heros, the typeface of every figure
├── inst/bin/amanhisitar    the command line
├── examples/               runnable scripts: curves, comparisons, what-if, simulation, grid fit
├── docs/                   model, parameters, usage, code structure, provenance
├── tests/                  fast tests (parameters, curves, paper values) and slow tests (fitting)
├── paper/                  reproduction of the paper's tables and figures
├── data-raw/               the script that built the parameters from the restricted fits
└── renv.lock               exact package versions
```

---

## Code architecture

```text
 params/models/*.json ──► sitar_model ──┬──► mean_curve · velocity_curve ──► project() ──► summary · differences · plots
                                        │
 your data ──► validate ──► candidate_grid() ──► fit_grid() ──► rank_candidates() ──► sitar_model
                                        │
                                        └──► simulate_cohort() · varexp_ci() · bootstrap_varexp()
```

| File | Responsibility |
|---|---|
| [`model.R`](R/model.R) | the SITAR curve: age axes, spline, mean, individual and velocity curves |
| [`parameters.R`](R/parameters.R) | `sitar_model`: loading, printing, writing and editing parameter sets |
| [`strata.R`](R/strata.R) | what a stratum is, stratum keys, `compare_by()` |
| [`inputs.R`](R/inputs.R) | the data format, content-based seeds, `simulate_cohort()` |
| [`grid.R`](R/grid.R) | `spec()` and the candidate-model grid |
| [`fit.R`](R/fit.R) | outlier screening, `fit_sitar()`, `fit_grid()`, the fit cache |
| [`metrics.R`](R/metrics.R) | random-effect summaries, plausibility checks, ranking of candidates |
| [`projection.R`](R/projection.R) | `project()`: strata → table of curves, summaries, differences, plots |
| [`observed.R`](R/observed.R) | observed visit means and the bundled summary tables |
| [`uncertainty.R`](R/uncertainty.R) | analytic and bootstrap intervals for the variance explained |
| [`figures.R`](R/figures.R) | the figure style, the single drawing routine, the grid layout |
| [`paper.R`](R/paper.R) | the paper's tables and figures (`amanhisitar paper …`) |
| [`cli.R`](R/cli.R) | the `amanhisitar` command |

Design notes and how to extend the package (new strata, axes, random-effect structures,
outcomes) are in [`docs/code-structure.md`](docs/code-structure.md).

---

## Data and parameters

Everything needed to run the models is in the repository: the best-fit parameters of all
166 models ([`inst/extdata/params/`](inst/extdata/params/README.md)) and aggregate
summaries of the study data ([`inst/extdata/data/`](inst/extdata/data/README.md)). The
bundled parameters reproduce the fitted values of the original model objects to a relative
error below 2 × 10<sup>−7</sup>.

The child-level AMANHI-ACT measurements are not public and are not in this repository, nor
are the fitted model objects, which embed them. Fitting is fully implemented and can be
run on your own data or on cohorts simulated from the fitted models.

<p align="center">
  <img src="docs/images/pooled_weight_fit.png" alt="Fitted pooled weight model against the observed visit means" width="100%">
</p>

**Figure 3.** Fit of the pooled weight model: the fitted mean curve with the observed mean
weight at each scheduled visit (left) and the fitted velocity curve (right)
(`amanhisitar fit pooled weight --plot fit.png`).

---

## Reproducing the paper

`amanhisitar paper all` rebuilds the paper's tables and curve figures from the bundled
parameters in about a minute and checks the fitted values of the main table against
reference values computed from the original fits. Commands per table and figure, what is
and is not reproduced, and the known differences are in
[`paper/README.md`](paper/README.md) and [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md).

---

## Documentation

| | |
|---|---|
| [`docs/model.md`](docs/model.md) | the SITAR model, age axes, units, identifiability |
| [`docs/parameters.md`](docs/parameters.md) | every fitted model and its headline parameters |
| [`docs/usage.md`](docs/usage.md) | command line and R guide |
| [`docs/code-structure.md`](docs/code-structure.md) | package design and how to extend it |
| [`docs/provenance.md`](docs/provenance.md) | where every bundled number comes from, and how it was checked |
| [`inst/extdata/params/README.md`](inst/extdata/params/README.md) | the parameter files, field by field |
| [`inst/extdata/data/README.md`](inst/extdata/data/README.md) | the bundled summary tables |
| [`paper/README.md`](paper/README.md) | reproducing the paper |
| [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) | recorded inconsistencies and the release checklist |

---

## Citation and licence

Please cite the paper and this repository ([`CITATION.cff`](CITATION.cff)).
Licence: *to be added by the authors*. TeX Gyre Heros is distributed under the GUST Font
License.
