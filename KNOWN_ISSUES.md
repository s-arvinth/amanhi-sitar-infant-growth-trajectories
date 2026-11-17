# Known issues

Inconsistencies found while building this repository, with the evidence and their effect.
Nothing here was corrected silently: the bundled parameters are exactly those of the
published fits.

## 1. Three-effect fits are numerically fragile

**Evidence.** In the child-level bootstrap only 29% of 17,000 resample refits succeeded
(median 26 of 100 per model). On cohorts simulated from the fitted models, `a+b+c` fits
with the default starting values fail in most trials (`NA/NaN/Inf in foreign function
call`, `Singularity in backsolve`), while `a+c` and `a+b` fits converge in about a second.
Some published fits reproduce only under the R and `nlme` versions, or on the hardware,
with which they were first fitted.
**Effect.** Mean curves and variance explained of the published models are unaffected
(they are reproduced from the stored parameters). Refitting the grid to new data will
record many candidates as `error`; that is the behaviour of the estimator, not a defect of
the code. Random-effect SDs and correlations of models flagged `boundary` should not be
interpreted.
**Status.** Documented (`docs/model.md`, Identifiability). The slow tests use
configurations that converge reliably.

## 2. Age-axis labels in file names and in one row of the paper's tables

**Evidence.** The original model file names carry an age-axis label that does not match
the fitted axis for 8 of the 166 models, and the three "log-scaled" labels cover three
different transforms (log of PMA in days, weeks or months). The axis was therefore
identified from each model's stored spline (`axis_identified` vs
`axis_label_in_filename` in `extraction_checks.csv`). In the manuscript's model tables the
Pakistan length model is listed with the axis "PMA, days"; the fitted axis is standardised
PMA.
**Effect.** One specification entry in the paper's Table 2 and Table S6. No fitted value
or statistic changes.
**Status.** Open: correct the table entry in the manuscript.

## 3. "Birth" values of the preterm strata in the paper's main table

**Evidence.** The manuscript read fitted means at the tabulated age nearest to the
target. Preterm strata have no records near a PMA of 280 days, so the nearest tabulated
age is far from it. The paper's Table 2 gives 47.2 cm and 4,440 g at "birth" for the
preterm stratum; the fitted curves at exactly 280 days give 49.2 cm and 4,651 g.
`paper_check()` reports these two rows as documented exceptions; the other 102 values
agree within 0.14%.
**Effect.** Two cells of Table 2. Both describe preterm infants who are several weeks old
at a PMA of 280 days, as the paper's limitations note.
**Status.** Open: decide which value the table should show.

## 4. Count of boundary estimates

**Evidence.** The paper reports 89 models with a random-effect SD at zero and 72 with a
correlation at ±1. The package flags a model when either holds (SD below 10⁻⁴ or
correlation beyond ±0.99), which gives 115.
**Effect.** None on results; the counts describe different rules.
**Status.** Documented.

## 5. Velocity definition

**Evidence.** The paper's figures used finite differences between observed ages; the
package uses the derivative of the curve. Largest difference 0.03 cm/month and 8 g/month,
at the sparse extremes of the age range (`extraction_checks.csv`).
**Effect.** Not visible in the figures. Tabulated velocities can differ in the third
significant figure.
**Status.** Documented.

## 6. Figures not reproduced from parameters

The individual-trajectory rows of the paper's Figure 3 need child-level data, and the flow
diagrams (Figures 1, 2 and S1) are drawn separately. `paper_figures()` produces the mean
and velocity rows of Figure 3 and Figures 4 to 7 and S2 to S7. Figures are redrawn with
the same layout, palette and typeface as the paper but by a different graphics device, so
they match in appearance rather than pixel for pixel.

## Release checklist

- [ ] Licence chosen and `LICENSE` replaced
- [ ] `CITATION.cff` completed with the article reference and DOI
- [ ] Data-sharing statement agreed with the AMANHI consortium and reflected in the README
- [ ] Decision on bundling the observed visit means and cohort tables confirmed by the study team
- [ ] Issues 2 and 3 resolved in the manuscript, or accepted
- [ ] `renv::restore()` and both test suites pass on a clean machine
- [ ] `amanhisitar paper all` output reviewed against the final accepted figures
- [ ] Repository made public and archived (Zenodo DOI)
