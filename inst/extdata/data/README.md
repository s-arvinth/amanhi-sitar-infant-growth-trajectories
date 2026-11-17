# Bundled summary data

Aggregate tables only. The child-level AMANHI-ACT measurements are not public and are not
in this repository. Read any table with `summary_table("<name>")`.

| File | Content | Units |
|---|---|---|
| `observed_visit_means.csv` | for each stratum, outcome and scheduled visit: children measured (`n`), mean PMA, mean and SD of the outcome, from the records the published model was fitted to; cells under 10 children suppressed | days, cm or g |
| `baseline_by_site.csv` | cohort characteristics by site (the paper's Table 1): n (%) or mean (SD) | as labelled |
| `attrition_measured_pct.csv` | percentage of children with a weight at each visit (`time`: 1 is the birth visit, then months), overall and by group | % |
| `complete_vs_incomplete_followup.csv` | baseline characteristics by completeness of follow-up, with P values | as labelled |
| `zscores_overall.csv`, `zscores_by_group.csv` | mean WHO weight-for-age and length-for-age z-scores by visit (`time` as above), with SEs and group sizes | z-score |
| `outlier_screening_counts.csv` | records flagged by the velocity-outlier screen in the full cohort, by threshold and rule | counts, % |
| `sensitivity_pooled.csv` | pooled models refitted on outlier-trimmed data: sample, variance explained, fitted means at the scheduled ages | %, cm or g |
| `covariate_lrt.csv` | likelihood-ratio tests of the pooled covariate models (M0 none, M1 site + sex + SGA + LBW on size and intensity, M2 with site interactions) | – |
| `covariate_fixed_effects.csv` | fixed effects of M1 and M2 (`a.` terms on size in cm or log g, `c.` terms on intensity) | as labelled |
