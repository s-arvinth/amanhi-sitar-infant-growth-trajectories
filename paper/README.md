# Reproducing the paper

*Understanding Child Growth Patterns in first Two Years of Life: A SITAR analysis of
AMANHI-ACT Cohorts.*

```bash
amanhisitar paper all                 # check + tables + figures into outputs/paper/ (about a minute)
amanhisitar paper check               # fitted means of the main table vs reference values
amanhisitar paper tables --dir out    # CSV tables
amanhisitar paper figures --dir out   # PNG figures, 300 dpi
```

or in R: `paper_check()`, `paper_tables()`, `paper_figures()`.

| Paper item | Output | Source |
|---|---|---|
| Table 1 | `table1_cohort_by_site.csv` | bundled summary table |
| Table 2 | `table2_primary_models.csv` | `paper_table2()` from the parameters |
| Table 3, Table S9 | `table3_site_interaction_tests.csv`, `tableS9_covariate_fixed_effects.csv` | bundled results of the covariate models |
| Tables S2, S3, S4, S7, S8 | `tableS…csv` | bundled summary tables |
| Tables S6 and S10 | `tableS6_S10_model_inventory.csv` | `paper_inventory()` from the parameters |
| Figure 3 (mean and velocity rows) | `Fig3_pooled_mean_velocity.png` | parameters |
| Figures 4, 5 | `Fig4_site.png`, `Fig5_sex.png` | parameters |
| Figures 6, 7 | `Fig6_length_…png`, `Fig7_weight_…png` | parameters |
| Figures S2 to S6 | `FigS2_…png` … `FigS6_…png` | parameters |
| Figure S7 | `FigS7_zscores.png` | bundled z-score means |

Not reproduced here: the individual-trajectory rows of Figure 3 (child-level data), the
flow diagrams (Figures 1, 2, S1), Tables S1 and S5, and the per-model and diagnostic
supplementary documents. Refitting the models requires the restricted data
(`fit_grid()` implements the search).

`paper_check()` compares 104 fitted means of Table 2 with reference values computed from
the original fits ([`table2_reference.csv`](../inst/extdata/paper/table2_reference.csv)):
102 agree within 0.14% and 2 are documented exceptions
([`KNOWN_ISSUES.md`](../KNOWN_ISSUES.md) #3). The same check runs in the fast tests.
