# 06 -- fit and rank a small candidate grid (about a minute on 4 cores)
library(amanhisitar)
cohort <- simulate_cohort(load_model("pooled", "weight"), n_children = 300)
grid <- candidate_grid(age_axes = c("weeks", "standardised"), df = 3:4, outcome_scales = "raw",
                       outlier_thresholds_sd = 3, outlier_rules = "all_flagged")
cat(length(grid), "candidates of the", length(candidate_grid()), "in the full grid\n")
gf <- fit_grid(cohort, "weight", grid = grid, workers = 4, timeout_secs = 300)
print(gf)
print(rank_candidates(gf)[, c("spec", "status", "varexp_pct", "bic", "birth_value", "plausible", "boundary")])
# a reduced random-effect structure, outside the paper's grid
print(fit_sitar(cohort, "weight", spec("weeks", 3, random = "a+c"))$model)
