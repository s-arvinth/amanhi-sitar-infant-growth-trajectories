# 05 -- simulate a cohort from a fitted model and fit a model to it (about 15 seconds)
library(amanhisitar)
truth <- load_model("pooled", "weight")
cohort <- simulate_cohort(truth, n_children = 400)                # simulated children, not study data
head(cohort)
res <- fit_sitar(cohort, "weight", spec("weeks", df = 3))
print(res$status); print(res$model)
t <- TERM_PMA_DAYS + c(3, 6, 12, 18) * DAYS_PER_MONTH
print(rbind(generating = mean_curve(truth, t), refitted = mean_curve(res$model, t, extrapolate = TRUE)))
