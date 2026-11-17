# 07 -- fit against the observed visit means, and the bundled intervals
library(amanhisitar)
dir.create("outputs/examples", recursive = TRUE, showWarnings = FALSE)
m <- load_model("tanzania", "weight")
print(fit_check(m))
plot_fit(m, "outputs/examples/07_tanzania_weight_fit.png")
print(varexp_ci(m))
print(random_effects_summary(m))
