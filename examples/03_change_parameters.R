# 03 -- what-if curves: change parameters of a copy of a model
library(amanhisitar)
dir.create("outputs/examples", recursive = TRUE, showWarnings = FALSE)
m <- load_model("pooled", "weight")
faster <- set_params(m, c = m$fixed$c + 0.10)                     # mean intensity up: about 10% faster growth
faster$stratum$key <- "faster"; faster$stratum$label <- "Intensity +0.10"
p <- project(models = list(m, faster))
print(summary(p, postnatal_months = c(3, 12, 24)))
plot_comparison(models = p$models, file = "outputs/examples/03_what_if.png")
