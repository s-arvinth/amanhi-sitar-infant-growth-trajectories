# 02 -- comparisons between strata
library(amanhisitar)
dir.create("outputs/examples", recursive = TRUE, showWarnings = FALSE)
p <- project(compare_by("site"))                                  # pooled + three sites, both outcomes
print(summary(p, postnatal_months = c(0, 12, 24)))
print(differences(p, reference = "pooled", postnatal_months = 24))
plot(p, "outputs/examples/02_sites.png")
q <- project(compare_by("sga", within = list(site = "tanzania"), reference = FALSE), "length")
print(differences(q, reference = "tanzania-aga"))
plot(q, "outputs/examples/02_tanzania_sga.png")
