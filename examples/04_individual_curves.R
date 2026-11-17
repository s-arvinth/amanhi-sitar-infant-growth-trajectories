# 04 -- curves of individual children from their size, timing and intensity effects
library(amanhisitar)
m <- load_model("pooled", "length"); s <- m$random$sd
pma <- TERM_PMA_DAYS + c(0, 6, 12, 24) * DAYS_PER_MONTH
print(rbind(mean = mean_curve(m, pma),
            large = mean_curve(m, pma, alpha = s[["a"]]),          # one SD larger (cm)
            late = mean_curve(m, pma, beta = s[["b"]]),            # one SD later (age-axis units)
            fast = mean_curve(m, pma, gamma = s[["c"]])))          # one SD faster (dimensionless)
cat("one SD of timing is", round(timing_in_days(m, s[["b"]])), "days\n")
