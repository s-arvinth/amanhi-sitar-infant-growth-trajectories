# 01 -- one model: parameters, mean and velocity
library(amanhisitar)
m <- load_model("pooled", "length")
print(m)
print(params_table(m))
ages <- TERM_PMA_DAYS + VISIT_MONTHS * DAYS_PER_MONTH            # PMA in days at the scheduled visits
print(data.frame(postnatal_months = VISIT_MONTHS, mean_cm = mean_curve(m, ages), velocity_cm_per_month = velocity_curve(m, ages)))
