test_that("a fit to a simulated cohort recovers the generating mean curve", {
  skip_if_fast(); options(amanhisitar.cache = tempfile("cache"))
  m <- load_model("pooled", "weight"); d <- simulate_cohort(m, 400)
  r <- fit_sitar(d, "weight", spec("weeks", 3)); expect_true(r$status %in% c("converged", "reached_max_iter"))
  t <- TERM_PMA_DAYS + c(3, 6, 12, 18) * DAYS_PER_MONTH
  expect_equal(mean_curve(r$model, t, extrapolate = TRUE), mean_curve(m, t), tolerance = 0.03)
  r2 <- fit_sitar(d, "weight", spec("weeks", 3)); expect_identical(r2$model$spline$coef, r$model$spline$coef)   # served from the cache
})
test_that("a small grid fits, ranks, and trimming removes records", {
  skip_if_fast(); options(amanhisitar.cache = tempfile("cache"))
  d <- simulate_cohort(load_model("pooled", "weight"), 300)
  g <- candidate_grid(age_axes = c("weeks", "standardised"), df = 3, outcome_scales = "raw", outlier_thresholds_sd = 3, outlier_rules = "all_flagged")
  gf <- fit_grid(d, "weight", grid = g, workers = 4, timeout_secs = 300); expect_equal(nrow(gf$candidates), 4)
  rk <- rank_candidates(gf); expect_equal(nrow(rk), 4); expect_true(any(gf$candidates$n_removed > 0, na.rm = TRUE)); expect_true(any(gf$candidates$status != "error"))
})
test_that("the bootstrap is reproducible", {
  skip_if_fast()
  d <- simulate_cohort(load_model("pooled", "length"), 200); sp <- spec("standardised", 3, random = "a+c")
  b1 <- bootstrap_varexp(d, "length", sp, B = 4, workers = 2); b2 <- bootstrap_varexp(d, "length", sp, B = 4, workers = 2)
  expect_equal(b1$replicates$varexp_pct, b2$replicates$varexp_pct); expect_gte(b1$summary$success, 2)
})
