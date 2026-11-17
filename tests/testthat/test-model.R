test_that("bundled parameters reproduce the fitted values of the original model objects", {
  ref <- read.csv(test_path("fixtures", "reference_curves.csv"), stringsAsFactors = FALSE)
  for (id in unique(ref$id)) { r <- ref[ref$id == id, ]; k <- strsplit(id, "__")[[1]]; m <- load_model(k[1], k[2])
    expect_equal(mean_curve(m, r$pma_days), r$mean, tolerance = 1e-6, info = id) }
})
test_that("random effects move the curve as documented", {
  m <- load_model("pooled", "length"); t <- TERM_PMA_DAYS + c(3, 12) * DAYS_PER_MONTH
  expect_equal(mean_curve(m, t, alpha = 2) - mean_curve(m, t), c(2, 2), tolerance = 1e-10)
  expect_true(all(mean_curve(m, t, beta = 0.5) < mean_curve(m, t)))
  expect_true(all(velocity_curve(m, t) > 0)); expect_true(is.na(mean_curve(m, 5000))); expect_false(is.na(mean_curve(m, 5000, extrapolate = TRUE)))
})
test_that("velocity is the derivative of the mean curve in units per month", {
  m <- load_model("pooled", "weight"); t <- 600
  expect_equal(velocity_curve(m, t), (mean_curve(m, t + 1) - mean_curve(m, t - 1)) / 2 * DAYS_PER_MONTH, tolerance = 1e-3)
})
test_that("the paper's main table is reproduced", {
  ck <- paper_check(); expect_true(all(ck$ok | ck$known_issue)); expect_equal(sum(ck$known_issue), 2)
  expect_equal(round(load_model("pooled", "length")$fit$varexp_pct, 1), 69.2)
})
