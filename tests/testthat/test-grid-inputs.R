test_that("the candidate grid is the full factorial", {
  g <- candidate_grid(); expect_equal(length(g), 7 * 7 * 2 * 10); expect_false(anyDuplicated(names(g)) > 0)
  expect_equal(length(candidate_grid(age_axes = "days", df = 3, outcome_scales = "raw", outlier_rules = character(0))), 1)
})
test_that("every published specification is a point on the grid", {
  idx <- model_index(); g <- names(candidate_grid())
  lab <- vapply(seq_len(nrow(idx)), function(i) spec_label(load_model(idx$stratum[i], idx$outcome[i])$spec), "")
  expect_true(all(lab %in% g))
})
test_that("seeds depend on content, and simulation is reproducible", {
  expect_identical(seed_for("a", 1), seed_for("a", 1)); expect_false(seed_for("a", 1) == seed_for("a", 2))
  m <- load_model("pooled", "length"); d1 <- simulate_cohort(m, 50); d2 <- simulate_cohort(m, 50)
  expect_identical(d1, d2); expect_equal(nrow(d1), 50 * length(VISIT_MONTHS)); expect_silent(validate_growth_data(d1, "length"))
  expect_error(validate_growth_data(data.frame(id = 1, pma_days = -1, length = 50)))
})
test_that("figures are written", {
  f <- tempfile(fileext = ".png"); plot_comparison(compare_by("sex"), "length", file = f); expect_gt(file.size(f), 10000)
  f2 <- tempfile(fileext = ".png"); plot_fit(load_model("pooled", "weight"), f2, transparent = TRUE); expect_gt(file.size(f2), 10000)
})
