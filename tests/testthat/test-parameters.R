test_that("all 166 models are indexed and load", {
  idx <- model_index()
  expect_equal(nrow(idx), 166); expect_equal(length(unique(idx$stratum)), 83); expect_setequal(unique(idx$outcome), c("length", "weight"))
  for (i in seq_len(nrow(idx))) { m <- load_model(idx$stratum[i], idx$outcome[i]); expect_s3_class(m, "sitar_model"); expect_equal(m$id, idx$id[i]); expect_equal(length(m$spline$coef), m$spec$df) }
})
test_that("parameters survive a write/read round trip at full precision", {
  m <- load_model("tanzania", "weight"); f <- tempfile(fileext = ".json"); write_model(m, f); m2 <- load_model(file = f)
  expect_identical(m2$spline$coef, m$spline$coef); expect_identical(m2$fixed, m$fixed); expect_identical(m2$random$sd, m$random$sd); expect_identical(m2$residual_sd, m$residual_sd)
})
test_that("set_params changes a copy only", {
  m <- load_model("pooled", "length"); m2 <- set_params(m, c = m$fixed$c + 0.1, sd_a = 1)
  expect_equal(m2$fixed$c, m$fixed$c + 0.1); expect_equal(m2$random$sd[["a"]], 1); expect_identical(load_model("pooled", "length")$fixed$c, m$fixed$c)
  expect_error(set_params(m, nonsense = 1))
})
test_that("stratum keys round trip and reject unknown levels", {
  s <- stratum(sex = "Female", site = "Pakistan"); expect_equal(s$key, "pakistan-female"); expect_equal(as_stratum(s$key)$filters, s$filters)
  expect_equal(stratum()$key, "pooled"); expect_error(stratum(site = "india")); expect_error(as_stratum("mars-male"))
  expect_equal(compare_by("sex"), c("pooled", "male", "female")); expect_equal(compare_by("sga", list(site = "tanzania"), reference = FALSE), c("tanzania-sga", "tanzania-aga"))
})
