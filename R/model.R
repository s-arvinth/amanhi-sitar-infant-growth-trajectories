# model.R -- the SITAR curve: mean, individual and velocity curves from model parameters

#' Unit of the age inside the logarithm of a log age axis
#'
#' @param age_axis An age-axis name (see [GRID_AGE_AXES]).
#' @return For the three standardised-log axes, the number of days in the unit that is
#'   logged (1, 7 or [DAYS_PER_MONTH]); `NA` for the other axes.
#' @keywords internal
log_axis_unit_days <- function(age_axis) {
  switch(age_axis, standardised_log_days = 1, standardised_log_weeks = 7, standardised_log_months = DAYS_PER_MONTH, NA_real_)
}

#' Convert post-menstrual age to a model's age axis
#'
#' Each model is fitted on one of seven age axes: PMA in days, weeks or months,
#' standardised PMA, or the standardised logarithm of PMA in days, weeks or months. All
#' are `x = (g(pma) - center) / scale`, with `g` the identity or `log(pma / unit + 1)`.
#'
#' @param pma_days Post-menstrual age, in days.
#' @param spec A model specification (the `spec` element of a `sitar_model`), with
#'   `age_axis`, `age_center` and `age_scale`.
#' @return The age on the model's axis (unit depends on the axis: days, weeks, months, or
#'   dimensionless for the standardised axes).
#' @export
age_to_axis <- function(pma_days, spec) {
  u <- log_axis_unit_days(spec$age_axis)
  g <- if (is.na(u)) pma_days else log(pma_days / u + 1)
  (g - spec$age_center) / spec$age_scale
}

#' Natural cubic spline basis of a SITAR model
#'
#' @param z Transformed age `(x - xoffset - beta) * exp(gamma)`, on the model's age axis.
#' @param spline The `spline` element of a `sitar_model` (`knots`, `boundary_knots`).
#' @return A matrix with one row per element of `z` and one column per spline coefficient
#'   (dimensionless basis values).
#' @keywords internal
spline_basis <- function(z, spline) {
  splines::ns(z, knots = spline$knots, Boundary.knots = spline$boundary_knots)
}

#' Linear predictor of a SITAR curve on the modelled scale
#'
#' `eta = (a + alpha) + h((x - xoffset - (b + beta)) * exp(c + gamma))`, where `h` is the
#' natural cubic spline, `a, b, c` the fixed effects and `alpha, beta, gamma` a child's
#' size, timing and intensity effects.
#'
#' @param model A `sitar_model`.
#' @param pma_days Post-menstrual age, in days.
#' @param alpha,beta,gamma Child-specific size (outcome units, or log units for log-scale
#'   models), timing (age-axis units) and intensity (dimensionless) effects. Zero gives
#'   the population mean curve. Each is a single number or a vector as long as `pma_days`.
#' @return The curve on the modelled scale: cm or g for raw-scale models, log(cm) or log(g)
#'   for log-scale models.
#' @keywords internal
linear_predictor <- function(model, pma_days, alpha = 0, beta = 0, gamma = 0) {
  x <- age_to_axis(pma_days, model$spec) - model$spline$xoffset
  z <- (x - (model$fixed$b + beta)) * exp(model$fixed$c + gamma)
  as.numeric(model$fixed$a + alpha + spline_basis(z, model$spline) %*% model$spline$coef)
}

#' Evaluate a SITAR curve
#'
#' With the default zero random effects this is the fitted population mean curve of the
#' model. Supplying `alpha`, `beta` and `gamma` gives the curve of a child with those
#' size, timing and intensity effects.
#'
#' @param model A `sitar_model` (see [load_model()]).
#' @param pma_days Post-menstrual age, in days.
#' @param alpha Size effect: cm (length) or g (weight) for raw-scale models, log units for
#'   log-scale models (0.10 is about 10% larger).
#' @param beta Timing effect, in units of the model's age axis (see [timing_in_days()]).
#'   Positive values mean the child reaches each point of the curve later.
#' @param gamma Intensity effect, dimensionless: `exp(gamma)` is the child's velocity
#'   relative to the mean, so 0.10 is about 10% faster growth.
#' @param extrapolate If `FALSE` (default), ages outside the range of ages the model was
#'   fitted to return `NA`.
#' @return Length in cm or weight in g (always on the natural scale).
#' @examples
#' m <- load_model("pooled", "length")
#' mean_curve(m, TERM_PMA_DAYS + c(0, 3, 6, 12, 24) * DAYS_PER_MONTH)
#' @export
mean_curve <- function(model, pma_days, alpha = 0, beta = 0, gamma = 0, extrapolate = FALSE) {
  eta <- linear_predictor(model, pma_days, alpha, beta, gamma)
  y <- if (identical(model$spec$outcome_scale, "log")) exp(eta) else eta
  if (!extrapolate) y[pma_days < model$fit$pma_range_days[1] | pma_days > model$fit$pma_range_days[2]] <- NA_real_
  y
}

#' Growth velocity of a SITAR curve
#'
#' First derivative of [mean_curve()] with respect to age, by central difference.
#'
#' @inheritParams mean_curve
#' @param step_days Half-width of the central difference, in days.
#' @return Velocity in cm/month (length) or g/month (weight), with a month of
#'   [DAYS_PER_MONTH] days.
#' @export
velocity_curve <- function(model, pma_days, alpha = 0, beta = 0, gamma = 0, extrapolate = FALSE, step_days = 0.01) {
  f <- function(t) mean_curve(model, t, alpha, beta, gamma, extrapolate = TRUE)
  v <- (f(pma_days + step_days) - f(pma_days - step_days)) / (2 * step_days) * DAYS_PER_MONTH
  if (!extrapolate) v[pma_days < model$fit$pma_range_days[1] | pma_days > model$fit$pma_range_days[2]] <- NA_real_
  v
}

#' Mean and velocity curves on a regular age grid
#'
#' @param model A `sitar_model`.
#' @param by_days Grid spacing, in days.
#' @param from_days,to_days Grid limits, in days PMA. Default: the model's fitted age range.
#' @return A data frame with `pma_days`, `pma_months`, `postnatal_months` (months after a
#'   term birth), `mean` (cm or g) and `velocity` (cm/month or g/month).
#' @export
curve_table <- function(model, by_days = 1, from_days = model$fit$pma_range_days[1], to_days = model$fit$pma_range_days[2]) {
  t <- seq(from_days, to_days, by = by_days)
  data.frame(pma_days = t, pma_months = t / DAYS_PER_MONTH, postnatal_months = (t - TERM_PMA_DAYS) / DAYS_PER_MONTH,
             mean = mean_curve(model, t), velocity = velocity_curve(model, t))
}

#' Express a timing effect in days
#'
#' @param model A `sitar_model`.
#' @param beta A timing effect or timing SD, in units of the model's age axis.
#' @return The same quantity in days of PMA; `NA` for the standardised-log axes, where a
#'   shift is not a constant number of days.
#' @export
timing_in_days <- function(model, beta) {
  if (!is.na(log_axis_unit_days(model$spec$age_axis))) return(rep(NA_real_, length(beta)))
  beta * model$spec$age_scale
}
