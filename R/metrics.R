# metrics.R -- fit statistics, random-effect summaries and plausibility checks

#' Random effects of a model in reporting units
#'
#' @param model A `sitar_model`.
#' @return A one-row data frame: `sd_size` (cm, g, or log units for log-scale models),
#'   `sd_timing_days` (days; `NA` on the standardised-log axis), `sd_intensity`
#'   (dimensionless; about the proportional SD of velocity), `corr_size_timing`,
#'   `corr_size_intensity`, `corr_timing_intensity`, and `boundary` (`TRUE` when an SD is
#'   effectively zero or a correlation is beyond +/-0.99, i.e. the component is not
#'   separately identifiable and the correlations should not be interpreted).
#' @export
random_effects_summary <- function(model) {
  s <- model$random$sd; r <- model$random$corr
  data.frame(sd_size = s[["a"]], sd_timing_days = timing_in_days(model, s[["b"]]), sd_intensity = s[["c"]],
             corr_size_timing = r["a", "b"], corr_size_intensity = r["a", "c"], corr_timing_intensity = r["b", "c"],
             boundary = isTRUE(model$random$boundary), row.names = NULL)
}

#' Plausibility checks of a fitted mean curve
#'
#' Simple, objective screens for mean curves that no infant population could follow.
#' They support, and do not replace, visual review of the candidate fits.
#'
#' @param model A `sitar_model`, or `NULL` (returns a row of `NA`).
#' @return A one-row data frame: `birth_value` (fitted mean at a PMA of 280 days; cm or
#'   g), `birth_plausible` (`TRUE` if within 40 to 56 cm or 1,800 to 4,800 g),
#'   `monotone` (`TRUE` if the mean curve never decreases between 280 days and the end of
#'   the fitted range), `min_velocity` (lowest velocity over that range; cm/month or
#'   g/month) and `plausible` (both checks pass).
#' @export
plausibility <- function(model) {
  if (is.null(model)) return(data.frame(birth_value = NA_real_, birth_plausible = NA, monotone = NA, min_velocity = NA_real_, plausible = NA))
  t <- seq(max(TERM_PMA_DAYS, model$fit$pma_range_days[1]), model$fit$pma_range_days[2], by = 5)
  y <- mean_curve(model, t); bv <- mean_curve(model, TERM_PMA_DAYS, extrapolate = TRUE)
  lim <- if (model$outcome == "length") c(40, 56) else c(1800, 4800)
  mono <- all(diff(y) >= 0, na.rm = TRUE); bp <- is.finite(bv) && bv >= lim[1] && bv <= lim[2]
  data.frame(birth_value = bv, birth_plausible = bp, monotone = mono, min_velocity = min(velocity_curve(model, t), na.rm = TRUE), plausible = mono && bp)
}

#' Distance between a mean curve and observed visit means
#'
#' @param model A `sitar_model`.
#' @param observed A data frame with `mean_pma_days` (days) and `mean` (cm or g), such as
#'   returned by [observed_means()]. Default: the bundled visit means of the model's
#'   stratum, when there are any.
#' @return Root-mean-square difference between the fitted mean curve and the observed
#'   means, in cm or g.
#' @export
fit_rmse <- function(model, observed = observed_means(model$stratum$key, model$outcome)) {
  if (is.null(observed) || !nrow(observed)) return(NA_real_)
  sqrt(mean((mean_curve(model, observed$mean_pma_days, extrapolate = TRUE) - observed$mean)^2, na.rm = TRUE))
}

#' Order the candidates of a grid fit
#'
#' Orders candidates the way the published models were chosen: plausible mean and velocity
#' curves first, then closeness to the observed age-specific means, then BIC. The final
#' choice in the paper also involved visual review of every candidate.
#'
#' @param grid_fit A `sitar_grid_fit` from [fit_grid()].
#' @param observed Optional observed visit means (see [fit_rmse()]) for the RMSE column.
#' @return The `candidates` data frame of `grid_fit` with an added `rmse` column (cm or
#'   g), ordered best first. Failed fits come last.
#' @export
rank_candidates <- function(grid_fit, observed = NULL) {
  cand <- grid_fit$candidates
  cand$rmse <- vapply(cand$spec, function(k) { m <- grid_fit$models[[k]]; if (is.null(m)) NA_real_ else if (is.null(observed)) NA_real_ else fit_rmse(m, observed) }, 0)
  ok <- cand$status != "error"
  cand[order(!ok, !(cand$plausible %in% TRUE), cand$rmse, cand$bic, na.last = TRUE), , drop = FALSE]
}
