# projection.R -- project(): strata and outcomes in, growth trajectories out

#' Growth trajectories of one or more strata
#'
#' The one-call entry point. Loads the fitted models of the requested strata, evaluates
#' their mean and velocity curves and returns them with summary and plot methods.
#'
#' @param strata Stratum keys or strata (see [strata()] and [compare_by()]). Default: the
#'   pooled cohort.
#' @param outcome `"length"`, `"weight"`, or both.
#' @param changes Optional named list of parameter changes applied to every model (see
#'   [set_params()]), e.g. `list(c = -0.3)`.
#' @param by_days Spacing of the age grid of the curves, in days.
#' @param models Optional list of `sitar_model` objects to use instead of bundled models
#'   (for example models you fitted yourself); `strata` and `outcome` are then ignored.
#' @return A `sitar_projection`: a list with `models` (the models used), `table` (data
#'   frame: `stratum`, `label`, `outcome`, `unit`, `pma_days`, `pma_months`,
#'   `postnatal_months`, `mean` in cm or g, `velocity` in cm/month or g/month) and
#'   `strata`. Use `summary()`, `plot()` and [differences()] on it.
#' @examples
#' p <- project(compare_by("sex"), outcome = "length")
#' summary(p)
#' @export
project <- function(strata = "pooled", outcome = c("length", "weight"), changes = NULL, by_days = 1, models = NULL) {
  if (is.null(models)) {
    outcome <- match_outcome(outcome); keys <- vapply(strata, function(s) as_stratum(s)$key, "")
    models <- unlist(lapply(outcome, function(o) lapply(keys, load_model, outcome = o)), recursive = FALSE)
  } else if (inherits(models, "sitar_model")) models <- list(models)
  if (!is.null(changes)) models <- lapply(models, function(m) do.call(set_params, c(list(m), changes)))
  names(models) <- vapply(models, function(m) m$id, "")
  tab <- do.call(rbind, lapply(models, function(m) cbind(stratum = m$stratum$key, label = m$stratum$label, outcome = m$outcome, unit = m$unit, curve_table(m, by_days), stringsAsFactors = FALSE)))
  rownames(tab) <- NULL
  structure(list(models = models, table = tab, strata = unique(tab$stratum)), class = "sitar_projection")
}

#' Fitted means and velocities at given postnatal ages
#'
#' @param object A `sitar_projection`.
#' @param postnatal_months Ages to tabulate, in months after a term birth (PMA of 280 days
#'   plus the age). Default: the scheduled visits.
#' @param ... Unused.
#' @return A data frame with one row per model: `stratum`, `label`, `outcome`, `unit`,
#'   `n_children`, `varexp_pct`, then `mean_<m>` (cm or g) and `velocity_<m>` (cm/month or
#'   g/month) for each age `m`. Ages outside a model's fitted range give `NA`.
#' @export
summary.sitar_projection <- function(object, postnatal_months = VISIT_MONTHS, ...) {
  t <- TERM_PMA_DAYS + postnatal_months * DAYS_PER_MONTH
  out <- do.call(rbind, lapply(object$models, function(m) {
    mu <- stats::setNames(as.list(mean_curve(m, t)), paste0("mean_", postnatal_months)); ve <- stats::setNames(as.list(velocity_curve(m, t)), paste0("velocity_", postnatal_months))
    data.frame(stratum = m$stratum$key, label = m$stratum$label, outcome = m$outcome, unit = m$unit, n_children = m$fit$n_children, varexp_pct = m$fit$varexp_pct, mu, ve, stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL; out
}

#' Differences between strata at given ages
#'
#' @param projection A `sitar_projection`.
#' @param reference Stratum key to subtract from the others. Default: the first stratum.
#' @param postnatal_months Ages, in months after a term birth.
#' @return A data frame: `stratum`, `label`, `outcome`, `unit`, and `diff_<m>`, the fitted
#'   mean of the stratum minus that of the reference at each age (cm or g).
#' @export
differences <- function(projection, reference = projection$strata[1], postnatal_months = VISIT_MONTHS) {
  s <- summary(projection, postnatal_months); cols <- paste0("mean_", postnatal_months)
  out <- do.call(rbind, lapply(split(s, s$outcome), function(g) {
    ref <- g[g$stratum == as_stratum(reference)$key, cols, drop = FALSE]; if (!nrow(ref)) stop("reference stratum is not in the projection")
    d <- sweep(as.matrix(g[, cols, drop = FALSE]), 2, as.numeric(ref[1, ])); colnames(d) <- paste0("diff_", postnatal_months)
    cbind(g[, c("stratum", "label", "outcome", "unit")], d)[g$stratum != as_stratum(reference)$key, ]
  }))
  rownames(out) <- NULL; out
}

#' @export
print.sitar_projection <- function(x, ...) {
  cat(sprintf("<sitar_projection> %d model(s): %s\n", length(x$models), paste(names(x$models), collapse = ", ")))
  print(summary(x)[, 1:6], row.names = FALSE); invisible(x)
}

#' Plot a projection
#'
#' Draws the fitted mean and velocity curves of the projection in the paper's figure
#' style: one row per outcome, mean curve on the left and velocity on the right.
#'
#' @param x A `sitar_projection`.
#' @param file Output PNG file; `NULL` draws on the current device.
#' @param ... Passed to [plot_comparison()] (e.g. `width_in`, `transparent`).
#' @return `file`, invisibly.
#' @export
plot.sitar_projection <- function(x, file = NULL, ...) plot_comparison(models = x$models, file = file, ...)
