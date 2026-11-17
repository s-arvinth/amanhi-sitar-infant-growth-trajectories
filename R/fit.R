# fit.R -- fitting SITAR models: outlier screening, one fit, the candidate grid, the cache

#' Axis transform constants for a data set
#'
#' @param pma_days Post-menstrual ages of the records to be fitted, in days.
#' @param age_axis One of [GRID_AGE_AXES].
#' @return A list with `age_center` and `age_scale` (days, or log units for the
#'   standardised-log axes) such that `x = (g(pma) - age_center) / age_scale`.
#' @keywords internal
axis_constants <- function(pma_days, age_axis) {
  u <- log_axis_unit_days(age_axis)
  if (!is.na(u)) { g <- log(pma_days / u + 1); return(list(age_center = mean(g), age_scale = stats::sd(g))) }
  switch(age_axis,
    days = list(age_center = 0, age_scale = 1),
    weeks = list(age_center = 0, age_scale = 7),
    months = list(age_center = 0, age_scale = DAYS_PER_MONTH),
    standardised = list(age_center = mean(pma_days), age_scale = stats::sd(pma_days)),
    stop("unknown age axis: ", age_axis))
}

#' Screen a data set for velocity outliers
#'
#' Uses `sitar::velout()`: for each consecutive triplet of a child's measurements the
#' middle one is flagged when a pairwise velocity lies more than `threshold_sd` SDs from
#' the median velocity of the data set, and is given a pattern code.
#'
#' @param data Growth data (see [validate_growth_data()]).
#' @param outcome `"length"` or `"weight"`.
#' @param threshold_sd Threshold, in SD of the velocity distribution.
#' @param rule One of [GRID_OUTLIER_RULES]: `"all_flagged"` (pattern codes 2 and above),
#'   `"excluding_mildest"` (codes 3 and above) or `"isolated_only"` (code 4).
#' @return A logical vector, `TRUE` for records to remove, one element per row of `data`
#'   (rows with a missing outcome or age are `FALSE`).
#' @export
screen_outliers <- function(data, outcome, threshold_sd = 3, rule = "all_flagged") {
  outcome <- match_outcome(outcome); stopifnot(rule %in% GRID_OUTLIER_RULES)
  ok <- !is.na(data[[outcome]]) & !is.na(data$pma_days)
  d <- data.frame(id = as.character(data$id[ok]), x = data$pma_days[ok], y = data[[outcome]][ok], row = which(ok))
  d <- d[order(d$id, d$x), ]
  # velout() evaluates its `data` argument in its own frame, so the data frame itself is passed through do.call()
  vl <- do.call(sitar::velout, list(x = quote(x), y = quote(y), id = quote(id), data = d, limit = threshold_sd, linearise = TRUE))
  code <- as.integer(as.character(vl$code)); code[is.na(code)] <- 0L
  drop <- switch(rule, all_flagged = code >= 2, excluding_mildest = code >= 3, isolated_only = code == 4)
  out <- rep(FALSE, nrow(data)); out[d$row[drop]] <- TRUE; out
}

#' Turn a fitted `sitar` object into a parameter set
#'
#' Extracts everything needed to evaluate the model without the data: spline knots and
#' coefficients, fixed effects, the random-effect covariance, the residual SD and fit
#' statistics. No child-level quantity is kept.
#'
#' @param fit A fitted object from `sitar::sitar()`.
#' @param spec The `sitar_spec` used, with `age_center` and `age_scale` filled in.
#' @param stratum A stratum or stratum key.
#' @param outcome `"length"` or `"weight"`.
#' @param pma_days Post-menstrual ages of the fitted records, in days.
#' @param n_children Number of children in the fit.
#' @return A `sitar_model` (see [load_model()]).
#' @export
as_model <- function(fit, spec, stratum, outcome, pma_days, n_children) {
  s <- as_stratum(stratum); outcome <- match_outcome(outcome); env <- environment(fit$fitnlme)
  fx <- nlme::fixef(fit); k <- grep("^s[0-9]+$", names(fx))
  V <- as.matrix(nlme::getVarCov(fit)); re <- c("a", "b", "c")
  sdv <- stats::setNames(rep(0, 3), re); cr <- matrix(NA_real_, 3, 3, dimnames = list(re, re)); diag(cr) <- 1
  have <- intersect(re, rownames(V)); sdv[have] <- sqrt(diag(V)[have])
  for (i in have) for (j in have) if (i != j) cr[i, j] <- V[i, j] / (sdv[[i]] * sdv[[j]])
  spline_sd <- summary(fit$ns)$sigma
  boundary <- any(sdv[have] < 1e-4) || any(abs(cr[upper.tri(cr)]) > 0.99, na.rm = TRUE)
  structure(list(
    id = paste0(s$key, "__", outcome),
    stratum = list(key = s$key, label = s$label, filters = s$filters),
    outcome = outcome, unit = OUTCOME_UNITS[[outcome]],
    spec = unclass(spec),
    spline = list(knots = as.numeric(get("knots", env)), boundary_knots = as.numeric(get("bounds", env)),
                  xoffset = as.numeric(fit$xoffset), coef = as.numeric(fx[k])),
    fixed = list(a = fx[["a"]], b = if ("b" %in% names(fx)) fx[["b"]] else 0, c = if ("c" %in% names(fx)) fx[["c"]] else 0),
    random = list(sd = sdv, corr = cr, boundary = boundary),
    residual_sd = fit$sigma,
    fit = list(n_children = as.integer(n_children), n_obs = length(pma_days), pma_range_days = range(pma_days),
               loglik = as.numeric(stats::logLik(fit)), aic = stats::AIC(fit), bic = stats::BIC(fit),
               spline_only_sd = spline_sd, varexp_pct = 100 * (1 - (fit$sigma / spline_sd)^2),
               iterations = as.integer(fit$numIter), reached_max_iter = fit$numIter >= spec$max_iter),
    uncertainty = list()), class = "sitar_model")
}

#' Folder of the fit cache
#'
#' @return Path of the cache folder (created if needed). Set the option
#'   `amanhisitar.cache` to move it.
#' @export
cache_dir <- function() {
  d <- getOption("amanhisitar.cache", tools::R_user_dir("amanhisitar", "cache"))
  dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}

#' Fit one SITAR model
#'
#' Applies one specification to one stratum and outcome of a data set: optional
#' velocity-outlier trimming, the age-axis and outcome transforms, then `sitar::sitar()`
#' with size, timing and intensity random effects. Results are cached: the same data,
#' stratum and specification are never fitted twice, and any change to them (or to the
#' `sitar`/`nlme` versions) triggers a refit.
#'
#' @param data Growth data (see [validate_growth_data()]).
#' @param outcome `"length"` or `"weight"`.
#' @param spec A specification from [spec()] or [candidate_grid()].
#' @param stratum A stratum or key; the data are subset with [in_stratum()].
#' @param cache Use the fit cache ([cache_dir()]).
#' @param timeout_secs Time limit for the fit, in seconds (`Inf` for none).
#' @param keep_fit Also return the full `sitar` object (never cached, holds the data).
#' @return A list with `status` (`"converged"`, `"reached_max_iter"` or `"error"`),
#'   `message`, `model` (a `sitar_model`, or `NULL` on error), `seconds` (elapsed time, s),
#'   `n_removed` (records removed by outlier trimming) and, if asked, `fit`.
#' @export
fit_sitar <- function(data, outcome, spec = amanhisitar::spec(), stratum = "pooled", cache = TRUE, timeout_secs = Inf, keep_fit = FALSE) {
  outcome <- match_outcome(outcome); data <- validate_growth_data(data, outcome); s <- as_stratum(stratum)
  d <- data[in_stratum(data, s) & !is.na(data[[outcome]]) & !is.na(data$pma_days), c("id", "pma_days", outcome)]
  names(d)[3] <- "y"; d <- d[order(d$id, d$pma_days), ]
  key <- digest::digest(list(d, unclass(spec)[c("age_axis", "df", "outcome_scale", "outlier_rule", "outlier_threshold_sd", "random", "max_iter", "tolerance")],
                             s$key, outcome, as.character(utils::packageVersion("sitar")), as.character(utils::packageVersion("nlme"))))
  cf <- file.path(cache_dir(), paste0(key, ".json.rds"))
  if (cache && !keep_fit && file.exists(cf)) return(readRDS(cf))
  n0 <- nrow(d)
  if (spec$outlier_rule != "none") {
    dd <- d; names(dd)[3] <- outcome
    d <- d[!screen_outliers(dd, outcome, spec$outlier_threshold_sd, spec$outlier_rule), ]
    d <- d[d$id %in% names(which(table(d$id) >= 2)), ]
  }
  ax <- axis_constants(d$pma_days, spec$age_axis); spec$age_center <- ax$age_center; spec$age_scale <- ax$age_scale
  d$x <- age_to_axis(d$pma_days, spec); d$yy <- if (spec$outcome_scale == "log") log(d$y) else d$y
  ctrl <- nlme::nlmeControl(maxIter = spec$max_iter, msMaxIter = 200, tolerance = spec$tolerance, returnObject = TRUE)
  t0 <- Sys.time()
  if (is.finite(timeout_secs)) { setTimeLimit(elapsed = timeout_secs, transient = TRUE); on.exit(setTimeLimit(elapsed = Inf)) }
  fit <- tryCatch(suppressWarnings(sitar::sitar(x = x, y = yy, id = id, data = d, df = spec$df, random = spec$random, control = ctrl)), error = function(e) e)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(fit, "error")) res <- list(status = "error", message = conditionMessage(fit), model = NULL, seconds = secs, n_removed = n0 - nrow(d))
  else {
    m <- as_model(fit, spec, s, outcome, d$pma_days, length(unique(d$id)))
    res <- list(status = if (m$fit$reached_max_iter) "reached_max_iter" else "converged", message = "", model = m, seconds = secs, n_removed = n0 - nrow(d))
  }
  if (cache) saveRDS(res, cf)
  if (keep_fit && !inherits(fit, "error")) res$fit <- fit
  res
}

#' Fit the candidate grid
#'
#' Fits every specification of a grid to one stratum and outcome, in parallel, and
#' returns one row per candidate with its fit statistics and plausibility checks. The
#' same grid is applied to every stratum; [rank_candidates()] orders the results.
#'
#' @param data Growth data (see [validate_growth_data()]).
#' @param outcome `"length"` or `"weight"`.
#' @param stratum A stratum or key.
#' @param grid A list of specifications (default: the full [candidate_grid()]).
#' @param workers Number of parallel workers (processes).
#' @param cache,timeout_secs Passed to [fit_sitar()].
#' @return A `sitar_grid_fit`: a list with `candidates` (data frame: `spec`, the grid
#'   columns, `status`, `seconds`, `n_children`, `n_obs`, `n_removed`, `varexp_pct`,
#'   `residual_sd`, `aic`, `bic`, `boundary`, and the checks of [plausibility()]) and
#'   `models` (named list of `sitar_model`, one per successful candidate).
#' @export
fit_grid <- function(data, outcome, stratum = "pooled", grid = candidate_grid(), workers = max(1L, parallel::detectCores() - 1L), cache = TRUE, timeout_secs = 3600) {
  run <- function(sp) tryCatch(fit_sitar(data, outcome, sp, stratum, cache = cache, timeout_secs = timeout_secs),
                               error = function(e) list(status = "error", message = conditionMessage(e), model = NULL, seconds = NA_real_, n_removed = NA_integer_))
  res <- if (workers > 1 && .Platform$OS.type != "windows") parallel::mclapply(grid, run, mc.cores = workers, mc.preschedule = FALSE) else lapply(grid, run)
  rows <- lapply(seq_along(grid), function(i) {
    sp <- grid[[i]]; r <- res[[i]]; m <- r$model
    base <- data.frame(spec = spec_label(sp), age_axis = sp$age_axis, df = sp$df, outcome_scale = sp$outcome_scale, outlier_rule = sp$outlier_rule,
                       outlier_threshold_sd = sp$outlier_threshold_sd, status = r$status, message = substr(r$message, 1, 80), seconds = round(r$seconds, 1), n_removed = r$n_removed, stringsAsFactors = FALSE)
    if (is.null(m)) return(cbind(base, n_children = NA, n_obs = NA, varexp_pct = NA, residual_sd = NA, aic = NA, bic = NA, boundary = NA, plausibility(NULL)))
    cbind(base, n_children = m$fit$n_children, n_obs = m$fit$n_obs, varexp_pct = m$fit$varexp_pct, residual_sd = m$residual_sd, aic = m$fit$aic, bic = m$fit$bic,
          boundary = m$random$boundary, plausibility(m))
  })
  models <- lapply(res, function(r) r$model); names(models) <- names(grid)
  structure(list(candidates = do.call(rbind, rows), models = Filter(Negate(is.null), models), stratum = as_stratum(stratum)$key, outcome = match_outcome(outcome)), class = "sitar_grid_fit")
}

#' @export
print.sitar_grid_fit <- function(x, ...) {
  cat(sprintf("<sitar_grid_fit %s, %s> %d candidates: %s\n", x$stratum, x$outcome, nrow(x$candidates),
              paste(names(table(x$candidates$status)), table(x$candidates$status), collapse = ", ")))
  invisible(x)
}
