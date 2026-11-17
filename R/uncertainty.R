# uncertainty.R -- confidence intervals for the percentage of variance explained

#' Confidence intervals bundled with a model
#'
#' @param model A `sitar_model`.
#' @return A one-row data frame: `varexp_pct`; the analytic cluster-robust 95% interval
#'   (`analytic_lo`, `analytic_hi`); the child-level bootstrap percentile interval
#'   (`bootstrap_lo`, `bootstrap_hi`) with the number of resamples (`bootstrap_B`) and of
#'   successful refits (`bootstrap_success`), and `bootstrap_quality` (`"full"` with at
#'   least 20 successful refits, `"indicative"` with 2 to 19, otherwise not available).
#'   All intervals are in percentage points.
#' @export
varexp_ci <- function(model) {
  a <- model$uncertainty$analytic; b <- model$uncertainty$bootstrap
  g <- function(x, k) if (is.null(x) || is.null(x[[k]])) NA else x[[k]]
  data.frame(varexp_pct = model$fit$varexp_pct, analytic_lo = g(a, "lo"), analytic_hi = g(a, "hi"),
             bootstrap_lo = g(b, "lo"), bootstrap_hi = g(b, "hi"), bootstrap_B = g(b, "B"), bootstrap_success = g(b, "success"),
             bootstrap_quality = g(b, "quality"), stringsAsFactors = FALSE)
}

#' Analytic confidence interval for the variance explained
#'
#' Delta method on the log ratio of the SITAR residual variance to the residual variance
#' of the spline-only model, with child-level (cluster-robust) variance estimates so that
#' repeated measurements of a child are not treated as independent. The fitted curve and
#' random effects are taken as fixed.
#'
#' @param fit A fitted `sitar` object (for example `fit_sitar(..., keep_fit = TRUE)$fit`).
#' @param id Child identifier of each fitted record, in the order of the fitted data.
#' @param level Confidence level (proportion).
#' @return A list with `varexp_pct`, `lo`, `hi` (percentage points) and `se_log_ratio`.
#' @export
analytic_varexp_ci <- function(fit, id, level = 0.95) {
  r1 <- as.numeric(stats::resid(fit, level = 1)); r2 <- as.numeric(stats::resid(fit$ns)); N <- length(r1)
  f <- factor(id, levels = unique(id)); n_i <- as.numeric(table(f))
  S1 <- as.numeric(tapply(r1^2, f, sum)); S2 <- as.numeric(tapply(r2^2, f, sum))
  d1 <- N - length(nlme::fixef(fit)); d2 <- N - length(stats::coef(fit$ns))
  v1 <- sum(S1) / d1; v2 <- sum(S2) / d2; u1 <- S1 - n_i * v1; u2 <- S2 - n_i * v2
  varL <- sum(u1^2) / d1^2 / v1^2 + sum(u2^2) / d2^2 / v2^2 - 2 * sum(u1 * u2) / (d1 * d2) / (v1 * v2)
  se <- sqrt(max(varL, 0)); L <- log(fit$sigma^2 / summary(fit$ns)$sigma^2); z <- stats::qnorm(1 - (1 - level) / 2)
  list(varexp_pct = 100 * (1 - exp(L)), lo = 100 * (1 - exp(L + z * se)), hi = 100 * (1 - exp(L - z * se)), se_log_ratio = se)
}

#' Child-level bootstrap of the variance explained
#'
#' Resamples children with replacement, refits the same specification to each resample
#' and recomputes the percentage of variance explained. Each replicate's seed depends only
#' on the stratum, outcome, specification and replicate number. With few measurements per
#' child the three random effects are weakly identified, so some resamples do not support
#' a converged refit; the number of successful refits is always reported.
#'
#' @param data Growth data (see [validate_growth_data()]).
#' @param outcome `"length"` or `"weight"`.
#' @param spec A specification (see [spec()]).
#' @param stratum A stratum or key.
#' @param B Number of bootstrap resamples (count).
#' @param workers Number of parallel workers (processes).
#' @param timeout_secs Time limit per refit, in seconds.
#' @return A list with `replicates` (data frame: `b`, `status`, `varexp_pct`, `seconds`)
#'   and `summary` (`B`, `success`, `lo`, `hi` percentile limits in percentage points,
#'   `quality` as in [varexp_ci()]).
#' @export
bootstrap_varexp <- function(data, outcome, spec, stratum = "pooled", B = 100, workers = max(1L, parallel::detectCores() - 1L), timeout_secs = 3600) {
  outcome <- match_outcome(outcome); data <- validate_growth_data(data, outcome); s <- as_stratum(stratum)
  d <- data[in_stratum(data, s) & !is.na(data[[outcome]]) & !is.na(data$pma_days), ]
  rows <- split(seq_len(nrow(d)), factor(d$id, levels = unique(d$id))); ids <- names(rows)
  one <- function(b) {
    set.seed(seed_for(s$key, outcome, spec_label(spec), "bootstrap", b))
    draw <- sample(ids, length(ids), replace = TRUE); bd <- d[unlist(rows[draw]), ]
    bd$id <- rep(paste0(draw, "_", seq_along(draw)), lengths(rows[draw]))
    for (k in names(s$filters)) bd[[k]] <- s$filters[[k]]
    r <- tryCatch(fit_sitar(bd, outcome, spec, s, cache = FALSE, timeout_secs = timeout_secs), error = function(e) list(status = "error", model = NULL, seconds = NA_real_))
    data.frame(b = b, status = r$status, varexp_pct = if (is.null(r$model)) NA_real_ else r$model$fit$varexp_pct, seconds = r$seconds)
  }
  rep <- do.call(rbind, if (workers > 1 && .Platform$OS.type != "windows") parallel::mclapply(seq_len(B), one, mc.cores = workers, mc.preschedule = FALSE) else lapply(seq_len(B), one))
  ok <- rep$varexp_pct[rep$status != "error" & is.finite(rep$varexp_pct)]; k <- length(ok)
  list(replicates = rep, summary = list(B = B, success = k, lo = if (k >= 2) unname(stats::quantile(ok, 0.025)) else NA_real_,
       hi = if (k >= 2) unname(stats::quantile(ok, 0.975)) else NA_real_, quality = if (k >= 20) "full" else if (k >= 2) "indicative" else "not estimable"))
}
