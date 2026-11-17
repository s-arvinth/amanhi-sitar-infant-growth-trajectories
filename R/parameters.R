# parameters.R -- fitted model parameters: where they live, loading, printing, editing

#' Folder holding the bundled parameters and summary data
#'
#' @param ... Path components below `inst/extdata`.
#' @return An absolute file path.
#' @keywords internal
extdata_path <- function(...) {
  root <- getOption("amanhisitar.extdata", system.file("extdata", package = "amanhisitar"))
  file.path(root, ...)
}

#' Check and normalise an outcome name
#'
#' @param outcome `"length"` or `"weight"` (also accepts `"len"`, `"wt"`, any case).
#' @return `"length"` or `"weight"`.
#' @keywords internal
match_outcome <- function(outcome) {
  o <- tolower(outcome); o[o %in% c("len", "l", "height")] <- "length"; o[o %in% c("wt", "w")] <- "weight"
  if (any(!o %in% names(OUTCOME_UNITS))) stop("outcome must be \"length\" or \"weight\"")
  o
}

#' Identifier of a model
#'
#' @param stratum A stratum or stratum key.
#' @param outcome `"length"` or `"weight"`.
#' @return The model id, `"<stratum key>__<outcome>"`.
#' @export
model_id <- function(stratum, outcome) paste0(as_stratum(stratum)$key, "__", match_outcome(outcome))

#' Index of the fitted models
#'
#' @return A data frame with one row per fitted model (166 rows): `id`, `stratum`, `label`,
#'   `outcome`, `unit`, the specification (`age_axis`, `df`, `outcome_scale`,
#'   `outlier_threshold_sd`, `outlier_rule`), the sample (`n_children`, `n_obs`), the fit
#'   (`varexp_pct` percentage of variance explained with its analytic 95% interval
#'   `varexp_lo`, `varexp_hi`; `residual_sd` in cm, g or log units; `aic`, `bic`,
#'   `iterations`) and `boundary` (`TRUE` when a random-effect SD is at zero or a
#'   correlation at +/-1).
#' @export
model_index <- function() {
  utils::read.csv(extdata_path("params", "models.csv"), stringsAsFactors = FALSE)
}

#' Load a fitted model
#'
#' @param stratum A stratum ([stratum()]) or stratum key such as `"pooled"` or
#'   `"tanzania-female"`.
#' @param outcome `"length"` or `"weight"`.
#' @param file Optional path to a model JSON file to read instead of a bundled model (for
#'   example one written by [write_model()] after your own fit).
#' @return A `sitar_model`: a list with `id`, `stratum`, `outcome`, `unit`, `spec`,
#'   `spline`, `fixed`, `random`, `residual_sd`, `fit` and `uncertainty`. See
#'   `docs/parameters.md` for every field and its unit.
#' @examples
#' m <- load_model("pooled", "weight")
#' m
#' @export
load_model <- function(stratum = "pooled", outcome = "length", file = NULL) {
  if (is.null(file)) {
    id <- model_id(stratum, outcome); file <- extdata_path("params", "models", paste0(id, ".json"))
    if (!file.exists(file)) stop("no fitted model for stratum '", as_stratum(stratum)$key, "' and outcome '", match_outcome(outcome), "'. See strata().")
  }
  m <- jsonlite::fromJSON(file, simplifyVector = TRUE)
  m$random$corr <- matrix(as.numeric(m$random$corr), 3, 3, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  m$random$sd <- unlist(m$random$sd)[c("a", "b", "c")]
  m$stratum$filters <- unlist(m$stratum$filters)
  for (k in c("knots", "boundary_knots", "coef")) m$spline[[k]] <- as.numeric(m$spline[[k]])
  m$fit$pma_range_days <- as.numeric(m$fit$pma_range_days)
  if (is.null(m$spec$outlier_threshold_sd)) m$spec$outlier_threshold_sd <- NA_real_
  structure(m, class = "sitar_model")
}

#' Load several models
#'
#' @param strata Character vector of stratum keys (or a list of strata).
#' @param outcome `"length"` or `"weight"`.
#' @return A named list of `sitar_model` objects (names are stratum keys).
#' @export
load_models <- function(strata, outcome) {
  keys <- vapply(strata, function(s) as_stratum(s)$key, "")
  stats::setNames(lapply(keys, load_model, outcome = outcome), keys)
}

#' Write a model to a JSON file at full precision
#'
#' @param model A `sitar_model`.
#' @param file Path of the JSON file to write.
#' @return `file`, invisibly.
#' @export
write_model <- function(model, file) {
  m <- unclass(model); m$random$sd <- as.list(m$random$sd); m$stratum$filters <- as.list(m$stratum$filters)
  jsonlite::write_json(m, file, digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  invisible(file)
}

#' Random-effect covariance matrix of a model
#'
#' @param model A `sitar_model`.
#' @return A 3 x 3 covariance matrix of the size, timing and intensity effects (units:
#'   products of the units of `random$sd`).
#' @export
random_covariance <- function(model) {
  s <- model$random$sd; r <- model$random$corr; r[is.na(r)] <- 0; diag(r) <- 1
  outer(s, s) * r
}

#' Parameters of a model as a table with meanings and units
#'
#' @param model A `sitar_model`.
#' @return A data frame with `parameter`, `value`, `unit` and `meaning`.
#' @export
params_table <- function(model) {
  u <- model$unit; lg <- identical(model$spec$outcome_scale, "log"); yu <- if (lg) paste0("log(", u, ")") else u
  lg_ax <- !is.na(log_axis_unit_days(model$spec$age_axis))
  ax <- if (lg_ax) "SD of log(PMA + 1)" else c(days = "days", weeks = "weeks", months = "months", standardised = "SD of PMA")[[model$spec$age_axis]]
  k <- length(model$spline$coef)
  rows <- list(
    data.frame(parameter = paste0("s", seq_len(k)), value = model$spline$coef, unit = yu, meaning = "spline coefficient of the mean curve"),
    data.frame(parameter = c("a", "b", "c"), value = unlist(model$fixed[c("a", "b", "c")]), unit = c(yu, ax, "-"),
               meaning = c("fixed effect: size (intercept of the mean curve)", "fixed effect: timing (shift along the age axis)", "fixed effect: intensity (log scaling of the age axis)")),
    data.frame(parameter = c("sd_a", "sd_b", "sd_c"), value = unname(model$random$sd), unit = c(yu, ax, "-"),
               meaning = c("between-child SD of size", "between-child SD of timing", "between-child SD of intensity")),
    data.frame(parameter = c("corr_ab", "corr_ac", "corr_bc"), value = c(model$random$corr["a", "b"], model$random$corr["a", "c"], model$random$corr["b", "c"]), unit = "-",
               meaning = c("correlation of size and timing", "correlation of size and intensity", "correlation of timing and intensity")),
    data.frame(parameter = "residual_sd", value = model$residual_sd, unit = yu, meaning = "within-child residual SD"),
    data.frame(parameter = c("xoffset", "age_center", "age_scale"), value = c(model$spline$xoffset, model$spec$age_center, model$spec$age_scale),
               unit = c(ax, if (lg_ax) "log units" else "days", if (lg_ax) "log units" else "days"),
               meaning = c("centring of the age axis inside the spline", "age-axis transform: centre", "age-axis transform: scale")))
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

#' Change parameters of a model
#'
#' Returns a copy of the model with some parameters replaced, for what-if curves. The
#' original bundled parameters are never modified.
#'
#' @param model A `sitar_model`.
#' @param ... Named replacements. Names are those of [params_table()]: `a`, `b`, `c`
#'   (fixed effects), `s1`, `s2`, ... (spline coefficients), `sd_a`, `sd_b`, `sd_c`,
#'   `corr_ab`, `corr_ac`, `corr_bc`, `residual_sd`. Values are in the units given by
#'   [params_table()].
#' @return A modified `sitar_model`, with `id` suffixed by `"+modified"`.
#' @examples
#' m <- load_model("pooled", "length")
#' faster <- set_params(m, c = m$fixed$c + 0.05)   # about 5% faster growth
#' @export
set_params <- function(model, ...) {
  ch <- list(...)
  for (k in names(ch)) {
    v <- ch[[k]]
    if (k %in% c("a", "b", "c")) model$fixed[[k]] <- v
    else if (grepl("^s[0-9]+$", k)) { i <- as.integer(sub("s", "", k)); if (i > length(model$spline$coef)) stop("model has only ", length(model$spline$coef), " spline coefficients"); model$spline$coef[i] <- v }
    else if (k %in% c("sd_a", "sd_b", "sd_c")) model$random$sd[[sub("sd_", "", k)]] <- v
    else if (k %in% c("corr_ab", "corr_ac", "corr_bc")) { ij <- strsplit(sub("corr_", "", k), "")[[1]]; model$random$corr[ij[1], ij[2]] <- v; model$random$corr[ij[2], ij[1]] <- v }
    else if (k == "residual_sd") model$residual_sd <- v
    else stop("unknown parameter '", k, "'. See params_table().")
  }
  if (!grepl("\\+modified$", model$id)) model$id <- paste0(model$id, "+modified")
  model
}

#' @export
print.sitar_model <- function(x, ...) {
  sp <- x$spec
  trim <- if (identical(sp$outlier_rule, "none")) "none" else sprintf("%s SD, %s", sp$outlier_threshold_sd, gsub("_", " ", sp$outlier_rule))
  cat(sprintf("<sitar_model %s>\n  %s, %s (%s)\n", x$id, x$stratum$label, x$outcome, x$unit))
  cat(sprintf("  children %s, records %s, PMA %.0f to %.0f days\n", format(x$fit$n_children, big.mark = ","), format(x$fit$n_obs, big.mark = ","), x$fit$pma_range_days[1], x$fit$pma_range_days[2]))
  cat(sprintf("  age axis %s, %d spline df, outcome scale %s, outlier trimming %s\n", sp$age_axis, sp$df, sp$outcome_scale, trim))
  ci <- x$uncertainty$analytic
  cat(sprintf("  variance explained %.1f%%%s, residual SD %.4g\n", x$fit$varexp_pct,
              if (!is.null(ci$lo)) sprintf(" (95%% CI %.1f to %.1f)", ci$lo, ci$hi) else "", x$residual_sd))
  cat(sprintf("  random-effect SD: size %.4g, timing %.4g, intensity %.4g%s\n", x$random$sd[["a"]], x$random$sd[["b"]], x$random$sd[["c"]],
              if (isTRUE(x$random$boundary)) "  [boundary estimate]" else ""))
  invisible(x)
}
