# grid.R -- the candidate-model grid: every specification tried for every stratum

#' Age axes of the candidate grid
#' @format Character vector of age-axis names (see [age_to_axis()]).
#' @export
GRID_AGE_AXES <- c("days", "weeks", "months", "standardised", "standardised_log_days", "standardised_log_weeks", "standardised_log_months")

#' Spline degrees of freedom of the candidate grid
#' @format Integer vector.
#' @export
GRID_DF <- 2:8

#' Outcome scales of the candidate grid
#' @format Character vector: `"raw"` (cm or g) and `"log"`.
#' @export
GRID_OUTCOME_SCALES <- c("raw", "log")

#' Velocity-outlier thresholds of the candidate grid
#' @format Numeric vector, in SD of the velocity distribution.
#' @export
GRID_OUTLIER_THRESHOLDS <- c(2, 3, 4)

#' Velocity-outlier flagging rules of the candidate grid
#'
#' `"all_flagged"` removes every flagged record, `"excluding_mildest"` keeps records whose
#' only abnormal velocity involves a flagged neighbour, `"isolated_only"` removes only
#' records inconsistent with both neighbours.
#' @format Character vector.
#' @export
GRID_OUTLIER_RULES <- c("all_flagged", "excluding_mildest", "isolated_only")

#' One model specification
#'
#' @param age_axis One of [GRID_AGE_AXES].
#' @param df Spline degrees of freedom of the mean curve (integer, 2 or more).
#' @param outcome_scale `"raw"` (cm or g) or `"log"`.
#' @param outlier_rule `"none"` or one of [GRID_OUTLIER_RULES].
#' @param outlier_threshold_sd Velocity-outlier threshold, in SD (ignored when
#'   `outlier_rule` is `"none"`).
#' @param random Random effects, as a formula-style string. All candidates of the grid
#'   use `"a+b+c"` (size, timing and intensity); reduced structures such as `"a+c"` can
#'   be fitted to explore identifiability.
#' @param max_iter Iteration budget of the fitting algorithm (count).
#' @param tolerance Convergence tolerance of the fitting algorithm (relative change).
#' @return A `sitar_spec` list. `age_center` and `age_scale` are filled in at fitting time.
#' @export
spec <- function(age_axis = "days", df = 3L, outcome_scale = "raw", outlier_rule = "none", outlier_threshold_sd = NA_real_,
                 random = "a+b+c", max_iter = 50L, tolerance = 1e-3) {
  stopifnot(age_axis %in% GRID_AGE_AXES, outcome_scale %in% GRID_OUTCOME_SCALES, outlier_rule %in% c("none", GRID_OUTLIER_RULES), df >= 2)
  if (outlier_rule == "none") outlier_threshold_sd <- NA_real_ else if (is.na(outlier_threshold_sd)) stop("outlier_threshold_sd is needed with an outlier rule")
  structure(list(age_axis = age_axis, age_center = NA_real_, age_scale = NA_real_, df = as.integer(df), outcome_scale = outcome_scale,
                 outlier_rule = outlier_rule, outlier_threshold_sd = outlier_threshold_sd, random = random,
                 max_iter = as.integer(max_iter), tolerance = tolerance), class = "sitar_spec")
}

#' Short label of a specification
#'
#' @param spec A `sitar_spec` (or the `spec` element of a model).
#' @return A string such as `"standardised|df4|raw|none"` (the random-effect structure is
#'   appended when it is not the default `"a+b+c"`).
#' @export
spec_label <- function(spec) {
  tr <- if (identical(spec$outlier_rule, "none")) "none" else paste0(spec$outlier_threshold_sd, "sd-", spec$outlier_rule)
  lab <- paste(spec$age_axis, paste0("df", spec$df), spec$outcome_scale, tr, sep = "|")
  if (!is.null(spec$random) && !identical(spec$random, "a+b+c")) lab <- paste(lab, spec$random, sep = "|")
  lab
}

#' The candidate-model grid
#'
#' The full factorial grid of specifications applied identically to every stratum and
#' outcome: 7 age axes x 7 spline df x 2 outcome scales x 10 outlier settings (none, plus
#' 3 thresholds x 3 rules) = 980 candidates. Restrict any argument to fit a smaller grid,
#' or widen it to try specifications beyond those in the paper.
#'
#' @param age_axes,df,outcome_scales Values to cross (defaults: the full grid).
#' @param outlier_thresholds_sd Velocity-outlier thresholds, in SD.
#' @param outlier_rules Flagging rules to cross with the thresholds.
#' @param untrimmed If `TRUE`, include the fit to all records (no outlier trimming).
#' @param max_iter,tolerance Passed to [spec()].
#' @return A list of `sitar_spec` objects, named by [spec_label()].
#' @examples
#' length(candidate_grid())
#' small <- candidate_grid(age_axes = "standardised", df = 3:4, outcome_scales = "raw", outlier_rules = character(0))
#' @export
candidate_grid <- function(age_axes = GRID_AGE_AXES, df = GRID_DF, outcome_scales = GRID_OUTCOME_SCALES,
                           outlier_thresholds_sd = GRID_OUTLIER_THRESHOLDS, outlier_rules = GRID_OUTLIER_RULES,
                           untrimmed = TRUE, max_iter = 50L, tolerance = 1e-3) {
  trims <- if (length(outlier_rules) && length(outlier_thresholds_sd)) expand.grid(rule = outlier_rules, thr = outlier_thresholds_sd, stringsAsFactors = FALSE) else data.frame(rule = character(0), thr = numeric(0))
  if (untrimmed) trims <- rbind(data.frame(rule = "none", thr = NA_real_), trims)
  g <- merge(expand.grid(age_axis = age_axes, df = df, outcome_scale = outcome_scales, stringsAsFactors = FALSE), trims, by = NULL)
  out <- lapply(seq_len(nrow(g)), function(i) spec(g$age_axis[i], g$df[i], g$outcome_scale[i], g$rule[i], g$thr[i], max_iter = max_iter, tolerance = tolerance))
  stats::setNames(out, vapply(out, spec_label, ""))
}
