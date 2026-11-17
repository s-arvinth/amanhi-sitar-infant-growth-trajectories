# observed.R -- aggregate summaries of the study data bundled with the package

#' Observed mean length or weight at the scheduled visits
#'
#' Aggregate summaries of the records each published model was fitted to. No child-level
#' data are included, and cells with fewer than 10 children are suppressed.
#'
#' @param stratum A stratum or stratum key; `NULL` for all strata.
#' @param outcome `"length"` or `"weight"`; `NULL` for both.
#' @return A data frame with `stratum`, `outcome`, `visit_months` (scheduled postnatal age,
#'   months), `n` (children measured), `mean_pma_days` (mean PMA at measurement, days),
#'   `mean` and `sd` (cm or g).
#' @export
observed_means <- function(stratum = NULL, outcome = NULL) {
  f <- extdata_path("data", "observed_visit_means.csv"); if (!file.exists(f)) return(NULL)
  o <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (!is.null(stratum)) o <- o[o$stratum == as_stratum(stratum)$key, ]
  if (!is.null(outcome)) o <- o[o$outcome == match_outcome(outcome), ]
  rownames(o) <- NULL; o
}

#' Names of the bundled summary tables
#'
#' @return A character vector of table names accepted by [summary_table()].
#' @export
summary_tables <- function() sub("\\.csv$", "", setdiff(list.files(extdata_path("data"), pattern = "\\.csv$"), "observed_visit_means.csv"))

#' A bundled summary table
#'
#' Cohort characteristics, attrition, z-scores, outlier-screening counts, sensitivity
#' analyses and covariate-model results, as aggregate tables. See
#' `inst/extdata/data/README.md` for the content and units of each table.
#'
#' @param name One of [summary_tables()].
#' @return A data frame.
#' @export
summary_table <- function(name) {
  f <- extdata_path("data", paste0(name, ".csv"))
  if (!file.exists(f)) stop("no table '", name, "'. Available: ", paste(summary_tables(), collapse = ", "))
  utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Compare a fitted mean curve with the observed visit means
#'
#' @param model A `sitar_model`.
#' @return A data frame with one row per scheduled visit: `visit_months`, `n`,
#'   `mean_pma_days`, `observed` and `fitted` (cm or g), `difference` (fitted minus
#'   observed) and `difference_pct`.
#' @export
fit_check <- function(model) {
  o <- observed_means(model$stratum$key, model$outcome)
  if (is.null(o) || !nrow(o)) stop("no observed visit means are bundled for ", model$id)
  fit <- mean_curve(model, o$mean_pma_days, extrapolate = TRUE)
  data.frame(visit_months = o$visit_months, n = o$n, mean_pma_days = o$mean_pma_days, observed = o$mean, fitted = fit,
             difference = fit - o$mean, difference_pct = 100 * (fit - o$mean) / o$mean)
}
