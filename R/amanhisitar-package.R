#' amanhisitar: SITAR growth-curve models of the AMANHI-ACT cohorts
#'
#' Fitted SITAR models of infant length and weight from birth to 24 months for the pooled
#' AMANHI-ACT cohort and 82 strata, with tools to evaluate, compare, simulate, refit and
#' plot them. Start with [project()], [load_model()] and [strata()].
#'
#' Conventions used throughout the package:
#' * age is **post-menstrual age (PMA) in days** (gestational age at birth plus postnatal
#'   age) unless an argument name says otherwise;
#' * length is in **cm**, weight in **g**, velocity in **cm/month** or **g/month**
#'   (one month = 30.4375 days);
#' * a term birth is 280 days PMA ([TERM_PMA_DAYS]).
#'
#' @keywords internal
"_PACKAGE"

#' Days in one month used for every age and velocity conversion
#'
#' @format A number, in days per month (365.25 / 12).
#' @export
DAYS_PER_MONTH <- 30.4375

#' Post-menstrual age of a term birth
#'
#' @format A number, in days (40 completed weeks).
#' @export
TERM_PMA_DAYS <- 280

#' Outcomes modelled, with their units
#'
#' @format A named character vector: outcome name -> unit of measurement.
#' @export
OUTCOME_UNITS <- c(length = "cm", weight = "g")

#' Postnatal ages of the scheduled study visits
#'
#' @format A numeric vector, in months after birth.
#' @export
VISIT_MONTHS <- c(0, 3, 6, 12, 18, 24)

# column names used inside sitar::sitar() and sitar::velout() calls
utils::globalVariables(c("x", "y", "yy", "id"))
