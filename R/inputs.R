# inputs.R -- growth data in the shape the package expects, and synthetic cohorts

#' Check a growth data set
#'
#' The package works on long-format data: one row per child and measurement occasion.
#'
#' @param data A data frame with columns `id` (child identifier), `pma_days`
#'   (post-menstrual age at measurement, in days) and at least one of `length` (cm) and
#'   `weight` (g). Optional stratification columns named as in [STRATUM_FACTORS] (`site`,
#'   `sex`, `ga`, `sga`, `bw`, `medu`) with the levels listed there.
#' @param outcome Outcome that must be present (`"length"` or `"weight"`), or `NULL` to
#'   require at least one.
#' @return `data`, invisibly, with `id` as character. Stops with a message describing the
#'   first problem found.
#' @export
validate_growth_data <- function(data, outcome = NULL) {
  if (!is.data.frame(data)) stop("data must be a data frame")
  need <- c("id", "pma_days", if (is.null(outcome)) NULL else match_outcome(outcome))
  miss <- setdiff(need, names(data)); if (length(miss)) stop("data is missing column(s): ", paste(miss, collapse = ", "))
  if (is.null(outcome) && !any(names(OUTCOME_UNITS) %in% names(data))) stop("data needs a 'length' (cm) or 'weight' (g) column")
  if (!is.numeric(data$pma_days) || any(data$pma_days <= 0, na.rm = TRUE)) stop("pma_days must be positive numbers (days)")
  for (k in intersect(names(STRATUM_FACTORS), names(data))) {
    bad <- setdiff(unique(tolower(stats::na.omit(as.character(data[[k]])))), STRATUM_FACTORS[[k]])
    if (length(bad)) stop("column '", k, "' has unknown level(s): ", paste(bad, collapse = ", "))
  }
  data$id <- as.character(data$id); invisible(data)
}

#' Reproducible seed from a description
#'
#' Seeds are derived from *what* is being simulated or resampled (model id, purpose,
#' replicate number), never from its position in a loop, so adding or reordering runs does
#' not change any result.
#'
#' @param ... Values that identify the run (coerced to character and joined).
#' @return An integer seed in the range 1 to 2^31 - 1.
#' @export
seed_for <- function(...) {
  h <- digest::digest(paste(..., sep = "|"), algo = "xxhash32", serialize = FALSE)
  as.integer(strtoi(substr(h, 1, 7), 16L) %% 2147483646L) + 1L
}

#' Simulate a cohort from a fitted model
#'
#' Draws children from the fitted random-effect distribution, evaluates each child's SITAR
#' curve at the scheduled visits and adds residual error. The result has the shape of real
#' data, so every fitting and plotting function can be tried without access to the
#' restricted study data. Simulated children are not study participants.
#'
#' @param model A `sitar_model`.
#' @param n_children Number of children to simulate.
#' @param visit_months Postnatal ages of the visits, in months after birth.
#' @param ga_days_mean,ga_days_sd Mean and SD of gestational age at birth, in days.
#' @param visit_jitter_days SD of the day-to-day scatter of visit timing, in days.
#' @param seed Random seed. Default: derived from the model id and `n_children`.
#' @return A data frame with `id`, `visit_months`, `pma_days`, and the outcome column
#'   (`length` in cm or `weight` in g), plus the stratum's filter columns.
#' @export
simulate_cohort <- function(model, n_children = 500, visit_months = VISIT_MONTHS, ga_days_mean = 274, ga_days_sd = 12,
                            visit_jitter_days = 6, seed = seed_for(model$id, "simulate", n_children)) {
  set.seed(seed)
  S <- random_covariance(model); e <- eigen(S, symmetric = TRUE); e$values[e$values < 0] <- 0
  re <- matrix(stats::rnorm(3 * n_children), n_children, 3) %*% (t(e$vectors) * sqrt(e$values))
  ga <- pmin(pmax(stats::rnorm(n_children, ga_days_mean, ga_days_sd), 190), 300)
  out <- do.call(rbind, lapply(seq_len(n_children), function(i) {
    age <- visit_months * DAYS_PER_MONTH + abs(stats::rnorm(length(visit_months), 0, visit_jitter_days)) * c(0.2, rep(1, length(visit_months) - 1))
    pma <- ga[i] + age
    eta <- linear_predictor(model, pma, re[i, 1], re[i, 2], re[i, 3]) + stats::rnorm(length(pma), 0, model$residual_sd)
    data.frame(id = sprintf("sim%05d", i), visit_months = visit_months, pma_days = pma,
               y = if (identical(model$spec$outcome_scale, "log")) exp(eta) else eta)
  }))
  names(out)[names(out) == "y"] <- model$outcome
  for (k in names(model$stratum$filters)) out[[k]] <- model$stratum$filters[[k]]
  out
}
