# strata.R -- what a stratum is, how it is named, and how strata are compared

#' Stratification factors and their levels
#'
#' The order of the factors fixes the order of the parts of a stratum key.
#'
#' @format A named list of character vectors (factor -> allowed levels, lower case).
#' @export
STRATUM_FACTORS <- list(
  site = c("bangladesh", "pakistan", "tanzania"),
  sex  = c("male", "female"),
  ga   = c("preterm", "term"),
  sga  = c("sga", "aga"),
  bw   = c("lbw", "nbw", "macrosomia"),
  medu = c("none", "upto10", "over10")
)

#' Human-readable names of the stratum levels
#'
#' @format A named character vector (level -> label used in tables and legends).
#' @keywords internal
LEVEL_LABELS <- c(
  bangladesh = "Bangladesh", pakistan = "Pakistan", tanzania = "Tanzania",
  male = "Male", female = "Female", preterm = "Preterm", term = "Term",
  sga = "SGA", aga = "AGA", lbw = "Low birth weight", nbw = "Normal birth weight",
  macrosomia = "Macrosomia", none = "No maternal schooling",
  upto10 = "Maternal schooling up to 10 years", over10 = "Maternal schooling over 10 years"
)

#' Definitions of the stratification factors
#'
#' @return A data frame with one row per level: `factor`, `level`, `label`, `definition`
#'   (thresholds in completed weeks of gestation, g of birth weight, or years of schooling).
#' @export
stratum_definitions <- function() {
  def <- c(
    bangladesh = "Sylhet District, Bangladesh", pakistan = "Karachi, Pakistan",
    tanzania = "Pemba Island, Tanzania", male = "Male infant", female = "Female infant",
    preterm = "Gestational age below 37 completed weeks (259 days)",
    term = "Gestational age of 37 completed weeks or more",
    sga = "Birth weight below the 10th centile for gestational age and sex (INTERGROWTH-21st)",
    aga = "Birth weight at or above the 10th centile (INTERGROWTH-21st)",
    lbw = "Birth weight below 2,500 g", nbw = "Birth weight 2,500 to 3,999 g",
    macrosomia = "Birth weight 4,000 g or more", none = "Mother with no formal schooling",
    upto10 = "Mother with up to 10 years of schooling",
    over10 = "Mother with more than 10 years of schooling")
  f <- rep(names(STRATUM_FACTORS), lengths(STRATUM_FACTORS)); l <- unlist(STRATUM_FACTORS, use.names = FALSE)
  data.frame(factor = f, level = l, label = unname(LEVEL_LABELS[l]), definition = unname(def[l]),
             stringsAsFactors = FALSE)
}

#' Define a stratum
#'
#' A stratum is a set of `factor = level` filters. No filters gives the pooled cohort.
#'
#' @param ... Named filters, e.g. `site = "bangladesh", sex = "female"`. Names must be in
#'   [STRATUM_FACTORS]; values are matched case-insensitively.
#' @return An object of class `sitar_stratum`: a list with `filters` (named character
#'   vector, in canonical factor order), `key` (e.g. `"bangladesh-female"`, or `"pooled"`)
#'   and `label` (e.g. `"Bangladesh, Female"`).
#' @examples
#' stratum()
#' stratum(site = "Tanzania", sga = "SGA")
#' @export
stratum <- function(...) {
  f <- list(...)
  if (length(f) == 1 && is.null(names(f)) && inherits(f[[1]], "sitar_stratum")) return(f[[1]])
  if (length(f) && (is.null(names(f)) || any(!nzchar(names(f))))) stop("stratum filters must be named, e.g. stratum(site = \"pakistan\")")
  bad <- setdiff(names(f), names(STRATUM_FACTORS))
  if (length(bad)) stop("unknown stratum factor(s): ", paste(bad, collapse = ", "), ". Use one of: ", paste(names(STRATUM_FACTORS), collapse = ", "))
  f <- vapply(f, function(v) tolower(as.character(v)), "")
  for (k in names(f)) if (!f[[k]] %in% STRATUM_FACTORS[[k]])
    stop("unknown level '", f[[k]], "' for factor '", k, "'. Use one of: ", paste(STRATUM_FACTORS[[k]], collapse = ", "))
  f <- f[intersect(names(STRATUM_FACTORS), names(f))]
  structure(list(filters = f, key = if (length(f)) paste(f, collapse = "-") else "pooled",
                 label = if (length(f)) paste(LEVEL_LABELS[f], collapse = ", ") else "Pooled cohort"),
            class = "sitar_stratum")
}

#' Turn a stratum key back into a stratum
#'
#' @param key A stratum key such as `"pakistan-male-sga"` or `"pooled"`. A `sitar_stratum`
#'   is returned unchanged.
#' @return A `sitar_stratum` (see [stratum()]).
#' @export
as_stratum <- function(key) {
  if (inherits(key, "sitar_stratum")) return(key)
  key <- tolower(trimws(key))
  if (key %in% c("pooled", "all", "")) return(stratum())
  parts <- strsplit(key, "-", fixed = TRUE)[[1]]
  lev2fac <- stats::setNames(rep(names(STRATUM_FACTORS), lengths(STRATUM_FACTORS)), unlist(STRATUM_FACTORS))
  if (any(!parts %in% names(lev2fac))) stop("cannot read stratum key '", key, "'. See strata() for valid keys.")
  do.call(stratum, as.list(stats::setNames(parts, lev2fac[parts])))
}

#' @export
print.sitar_stratum <- function(x, ...) {
  cat("<stratum ", x$key, "> ", x$label, "\n", sep = ""); invisible(x)
}

#' List the modelled strata
#'
#' @param outcome Optional outcome (`"length"` or `"weight"`) to restrict to.
#' @return A data frame with one row per stratum: `stratum` (key), `label`, one column per
#'   stratification factor, `n_factors`, and the number of children in the length and
#'   weight models (`n_children_length`, `n_children_weight`).
#' @export
strata <- function(outcome = NULL) {
  idx <- model_index()
  if (!is.null(outcome)) idx <- idx[idx$outcome == match_outcome(outcome), ]
  keys <- unique(idx$stratum)
  out <- do.call(rbind, lapply(keys, function(k) {
    s <- as_stratum(k); f <- as.list(stats::setNames(rep(NA_character_, length(STRATUM_FACTORS)), names(STRATUM_FACTORS)))
    f[names(s$filters)] <- s$filters
    n <- function(o) { v <- idx$n_children[idx$stratum == k & idx$outcome == o]; if (length(v)) v else NA_integer_ }
    data.frame(stratum = k, label = s$label, f, n_factors = length(s$filters),
               n_children_length = n("length"), n_children_weight = n("weight"), stringsAsFactors = FALSE)
  }))
  out[order(out$n_factors, out$stratum), , drop = FALSE]
}

#' Strata that differ only in one factor
#'
#' Builds the set of strata needed for a comparison: every modelled level of `factor`,
#' within the sub-population fixed by `within`.
#'
#' @param factor The factor to compare across (one of the names of [STRATUM_FACTORS]).
#' @param within Named list of filters held fixed, e.g. `list(site = "pakistan")`.
#' @param reference If `TRUE`, the stratum defined by `within` alone (the pooled cohort when
#'   `within` is empty) is added first as a reference curve.
#' @return A character vector of stratum keys that have fitted models.
#' @examples
#' compare_by("sex")
#' compare_by("sga", within = list(site = "tanzania"), reference = FALSE)
#' @export
compare_by <- function(factor, within = list(), reference = TRUE) {
  stopifnot(factor %in% names(STRATUM_FACTORS))
  have <- unique(model_index()$stratum)
  keys <- vapply(STRATUM_FACTORS[[factor]], function(l) do.call(stratum, c(within, stats::setNames(list(l), factor)))$key, "")
  if (reference) keys <- c(do.call(stratum, within)$key, keys)
  unname(keys[keys %in% have])
}

#' Rows of a data set that belong to a stratum
#'
#' @param data A data frame with one column per stratification factor used by `stratum`
#'   (see [validate_growth_data()]).
#' @param stratum A stratum or stratum key.
#' @return A logical vector, one element per row of `data`.
#' @export
in_stratum <- function(data, stratum) {
  s <- as_stratum(stratum); keep <- rep(TRUE, nrow(data))
  for (k in names(s$filters)) {
    if (!k %in% names(data)) stop("data has no column '", k, "' needed for stratum '", s$key, "'")
    keep <- keep & !is.na(data[[k]]) & tolower(as.character(data[[k]])) == s$filters[[k]]
  }
  keep
}
