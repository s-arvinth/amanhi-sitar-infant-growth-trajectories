# paper.R -- the paper's tables and figures, rebuilt from the bundled parameters
# (kept apart from the general-purpose code: nothing outside this file depends on it)

#' Strata of the paper's main model table
#'
#' @format Character vector of stratum keys: the pooled cohort and the 12 primary
#'   single-factor strata (Table 2 of the paper).
#' @export
PAPER_PRIMARY_STRATA <- c("pooled", "bangladesh", "pakistan", "tanzania", "male", "female", "sga", "aga", "lbw", "nbw", "macrosomia", "preterm", "term")

#' Table 2 of the paper
#'
#' @param strata Stratum keys to tabulate (default: [PAPER_PRIMARY_STRATA]).
#' @return A data frame with one row per stratum and outcome: sample size, specification,
#'   percentage of variance explained with its analytic 95% interval, residual SD,
#'   random-effect SDs (size in cm, g or log units; timing in days; intensity
#'   dimensionless), and fitted means (cm or g) at PMA equivalent to birth, 3, 12 and 24
#'   months after a term birth.
#' @export
paper_table2 <- function(strata = PAPER_PRIMARY_STRATA) {
  do.call(rbind, lapply(c("length", "weight"), function(o) do.call(rbind, lapply(strata, function(k) {
    m <- load_model(k, o); re <- random_effects_summary(m); mu <- mean_curve(m, TERM_PMA_DAYS + c(0, 3, 12, 24) * DAYS_PER_MONTH)
    data.frame(stratum = k, label = m$stratum$label, outcome = o, n_children = m$fit$n_children, n_obs = m$fit$n_obs, age_axis = m$spec$age_axis, df = m$spec$df,
               outcome_scale = m$spec$outcome_scale, outlier_rule = m$spec$outlier_rule, outlier_threshold_sd = m$spec$outlier_threshold_sd,
               varexp_pct = m$fit$varexp_pct, varexp_lo = m$uncertainty$analytic$lo, varexp_hi = m$uncertainty$analytic$hi, residual_sd = m$residual_sd,
               sd_size = re$sd_size, sd_timing_days = re$sd_timing_days, sd_intensity = re$sd_intensity, boundary = re$boundary,
               mean_birth = mu[1], mean_3m = mu[2], mean_12m = mu[3], mean_24m = mu[4], stringsAsFactors = FALSE) }))))
}

#' Inventory of all fitted models with their intervals (Tables S6 and S10)
#'
#' @return A data frame with one row per model: the columns of [model_index()], the
#'   random-effect summary of [random_effects_summary()] and the intervals of
#'   [varexp_ci()].
#' @export
paper_inventory <- function() {
  idx <- model_index()
  ex <- do.call(rbind, lapply(seq_len(nrow(idx)), function(i) { m <- load_model(idx$stratum[i], idx$outcome[i]); cbind(random_effects_summary(m)[, 1:6], varexp_ci(m)[, -1]) }))
  cbind(idx, ex)
}

#' Write the paper's tables
#'
#' @param dir Output folder.
#' @return The paths of the CSV files written, invisibly.
#' @export
paper_tables <- function(dir = "outputs/paper/tables") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tabs <- list(table1_cohort_by_site = summary_table("baseline_by_site"), table2_primary_models = paper_table2(), table3_site_interaction_tests = summary_table("covariate_lrt"),
               tableS2_measured_pct_by_visit = summary_table("attrition_measured_pct"), tableS3_complete_vs_incomplete = summary_table("complete_vs_incomplete_followup"),
               tableS4_outlier_screening = summary_table("outlier_screening_counts"), tableS6_S10_model_inventory = paper_inventory(), tableS7_sensitivity = summary_table("sensitivity_pooled"),
               tableS8_zscores_by_group = summary_table("zscores_by_group"), tableS9_covariate_fixed_effects = summary_table("covariate_fixed_effects"))
  files <- vapply(names(tabs), function(n) { f <- file.path(dir, paste0(n, ".csv")); utils::write.csv(tabs[[n]], f, row.names = FALSE); f }, "")
  invisible(files)
}

#' Panel of mean z-scores by scheduled visit
#'
#' @param z Rows of the `zscores_by_group` table for one grouping factor.
#' @param which `"WAZ"` or `"HAZ"`.
#' @param levels The two group names, reference group first.
#' @param scale Line-width scale of the panel.
#' @return Nothing; draws on the current device. Bars are 95% confidence intervals
#'   (z-score units).
#' @keywords internal
draw_zscore_panel <- function(z, which, levels, scale) {
  se <- z[[paste0(which, "_se")]]; x <- ifelse(z$time == 1, 0, z$time)
  graphics::par(cex.axis = 1.05, cex.lab = 1.2, tcl = 0.35, mgp = c(2.7, 0.45, 0), las = 1, lwd = scale)
  graphics::plot(NA, xlim = c(-0.8, 25), ylim = range(c(z[[which]] - 2 * se, z[[which]] + 2 * se, 0)), xaxt = "n", xaxs = "i",
                 xlab = "Scheduled visit (months after birth)", ylab = if (which == "WAZ") "Weight-for-age z-score" else "Length-for-age z-score")
  graphics::axis(1, at = VISIT_MONTHS, labels = c("Birth", VISIT_MONTHS[-1])); graphics::grid(nx = NA, ny = NULL, col = STYLE$grid_colour, lty = 1, lwd = 0.6 * scale)
  graphics::abline(v = VISIT_MONTHS, col = "grey85", lwd = 0.6 * scale); graphics::abline(h = 0, lty = 2, col = "grey40", lwd = scale); graphics::abline(h = -2, lty = 3, col = "grey40", lwd = scale)
  for (i in 1:2) { g <- z[z$grp == levels[i], ]; g <- g[order(g$time), ]; gx <- ifelse(g$time == 1, 0, g$time); e <- g[[paste0(which, "_se")]]
    graphics::arrows(gx, g[[which]] - 1.96 * e, gx, g[[which]] + 1.96 * e, angle = 90, code = 3, length = 0.04 * scale, col = STYLE$palette[i], lwd = 1.4 * scale)
    graphics::lines(gx, g[[which]], col = STYLE$palette[i], lwd = 3 * scale); graphics::points(gx, g[[which]], pch = 19, col = STYLE$palette[i], cex = 1.1) }
  graphics::box(lwd = scale)
  graphics::legend("topright", sprintf("%s (n = %s)", levels, format(vapply(levels, function(l) max(z$n[z$grp == l]), 0), big.mark = ",")), col = STYLE$palette[1:2], lwd = 3 * scale, pch = 19, bty = "n", cex = 0.95, inset = c(0.02, 0.02))
}

#' Draw the paper's figures
#'
#' Rebuilds the curve figures of the paper and its supplement from the bundled
#' parameters, with the same drawing code as [plot_comparison()]. The individual-
#' trajectory rows of Figure 3 and the flow diagrams (Figures 1, 2 and S1) need the
#' restricted study data or are drawn separately, and are not produced here.
#'
#' @param dir Output folder.
#' @param transparent No background.
#' @return The paths of the PNG files written, invisibly.
#' @export
paper_figures <- function(dir = "outputs/paper/figures", transparent = FALSE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE); xl <- "Postmenstrual age (months)"; f <- function(n) file.path(dir, paste0(n, ".png"))
  cell <- function(keys, o, what) { ms <- load_models(keys, o); function(sc) draw_panel(panel_curves(ms, what), xl, axis_title(o, what), if (what == "mean") "bottomright" else "topright", sc) }
  out <- c()
  pooled <- lapply(c("mean", "velocity"), function(w) lapply(c("length", "weight"), function(o) { m <- list(load_model("pooled", o)); cu <- panel_curves(m, w, if (w == "mean") "Fitted mean curve" else "Fitted mean velocity")
    cu[[1]]$colour <- if (w == "mean") "#B71C1C" else "#1B5E20"; function(sc) draw_panel(cu, xl, axis_title(o, w), if (w == "mean") "bottomright" else "topright", sc) }))
  out["fig3"] <- grid_figure(pooled, c("Length", "Weight"), c("Fitted mean curve", "Fitted mean velocity curve"), f("Fig3_pooled_mean_velocity"), 5.6, transparent)
  two <- list(Fig4_site = compare_by("site"), Fig5_sex = compare_by("sex"), FigS2_birth_phenotypes = c("preterm-sga", "preterm-aga", "term-sga", "term-aga"),
              FigS3_maternal_education = compare_by("medu"), FigS4_site_by_sex = as.vector(t(outer(STRATUM_FACTORS$site, STRATUM_FACTORS$sex, paste, sep = "-"))),
              FigS5_site_by_sga = as.vector(t(outer(STRATUM_FACTORS$site, c("aga", "sga"), paste, sep = "-"))))
  for (n in names(two)) out[n] <- plot_comparison(two[[n]], file = f(n), transparent = transparent)
  cmp <- list(compare_by("sga"), compare_by("bw"), compare_by("ga")); ct <- c("SGA status", "Birth-weight category", "Gestational age")
  for (o in c("length", "weight")) { n <- if (o == "length") "Fig6_length_by_birth_characteristics" else "Fig7_weight_by_birth_characteristics"
    out[n] <- grid_figure(lapply(c("mean", "velocity"), function(w) lapply(cmp, cell, o = o, what = w)), ct, c("Fitted mean curve", "Fitted mean velocity curve"), f(n), 6.5, transparent) }
  sx <- list(c("male-sga", "male-aga", "female-sga", "female-aga"), c("male-preterm", "male-term", "female-preterm", "female-term"))
  out["figS6"] <- grid_figure(lapply(c("length", "weight"), function(o) lapply(sx, cell, o = o, what = "mean")), c("Sex and SGA status", "Sex and gestational age"), c("Length", "Weight"), f("FigS6_sex_by_factor"), 6.5, transparent)
  z <- summary_table("zscores_by_group"); zf <- list(list("SGA status", c("AGA", "SGA")), list("Gestational age", c("Term", "Preterm")), list("Birth weight", c("NBW", "LBW")))
  out["figS7"] <- grid_figure(lapply(c("WAZ", "HAZ"), function(w) lapply(zf, function(k) function(sc) draw_zscore_panel(z[z$factor == k[[1]], ], w, k[[2]], sc))),
                              vapply(zf, function(k) k[[1]], ""), c("Weight-for-age z-score", "Length-for-age z-score"), f("FigS7_zscores"), 6.5, transparent)
  invisible(out)
}

#' Check the bundled parameters against the paper's reference values
#'
#' Recomputes the fitted means of the paper's main table and compares them with the
#' values computed from the original fitted objects.
#'
#' @param tolerance_pct Largest acceptable difference, in percent of the reference value.
#' @return A data frame with `stratum`, `outcome`, `age` (`birth`, `3m`, `12m`, `24m`),
#'   `reference` and `rebuilt` (cm or g), `diff_pct`, `ok` and `known_issue` (rows explained
#'   in `KNOWN_ISSUES.md`). Stops if any other row fails.
#' @export
paper_check <- function(tolerance_pct = 0.5) {
  ref <- utils::read.csv(extdata_path("paper", "table2_reference.csv"), stringsAsFactors = FALSE); t2 <- paper_table2()
  long <- do.call(rbind, lapply(c("birth", "3m", "12m", "24m"), function(a) data.frame(stratum = t2$stratum, outcome = t2$outcome, age = a, rebuilt = t2[[paste0("mean_", a)]])))
  out <- merge(ref, long, by = c("stratum", "outcome", "age")); out$diff_pct <- 100 * (out$rebuilt - out$reference) / out$reference; out$ok <- abs(out$diff_pct) <= tolerance_pct
  # KNOWN_ISSUES.md #3: the manuscript read each value at the nearest age present in the data; preterm strata
  # have no records near a PMA of 280 days, so their "birth" entries in the paper are from a different age
  out$known_issue <- out$stratum == "preterm" & out$age == "birth"
  if (any(!out$ok & !out$known_issue)) stop(sum(!out$ok & !out$known_issue), " value(s) differ from the paper's reference by more than ", tolerance_pct, "%")
  out
}
