#!/usr/bin/env Rscript
# ============================================================================
#  extract_parameters.R -- build the bundled parameter sets from the fitted model objects.
#
#  This is the only script that reads the restricted material (the fitted `sitar` objects,
#  which embed child-level study data). It writes aggregate, child-free outputs only:
#    inst/extdata/params/models/<id>.json   one parameter set per model, full precision
#    inst/extdata/params/models.csv         index of the models
#    inst/extdata/params/extraction_checks.csv  how exactly each parameter set reproduces
#                                           the fitted object (evidence for docs/provenance.md)
#    inst/extdata/data/*.csv                aggregate summary tables
#    tests/testthat/fixtures/reference_curves.csv  fitted mean values from the original objects
#
#  Usage: Rscript data-raw/extract_parameters.R <RESTRICTED_PACKAGE_DIR>
#  where the directory holds Models/, Data/ and Scripts/ of the analysis package.
# ============================================================================
args <- commandArgs(TRUE); SRC <- normalizePath(args[1]); stopifnot(dir.exists(file.path(SRC, "Models")))
suppressPackageStartupMessages({library(sitar); library(nlme); library(jsonlite)})
for (f in list.files("R", full.names = TRUE)) source(f)
options(amanhisitar.extdata = normalizePath("inst/extdata"))
source(file.path(SRC, "Scripts", "_bootstrap_spec.R"))            # spec_of(): recovers x, y, id and control of a stored fit
ms <- read.csv(file.path(SRC, "Data", "model_summary_extended.csv"), stringsAsFactors = FALSE)
an <- read.csv(file.path(SRC, "Data", "analytic_varexp_ci.csv"), stringsAsFactors = FALSE)
bo <- read.csv(file.path(SRC, "Data", "bootstrap_ci_all166.csv"), stringsAsFactors = FALSE)

TOKEN <- list("Pooled cohort" = list(), Bangladesh = list(site = "bangladesh"), Pakistan = list(site = "pakistan"), Tanzania = list(site = "tanzania"),
  Male = list(sex = "male"), Female = list(sex = "female"), SGA = list(sga = "sga"), "not-SGA" = list(sga = "aga"), AGA = list(sga = "aga"),
  Preterm = list(ga = "preterm"), Term = list(ga = "term"), LBW = list(bw = "lbw"), NBW = list(bw = "nbw"), Macrosomia = list(bw = "macrosomia"),
  "No maternal education" = list(medu = "none"), "Maternal education up to 10y" = list(medu = "upto10"), "Maternal education over 10y" = list(medu = "over10"))
label_to_stratum <- function(lab) { tk <- trimws(unlist(strsplit(unlist(strsplit(lab, " x ", fixed = TRUE)), " & ", fixed = TRUE)))
  stopifnot(all(tk %in% names(TOKEN))); do.call(stratum, unlist(unname(TOKEN[tk]), recursive = FALSE)) }
RULE <- c(g2 = "all_flagged", g3 = "excluding_mildest", c4 = "isolated_only")
unlink("inst/extdata/params/models", recursive = TRUE); dir.create("inst/extdata/params/models", recursive = TRUE)
idx <- list(); chk <- list(); ref <- list(); obs <- list()
for (i in seq_len(nrow(ms))) {
  r <- ms[i, ]; f <- file.path(SRC, "Models", r$stratum, r$model); fit <- readRDS(f); so <- spec_of(f, r$stratum); d <- as.data.frame(getData(fit))
  s <- label_to_stratum(r$label); outcome <- if (r$outcome == "len") "length" else "weight"; pma <- d$pmen_age
  # The age axis is identified from the fitted spline itself (never from file names): the stored boundary
  # knots give the range of the fitted x, and the candidate axis that reproduces the stored fitted values wins.
  env <- environment(fit$fitnlme); bd <- get("bounds", env) + fit$xoffset; rg <- diff(bd) / 1.08; xr <- c(bd[1] + 0.04 * rg, bd[2] - 0.04 * rg)
  f0 <- as.numeric(fitted(fit, level = 0)); fx <- fixef(fit); kk <- grep("^s[0-9]+$", names(fx)); best <- NULL
  fb <- if ("b" %in% names(fx)) fx[["b"]] else 0; fc <- if ("c" %in% names(fx)) fx[["c"]] else 0
  for (cand in c("raw", "standardised_log_days", "standardised_log_weeks", "standardised_log_months")) {
    u <- log_axis_unit_days(cand); g <- if (is.na(u)) pma else log(pma / u + 1)
    sc <- diff(range(g)) / diff(xr); ce <- min(g) - xr[1] * sc; x <- (g - ce) / sc
    lp <- fx[["a"]] + as.numeric(splines::ns((x - fit$xoffset - fb) * exp(fc), knots = get("knots", env), Boundary.knots = get("bounds", env)) %*% fx[kk])
    err <- max(abs(lp - f0) / pmax(abs(f0), 1e-12)); if (is.null(best) || err < best$err) best <- list(cand = cand, ce = ce, sc = sc, err = err, x = x)
  }
  ax <- best$cand; cs <- c(best$ce, best$sc)
  if (ax == "raw") { ax <- if (abs(cs[1]) < 1e-6 * cs[2] + 1e-6 && abs(cs[2] - 1) < 1e-6) "days" else if (abs(cs[1]) < 1e-4 && abs(cs[2] - 7) < 1e-5) "weeks" else if (abs(cs[1]) < 1e-4 && abs(cs[2] - DAYS_PER_MONTH) < 1e-4) "months" else "standardised"
    if (ax != "standardised") cs <- c(0, c(days = 1, weeks = 7, months = DAYS_PER_MONTH)[[ax]]) }
  x_bootstrap <- so$x; so$x <- best$x   # x_bootstrap: the axis the October 2026 bootstrap refits assumed for this model
  thr <- if (r$velout == "none") NA_real_ else as.numeric(substr(r$velout, 2, 2)); rule <- if (r$velout == "none") "none" else RULE[[substr(r$velout, 3, 4)]]
  sp <- spec(ax, sum(grepl("^s[0-9]+$", names(fixef(fit)))), r$scale, rule, thr, random = so$random, max_iter = so$ctl$maxIter, tolerance = so$ctl$tolerance)
  sp$age_center <- cs[1]; sp$age_scale <- cs[2]
  m <- as_model(fit, sp, s, outcome, pma, length(unique(so$id)))
  a <- an[an$stratum == r$stratum, ]; b <- bo[bo$stratum == r$stratum, ]
  m$uncertainty <- list(analytic = list(lo = a$ci_lo, hi = a$ci_hi, se_log_ratio = a$se_logratio, method = "cluster-robust delta method on the log variance ratio"),
    bootstrap = if (b$B > 0) list(B = b$B, success = b$k_success, lo = if (b$k_success >= 2) b$boot_lo else NULL, hi = if (b$k_success >= 2) b$boot_hi else NULL,
                                  quality = b$boot_quality, environment = b$boot_env) else list(B = 0, success = 0, quality = "not reproducible"))
  write_model(m, file.path("inst/extdata/params/models", paste0(m$id, ".json")))
  m2 <- load_model(file = file.path("inst/extdata/params/models", paste0(m$id, ".json")))            # check the round trip through JSON
  lp <- linear_predictor(m2, pma)
  vc <- read.csv(file.path(SRC, "Data", "Model_Curves", r$stratum, "velocity_curve.csv")); mc <- read.csv(file.path(SRC, "Data", "Model_Curves", r$stratum, "mean_curve.csv"))
  vnew <- velocity_curve(m2, vc$pma_months * DAYS_PER_MONTH, extrapolate = TRUE); mnew <- mean_curve(m2, mc$pma_months * DAYS_PER_MONTH, extrapolate = TRUE)
  chk[[i]] <- data.frame(id = m$id, axis_identified = ax, axis_label_in_filename = r$timescale, axis_in_paper_table = r$x_axis_actual,
    bootstrap_axis_max_abs_diff_sd = if (length(x_bootstrap) == length(best$x)) max(abs(as.numeric(x_bootstrap) - best$x)) / sd(best$x) else NA_real_, bootstrap_environment = b$boot_env, linear_predictor_max_abs_error = max(abs(lp - f0)),
    linear_predictor_max_rel_error = max(abs(lp - f0) / pmax(abs(f0), 1e-12)), varexp_abs_error = abs(m$fit$varexp_pct - r$varexp_pct),
    paper_mean_curve_max_rel_diff = max(abs(mnew - mc$mean) / abs(mc$mean)), paper_velocity_max_abs_diff = max(abs(vnew - vc$velocity_per_month)),
    paper_velocity_median_abs_diff = median(abs(vnew - vc$velocity_per_month)), velocity_unit = if (outcome == "length") "cm/month" else "g/month")
  q <- unique(as.numeric(quantile(pma, seq(0, 1, length.out = 25), type = 1)))
  ref[[i]] <- data.frame(id = m$id, pma_days = q, mean = vapply(q, function(t) { v <- f0[which(pma == t)[1]]; if (r$scale == "log") exp(v) else v }, 0))
  y <- d[[r$outcome]]; vm <- c("1" = 0, "3" = 3, "6" = 6, "12" = 12, "18" = 18, "24" = 24)[as.character(d$time)]
  o <- do.call(rbind, lapply(split(seq_along(y), vm), function(ix) data.frame(n = length(ix), mean_pma_days = mean(pma[ix]), mean = mean(y[ix]), sd = sd(y[ix]))))
  o <- cbind(stratum = s$key, outcome = outcome, visit_months = as.numeric(rownames(o)), o); obs[[i]] <- o[o$n >= 10, ]
  idx[[i]] <- data.frame(id = m$id, stratum = s$key, label = s$label, outcome = outcome, unit = m$unit, age_axis = ax, df = sp$df, outcome_scale = sp$outcome_scale,
    outlier_threshold_sd = thr, outlier_rule = rule, n_children = m$fit$n_children, n_obs = m$fit$n_obs, varexp_pct = m$fit$varexp_pct, varexp_lo = a$ci_lo, varexp_hi = a$ci_hi,
    residual_sd = m$residual_sd, aic = m$fit$aic, bic = m$fit$bic, iterations = m$fit$iterations, boundary = m$random$boundary)
}
idx <- do.call(rbind, idx); stopifnot(!anyDuplicated(idx$id), nrow(idx) == 166)
write.csv(idx[order(idx$stratum, idx$outcome), ], "inst/extdata/params/models.csv", row.names = FALSE)
write.csv(do.call(rbind, chk), "inst/extdata/params/extraction_checks.csv", row.names = FALSE)
write.csv(do.call(rbind, ref), "tests/testthat/fixtures/reference_curves.csv", row.names = FALSE)
o <- do.call(rbind, obs); rownames(o) <- NULL; write.csv(o, "inst/extdata/data/observed_visit_means.csv", row.names = FALSE)
ck <- do.call(rbind, chk)
# ---- aggregate summary tables (no child-level data) ---------------------------------------------------
cp <- function(from, to) file.copy(file.path(SRC, "Data", from), file.path("inst/extdata/data", to), overwrite = TRUE)
cp("Cohort_Tables/table1_baseline_by_site.csv", "baseline_by_site.csv"); cp("Cohort_Tables/attrition_pct_measured_by_visit_group.csv", "attrition_measured_pct.csv")
cp("Cohort_Tables/complete_vs_incomplete_followup.csv", "complete_vs_incomplete_followup.csv"); cp("Cohort_Tables/zscore_trajectories.csv", "zscores_by_group.csv")
cp("Cohort_Tables/zscore_overall_by_visit.csv", "zscores_overall.csv")
sens <- read.csv(file.path(SRC, "Data", "Sensitivity", "sensitivity_pooled.csv")); names(sens)[names(sens) %in% c("m1", "m3", "m6", "m12", "m18", "m24")] <- paste0("mean_month_", c(0, 3, 6, 12, 18, 24))
sens$outcome <- ifelse(sens$outcome == "len", "length", "weight"); sens$analysis <- c(A_main_all = "all_children", B_velout_lim3_ge3 = "outlier_trimmed_3sd_excluding_mildest")[sens$analysis]
write.csv(sens, "inst/extdata/data/sensitivity_pooled.csv", row.names = FALSE)
lrt <- list(); fe <- list()
for (oc in c("len", "wt")) { prev <- NULL
  for (mk in c("M0", "M1", "M2")) { cm <- readRDS(file.path(SRC, "Data", "Covariate_Models", sprintf("%s_%s_v3.rds", oc, mk))); ll <- logLik(cm); k <- attr(ll, "df")
    lrt[[length(lrt) + 1]] <- data.frame(outcome = if (oc == "len") "length" else "weight", model = mk, n_parameters = k, loglik = as.numeric(ll), aic = AIC(cm), bic = BIC(cm),
      lr_chisq = if (is.null(prev)) NA else 2 * (as.numeric(ll) - prev$ll), lr_df = if (is.null(prev)) NA else k - prev$k,
      p_value = if (is.null(prev)) NA else pchisq(2 * (as.numeric(ll) - prev$ll), k - prev$k, lower.tail = FALSE), varexp_pct = as.numeric(varexp(cm)))
    prev <- list(ll = as.numeric(ll), k = k)
    if (mk != "M0") { tt <- summary(cm)$tTable; tt <- tt[!grepl("^s[0-9]+$", rownames(tt)), ]
      fe[[length(fe) + 1]] <- data.frame(outcome = if (oc == "len") "length" else "weight", model = mk, term = rownames(tt), estimate = tt[, "Value"], se = tt[, "Std.Error"], p_value = tt[, "p-value"], row.names = NULL) } } }
write.csv(do.call(rbind, lrt), "inst/extdata/data/covariate_lrt.csv", row.names = FALSE); write.csv(do.call(rbind, fe), "inst/extdata/data/covariate_fixed_effects.csv", row.names = FALSE)
raw <- as.data.frame(haven::read_dta(file.path(SRC, "Data", "Growth_3_Dataset_Dec2024_LongFormat.dta")))
gd <- data.frame(id = as.character(raw$WHOBID), pma_days = raw$pmen_age, length = raw$len, weight = raw$wt); sc <- list()
for (oc in c("weight", "length")) for (thr in GRID_OUTLIER_THRESHOLDS) for (rule in GRID_OUTLIER_RULES) {
  n <- sum(!is.na(gd[[oc]]) & !is.na(gd$pma_days)); k <- sum(screen_outliers(gd, oc, thr, rule))
  sc[[length(sc) + 1]] <- data.frame(outcome = oc, threshold_sd = thr, rule = rule, records = n, flagged = k, flagged_pct = 100 * k / n) }
write.csv(do.call(rbind, sc), "inst/extdata/data/outlier_screening_counts.csv", row.names = FALSE)
# ---- reference values of the paper's main table, computed as in the manuscript (nearest tabulated age) ----
prim <- c(pooled = "Full_Data/%s", bangladesh = "Site_Stratified/%s/SITE_11", pakistan = "Site_Stratified/%s/SITE_17", tanzania = "Site_Stratified/%s/SITE_20", male = "Sex_Stratified/%s/Sex_1",
  female = "Sex_Stratified/%s/Sex_2", sga = "Subgroup_Stratified/%s/A_SGA", aga = "Subgroup_Stratified/%s/A_notSGA", lbw = "Subgroup_Stratified/%s/A_LBW", nbw = "Subgroup_Stratified/%s/A_NBW",
  macrosomia = "Subgroup_Stratified/%s/A_MAC", preterm = "GA_x_SGA_Stratified/%s/B_PT", term = "GA_x_SGA_Stratified/%s/B_TRM")
t2 <- list(); for (k in names(prim)) for (o in c("length", "weight")) { cv <- read.csv(file.path(SRC, "Data", "Model_Curves", sprintf(prim[[k]], if (o == "length") "Len" else "Wt"), "mean_curve.csv"))
  for (a in c(birth = 0, "3m" = 3, "12m" = 12, "24m" = 24)) { tg <- TERM_PMA_DAYS / DAYS_PER_MONTH + a; j <- which.min(abs(cv$pma_months - tg))
    t2[[length(t2) + 1]] <- data.frame(stratum = k, outcome = o, age = names(which(c(birth = 0, "3m" = 3, "12m" = 12, "24m" = 24) == a)), reference = cv$mean[j]) } }
dir.create("inst/extdata/paper", showWarnings = FALSE); write.csv(do.call(rbind, t2), "inst/extdata/paper/table2_reference.csv", row.names = FALSE)
cat(sprintf("models written: %d | strata: %d\n", nrow(idx), length(unique(idx$stratum))))
cat("age axes identified:"); print(table(ck$axis_identified))
cat(sprintf("mean curve vs stored fitted values: max abs error %.3g, max rel error %.3g\n", max(ck$linear_predictor_max_abs_error), max(ck$linear_predictor_max_rel_error)))
cat(sprintf("variance explained vs stored: max abs error %.3g\n", max(ck$varexp_abs_error)))
cat(sprintf("paper mean-curve files: max rel diff %.3g | paper velocity files: max abs diff length %.3g cm/month, weight %.3g g/month\n", max(ck$paper_mean_curve_max_rel_diff),
            max(ck$paper_velocity_max_abs_diff[ck$velocity_unit == "cm/month"]), max(ck$paper_velocity_max_abs_diff[ck$velocity_unit == "g/month"])))
