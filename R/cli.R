# cli.R -- the `amanhisitar` command line

#' Parse command-line arguments
#'
#' @param args Character vector of arguments after the command name.
#' @return A list with `positional` (character vector) and `options` (named list; an
#'   option given without a value is `TRUE`, repeated values are kept as a vector).
#' @keywords internal
parse_cli <- function(args) {
  pos <- character(0); opt <- list(); cur <- NULL
  for (a in args) {
    if (grepl("^--", a)) { cur <- sub("^--", "", a); opt[[cur]] <- TRUE }
    else if (!is.null(cur)) opt[[cur]] <- if (isTRUE(opt[[cur]])) a else c(opt[[cur]], a)
    else pos <- c(pos, a)
  }
  list(positional = pos, options = opt)
}

#' Help text of the command line
#' @return A character string.
#' @keywords internal
cli_help <- function() paste(
  "amanhisitar <command> [arguments]", "",
  "  strata [--outcome length|weight]         list the modelled strata (alias: units)",
  "  params <stratum> <outcome>               fitted parameters of one model, with meanings and units",
  "  fit <stratum> <outcome> [--plot f.png]   fitted mean curve against the observed visit means",
  "  run <stratum...> [--outcome o] [--by factor] [--within f=level ...] [--set p=value ...]",
  "      [--ages 0 3 6 12 18 24] [--plot f.png] [--out f.csv]",
  "                                           mean and velocity curves of one or more strata",
  "  grid <data.csv> <outcome> [--stratum s] [--axes ...] [--df ...] [--scales ...] [--no-trim]",
  "      [--workers n] [--out f.csv]          fit the candidate grid to your own data",
  "  simulate <stratum> <outcome> [--n 500] --out f.csv   simulate a cohort from a fitted model",
  "  paper tables|figures|check|all [--dir d] reproduce the paper's tables and figures",
  "", "Strata are keys such as pooled, tanzania, pakistan-female, male-term-sga (see `amanhisitar strata`).", sep = "\n")

#' Run the command line
#'
#' Entry point of the `amanhisitar` script (`inst/bin/amanhisitar`).
#'
#' @param args Command-line arguments (default: those of the current R process).
#' @return Invisibly, the object printed by the command (a data frame or file paths).
#' @export
cli_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) || args[1] %in% c("help", "--help", "-h")) { cat(cli_help(), "\n"); return(invisible(NULL)) }
  cmd <- args[1]; a <- parse_cli(args[-1]); p <- a$positional; o <- a$options
  show <- function(d, digits = 5) { print(d, row.names = FALSE, digits = digits); invisible(d) }
  num <- function(x) as.numeric(x)
  switch(cmd,
    strata = , units = show(strata(o[["outcome"]])[, c("stratum", "label", "n_children_length", "n_children_weight")]),
    params = { m <- load_model(p[1], p[2]); print(m); cat("\n"); show(params_table(m), 8) },
    fit = { m <- load_model(p[1], p[2]); print(m); cat("\n"); d <- show(fit_check(m)); if (!is.null(o[["plot"]])) cat("figure:", plot_fit(m, o[["plot"]]), "\n"); invisible(d) },
    run = {
      keys <- if (length(p)) p else "pooled"
      if (!is.null(o[["by"]])) { w <- if (is.null(o[["within"]])) list() else { kv <- strsplit(o[["within"]], "="); stats::setNames(lapply(kv, `[`, 2), vapply(kv, `[`, "", 1)) }; keys <- compare_by(o[["by"]], w) }
      ch <- if (is.null(o[["set"]])) NULL else { kv <- strsplit(o[["set"]], "="); stats::setNames(lapply(kv, function(k) as.numeric(k[2])), vapply(kv, `[`, "", 1)) }
      pr <- project(keys, if (is.null(o[["outcome"]])) c("length", "weight") else o[["outcome"]], changes = ch)
      s <- summary(pr, if (is.null(o[["ages"]])) VISIT_MONTHS else num(o[["ages"]])); show(s[, !names(s) %in% c("label", "unit")])
      if (!is.null(o[["plot"]])) cat("figure:", plot(pr, o[["plot"]]), "\n")
      if (!is.null(o[["out"]])) { utils::write.csv(pr$table, o[["out"]], row.names = FALSE); cat("curves:", o[["out"]], "\n") }
      invisible(s) },
    grid = {
      d <- utils::read.csv(p[1], stringsAsFactors = FALSE)
      g <- candidate_grid(age_axes = if (is.null(o[["axes"]])) GRID_AGE_AXES else o[["axes"]], df = if (is.null(o[["df"]])) GRID_DF else as.integer(o[["df"]]),
                          outcome_scales = if (is.null(o[["scales"]])) GRID_OUTCOME_SCALES else o[["scales"]], outlier_rules = if (isTRUE(o[["no-trim"]])) character(0) else GRID_OUTLIER_RULES)
      gf <- fit_grid(d, p[2], if (is.null(o[["stratum"]])) "pooled" else o[["stratum"]], g, workers = if (is.null(o[["workers"]])) max(1L, parallel::detectCores() - 1L) else as.integer(o[["workers"]]))
      print(gf); r <- rank_candidates(gf); show(utils::head(r[, c("spec", "status", "varexp_pct", "bic", "birth_value", "monotone", "plausible", "boundary")], 15))
      if (!is.null(o[["out"]])) { utils::write.csv(r, o[["out"]], row.names = FALSE); cat("candidates:", o[["out"]], "\n") }
      invisible(r) },
    simulate = { d <- simulate_cohort(load_model(p[1], p[2]), n_children = if (is.null(o[["n"]])) 500 else as.integer(o[["n"]])); utils::write.csv(d, o[["out"]], row.names = FALSE); cat("simulated cohort:", o[["out"]], "\n"); invisible(d) },
    paper = {
      dir <- if (is.null(o[["dir"]])) "outputs/paper" else o[["dir"]]; what <- if (length(p)) p[1] else "all"
      if (what %in% c("check", "all")) { ck <- paper_check(); cat(sprintf("paper check: %d values agree within %.2f%% (%d documented exception(s), see KNOWN_ISSUES.md)\n", sum(!ck$known_issue), max(abs(ck$diff_pct[!ck$known_issue])), sum(ck$known_issue))) }
      if (what %in% c("tables", "all")) cat("tables:", paste(basename(paper_tables(file.path(dir, "tables"))), collapse = ", "), "\n")
      if (what %in% c("figures", "all")) cat("figures:", paste(basename(paper_figures(file.path(dir, "figures"))), collapse = ", "), "\n")
      invisible(dir) },
    stop("unknown command '", cmd, "'.\n", cli_help()))
}
