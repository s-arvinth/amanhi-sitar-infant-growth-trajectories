# figures.R -- one figure style, one device, shared by user plots and the paper's figures

#' Figure style constants
#'
#' Colours, line widths and sizes used by every figure. The palette is the Okabe-Ito
#' colour-blind-safe set; the reference (pooled) curve is dark grey.
#'
#' @format A list: `palette` and `reference_colour` (hex colours), `grid_colour`,
#'   `header_fill`, `panel_in` (width and height of a panel at full size, inches),
#'   `lwd_curve` (line width at full size), `font` (font family name), `dpi`.
#' @export
STYLE <- list(
  palette = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#8B4513", "#111111"),
  reference_colour = "#555555", grid_colour = "grey70", header_fill = "#D1D1D1",
  panel_in = c(4.6, 3.68), lwd_curve = 3.2, font = "TeX Gyre Heros", dpi = 300)

#' Register the bundled fonts
#'
#' Makes the bundled TeX Gyre Heros (a Helvetica clone) available to the graphics device,
#' so figures look the same on every machine.
#'
#' @return The font family name, invisibly.
#' @keywords internal
register_fonts <- function() {
  if (!STYLE$font %in% systemfonts::registry_fonts()$family) {
    f <- function(x) system.file("fonts", paste0("texgyreheros-", x, ".otf"), package = "amanhisitar")
    if (nzchar(f("regular"))) systemfonts::register_font(STYLE$font, plain = f("regular"), bold = f("bold"), italic = f("italic"), bolditalic = f("bolditalic"))
  }
  invisible(STYLE$font)
}

#' Open the figure device
#'
#' All figures are drawn with one device, `ragg::agg_png()`, at 300 dpi with the bundled
#' font.
#'
#' @param file Output PNG file.
#' @param width_in,height_in Figure size, in inches.
#' @param transparent If `TRUE`, the figure has no background.
#' @return Nothing; call `grDevices::dev.off()` when done.
#' @keywords internal
open_device <- function(file, width_in, height_in, transparent = FALSE) {
  register_fonts(); dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ragg::agg_png(file, width = width_in, height = height_in, units = "in", res = STYLE$dpi, background = if (transparent) NA else "white")
  graphics::par(family = STYLE$font)
}

#' Legend label of a stratum within a comparison
#'
#' @param keys Stratum keys being compared.
#' @return Labels with the filters shared by all strata removed (the pooled cohort is
#'   labelled "Full cohort").
#' @keywords internal
comparison_labels <- function(keys) {
  lab <- c(LEVEL_LABELS, none = "No formal education", upto10 = "Up to 10 years schooling", over10 = "Over 10 years schooling")
  lab <- lab[!duplicated(names(lab), fromLast = TRUE)]
  fl <- lapply(keys, function(k) as_stratum(k)$filters); nonpooled <- fl[lengths(fl) > 0]
  common <- if (length(nonpooled) > 1) Reduce(intersect, lapply(nonpooled, function(f) paste(names(f), f))) else character(0)
  vapply(fl, function(f) { if (!length(f)) return("Full cohort"); keep <- f[!paste(names(f), f) %in% common]; if (!length(keep)) keep <- f; paste(lab[keep], collapse = ", ") }, "")
}

#' Draw one panel of curves
#'
#' The single drawing routine behind every curve figure: axes, grid, inward ticks, curves
#' and legend.
#'
#' @param curves A list of curves, each a list with `x` (PMA in months), `y` (cm, g,
#'   cm/month or g/month), `label` and `colour`.
#' @param xlab,ylab Axis titles.
#' @param legend_pos Legend position keyword (e.g. `"bottomright"`), or `NA` for none.
#' @param scale Size of the panel relative to full size (1 = 4.6 in wide); scales line
#'   widths.
#' @param points Optional list of point sets, each with `x`, `y`, `colour` (drawn over the
#'   curves, e.g. observed means).
#' @param zero_line Draw a dashed line at zero.
#' @return Nothing; draws on the current device.
#' @keywords internal
draw_panel <- function(curves, xlab, ylab, legend_pos = "bottomright", scale = 1, points = NULL, zero_line = FALSE) {
  xr <- range(unlist(lapply(curves, function(k) range(k$x, na.rm = TRUE)))); yv <- c(unlist(lapply(curves, function(k) k$y)), unlist(lapply(points, function(p) p$y)))
  graphics::par(cex.axis = 1.05, cex.lab = 1.2, tcl = 0.35, mgp = c(2.7, 0.45, 0), las = 1, bty = "o", lwd = scale)
  graphics::plot(NA, xlim = xr, ylim = range(yv, na.rm = TRUE), xlab = xlab, ylab = ylab, xaxs = "i", yaxs = "r")
  graphics::grid(nx = NULL, ny = NULL, col = STYLE$grid_colour, lty = 1, lwd = 0.6 * scale)
  for (side in 1:2) { t <- graphics::axTicks(side); if (length(t) > 1) { a <- seq(t[1], t[length(t)], by = (t[2] - t[1]) / 4); a <- a[!a %in% t]
    graphics::axis(side, at = a, labels = FALSE, tcl = 0.175, lwd = 0, lwd.ticks = 0.5 * scale) } }
  if (zero_line) graphics::abline(h = 0, lty = 2, col = "grey55", lwd = scale)
  for (k in curves) graphics::lines(k$x, k$y, col = k$colour, lwd = STYLE$lwd_curve * scale)
  for (p in points) graphics::points(p$x, p$y, pch = 21, bg = "white", col = p$colour, cex = 1.1, lwd = 1.6 * scale)
  graphics::box(lwd = scale)
  if (!is.na(legend_pos)) graphics::legend(legend_pos, legend = vapply(curves, function(k) k$label, ""), col = vapply(curves, function(k) k$colour, ""),
                                           lwd = STYLE$lwd_curve * scale, bty = "n", cex = 0.85, inset = c(0.02, 0.02))
}

#' Compose a figure as a grid of panels with header strips
#'
#' The layout used by every multi-panel figure: an outer frame, grey strips with the
#' column titles across the top and the row titles (rotated) down the left, thin borders
#' around every cell, and title-free panels inside the cells.
#'
#' @param panels A list of rows, each a list of functions; each function draws one panel
#'   and takes the panel scale as its argument.
#' @param col_titles,row_titles Titles of the columns and rows (`row_titles` may be `NULL`).
#' @param file Output PNG file, or `NULL` to draw on the current device.
#' @param width_in Width of the figure, in inches.
#' @param transparent No background (see `docs/usage.md`).
#' @return `file`, invisibly.
#' @export
grid_figure <- function(panels, col_titles, row_titles = NULL, file = NULL, width_in = 6.5, transparent = FALSE) {
  nr <- length(panels); nc <- length(col_titles); hdr <- 0.26; rw <- if (is.null(row_titles)) 0 else 0.30
  cw <- (width_in - rw) / nc; ch <- cw * STYLE$panel_in[2] / STYLE$panel_in[1]; H <- hdr + nr * ch; W <- width_in
  if (!is.null(file)) { open_device(file, W, H, transparent); on.exit(grDevices::dev.off()) } else { register_fonts(); graphics::par(family = STYLE$font) }
  sc <- (cw - 0.08) / STYLE$panel_in[1]
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    x0 <- rw + (j - 1) * cw; y1 <- H - hdr - (i - 1) * ch
    # the paper's panels were set in 10 pt type with line widths in units of 0.4 pt; this device uses 12 pt and 0.75 pt
    graphics::par(fig = c((x0 + 0.04) / W, (x0 + cw - 0.04) / W, (y1 - ch + 0.03) / H, (y1 - 0.03) / H), new = !(i == 1 && j == 1), cex = sc * 10 / 12, mar = c(4.4, 4.9, 1.0, 1.0), family = STYLE$font)
    panels[[i]][[j]](sc * 0.4 / 0.75)
  }
  graphics::par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), new = TRUE, cex = 1, lwd = 1)
  graphics::plot.new(); graphics::plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")
  lw <- 0.9; tc <- 8 / 12
  graphics::rect(rw, H - hdr, W, H, col = STYLE$header_fill, border = NA)
  if (rw > 0) graphics::rect(0, 0, rw, H, col = STYLE$header_fill, border = NA)
  for (j in seq_len(nc)) graphics::text(rw + (j - 0.5) * cw, H - hdr / 2, col_titles[j], font = 2, cex = tc)
  if (rw > 0) for (i in seq_len(nr)) graphics::text(rw / 2, H - hdr - (i - 0.5) * ch, row_titles[i], font = 2, cex = tc, srt = 90)
  graphics::segments(0, H - hdr - (0:nr) * ch, W, H - hdr - (0:nr) * ch, lwd = lw)
  graphics::segments(rw + (0:nc) * cw, 0, rw + (0:nc) * cw, H, lwd = lw)
  graphics::rect(0, 0, W, H, lwd = 1.4, border = "black", xpd = NA)
  invisible(file)
}

#' Curves of a set of models, ready for a panel
#'
#' @param models List of `sitar_model` objects of one outcome.
#' @param what `"mean"` or `"velocity"`.
#' @param labels Legend labels (default: [comparison_labels()]).
#' @return A list of curves for [draw_panel()]: `x` in months PMA, `y` in cm or g (mean)
#'   or cm/month or g/month (velocity).
#' @keywords internal
panel_curves <- function(models, what = "mean", labels = NULL) {
  keys <- vapply(models, function(m) m$stratum$key, "")
  # models that are not bundled strata (modified or user-fitted) keep their own labels
  if (is.null(labels)) labels <- tryCatch(comparison_labels(keys), error = function(e) vapply(models, function(m) m$stratum$label, ""))
  k <- 0
  lapply(seq_along(models), function(i) { m <- models[[i]]; tb <- curve_table(m, 1, m$fit$pma_range_days[1] + 1, m$fit$pma_range_days[2] - 1)
    col <- if (keys[i] == "pooled" && length(models) > 1) STYLE$reference_colour else { k <<- k + 1; STYLE$palette[(k - 1) %% length(STYLE$palette) + 1] }
    list(x = tb$pma_months, y = tb[[what]], label = labels[i], colour = col) })
}

#' Axis titles of an outcome
#'
#' @param outcome `"length"` or `"weight"`.
#' @param what `"mean"` or `"velocity"`.
#' @return The y-axis title, with units.
#' @keywords internal
axis_title <- function(outcome, what) {
  if (what == "mean") c(length = "Length / height (cm)", weight = "Weight (g)")[[outcome]] else c(length = "Length velocity (cm / month)", weight = "Weight velocity (g / month)")[[outcome]]
}

#' Compare strata: mean and velocity curves
#'
#' One row per outcome, with the fitted mean curves on the left and the velocity curves
#' on the right. This is the drawing code of the paper's comparison figures.
#'
#' @param strata Stratum keys to overlay (e.g. from [compare_by()]).
#' @param outcome `"length"`, `"weight"` or both.
#' @param models Optional list of models to plot instead (any mix of outcomes).
#' @param file Output PNG file, or `NULL` for the current device.
#' @param width_in Figure width, in inches.
#' @param transparent No background.
#' @return `file`, invisibly.
#' @examples
#' \dontrun{plot_comparison(compare_by("site"), file = "site.png")}
#' @export
plot_comparison <- function(strata = "pooled", outcome = c("length", "weight"), models = NULL, file = NULL, width_in = 6.5, transparent = FALSE) {
  if (is.null(models)) models <- project(strata, outcome)$models
  oc <- unique(vapply(models, function(m) m$outcome, "")); xl <- "Postmenstrual age (months)"
  rows <- lapply(oc, function(o) { ms <- Filter(function(m) m$outcome == o, models)
    list(function(sc) draw_panel(panel_curves(ms, "mean"), xl, axis_title(o, "mean"), "bottomright", sc),
         function(sc) draw_panel(panel_curves(ms, "velocity"), xl, axis_title(o, "velocity"), "topright", sc)) })
  grid_figure(rows, c("Fitted mean curve", "Fitted mean velocity curve"), c(length = "Length", weight = "Weight")[oc], file, width_in, transparent)
}

#' Plot a fitted mean curve against the observed visit means
#'
#' @param model A `sitar_model` with bundled observed means (see [observed_means()]).
#' @param file Output PNG file, or `NULL` for the current device.
#' @param width_in Figure width, in inches.
#' @param transparent No background.
#' @return `file`, invisibly.
#' @export
plot_fit <- function(model, file = NULL, width_in = 6.5, transparent = FALSE) {
  o <- observed_means(model$stratum$key, model$outcome); xl <- "Postmenstrual age (months)"
  cu <- panel_curves(list(model), "mean", "Fitted mean curve"); cv <- panel_curves(list(model), "velocity", "Fitted mean velocity")
  pts <- list(list(x = o$mean_pma_days / DAYS_PER_MONTH, y = o$mean, colour = STYLE$palette[2]))
  grid_figure(list(list(function(sc) { draw_panel(cu, xl, axis_title(model$outcome, "mean"), NA, sc, points = pts)
      graphics::legend("bottomright", c("Fitted mean curve", "Observed visit means"), col = c(STYLE$palette[1], STYLE$palette[2]), lwd = c(STYLE$lwd_curve * sc, NA), pch = c(NA, 21), pt.bg = "white", bty = "n", cex = 0.85, inset = c(0.02, 0.02)) },
    function(sc) draw_panel(cv, xl, axis_title(model$outcome, "velocity"), "topright", sc))),
    c("Fitted mean curve and observed means", "Fitted mean velocity curve"), c(length = "Length", weight = "Weight")[[model$outcome]], file, width_in, transparent)
}

#' Diagram of the SITAR model
#'
#' Three panels showing how the size, timing and intensity effects move a child's curve
#' away from the mean curve, drawn from the pooled length model.
#'
#' @param file Output PNG file.
#' @param theme `"light"` (dark ink) or `"dark"` (light ink, for dark backgrounds); both
#'   have a transparent background.
#' @param width_in Figure width, in inches.
#' @return `file`, invisibly.
#' @export
sitar_diagram <- function(file, theme = "light", width_in = 9) {
  m <- load_model("pooled", "length"); t <- seq(TERM_PMA_DAYS, TERM_PMA_DAYS + 24 * DAYS_PER_MONTH, by = 2); x <- (t - TERM_PMA_DAYS) / DAYS_PER_MONTH
  ink <- if (theme == "dark") "#E6EDF3" else "#1F2328"; soft <- if (theme == "dark") "#8B949E" else "#6E7781"; col <- c("#D55E00", "#0072B2")
  open_device(file, width_in, width_in / 3 + 0.25, transparent = TRUE); on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(1, 3), mar = c(3.6, 3.8, 2.6, 0.8), mgp = c(2.2, 0.5, 0), tcl = 0.3, las = 1, family = STYLE$font, fg = ink, col.axis = ink, col.lab = ink, col.main = ink, cex.main = 1.25, cex.lab = 1.1)
  sdv <- m$random$sd; base <- mean_curve(m, t, extrapolate = TRUE)
  sets <- list(list("Size (\u03B1): curve shifts up or down", list(alpha = c(1.5, -1.5) * sdv[["a"]])), list("Timing (\u03B2): curve shifts earlier or later", list(beta = c(-1.5, 1.5) * sdv[["b"]])),
               list("Intensity (\u03B3): growth faster or slower", list(gamma = c(1.5, -1.5) * sdv[["c"]])))
  for (s in sets) { arg <- names(s[[2]]); ys <- lapply(s[[2]][[1]], function(v) do.call(mean_curve, c(list(m, t, extrapolate = TRUE), stats::setNames(list(v), arg))))
    graphics::plot(NA, xlim = range(x), ylim = range(base, unlist(ys)), xlab = "Age (months)", ylab = "Length (cm)", main = s[[1]], xaxs = "i", bty = "l")
    for (k in 1:2) graphics::lines(x, ys[[k]], col = col[k], lwd = 2.4, lty = 2); graphics::lines(x, base, col = ink, lwd = 3)
    graphics::legend("bottomright", c("Mean curve", "Child above / earlier / faster", "Child below / later / slower"), col = c(ink, col), lty = c(1, 2, 2), lwd = c(3, 2.4, 2.4), bty = "n", cex = 0.85, text.col = soft) }
  invisible(file)
}
