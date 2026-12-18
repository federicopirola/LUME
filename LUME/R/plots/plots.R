# Plotting helpers for `lume_fit` objects. Base graphics unless stated; ggplot2 is only needed for
# PlotTransitionNetwork(), PlotOrderedChangepoints() and PlotMissingImputation().

.RequireGG <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required for this plot.")
}

# Open a PNG device sized in inches at a print-quality resolution, for any of the Plot*() functions below
# (base graphics and ggplot2 alike: both scale text/line widths from the device's physical size and `res`,
# so this is enough on its own - no need to touch cex/lwd in the individual plot functions). Giving a size in
# INCHES rather than pixels keeps the same visual proportions (text, line width, point size) regardless of
# `res`; only the pixel density - and therefore sharpness on high-DPI displays - changes.
#   width, height   figure size in inches (7 x 5 suits a single panel; widen for a two-panel plot)
#   res             pixels per inch; 200 is crisp on-screen and in print, 300 for higher-resolution print
#   pointsize       base font size in points, as in graphics::par(ps = )
SavePlot <- function(file, width = 7, height = 5, res = 200, pointsize = 12) {
  grDevices::png(file, width = width, height = height, units = "in", res = res, pointsize = pointsize)
}

# Posterior histograms (or, with several segments/groups, overlaid densities) of the coefficients of one outcome.
# Only covariates with posterior inclusion probability above `min_inclusion` are shown (the intercept always is).
PlotCoefficientPosteriors <- function(fit, outcome, burn_in = 0.5, thin = 5, ncols = 3,
                                      min_inclusion = 0.5, n_segments = NULL, true_values = NULL) {
  samples <- CoefficientSamples(fit, outcome, burn_in, thin, n_segments)
  H <- length(samples)
  keep <- RetainedIterations(fit, burn_in, thin)
  incl <- c(`1` = 1, colMeans(fit$posterior[[outcome]]$edges[keep, , drop = FALSE]))
  shown <- names(incl)[incl > min_inclusion]
  cols <- if (H == 1) "gray40" else grDevices::rainbow(H, alpha = 0.7)
  op <- par(mfrow = c(ceiling(length(shown) / ncols), min(ncols, length(shown))), oma = c(0, 0, 3, 0))
  on.exit(par(op))
  summaries <- list()
  for (cov in shown) {
    dens <- lapply(samples, function(m) density(m[, cov]))
    xr <- range(unlist(lapply(dens, `[[`, "x")), if (!is.null(true_values)) true_values[[cov]])
    yr <- c(0, max(unlist(lapply(dens, `[[`, "y"))))
    plot(NA, xlim = xr, ylim = yr, xlab = paste("coefficient of", cov), ylab = "density",
         main = paste0(cov, " (inclusion ", round(incl[[cov]], 2), ")"))
    for (h in seq_len(H)) {
      lines(dens[[h]], col = cols[h], lwd = 2)
      polygon(dens[[h]], col = adjustcolor(cols[h], 0.25), border = NA)
    }
    if (!is.null(true_values)) abline(v = true_values[[cov]], col = "green3", lwd = 2)
    summaries[[cov]] <- t(vapply(samples, function(m) c(mean = mean(m[, cov]), quantile(m[, cov], c(0.025, 0.5, 0.975))), numeric(4)))
  }
  mtext(paste("Outcome:", outcome), outer = TRUE, font = 2)
  invisible(summaries)
}

# Colour palette for the H segments/groups of one scenario. NH segments and continuous-grouping intervals are
# ORDERED (segment 1 is always earliest in time / lowest in the static variable, across every iteration), so a
# sequential gradient conveys that order; GH / discrete-grouping labels carry no such order (canonical labels are
# just "order of first appearance", not a meaningful axis), so an ordinary qualitative palette is used instead.
.ScenarioPalette <- function(fit, H) {
  if (H == 1) return("gray40")
  ordered <- identical(fit$model, "NH") || (!is.null(fit$static) && fit$static$kind == "continuous")
  if (ordered) grDevices::hcl.colors(H, "Viridis") else grDevices::rainbow(H, alpha = 0.7)
}

# A layout() matrix for n_panels panels wrapped at ncols per row, with any PARTIAL row (fewer than ncols
# panels - always just the last one, since every earlier row is exactly ncols wide) EXACTLY centered rather
# than left-aligned: panels 1, 2, ... fill row-major as usual, but a short row is padded with empty (0) cells
# split evenly left/right of it instead of being flush with the left edge. 0 cells are layout()'s own "no plot
# here" convention. Each real column is represented by 2 adjacent grid COLUMNS (so the matrix has 2*ncols
# columns, not ncols) purely so the left/right padding always splits into a whole number of half-columns on
# each side - with a single-resolution ncols-wide matrix, an odd gap (e.g. 2 panels short of a 3-wide row)
# can only split as 0+1 or 1+0, which is left- or right-biased, never centered. Doubling the resolution makes
# every gap even, so centering is always exact; a panel always spans 2 of these grid columns, so its final
# width is still exactly 1/ncols of the row - THE SAME width as in a full row of ncols panels, regardless of
# how many panels n_panels actually has (unlike par(mfrow = c(nrow, min(ncols, n_panels))), which narrows the
# whole grid - and so widens each panel - whenever n_panels is less than one full row).
.CenteredLayoutMatrix <- function(n_panels, ncols) {
  n_rows <- ceiling(n_panels / ncols)
  mat <- matrix(0L, nrow = n_rows, ncol = 2L * ncols)
  idx <- 1L
  for (r in seq_len(n_rows)) {
    n_this_row <- min(ncols, n_panels - idx + 1L)
    pad_left <- ncols - n_this_row   # half-columns of padding on each side (exact, never rounded)
    for (j in seq_len(n_this_row)) {
      sc <- pad_left + (j - 1L) * 2L + 1L
      mat[r, sc:(sc + 1L)] <- idx
      idx <- idx + 1L
    }
  }
  mat
}

# TRUE for a colour the eye reads as "dark" (so white text on top is more legible than black).
.IsDarkColour <- function(col) {
  rgb <- grDevices::col2rgb(col) / 255
  (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) < 0.5
}

# Continuous-grouping group labels (ScenarioInfo()'s "<var> <= x" / "lo < <var> <= hi" / "<var> > lo") with the
# (known, already-displayed-once) variable name stripped back out, for a compact per-swatch range label: "<= x",
# "lo - hi", "> lo". Relies on ScenarioInfo()'s exact three formatting strings (static_grouping.R), not on
# parsing arbitrary text.
.StripContinuousVarName <- function(groups, var_name) {
  esc <- function(x) gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", x)
  v <- esc(var_name)
  s <- groups
  s <- sub(paste0("^", v, " <= "), "<= ", s)
  s <- sub(paste0("^([^ ]+) < ", v, " <= "), "\\1 - ", s)
  s <- sub(paste0("^", v, " > "), "> ", s)
  s
}

# Same idea as PlotCoefficientPosteriors(), for ONE structural SCENARIO from CoefficientSamplesByScenario() at a
# time - `scenario` selects which one by rank (1 = most probable, matching that function's ordering; error if
# out of range). Call it once per scenario you want to see - e.g. in a loop with SavePlot()/dev.off() around
# each call, as in example.R - to get a separate, full-size plot per posterior configuration instead of cramming
# all of them into one figure. `ncols` wraps the shown covariates into a grid, exactly as in
# PlotCoefficientPosteriors(). Overlaid densities are that scenario's own segments/groups, in canonical order,
# colour-coded by .ScenarioPalette(); they are identified by a legend spanning the bottom of the figure, built
# from scn$groups - time ranges (NH), static-variable ranges (continuous grouping) or member profiles (discrete
# grouping). Plain GH has no such per-group description (scn$groups is NULL) and is shown without a legend,
# exactly as PlotCoefficientPosteriors() already does. For continuous static grouping specifically, the legend
# is drawn as one swatch per group - a filled rectangle in that group's colour with its value range written on
# top of it - rather than a coloured line segment, and the static variable's name is stated once above the
# swatches instead of being repeated inside every range label.
# When thresholds were imposed rather than learned (fit$fixed$thresholds, see LUME_GH_static's
# `fixed_thresholds`), the overall title drops the threshold listing and its (trivial, always 1.00) scenario
# probability - there is nothing the data "selected" to report. Likewise, when the network structure was
# imposed (fit$fixed$structure, `fixed_structure`), each panel's title drops the per-covariate inclusion
# fraction - it is trivially 0 or 1 by construction, not a posterior quantity.
PlotCoefficientPosteriorsByScenario <- function(fit, outcome, burn_in = 0.5, thin = 5, ncols = 3,
                                                min_inclusion = 0.5, min_probability = 0.05, top = NULL,
                                                true_values = NULL, scenario = 1) {
  scenarios <- CoefficientSamplesByScenario(fit, outcome, burn_in, thin, min_probability, top)
  if (scenario > length(scenarios)) {
    stop(sprintf("scenario = %d requested, but only %d scenario(s) reach min_probability.", scenario, length(scenarios)))
  }
  scn <- scenarios[[scenario]]
  keep <- RetainedIterations(fit, burn_in, thin)
  incl <- c(`1` = 1, colMeans(fit$posterior[[outcome]]$edges[keep, , drop = FALSE]))
  shown <- names(incl)[incl > min_inclusion]
  H <- length(scn$beta)
  cols <- .ScenarioPalette(fit, H)
  is_continuous <- !is.null(fit$static) && fit$static$kind == "continuous"
  is_fixed_thr <- isTRUE(fit$fixed$thresholds)
  is_fixed_struct <- isTRUE(fit$fixed$structure)
  has_legend <- H > 1 && !is.null(scn$groups)
  legend_ncol <- if (has_legend && !is_continuous) min(length(scn$groups), 4) else length(scn$groups)
  legend_rows <- if (!has_legend) 0 else if (is_continuous) 1 else ceiling(length(scn$groups) / legend_ncol)
  # Full state (not just mfrow/oma): the bottom-legend overlay below also changes fig/mar/new, and all of it
  # must be restored on exit - otherwise it leaks into the NEXT plot on the same device (e.g. mar left at
  # all-zero from the overlay, cramping every subsequent plot's axis labels against the panel edges).
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  # mar is set explicitly (not inherited from whatever the device happened to have) so panel spacing and the
  # outer title/legend are correct regardless of ambient state - e.g. of a plot left open from a previous call.
  # layout() (not plain mfrow) so a partial last row is centered rather than left-aligned - see
  # .CenteredLayoutMatrix().
  layout(.CenteredLayoutMatrix(length(shown), ncols))
  par(mar = c(5.1, 4.1, 4.1, 2.1), oma = c(if (has_legend) 2 + 2 * legend_rows else 1, 0, 3, 0))
  summaries <- list()
  for (cov in shown) {
    dens <- lapply(scn$beta, function(m) density(m[, cov]))
    xr <- range(unlist(lapply(dens, `[[`, "x")), if (!is.null(true_values)) true_values[[cov]])
    yr <- c(0, max(unlist(lapply(dens, `[[`, "y"))))
    main_label <- if (is_fixed_struct) cov else paste0(cov, " (inclusion ", round(incl[[cov]], 2), ")")
    plot(NA, xlim = xr, ylim = yr, xlab = paste("coefficient of", cov), ylab = "density", main = main_label)
    for (h in seq_len(H)) {
      lines(dens[[h]], col = cols[h], lwd = 2)
      polygon(dens[[h]], col = adjustcolor(cols[h], 0.25), border = NA)
    }
    if (!is.null(true_values)) abline(v = true_values[[cov]], col = "green3", lwd = 2)
    summaries[[cov]] <- t(vapply(scn$beta, function(m) c(mean = mean(m[, cov]), quantile(m[, cov], c(0.025, 0.5, 0.975))), numeric(4)))
  }
  title_text <- if (is_continuous && is_fixed_thr) sprintf("Outcome: %s", outcome) else
    sprintf("Outcome: %s | %s (p=%.2f)", outcome, scn$configuration, scn$probability)
  mtext(title_text, outer = TRUE, font = 2)
  if (has_legend) {
    # Confine the overlay to the reserved bottom OMA STRIP itself (not the whole device): read how many inches
    # of it there are (omi[1]) BEFORE resetting oma to 0, as a fraction of the total device height, and use
    # that as the new fig's upper bound. Without this, a plain fig = c(0,1,0,1) spans the WHOLE device
    # (title/panels included), so simple 0-1 y-coordinates for stacking legend rows land in the middle of the
    # panels rather than near the bottom edge - confining fig first makes plain 0-1 coordinates within it
    # correctly confined to just that strip.
    omi <- par("omi"); din <- par("din")
    fig_bottom <- if (din[2] > 0) omi[1] / din[2] else 0.2
    par(fig = c(0, 1, 0, fig_bottom), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    plot.new()
    if (is_continuous) {
      # One row: the static variable's name stated once, then H filled rectangles (one per group) with that
      # group's value range written on top - the "correct colour" is cols[h], matching the density lines/fill
      # used for that group in every panel above.
      var_name <- fit$static$variables
      range_labels <- .StripContinuousVarName(scn$groups, var_name)
      gap <- 0.015
      span <- 0.82
      left <- 0.5 - span / 2; right <- 0.5 + span / 2
      text((left + right) / 2, 0.62, labels = paste0("Static variable: ", var_name),
           adj = c(0.5, 0.5), cex = 0.85, xpd = NA, font = 2)
      box_w <- (right - left - gap * (H - 1)) / H
      x0 <- left + (seq_len(H) - 1) * (box_w + gap)
      # Same colour convention as the density panels above: a solid cols[h] outline (the density line) around a
      # translucent cols[h] fill (the density polygon) - so each swatch reads as that panel's own curve.
      fill_col <- grDevices::adjustcolor(cols, 0.25)
      blended <- grDevices::col2rgb(cols) / 255 * 0.25 + 0.75
      text_col <- ifelse(.IsDarkColour(grDevices::rgb(blended[1, ], blended[2, ], blended[3, ])), "white", "black")
      for (h in seq_len(H)) {
        rect(x0[h], 0.08, x0[h] + box_w, 0.42, col = fill_col[h], border = cols[h], lwd = 2, xpd = NA)
        text(x0[h] + box_w / 2, 0.25, labels = range_labels[h], cex = 0.78, col = text_col[h], xpd = NA)
      }
    } else {
      # One legend() call per row (reading order: row 1 = groups[1..legend_ncol], etc.), each independently
      # centered via xjust = 0.5. A single legend(ncol = ...) call would fill column-major and, whenever H is not
      # a multiple of legend_ncol, leave a short last row flush with the block's LEFT edge rather than centered
      # under the fuller rows above it - correct as a whole bounding box, but visibly off-centre row by row
      # (reported by the user for a 5-group legend, split 3 items over 2 rows).
      row_idx <- split(seq_len(H), ceiling(seq_len(H) / legend_ncol))
      n_rows <- length(row_idx)
      for (r in seq_len(n_rows)) {
        idx <- row_idx[[r]]
        legend(x = 0.5, y = (n_rows - r + 1) / (n_rows + 1), legend = scn$groups[idx], col = cols[idx], lwd = 2,
              bty = "n", xpd = NA, xjust = 0.5, yjust = 0.5, horiz = TRUE, cex = 0.9, seg.len = 1.5)
      }
    }
  }
  invisible(summaries)
}

# Double-circle bubble plot of the global mean vectors mu (shared across every segment/group an outcome has -
# see `fit$posterior[[outcome]]$mu`), one cell per (child, parent) pair including the intercept ("1"). For
# each cell, over the retained iterations: the filled inner disc's AREA is proportional to |posterior point
# estimate of mu| (the posterior MEDIAN by default - `center = "mean"` switches to the posterior mean - median
# is the default because it keeps one far-tailed draw from dominating a magnitude that is otherwise exactly 0
# at most iterations, the common case for a rarely-included parent), and the open outer ring's area is
# proportional to |point estimate| + the half-width of the `level` empirical credible interval - so the ring
# always encloses the disc, and a cell whose disc nearly fills its ring is a confidently estimated effect,
# while a small disc inside a conspicuously larger ring flags a near-zero, poorly-identified one. Area (not
# radius) carries the magnitude, following standard bubble-chart practice so size differences aren't visually
# exaggerated. Disc/ring colour encodes the sign of the point estimate.
# `only_included` (default TRUE) drops (child, parent) cells never included in any retained iteration (mu is
# exactly 0 for every unincluded parent at every iteration - see UpdateParameters() - so these cells carry no
# information and would only clutter the grid); the intercept column is always kept.
# The legend (sign/ring meaning + a size scale, drawn at reference |mu| values) lives in its own fixed-height
# strip below the grid (via layout()), so it never migrates or gets squeezed as the grid grows wider/taller
# with more variables - unlike placing it inside the data panel's own coordinate system, which stopped
# centering correctly once the grid was large (k in the dozens) rather than the handful of variables it was
# first tuned on; the whole "|mu| = O O O" size-scale block is centred by its actual MEASURED text width
# (strwidth()), so it stays centred regardless of label length or how many reference bubbles are requested.
# By default, reference values are QUANTILES of |point estimate| + halfwidth actually present across the
# plotted cells - the SAME quantity every circle's radius (disc AND ring) is normalised against - rather than
# values picked evenly across the raw VALUE range: most real fits have many small-but-real cells and a few
# large ones, so evenly-spaced-in-VALUE references put almost every bubble at the large end and left the many
# small dots with nothing nearby to compare against, while evenly-spaced QUANTILES guarantee one reference per
# "slice" of the actual distribution, however skewed. `size_legend_values` (a plain numeric vector of |mu|
# values, e.g. c(0.01, 0.05, 0.2, 0.8)) overrides this entirely - pass it to choose exactly which reference
# bubbles are shown, when the automatic quantile pick still isn't the set of values you want highlighted;
# `size_legend_n` (ignored when `size_legend_values` is given) sets how many automatic quantiles to show.
# Reference bubbles are sized in PHYSICAL inches, anchored to rmax (the SAME value that scales every disc and
# ring in the data grid - see below) rather than to the largest value in whatever reference set is shown, so a
# reference bubble's size is always the one its value would actually have in the grid above - including when
# `size_legend_values` is a set of entirely small values nowhere near the plot's own maximum. Sizes are
# measured against the legend panel's own actual size (par("pin")) - the data grid's circles use inches =
# FALSE (data-unit radii, correct there since that panel is asp = 1), but this legend strip is wide and short,
# so a data-unit radius would draw a far-too-tall circle; inches = FALSE was exactly what caused earlier
# reference bubbles to overflow out of the strip.
# `label_gap` is the vertical gap, in row-heights, left between the bottom data row and the diagonal x-axis
# labels - widen it if labels still look cramped against the grid.
# Returns the underlying per-cell data.frame (point estimate, credible interval, inclusion fraction) invisibly.
PlotMuBubble <- function(fit, burn_in = 0.5, thin = 5, level = 0.95, center = c("median", "mean"),
                         only_included = TRUE, max_radius = 0.42, label_gap = 1.3,
                         size_legend_n = 3, size_legend_values = NULL,
                         pos_col = "steelblue4", neg_col = "firebrick3") {
  center <- match.arg(center)
  center_fun <- if (center == "median") stats::median else base::mean
  keep <- RetainedIterations(fit, burn_in, thin)
  outcomes <- fit$variables
  parents <- c("1", fit$variables)
  a <- (1 - level) / 2

  cells <- do.call(rbind, lapply(outcomes, function(oc) {
    mu <- fit$posterior[[oc]]$mu[keep, , drop = FALSE]
    incl <- colMeans(fit$posterior[[oc]]$edges[keep, , drop = FALSE])
    data.frame(outcome = oc, parent = parents, estimate = apply(mu, 2, center_fun),
              lo = apply(mu, 2, quantile, probs = a), hi = apply(mu, 2, quantile, probs = 1 - a),
              included = c(1, incl), stringsAsFactors = FALSE)
  }))
  cells$halfwidth <- (cells$hi - cells$lo) / 2
  if (only_included) cells <- cells[cells$included > 0, ]
  if (nrow(cells) == 0) stop("No (child, parent) cell is ever included; nothing to plot.")

  cells$outcome <- factor(cells$outcome, levels = rev(outcomes))
  cells$parent <- factor(cells$parent, levels = parents)
  cells$x <- as.integer(cells$parent)
  cells$y <- as.integer(cells$outcome)

  rmax <- sqrt(max(abs(cells$estimate) + cells$halfwidth))
  r_disc <- sqrt(abs(cells$estimate)) / rmax * max_radius
  r_ring <- sqrt(abs(cells$estimate) + cells$halfwidth) / rmax * max_radius
  col <- ifelse(cells$estimate >= 0, pos_col, neg_col)

  # Cells with negligible magnitude (near-zero median AND near-zero CI - e.g. a rarely/never included edge,
  # most common with only_included = FALSE) get one tiny fixed-size dot instead of the double-circle: at a
  # circle radius near 0, symbols()'s own ring STROKE still paints a visible dot regardless of the true
  # radius, which is what made excluded edges look too big - a plain small point sidesteps that artifact.
  eps <- max_radius * 0.03
  tiny <- r_ring < eps

  n_out <- length(outcomes); n_par <- length(parents)

  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  layout(matrix(1:2, nrow = 2), heights = c(10, lcm(2.6)))

  # --- data grid panel (drawn first - top) ------------------------------------------------------------------
  par(mar = c(4.3, 9, 0.5, 1))
  plot(NA, xlim = c(0.5, n_par + 0.5), ylim = c(1 - label_gap - 0.3, n_out + 0.5),
       xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", asp = 1)
  abline(h = seq_along(outcomes), col = "grey92", lwd = 0.5)
  abline(v = seq_along(parents), col = "grey92", lwd = 0.5)
  if (any(!tiny)) {
    symbols(cells$x[!tiny], cells$y[!tiny], circles = r_ring[!tiny], inches = FALSE, add = TRUE,
            fg = col[!tiny], bg = NA, lwd = 1.1)
    symbols(cells$x[!tiny], cells$y[!tiny], circles = r_disc[!tiny], inches = FALSE, add = TRUE,
            fg = NA, bg = col[!tiny])
  }
  if (any(tiny)) points(cells$x[tiny], cells$y[tiny], pch = 16, cex = 0.3, col = adjustcolor("grey50", 0.6))

  # diagonal (45deg) x-axis labels, right-aligned at the tick so they read bottom-left to top-right
  axis(1, at = seq_along(parents), labels = FALSE, tick = FALSE)
  text(x = seq_along(parents), y = 1 - label_gap, labels = parents, srt = 45, adj = 1, xpd = NA, cex = 0.75)
  axis(2, at = seq_along(outcomes), labels = rev(outcomes), las = 2, cex.axis = 0.75, tick = FALSE)
  mtext("Parent", side = 1, line = 2.9)
  mtext("Child", side = 2, line = 7.5)

  # --- legend strip (drawn second - bottom): own panel, normalised [0,1] coordinates, independent of the --
  # grid's own size/aspect ------------------------------------------------------------------------------------
  par(mar = c(0.1, 9, 0.1, 1))
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  legend(x = 0.5, y = 0.95, xjust = 0.5, yjust = 1,
         legend = c(paste("positive", center), paste("negative", center), paste0(round(100 * level), "% CI (ring)")),
         pch = c(21, 21, 21), pt.bg = c(pos_col, neg_col, NA), col = c(pos_col, neg_col, "grey40"),
         pt.cex = 1.2, bty = "n", cex = 0.78, horiz = TRUE, xpd = NA)
  if (!is.null(size_legend_values)) {
    ref_vals <- sort(unique(abs(size_legend_values)[abs(size_legend_values) > 0]))
    if (length(ref_vals) == 0) stop("`size_legend_values` has no positive value to show.")
  } else {
    # QUANTILES of abs(estimate) + halfwidth actually present across the cells being plotted - the same
    # quantity every circle's radius (disc, scaled by |estimate|, and ring, scaled by |estimate| + halfwidth)
    # is normalised against (rmax <- sqrt(max(...)) of this same quantity) - rather than values picked evenly
    # across the VALUE range (pretty()'s approach). Most real fits have many small-but-real cells and a few
    # large ones, so evenly-spaced values put almost every reference bubble at the large end and left the many
    # small dots with nothing nearby to compare against; evenly-spaced QUANTILES instead guarantee one
    # reference point per "slice" of the actual distribution, however skewed it is.
    domain_vals <- abs(cells$estimate) + cells$halfwidth
    domain_vals <- domain_vals[domain_vals > 0]
    if (length(domain_vals) == 0) domain_vals <- 0
    probs <- seq_len(size_legend_n) / size_legend_n
    ref_vals <- signif(stats::quantile(domain_vals, probs = probs, names = FALSE, type = 7), 2)
    ref_vals <- sort(unique(ref_vals[ref_vals > 0]))
    if (length(ref_vals) == 0) ref_vals <- signif(max(domain_vals), 2)
  }
  n_ref <- length(ref_vals)
  # Centre the whole "|mu| = O O O" block as one unit. Bubble PHYSICAL size is anchored to rmax, NOT to
  # max(ref_vals) - i.e. a reference bubble's size is whatever that value would actually draw as in the data
  # grid above, even if size_legend_values is a set of small values nowhere near the plot's true maximum.
  # Sizing is computed in PHYSICAL inches by hand (not via symbols(inches = <number>), which auto-scales the
  # LARGEST value in the circles vector to fill that many inches - exactly the "rescale to my own subset's
  # max" behaviour this must avoid), then converted to this panel's x/y UNIT scales (measured live via
  # par("pin")/par("usr")) for symbols(inches = FALSE): this strip is wide and short, so a single data-unit
  # radius (as used in the square, asp = 1 data grid panel) would draw a far-too-tall circle here - inches =
  # FALSE with a naive shared radius was exactly what caused earlier reference bubbles to overflow the strip.
  pin <- par("pin")   # c(width_in, height_in) of this legend panel, now that plot.new()/plot.window() have run
  usr <- par("usr")   # c(x1, x2, y1, y2) of this panel's own coordinate system
  bubble_radius_in <- min(0.1, pin[2] * 0.32)   # physical radius a value of rmax^2 (the plot's true max) gets
  gap_in <- 0.05
  min_spacing_in <- 2 * bubble_radius_in + gap_in
  label_cex <- 0.78
  label_txt <- expression("|" * mu * "| =")
  label_w <- strwidth(label_txt, cex = label_cex)
  label_gap_x <- 0.025
  avail_w <- 0.92 - label_w - label_gap_x
  # Spread out to fill the available width when there's room, but never shrink below the overlap-safe minimum.
  bubble_spacing <- max(min_spacing_in / pin[1], avail_w / n_ref)
  bubbles_w <- (n_ref - 1) * bubble_spacing
  block_w <- label_w + label_gap_x + bubbles_w
  block_left <- 0.5 - block_w / 2
  text(block_left, 0.3, labels = label_txt, cex = label_cex, xpd = NA, adj = c(0, 0.5))
  ref_x <- block_left + label_w + label_gap_x + seq(0, bubbles_w, length.out = n_ref)
  ref_r_in <- bubble_radius_in * sqrt(ref_vals) / rmax           # physical radius, anchored to rmax
  ref_r_x <- ref_r_in * (usr[2] - usr[1]) / pin[1]               # -> this panel's x-units, for symbols()
  symbols(ref_x, rep(0.3, n_ref), circles = ref_r_x, inches = FALSE, add = TRUE,
          fg = "grey40", bg = "grey75", xpd = NA)
  ref_r_y <- ref_r_in / pin[2]                                    # physical radius -> this panel's y-units
  text(ref_x, 0.3 - ref_r_y - 0.1, labels = sprintf("%.2g", ref_vals), cex = 0.68, xpd = NA)

  invisible(cells)
}

PlotVariancePosteriors <- function(fit, outcome, burn_in = 0.5, thin = 5, true_sigma2 = NULL, true_delta2 = NULL) {
  keep <- RetainedIterations(fit, burn_in, thin)
  post <- fit$posterior[[outcome]]
  op <- par(mfrow = c(1, 2)); on.exit(par(op))
  for (par_name in c("sigma2", "delta2")) {
    x <- post[[par_name]][keep]
    hist(x, breaks = 20, col = "gray", border = "white", main = paste("Posterior of", par_name), xlab = par_name)
    abline(v = median(x), col = "blue", lwd = 2, lty = 2)
    truth <- if (par_name == "sigma2") true_sigma2 else true_delta2
    if (!is.null(truth)) abline(v = truth, col = "green3", lwd = 2)
  }
  invisible(sapply(post[c("sigma2", "delta2")], function(x) quantile(x[keep], c(0.025, 0.975))))
}

PlotTraces <- function(fit, outcome, true_sigma2 = NULL, true_delta2 = NULL) {
  post <- fit$posterior[[outcome]]
  op <- par(mfrow = c(2, 1), mar = c(4, 4, 2, 1)); on.exit(par(op))
  plot(post$sigma2, type = "l", col = "blue", log = "y", xlab = "Iteration", ylab = expression(sigma^2), main = "Trace of sigma2")
  if (!is.null(true_sigma2)) abline(h = true_sigma2, col = "darkgreen", lwd = 2, lty = 2)
  plot(post$delta2, type = "l", col = "purple", log = "y", xlab = "Iteration", ylab = expression(delta^2), main = "Trace of delta2")
  if (!is.null(true_delta2)) abline(h = true_delta2, col = "darkgreen", lwd = 2, lty = 2)
}

PlotChangepointProbabilities <- function(fit, outcome, burn_in = 0.5, thin = 5) {
  probs <- ChangepointProbabilities(fit, outcome, burn_in, thin)
  barplot(probs, col = "skyblue", border = NA, las = 2, xlab = "Transition", ylab = "Posterior probability",
          main = paste("Changepoint location probabilities -", outcome))
  invisible(probs)
}

# Boxplots of the position of the 1st, 2nd, ... changepoint, faceted by the number of changepoints.
PlotOrderedChangepoints <- function(fit, outcome, burn_in = 0.5, thin = 5, n_changepoints = NULL) {
  .RequireGG()
  keep <- RetainedIterations(fit, burn_in, thin)
  cps <- fit$posterior[[outcome]]$changepoints[keep]
  n_cp <- lengths(cps)
  if (!is.null(n_changepoints)) cps <- cps[n_cp == n_changepoints]
  cps <- cps[lengths(cps) > 0]
  if (length(cps) == 0) stop("No retained sample has changepoints.")
  long <- do.call(rbind, lapply(cps, function(x) data.frame(n_changepoints = length(x), order = factor(seq_along(x)), position = x)))
  g <- ggplot2::ggplot(long, ggplot2::aes(x = position, y = order, fill = order)) +
    ggplot2::geom_boxplot(alpha = 0.7, outlier.size = 0.8, outlier.alpha = 0.5) +
    ggplot2::scale_x_continuous(limits = c(2, length(fit$times) - 1L)) +
    ggplot2::theme_minimal() + ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = "Ordered changepoint position distributions", x = "Transition", y = "Changepoint order")
  if (is.null(n_changepoints)) g <- g + ggplot2::facet_wrap(~ n_changepoints, ncol = 1, labeller = ggplot2::label_both)
  g
}

# Number of groups over the iterations and the co-allocation matrix of the samples (GH-DBNs).
PlotGroupSummary <- function(fit, burn_in = 0.5, thin = 5) {
  gs <- GroupSummary(fit, burn_in, thin)
  op <- par(mfrow = c(1, 2)); on.exit(par(op))
  plot(apply(fit$allocation, 1, max), type = "l", xlab = "Iteration", ylab = "Number of groups", main = "Number of groups")
  ord <- order(fit$allocation[fit$epochs, ])
  image(seq_along(ord), seq_along(ord), gs$co_allocation[ord, ord], col = grDevices::hcl.colors(20, "Blues", rev = TRUE),
        xlab = "Sample", ylab = "Sample", main = "Co-allocation probability")
  invisible(gs)
}

# Same idea as PlotGroupSummary(), but at the level of the distinct static profiles (LUME_GH_static,
# discrete case): the number of groups over the retained iterations, and the profile x profile co-allocation
# probability, ordered and labelled by profile (small and readable, unlike a sample-level heatmap where most
# rows/columns are identical repeats of the same few profiles). Axis labels include the profile's sample size.
PlotProfileGroupSummary <- function(fit, burn_in = 0.5, thin = 5) {
  ps <- ProfileGroupSummary(fit, burn_in, thin)
  op <- par(mfrow = c(1, 2)); on.exit(par(op))
  plot(ps$n_groups, type = "l", xlab = "Retained iteration", ylab = "Number of groups", main = "Number of groups")
  final_profile_group <- fit$allocation[fit$epochs, ][match(seq_along(ps$profile_labels), fit$static$unit_of_sample)]
  ord <- order(final_profile_group)
  labels <- paste0(ps$profile_labels, " (n=", ps$profile_sizes, ")")[ord]
  image(seq_along(ord), seq_along(ord), ps$co_allocation[ord, ord], col = grDevices::hcl.colors(20, "Blues", rev = TRUE),
        xlab = "", ylab = "", main = "Profile co-allocation probability", axes = FALSE)
  axis(1, at = seq_along(ord), labels = labels, las = 2, cex.axis = 0.8)
  axis(2, at = seq_along(ord), labels = labels, las = 2, cex.axis = 0.8)
  box()
  invisible(ps)
}

PlotConvergence <- function(psrf, threshold = 1.1) {
  plot(psrf$iteration, psrf$rate, type = "l", lwd = 2, ylim = c(0, 1), xlab = "Iteration",
       ylab = paste0("Share of edges with PSRF <= ", threshold), main = "Structural convergence")
  abline(h = 1, lty = 3)
}

# Network as two time slices (t-1 -> t). `edges` is a k x k matrix (rows = children, columns = parents)
# of inclusion probabilities or of a binary adjacency; edges below `threshold` are dotted and edges
# below `min_probability` are not drawn (forbidden edges therefore disappear). If `edge_scores` (the matrix given to
# an expert prior) is supplied, mandatory edges (score == max_score) are drawn thicker.
PlotTransitionNetwork <- function(edges, threshold = 0.5, min_probability = 0.05, edge_scores = NULL, max_score = 5,
                                  node_size = 10, text_size = 4.5) {
  .RequireGG()
  if (!is.null(edge_scores) && !is.null(rownames(edge_scores))) edge_scores <- edge_scores[rownames(edges), colnames(edges)]
  vars <- rownames(edges); k <- length(vars)
  layout <- function(x, time) data.frame(var = vars, x = x, y = seq(k, 1), time = time)
  nodes <- rbind(layout(0, "t-1"), layout(3, "t"))
  idx <- which(edges >= min_probability & edges > 0, arr.ind = TRUE)
  segs <- data.frame(x = 0, y = k + 1 - idx[, 2], xend = 3, yend = k + 1 - idx[, 1],
                     lty = ifelse(edges[idx] >= threshold, "solid", "dotted"),
                     lwd = 0.5)
  if (!is.null(edge_scores)) segs$lwd <- ifelse(edge_scores[idx] == max_score, 1.8, 0.5)
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = segs, ggplot2::aes(x = x, y = y, xend = xend, yend = yend, linetype = lty, linewidth = lwd),
                          arrow = grid::arrow(length = grid::unit(0.2, "cm")), color = "gray30", show.legend = FALSE) +
    ggplot2::geom_point(data = nodes, ggplot2::aes(x = x, y = y, fill = time), size = node_size, shape = 21, color = "black") +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x = x, y = y, label = var), size = text_size) +
    ggplot2::scale_fill_manual(values = c("t-1" = "skyblue", "t" = "tomato")) +
    ggplot2::scale_linetype_identity() + ggplot2::scale_linewidth_identity() +
    ggplot2::coord_fixed(xlim = c(-1, 4), ylim = c(0.5, k + 1)) + ggplot2::theme_void() +
    ggplot2::ggtitle("Transition network") +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 16, face = "bold"))
}

# Credible intervals of the imputed values by variable, with the true values when available.
PlotMissingImputation <- function(fit, true_data = NULL, sample_id = "Sample_Id", time_id = "Time",
                                  burn_in = 0.5, level = 0.95) {
  .RequireGG()
  summ <- if (is.null(true_data)) MissingValueSummary(fit, burn_in, level) else
    MissingValueCoverage(fit, true_data, sample_id, time_id, burn_in, level)$details
  summ$variable <- factor(summ$variable, levels = fit$variables)
  summ$index <- ave(seq_len(nrow(summ)), summ$variable, FUN = seq_along)
  g <- ggplot2::ggplot(summ, ggplot2::aes(x = variable, group = interaction(variable, index))) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = upper), position = ggplot2::position_dodge(width = 0.6), color = "gray40") +
    ggplot2::labs(title = paste0("Posterior ", round(100 * level), "% credible intervals of the missing values"), x = "Variable", y = "Value") +
    ggplot2::theme_bw()
  if (!is.null(summ$truth)) g <- g + ggplot2::geom_point(ggplot2::aes(y = truth), position = ggplot2::position_dodge(width = 0.6), size = 1.5)
  g
}

# Posterior probability of a threshold at each candidate value of a continuous static variable (LUME_GH_static).
# `true_thresholds` optionally marks the generating thresholds.
PlotThresholdProbabilities <- function(fit, burn_in = 0.5, thin = 5, true_thresholds = NULL) {
  tp <- ThresholdProbabilities(fit, burn_in, thin)
  plot(tp$value, tp$probability, type = "h", lwd = 2, col = "steelblue", ylim = c(0, 1),
       xlab = paste("Static variable:", fit$static$variables), ylab = "Posterior probability of a threshold",
       main = "Threshold probabilities")
  if (!is.null(true_thresholds)) abline(v = true_thresholds, col = "green3", lwd = 2, lty = 2)
  invisible(tp)
}
