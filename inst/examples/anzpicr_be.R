# Descriptive ANZPICR example, sourced by workflow.R. No data are read here.
# Source codes and measurement window are defined in ANZPICR Data Dictionary,
# version 3.0 (Jan 2026), sections 5.5-5.6. Check historical releases separately.
# ANZPIC Registry PIM2/PIM3 booklet, printed p. 12 (PDF p. 15), gives the PIM3-anz15 |BE| term.
# A source code alone cannot verify the timing or the provenance of a sample.
#
# Use with an extract already checked for units, plausible values and the
# registry time window. Keep a measured zero. Recode 999 only for fields
# where it is a documented missing marker and is present in the extract.
anzpicr_be_profile <- function(d) {
  if (!is.data.frame(d) || !nrow(d) ||
      !all(c("BEA", "BE_SOURCE") %in% names(d)))
    stop("Supply a nonempty data frame with BEA and BE_SOURCE.")
  be <- d$BEA
  if (!is.numeric(be) || !is.null(dim(be)) || any(is.infinite(be)))
    stop("BEA must be a numeric vector in mmol/L.")
  be[be %in% 999] <- NA_real_
  src <- trimws(as.character(d$BE_SOURCE))
  # Do not turn a missing source into code 0. Do not treat venous BE as absent.
  recorded <- !is.na(be)
  usable <- recorded & src %in% c("1", "2")
  check <- !src %in% as.character(0:3) |
    ((src %in% "0") & recorded) | (src %in% c("1","2","3") & !recorded)
  if (any(check)) stop("Review BEA and BE_SOURCE together at row(s) ",
                         paste(which(check), collapse = ", "), ".")
  # The printed limits and warning bands disagree at exactly +/-49.9.
  if (any(abs(be) >= 49.9, na.rm = TRUE))
    stop("Check BEA against the applicable data dictionary, including endpoints.")
  z <- be[usable]
  mag <- abs(z)
  band <- c(sum(mag == 0), sum(mag > 0 & mag < 5),
            sum(mag >= 5 & mag < 10), sum(mag >= 10))
  names(band) <- c("0", ">0 to <5", "5 to <10", "10 or more")
  source_n <- tabulate(match(src, as.character(0:3)), nbins = 4)
  names(source_n) <- c("No BE", "Arterial", "Capillary", "Venous")
  list(n = nrow(d), recorded_n = sum(recorded), usable_n = length(z),
       source_n = source_n, source_pct = 100 * source_n / nrow(d),
       band_n = band, band_pct = if (length(z)) 100 * band / length(z) else band * NA_real_,
       signed = z, absolute = mag)
}

# Draw the same categories for both cohorts, with each denominator shown.
# The bands are illustrative summaries, not clinical or validation thresholds.
plot_be_profiles <- function(reference, comparison) {
  a <- reference
  b <- comparison
  if (!a$usable_n || !b$usable_n) stop("Both groups need a usable BE sample.")
  old <- par(no.readonly = TRUE)
  on.exit(par(old))
  par(mfrow = c(1, 2), mar = c(3.4, 3.8, 3.4, .8), oma = c(1.8, .2, 0, .1),
      mgp = c(2.3, .6, 0), tcl = -.2, las = 1, cex = .88,
      col.axis = "#304B5C", col.lab = "#304B5C", col.main = "#143853")
  palette <- c("#155675", "#BC561E")
  panel <- function(pct, heading, denom, label) {
    top <- min(110, max(50, 10 * ceiling((max(pct) + 7) / 10)))
    mid <- barplot(pct, beside = TRUE, border = NA, col = palette,
                   ylim = c(0, top), yaxt = "n", ylab = "Percent",
                   cex.names = .85, main = "", xlab = label)
    axis(2, at = seq(0, min(top, 100), by = 20))
    title(main = heading, adj = 0, line = 1.85, cex.main = 1.08)
    mtext(denom, side = 3, adj = 0, line = .54, cex = .78, col = "#476276")
    text(mid, pct, sprintf("%g", round(pct, 1)), pos = 3, offset = .29,
         cex = .8, col = "#1A3C4C")
    abline(h = 0, col = "#A5B8BE")
  }
  panel(rbind(a$source_pct, b$source_pct), "Base excess by source",
        sprintf("All admissions  (n = %d and %d)", a$n, b$n), "Recorded source")
  panel(rbind(a$band_pct, b$band_pct), "Absolute base excess",
        sprintf("Arterial or capillary  (n = %d and %d)", a$usable_n, b$usable_n),
        "Absolute BE (mmol/L)")
  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot.new()
  legend("bottom", c("Pooled peers", "Unit"), bty = "n", fill = palette,
         border = NA, horiz = TRUE, cex = 1)
  invisible(NULL)
}
