# Formatting is separate from calculation. Keep full-precision numeric
# columns available even when users copy the displayed tables to a report.
.fraction <- function(n, total, pct) {
  ifelse(total > 0, sprintf("%d/%d (%.1f%%)", n, total, pct), "No observations")
}
.pp <- function(x) ifelse(is.na(x), "", sprintf("%+.2f", x))
.median_iqr <- function(m, lo, hi, n) {
  if (!n) return("No observations")
  sprintf("%.5g [%.5g, %.5g] (n=%d)", m, lo, hi, n)
}
.show_p <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x < .0001, "<0.0001", sprintf("%.4f", x)))
}
.add_tests <- function(df, results, inference, adjust) {
  if (!inference) return(df)
  df$Test <- results$test
  df$p <- .show_p(results$p)
  if (adjust != "none") {
    heading <- if (adjust == "holm") "Holm p" else "Bonferroni p"
    df[[heading]] <- .show_p(results$p_adjusted)
  }
  df
}

.comparison_report <- function(m, cats, nums, tests, inference, adjust, special) {
  missing <- data.frame(Variable = m$variable,
    Reference = .fraction(m$reference_missing, m$reference_n, m$reference_missing_pct),
    Comparison = .fraction(m$comparison_missing, m$comparison_n, m$comparison_missing_pct),
    Difference_pp = .pp(m$difference_pp))
  missing <- .add_tests(missing, m, inference, adjust)
  rows <- lapply(seq_len(nrow(tests)), function(i) {
    t <- tests[i, ]
    v <- t$variable
    if (t$type == "continuous") {
      z <- nums[nums$variable == v, ]
      row <- data.frame(Variable = v, Statistic = "Median [Q1, Q3]",
        Reference = .median_iqr(z$reference_median, z$reference_q1,
                                z$reference_q3, z$reference_valid),
        Comparison = .median_iqr(z$comparison_median, z$comparison_q1,
                                 z$comparison_q3, z$comparison_valid),
        Difference_pp = "")
      row <- .add_tests(row, t, inference, adjust)
      d <- special[special$variable == v, , drop = FALSE]
      if (!nrow(d)) return(row)
      values <- data.frame(Variable = v, Statistic = paste("=", d$value),
        Reference = .fraction(d$reference_n, d$reference_valid, d$reference_pct),
        Comparison = .fraction(d$comparison_n, d$comparison_valid, d$comparison_pct),
        Difference_pp = .pp(d$difference_pp))
      row$Statistic <- "Remaining, median [Q1, Q3]"
      return(rbind(.add_tests(values, d, inference, adjust), row))
    }
    header <- data.frame(Variable = v, Statistic = "Overall",
                         Reference = paste("n =", t$reference_valid),
                         Comparison = paste("n =", t$comparison_valid),
                         Difference_pp = "")
    header <- .add_tests(header, t, inference, adjust)
    d <- cats[cats$variable == v, ]
    if (!nrow(d)) return(header)
    body <- data.frame(Variable = v, Statistic = d$code,
        Reference = .fraction(d$reference_n, d$reference_valid, d$reference_pct),
        Comparison = .fraction(d$comparison_n, d$comparison_valid, d$comparison_pct),
        Difference_pp = .pp(d$difference_pp))
    for (nm in setdiff(names(header), names(body))) body[[nm]] <- ""
    rbind(header, body)
  })
  # Keep the compact export in field order, with its denominators visible.
  columns <- setdiff(names(missing), c("Variable", "Difference_pp", "Test"))
  compact <- lapply(seq_along(rows), function(i) {
    v <- tests$variable[i]
    r <- rows[[i]]
    labels <- paste(v, r$Statistic)
    if (tests$type[i] == "categorical") {
      labels[1L] <- v
    } else {
      name <- if (nrow(r) > 1L) paste("Remaining", v) else v
      labels[nrow(r)] <- paste0(name, ", median [Q1, Q3]")
    }
    data.frame(Measure = c(paste(v, "missing"), labels),
               rbind(missing[i, columns, drop = FALSE], r[columns]),
               check.names = FALSE)
  })
  list(missingness = missing, values = .bind_fields(rows), table = .bind_fields(compact))
}

#' @rdname compare_variables
#' @param x Output from compare_variables().
#' @param ... Optional arguments passed to print.data.frame.
#' @export
print.clinqc_variables <- function(x, ...) {
  old <- options(width = max(148L, getOption("width")))
  on.exit(options(old))
  cat("Missingness, all cases\n")
  print(x$report$missingness, row.names = FALSE, right = FALSE, ...)
  cat("\nRecorded values, excluding missing observations\n")
  print(x$report$values, row.names = FALSE, right = FALSE, ...)
  cat("\nDifferences are comparison minus reference in percentage points.\n")
  if (x$settings$inference && x$settings$adjust != "none") {
    cat("Separate adjustments for missingness and recorded values.",
        x$settings$family_size, "and", x$settings$value_family_size,
        "planned tests respectively.\n")
  }
  invisible(x)
}
