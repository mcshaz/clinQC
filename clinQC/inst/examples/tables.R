# Optional Word export. Install flextable once with install.packages("flextable").
# Source this script, then call save_example_tables("tables.docx").
library(clinQC)
library(flextable)

# Format analysis output separately, so the underlying numbers stay available.
report_table <- function(x, title, note, widths) {
  stopifnot(length(widths) == ncol(x))
  flextable(x) |>
    theme_booktabs(bold_header = TRUE) |>
    add_header_lines(title, top = TRUE) |>
    add_footer_lines(note) |>
    font(fontname = "Times New Roman", part = "all") |>
    fontsize(size = 11, part = "all") |>
    fontsize(i = 1, size = 13, part = "header") |>
    fontsize(size = 10, part = "footer") |>
    bold(i = 1, part = "header") |>
    italic(italic = FALSE, part = "footer") |>
    color(color = "#181818", part = "all") |>
    bg(i = 2, bg = "#EDF1F4", part = "header") |>
    padding(padding = 4, part = "all") |>
    padding(i = 1, padding.top = 6, padding.bottom = 8, part = "header") |>
    padding(padding.top = 6, part = "footer") |>
    align(align = "left", part = "all") |>
    align(j = 2:ncol(x), align = "right", part = "body") |>
    align(i = 2, j = 2:ncol(x), align = "right", part = "header") |>
    width(j = seq_along(widths), width = widths) |>
    set_table_properties(layout = "fixed", opts_word = list(split = FALSE))
}

save_example_tables <- function(path) {
  ref <- example_cohorts$reference
  cmp <- example_cohorts$comparison
  bp <- compare_variables(ref, cmp, continuous = "SBPA",
                          special_values = list(SBPA = c(0, 30)))
  x <- bp$report$table
  x$Measure <- c("Missing", "0 mmHg", "30 mmHg", "Other readings")
  t1 <- report_table(x,
    "Table 1. Systolic blood pressure at admission",
    paste("Simulated data. Missingness uses all admissions. Percentages for 0 and 30 mmHg use",
          "recorded pressures. Fisher's exact test compares each proportion. Other readings are",
          "shown as median [Q1, Q3] in mmHg and compared by the Mann-Whitney test.",
          "Holm adjustment groups the three recorded-value tests. Missingness is tested separately."),
    c(1.5, 1.85, 1.85, .58, .72))

  dx <- compare_categories(ref$PDX, cmp$PDX)
  x <- with(dx$all, data.frame(
    Diagnosis = code,
    Reference = sprintf("%d (%.1f%%)", reference_n, reference_pct),
    Comparison = sprintf("%d (%.1f%%)", comparison_n, comparison_pct),
    "Difference (95% CI)" = sprintf("%+.1f (%+.1f to %+.1f)",
                                   difference_pp, lower95_pp, upper95_pp),
    "Holm p" = ifelse(p_holm < .0001, "<0.0001", sprintf("%.4f", p_holm)),
    check.names = FALSE))
  names(x)[2:3] <- sprintf("%s\n(n = %d)", names(x)[2:3], dx$denominators$valid)
  t2 <- report_table(x,
    "Table 2. Primary diagnosis by cohort",
    paste("Simulated admissions. Percentages use non-missing diagnoses.",
          "Differences are comparison minus reference in percentage points, with",
          "pointwise 95% confidence intervals. Two-sided Fisher tests compare each",
          "diagnosis with all other diagnoses. Holm adjustment covers all four tests."),
    c(1.22, 1.19, 1.24, 2.08, .77))

  section <- officer::prop_section(
    page_size = officer::page_size(width = 8.5, height = 11),
    page_margins = officer::page_mar(gutter = 0))
  save_as_docx(t1, t2, path = path, pr_section = section)
}
