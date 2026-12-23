#' Clinical data quality and risk-adjusted outcome monitoring
#'
#' Use [compare_variables()] to tabulate missingness and recorded values.
#' Inspect individual fields with [assess_missingness()] for completeness,
#' [compare_categories()] for codes and [compare_distributions()] for
#' continuous measurements. Compare predicted risks with [compare_risk_bands()].
#'
#' Calibrate the moving average with [calibrate_ewma()] and the
#' expected minus observed chart with [calibrate_vmask()]. Inspect
#' fitted charts with [plot_ewma()] and [plot_vmask()].
#'
#' Evaluate a fixed design with [simulate_run_lengths()] and display
#' the distribution of time to first signal with [plot_run_lengths()].
#'
#' @section ANZPICR example:
#' The synthetic example compares base excess recording, specimen source
#' and the absolute values from arterial and capillary samples. The file
#' ANZPICR_fields_2026.csv in extdata summarises the January 2026 data
#' dictionary. Older extracts require their own definitions. The package
#' does not apply current validation rules automatically.
#' @references
#' ANZICS CORE. ANZPICR Data Dictionary, version 3.0 (January 2026),
#' sections 5.1, 5.5 and 5.6 and appendices A and B.
#' \href{https://www.anzics.org/public/311/files/PDFs/CORE/ANZPICR-Data-Dictionary-1.pdf}{Official dictionary}.
#'
#' ANZICS CORE. PIM2 and PIM3 information booklet, printed p. 12,
#' \href{https://www.anzics.org/public/311/files/PDFs/CORE/ANZPICR-PIM2-PIM3-Information-Booklet.pdf}{PIM3-anz15 specification}.
#'
#' Vandenbroucke JP et al. (2007). Strengthening the Reporting of
#' Observational Studies in Epidemiology (STROBE): Explanation and
#' Elaboration. PLoS Medicine 4, e297. See item 14(b).
#' \doi{10.1371/journal.pmed.0040297}.
#'
#' Cook DA, Coory M, Webster RA (2011). Exponentially weighted moving
#' average charts to compare observed and expected values for monitoring
#' risk-adjusted hospital indicators. BMJ Quality and Safety 20, 469-474.
#' \doi{10.1136/bmjqs.2008.031831}.
#'
#' Wittenberg P, Gan FF, Knoth S (2018). A simple signaling rule for
#' variable life-adjusted display derived from an equivalent risk-adjusted
#' CUSUM chart. Statistics in Medicine 37,
#' 2455-2473. \doi{10.1002/sim.7647}.
#' @examples
#' demo_path <- system.file("examples", "workflow.R", package = "clinQC")
#' # Run the workflow interactively with source(demo_path).
#'
#' @useDynLib clinQC, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom graphics abline axis barplot legend lines mtext par plot plot.new plot.window points rect segments text title
#' @importFrom stats median sd
#' @importFrom utils tail
"_PACKAGE"
