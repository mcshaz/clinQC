# Keep the same missing-value definition for both parts of the comparison.
# Return a list so that subsetting a tibble or a data.table is unambiguous.
.clean_columns <- function(data, variables, missing_values, blank_missing = TRUE) {
  if (!is.character(variables) || !length(variables) || anyNA(variables) ||
      any(!nzchar(variables)) || anyDuplicated(variables))
    stop("variables must contain distinct, nonempty column names.")
  if (!.flag(blank_missing) || !is.list(missing_values) ||
      (length(missing_values) && (is.null(names(missing_values)) ||
        anyDuplicated(names(missing_values)) ||
        !all(names(missing_values) %in% variables))))
    stop("Use a named list of missing codes for selected variables.")
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
      !all(variables %in% names(data)))
    stop("Supply nonempty data frames containing all selected variables.")
  cols <- lapply(variables, function(v) {
    x <- data[[v]]
    if (!is.atomic(x) || !is.null(dim(x))) stop("Unsupported column: ", v)
    codes <- missing_values[[v]]
    if (is.factor(x) || is.character(x)) {
      x <- trimws(as.character(x))
      if (blank_missing) x[!nzchar(x)] <- NA_character_
      codes <- trimws(as.character(codes))
    }
    if (length(codes)) x[x %in% codes] <- NA
    x
  })
  names(cols) <- variables
  cols
}

.adjust_method <- function(adjust) {
  if (!is.character(adjust) || length(adjust) != 1L ||
      !adjust %in% c("none", "holm", "bonferroni"))
    stop("Choose adjust = 'holm', 'bonferroni' or 'none'.")
  adjust
}

# Count planned hypotheses even if a particular contrast is uninformative.
.adjust_family <- function(p, adjust) {
  stats::p.adjust(p, method = adjust, n = length(p))
}

.missing_table <- function(cmp, ref, inference, adjust) {
  count <- function(cols) vapply(cols, function(x) sum(is.na(x)), numeric(1),
                                  USE.NAMES = FALSE)
  n <- length(cmp[[1L]])
  m <- count(cmp)
  out <- data.frame(variable = names(cmp), n = n, missing = m,
                    missing_pct = 100 * m / n)
  if (is.null(ref)) return(out)
  nr <- length(ref[[1L]])
  mr <- count(ref)
  out$reference_n <- nr
  out$reference_missing <- mr
  out$reference_missing_pct <- 100 * mr / nr
  out$difference_pp <- out$missing_pct - out$reference_missing_pct
  if (inference) {
    informative <- (mr + m > 0) & (mr + m < n + nr)
    out$p <- vapply(seq_along(m), function(j) {
      if (!informative[j]) return(NA_real_)
      tab <- rbind(c(mr[j], nr - mr[j]), c(m[j], n - m[j]))
      stats::fisher.test(tab, alternative = "two.sided", conf.int = FALSE)$p.value
    }, numeric(1))
    out$p_adjusted <- .adjust_family(out$p, adjust)
    out$test <- ifelse(informative, "Fisher exact", "Constant missingness")
  }
  out
}

#' Compare the percentage missing for each field
#'
#' For each field the denominator is the total number of admissions in its
#' cohort. The difference in percentage points is comparison minus reference.
#' Zero remains a recorded value unless explicitly declared missing.
#'
#' @param data Data frame of comparison admissions, one row per admission.
#' @param reference Optional reference data frame.
#' @param variables Field names. Defaults to the columns of data.
#' @param missing_values Named list of additional unknown or missing codes
#'   by field, applied to both cohorts. Character codes are trimmed.
#' @param blank_missing Count empty or whitespace-only strings as missing.
#' @param inference If TRUE and a reference is supplied, compare missing
#'   versus recorded counts using two-sided Fisher exact tests.
#' @param adjust Multiple testing method. Use "holm" (default),
#'   "bonferroni" or "none". With "none", p_adjusted equals p.
#' @details The adjustment family is all requested fields in this call.
#'   A field with a constant missingness indicator across the pooled data
#'   has no contrast. It returns NA for both p-values and retains its place
#'   in the planned family size. Tests assume independent admissions.
#'   A difference in completeness does not establish a missing-data mechanism.
#' @return A data frame. The columns n, missing and missing_pct describe
#'   data. Reference columns have the prefix reference_. With both cohorts,
#'   difference_pp is supplied. With inference, p and p_adjusted are numeric
#'   and test identifies uninformative fields.
#' @seealso [compare_variables()] for a combined report.
#' @references
#' Vandenbroucke JP et al. (2007). Strengthening the Reporting of
#' Observational Studies in Epidemiology (STROBE): Explanation and
#' Elaboration. PLoS Medicine 4, e297. See item 14(b).
#' \doi{10.1371/journal.pmed.0040297}.
#'
#' Agresti A (2007). An Introduction to Categorical Data Analysis,
#' 2nd ed. Wiley. \doi{10.1002/0470114754}.
#'
#' Holm S (1979). A simple sequentially rejective multiple test
#' procedure. Scandinavian Journal of Statistics 6, 65-70.
#' \url{https://www.jstor.org/stable/4615733}.
#' @examples
#' unit <- data.frame(SBPA = c(90, 78, 999), BEA = c(-1, 0, 999))
#' peer <- data.frame(SBPA = c(85, 100), BEA = c(1, 999))
#' codes <- list(SBPA = 999, BEA = 999)
#' assess_missingness(unit, peer, missing_values = codes)
#' assess_missingness(unit, peer, missing_values = codes, adjust = "none")
#' @export
assess_missingness <- function(data, reference = NULL, variables = names(data),
                               missing_values = list(), blank_missing = TRUE,
                               inference = TRUE, adjust = "holm") {
  if (!.flag(inference)) stop("inference must be TRUE or FALSE.")
  adjust <- .adjust_method(adjust)
  cmp <- .clean_columns(data, variables, missing_values, blank_missing)
  ref <- if (!is.null(reference))
    .clean_columns(reference, variables, missing_values, blank_missing)
  .missing_table(cmp, ref, inference, adjust)
}
