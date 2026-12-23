#' Compare missingness and recorded values across multiple fields
#'
#' Produce two printable tables and their numeric components. Specify the
#' field types explicitly so integer diagnosis codes are treated as categories.
#' All differences are comparison minus reference.
#'
#' @param reference,comparison Data frames with one row per admission.
#' @param categorical,continuous Character vectors of distinct, non-overlapping
#'   field names. Supply at least one of the two vectors.
#' @inheritParams assess_missingness
#' @param inference Set FALSE to omit inference from both printed tables.
#' @param rank_test Two-sided Mann-Whitney method for recorded measurements.
#'   "asymptotic" uses the tie-corrected normal approximation with continuity
#'   correction. "permutation" randomly reallocates pooled midranks.
#' @param B Monte Carlo replicates for sparse multi-category tables and
#'   for each optional rank permutation test. No KS test is run here.
#' @param seed Nonnegative integer for the Monte Carlo tests.
#' @param cores Number of local workers for rank permutations.
#' @details
#' All rows enter the missingness denominator. Empty and whitespace-only
#' strings, NA and user-specified missing codes are excluded from recorded
#' values. A zero denominator yields NA, and an absent category in a cohort
#' with recorded data has frequency zero. Medians and quartiles use type 7.
#'
#' The first family contains one two-sided Fisher test of missingness per
#' requested variable. The second contains one overall test per variable
#' using recorded values. The two families are adjusted separately. Fields
#' without a testable contrast retain their place in the planned family
#' size and have NA p-values. Set adjust = "none" for raw p-values alone
#' in the printed report. Adjustments do not span multiple calls.
#'
#' Binary variables use a two-sided Fisher test. With more categories the
#' comparison uses Pearson's statistic, with fixed-margin Monte Carlo
#' inference when any expected count is less than five. A categorical
#' p-value applies to the variable as a whole. For individual category
#' contrasts use [compare_categories()]. For rank test assumptions and the
#' direction of the probability index see [compare_distributions()].
#'
#' Inference assumes independent admissions. Permutation tests require
#' exchangeability under the null. These tests do not correct for repeated
#' patients, clustering by site or time, or selection of variables after
#' inspecting the results. The two families have separate error control.
#' @return A clinqc_variables object with numeric data frames named
#'   missingness, categorical, continuous and tests. The tests table has
#'   one recorded-value test per variable. The continuous table also
#'   includes those rows' p-values. The report list holds two formatted
#'   data frames (missingness and values). Settings give the family size
#'   and analysis options. Raw p-values are in p and adjusted values in
#'   p_adjusted. When inference is disabled, numeric p-values are NA.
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
#'
#' Mann HB, Whitney DR (1947). On a test of whether one of two random
#' variables is stochastically larger than the other.
#' Annals of Mathematical Statistics 18, 50-60.
#' \doi{10.1214/aoms/1177730491}.
#'
#' Fay MP, Proschan MA (2010). Wilcoxon-Mann-Whitney or t-test?
#' On assumptions for hypothesis tests and multiple interpretations of
#' decision rules. Statistics Surveys 4, 1-39.
#' \doi{10.1214/09-SS051}.
#'
#' Phipson B, Smyth GK (2010). Permutation P-values should never be
#' zero: calculating exact P-values when permutations are randomly
#' drawn. Statistical Applications in
#' Genetics and Molecular Biology 9, Article 39.
#' \doi{10.2202/1544-6115.1585}.
#' @examples
#' ref <- data.frame(BE_SOURCE = c(1,1,2,0), BEA = c(-3,0,0,999))
#' cmp <- data.frame(BE_SOURCE = c(1,3,3,0), BEA = c(-4,0,1,999))
#' tab <- compare_variables(ref, cmp, categorical = "BE_SOURCE",
#'                          continuous = "BEA",
#'                          missing_values = list(BEA = 999),
#'                          rank_test = "permutation", B = 199)
#' print(tab)
#' tab$categorical
#' tab$tests
#' @export
compare_variables <- function(reference, comparison, categorical = NULL,
                              continuous = NULL, missing_values = list(),
                              adjust = "holm", inference = TRUE,
                              rank_test = c("asymptotic", "permutation"),
                              B = 9999L, seed = 812L, cores = 1L) {
  rank_test <- match.arg(rank_test)
  adjust <- .adjust_method(adjust)
  if ((!is.null(categorical) && !is.character(categorical)) ||
      (!is.null(continuous) && !is.character(continuous)))
    stop("Specify field names as character vectors.")
  vars <- unname(c(categorical, continuous))
  if (!.flag(inference) || !.count(B) || !.count(cores) || !.count(seed, 0) ||
      seed + 32 * length(vars) >= .Machine$integer.max)
    stop("Check inference, B, seed and cores.")
  a <- .clean_columns(reference, vars, missing_values)
  b <- .clean_columns(comparison, vars, missing_values)
  miss <- .missing_table(b, a, inference, adjust)
  names(miss)[2:4] <- c("comparison_n", "comparison_missing",
                        "comparison_missing_pct")
  if (!inference) {
    miss$p <- miss$p_adjusted <- NA_real_
    miss$test <- "Descriptive only"
  }
  miss <- miss[c("variable", "reference_n", "reference_missing",
                 "reference_missing_pct", "comparison_n", "comparison_missing",
                 "comparison_missing_pct", "difference_pp", "p", "p_adjusted", "test")]
  tests <- data.frame(variable = vars,
      type = ifelse(vars %in% categorical, "categorical", "continuous"),
      reference_valid = miss$reference_n - miss$reference_missing,
      comparison_valid = miss$comparison_n - miss$comparison_missing,
      test = "Descriptive only", p = NA_real_)
  cl <- NULL
  if (inference && rank_test == "permutation" && length(continuous)) {
    cl <- .start_workers(cores, min(32L, B))
    if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
  }
  cats <- nums <- list()
  for (i in seq_along(vars)) {
    v <- vars[i]
    x <- a[[v]][!is.na(a[[v]])]
    y <- b[[v]][!is.na(b[[v]])]
    nr <- length(x)
    nc <- length(y)
    # Each field has room for up to 32 fixed permutation batches.
    s <- seed + (i - 1) * 32
    if (v %in% categorical) {
      x <- as.character(x)
      y <- as.character(y)
      codes <- sort(unique(c(x, y)))
      r <- tabulate(match(x, codes), nbins = length(codes))
      q <- tabulate(match(y, codes), nbins = length(codes))
      pr <- if (nr) 100 * r / nr else rep(NA_real_, length(codes))
      pq <- if (nc) 100 * q / nc else rep(NA_real_, length(codes))
      cats[[v]] <- data.frame(variable = rep(v, length(codes)), code = codes,
          reference_n = r, reference_valid = rep(nr, length(codes)), reference_pct = pr,
          comparison_n = q, comparison_valid = rep(nc, length(codes)), comparison_pct = pq,
          difference_pp = pq - pr)
      if (!inference) next
      if (!nr || !nc) {
        tests$test[i] <- "No recorded values in a cohort"
      } else if (length(codes) < 2L) {
        tests$test[i] <- "Constant recorded value"
      } else {
        g <- .category_global(rbind(r, q), B, s)
        tests$p[i] <- g$p.value
        tests$test[i] <- if (length(codes) == 2L) "Fisher exact" else
          if (any(g$expected < 5)) "Pearson (Monte Carlo)" else "Pearson"
      }
    } else {
      if (nr) .check_numeric(x, v, allow_missing = FALSE)
      if (nc) .check_numeric(y, v, allow_missing = FALSE)
      rx <- .quartiles(x)
      ry <- .quartiles(y)
      m <- .rank_result(x, y, if (inference) rank_test else "none", B, s, cores, cl)
      nums[[v]] <- data.frame(variable = v,
          reference_valid = nr, reference_q1 = rx[1], reference_median = rx[2],
          reference_q3 = rx[3], comparison_valid = nc, comparison_q1 = ry[1],
          comparison_median = ry[2], comparison_q3 = ry[3],
          U = m$U, probability_index = m$probability_index)
      if (inference) {
        tests$test[i] <- m$test
        tests$p[i] <- m$p
      }
    }
  }
  tests$p_adjusted <- .adjust_family(tests$p, adjust)
  cat_table <- .bind_fields(cats)
  num_table <- .bind_fields(nums)
  if (nrow(num_table)) {
    ii <- match(num_table$variable, tests$variable)
    num_table <- cbind(num_table, tests[ii, c("p", "p_adjusted", "test")])
    rownames(num_table) <- NULL
  }
  report <- .comparison_report(miss, cat_table, num_table, tests, inference, adjust)
  structure(list(missingness = miss, categorical = cat_table, continuous = num_table,
                 tests = tests, report = report,
                 settings = list(adjust = adjust, family_size = length(vars),
                     inference = inference, rank_test = rank_test,
                     B = B, seed = seed, cores = cores)),
            class = "clinqc_variables")
}

.quartiles <- function(x) {
  if (!length(x)) return(rep(NA_real_, 3L))
  stats::quantile(x, c(.25, .5, .75), type = 7, names = FALSE)
}

.bind_fields <- function(x) {
  if (!length(x)) return(data.frame())
  out <- do.call(rbind, unname(x))
  rownames(out) <- NULL
  out
}
