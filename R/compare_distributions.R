.permute_job <- function(i, sizes, seed, group, nr, J, ranks, stat, gaps, low) {
  qc_permute_cpp(group, nr, J, as.integer(ranks), stat, gaps, low,
                 sizes[i], seed+i-1)
}

.permutation_p <- function(B, seed, cores, group, nr, J, stat, ranks=integer(),
                           gaps=numeric(), low=0) {
  if (!.count(B,0) || !.count(seed,0) || seed+32>=.Machine$integer.max ||
      !.count(cores)) stop("Check B, seed and cores.")
  if (!B) return(rep(NA_real_,12L))
  sizes <- .batch_sizes(B)
  cl <- .start_workers(cores,length(sizes))
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
  parts <- .map_jobs(cl,seq_along(sizes),.permute_job,sizes=sizes,seed=seed,
                     group=group,nr=nr,J=J,ranks=ranks,stat=stat,gaps=gaps,low=low)
  (1+Reduce("+",parts))/(B+1)
}

#' Compare two continuous distributions, including tied measurements
#'
#' Reports comparison minus reference at selected quantiles, and the
#' largest absolute gap between empirical cumulative distributions (the
#' two-sample Kolmogorov-Smirnov statistic). The optional two-sided
#' randomisation test keeps tied measurements intact and permutes labels.
#' Missing values are counted then excluded. Use the same units in each vector.
#'
#' @param reference,comparison Numeric vectors of measurements.
#' @param probs Quantiles to display. The default uses the minimum, 10th,
#'   25th, 50th, 75th and 90th percentiles and maximum. Uses R type 7.
#' @param B Number of label permutations. Zero omits the KS p-value.
#'   A positive B is required for rank_test = "permutation".
#'   Inference assumes exchangeable admission labels under the null. Repeated
#'   patients and unit or time effects can invalidate this assumption.
#' @param rank_test Two-sided Mann-Whitney method. The default "asymptotic"
#'   uses midranks, a tie-adjusted variance and a continuity correction.
#'   "permutation" uses B random allocations of the pooled midranks.
#'   "none" omits rank inference. Use B = 0 and rank_test = "none"
#'   for a descriptive comparison.
#' @param seed Nonnegative integer seed.
#' @param cores Number of local workers for permutation batches.
#' @details The rank test assesses ordering. A simple median-shift
#'   interpretation requires additional distributional assumptions.
#'   An empirical cumulative plot displays the share at or below each
#'   value. It can reveal a shift in a tail despite similar medians.
#'   Its horizontal axis is the measurement, independent of admission order.
#'   The normal approximation uses [stats::wilcox.test()] with
#'   exact = FALSE and correct = TRUE. Measurements are ranked as stored.
#'   Apply the recording precision before calling if floating-point noise
#'   could split intended ties.
#'   The permutation option uses absolute deviations from the null mean
#'   of U and preserves ties. It can be useful with small or heavily tied
#'   samples. If all pooled measurements are equal the rank p-value is NA.
#' @return A list with counts, quantiles, empirical CDFs, the KS statistic
#'   D, its first location, signed gap and optional KS p_value. The separate
#'   mann_whitney list contains the comparison U, probability_index
#'   (a comparison value exceeds a reference value, with half credit
#'   for equality), the two-sided p and test label.
#' @references
#' Hyndman RJ, Fan Y (1996). Sample quantiles in statistical packages.
#' The American Statistician 50, 361-365.
#' \doi{10.1080/00031305.1996.10473566}.
#'
#' Schroer G, Trenkler D (1995). Exact and randomization distributions
#' of Kolmogorov-Smirnov tests two or three samples.
#' Computational Statistics and Data
#' Analysis 20, 185-202. \doi{10.1016/0167-9473(94)00040-P}.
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
#' # Synthetic signed observations from eligible samples only.
#' a <- c(-6, -2, 0, 2, 6)
#' b <- c(-12, -4, 0, 4, 12)
#' compare_distributions(a, b)$quantiles
#' magnitude <- compare_distributions(abs(a), abs(b), B = 199,
#'                                    rank_test = "permutation")
#' magnitude$quantiles
#' magnitude$mann_whitney
#' @export
compare_distributions <- function(reference, comparison,
                                  probs=c(0,.1,.25,.5,.75,.9,1),
                                  B=0L, seed=812L, cores=1L,
                                  rank_test=c("asymptotic","permutation","none")) {
  rank_test <- match.arg(rank_test)
  .check_numeric(reference,"reference")
  .check_numeric(comparison,"comparison")
  .check_numeric(probs,"probs",FALSE)
  if (any(probs<0 | probs>1)) stop("probs must be in [0,1].")
  a <- reference[!is.na(reference)]
  b <- comparison[!is.na(comparison)]
  nr <- length(a)
  nc <- length(b)
  values <- sort(unique(c(a,b)))
  J <- length(values)
  group <- match(c(a,b),values)
  ra <- cumsum(tabulate(group[seq_len(nr)],nbins=J))/nr
  rb <- cumsum(tabulate(group[nr+seq_len(nc)],nbins=J))/nc
  i <- which.max(abs(rb-ra))
  D <- abs(rb[i]-ra[i])
  qa <- stats::quantile(a,probs,names=FALSE)
  qb <- stats::quantile(b,probs,names=FALSE)
  if (rank_test == "permutation" && !.count(B))
    stop("Set B to a positive integer for the rank permutation test.")
  pv <- .permutation_p(B,seed,cores,group,nr,J,D)[1L]
  structure(list(n=c(reference=nr,comparison=nc),
       missing=c(reference=sum(is.na(reference)),comparison=sum(is.na(comparison))),
       quantiles=data.frame(probability=probs,reference=qa,comparison=qb,difference=qb-qa),
       cdf=data.frame(value=values,reference=ra,comparison=rb),
       mann_whitney=.rank_result(a,b,rank_test,B,seed,cores),
       D=D, at=values[i], difference_pp=100*(rb[i]-ra[i]), B=B, p_value=pv),
       class="clinqc_distribution")
}

#' @rdname compare_distributions
#' @usage \method{plot}{clinqc_distribution}(x, xlab = "Value",
#'     labels = c("Reference", "Comparison"), ...)
#' @param x Object returned by compare_distributions().
#' @param xlab Horizontal axis title.
#' @param labels Legend entries for reference and comparison.
#' @param ... Other graphical arguments.
#' @export
plot.clinqc_distribution <- function(x, xlab="Value",
                                     labels=c("Reference","Comparison"), ...) {
  d <- x$cdf
  pal <- c("#156B79","#B54C20")
  plot(d$value,d$reference,type="n",ylim=c(0,1),xlab=xlab,
       ylab="Cumulative proportion",bty="l",...)
  xx <- c(par("usr")[1],d$value)
  lines(xx,c(0,d$reference),type="s",col=pal[1],lwd=2)
  lines(xx,c(0,d$comparison),type="s",col=pal[2],lwd=2,lty=2)
  legend("bottomright",labels,col=pal,lty=1:2,lwd=2,bty="n")
  invisible(x)
}
