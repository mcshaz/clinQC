#' Compare predicted risk bands defined by the reference cohort
#'
#' Uses type 1 empirical deciles from the reference only. A tie at a boundary
#' remains in the band ending there. Empty bands are omitted. Actual percentages
#' can differ from ten. No outcome is used. Each admission receives equal weight.
#'
#' @inheritParams compare_distributions
#' @param B Number of random label permutations. Zero gives descriptive
#'   results. Permutation inference assumes exchangeability under the null.
#' @param reference,comparison Vectors of predicted probabilities in the interval from 0 to 1.
#'   Missing probabilities are counted and excluded.
#' @param low_percentile Optional percentile between 0 and 100 for a single
#'   prespecified cumulative lower-tail comparison, inclusive at the cutoff.
#' @details With positive B, each permutation re-estimates reference quantiles.
#'   The global statistic is Pearson's chi-squared statistic. Each p_max_gap
#'   compares the absolute band difference with the permutation maximum over all
#'   bands under equal distributions. The optional lower-tail test is two-sided
#'   and separate. Interpret in the light of clustering or repeated admissions.
#'   The cited work covers quantiles and Monte Carlo inference. Re-estimating
#'   reference cutpoints and using maximum absolute gaps are design choices
#'   for this comparison. This procedure uses no observed mortality.
#' @return A list containing bands, cutpoints, an optional lower-tail row,
#'   sample sizes, missing counts, the global statistic and permutation p-value.
#'   Ratios divide comparison by reference. A zero denominator yields NA.
#' @references
#' Hyndman RJ, Fan Y (1996). Sample quantiles in statistical packages.
#' The American Statistician 50, 361-365.
#' \doi{10.1080/00031305.1996.10473566}.
#'
#' Agresti A (2007). An Introduction to Categorical Data Analysis,
#' 2nd ed. Wiley. \doi{10.1002/0470114754}.
#'
#' Phipson B, Smyth GK (2010). Permutation P-values should never be
#' zero: calculating exact P-values when permutations are randomly
#' drawn. Statistical Applications in
#' Genetics and Molecular Biology 9, Article 39.
#' \doi{10.2202/1544-6115.1585}.
#' @examples
#' b <- compare_risk_bands((1:100)/1000,(2:80)/1000,B=99,low_percentile=20)
#' b$lower
#' plot(b)
#' @export
compare_risk_bands <- function(reference, comparison, B=0L, seed=812L,
                               low_percentile=NULL, cores=1L) {
  .check_risk(reference, allow_missing=TRUE)
  .check_risk(comparison, allow_missing=TRUE)
  if (!is.null(low_percentile) &&
      (!is.numeric(low_percentile) || length(low_percentile)!=1L ||
       !is.finite(low_percentile) || low_percentile<=0 || low_percentile>=100))
    stop("low_percentile must be strictly between 0 and 100.")

  missing <- c(reference=sum(is.na(reference)), comparison=sum(is.na(comparison)))
  ref <- reference[!is.na(reference)]
  cmp <- comparison[!is.na(comparison)]
  nr <- length(ref)
  nc <- length(cmp)
  N <- nr + nc
  if (N >= .Machine$integer.max) stop("This implementation requires fewer than 2^31-1 observations.")

  # Sort unique risks once. Cumulative counts allow each permutation to
  # re-estimate the cutpoints without sorting the entire sample again.
  z <- c(ref, cmp)
  values <- sort(unique(z))
  group <- match(z, values)
  J <- length(values)
  pooled <- tabulate(group, nbins=J)
  pooled_cum <- cumsum(pooled)
  pct <- c(seq(10,90,10),low_percentile)
  ranks <- pmax(1, pmin(nr, ceiling(as.double(nr)*pct/100)))

  evaluate <- function(freq_ref) {
    cr <- cumsum(freq_ref)
    ix <- findInterval(ranks-1, cr) + 1L
    r <- cr[ix]
    c1 <- pooled_cum[ix] - r
    R <- diff(c(0,r[1:9],nr))
    C <- diff(c(0,c1[1:9],nc))
    total <- R+C
    ok <- total>0
    # Pearson statistic for group by band. Repeated cutpoints can leave
    # empty intervals. They contribute zero and are omitted in the report.
    pearson <- sum((as.double(nr)*C[ok] - as.double(nc)*R[ok])^2 /
                   (as.double(nr)*nc*total[ok]))
    delta <- 100*(C/nc-R/nr)
    low <- if (length(ix)>9L) 100*(c1[10]/nc-r[10]/nr) else NA_real_
    list(pearson=pearson, delta=delta, low=low, ix=ix, r=r, c1=c1,
         ref=R, cmp=C, use=ok)
  }
  fr <- tabulate(group[seq_len(nr)], nbins=J)
  obs <- evaluate(fr)
  cuts <- values[obs$ix[1:9]]
  cutpoints <- data.frame(percentile=pct[1:9], risk=cuts,
       reference_pct_at_cut=100*fr[obs$ix[1:9]]/nr,
       reference_pct_at_or_below=100*obs$r[1:9]/nr,
       comparison_pct_at_or_below=100*obs$c1[1:9]/nc)
  if (anyDuplicated(cuts))
    message("Tied cutpoints. Empty intervals have been omitted. See $cutpoints.")
  rprop <- obs$ref/nr
  cprop <- obs$cmp/nc
  ratio <- ifelse(obs$ref>0, cprop/rprop, NA_real_)
  bands <- data.frame(band=seq_len(10), lower_exclusive=c(-Inf,cuts),
      upper_inclusive=c(cuts,Inf), reference_n=obs$ref, comparison_n=obs$cmp,
      reference_pct=100*rprop, comparison_pct=100*cprop,
      difference_pp=obs$delta, representation_ratio=ratio)
  low <- NULL
  if (!is.null(low_percentile))
    low <- data.frame(percentile=low_percentile, upper_inclusive=values[obs$ix[10]],
                      reference_pct=100*obs$r[10]/nr,
                      comparison_pct=100*obs$c1[10]/nc, difference_pp=obs$low)
  pv <- .permutation_p(B,seed,cores,group,nr,J,obs$pearson,ranks,obs$delta,obs$low)
  global_p <- pv[1]
  if (B>0L) {
    bands$p_max_gap <- pv[2:11]
    if (!is.null(low)) low$p_two_sided <- pv[12]
  }
  bands <- bands[obs$use,,drop=FALSE]
  rownames(bands) <- NULL
  structure(list(bands=bands,cutpoints=cutpoints,lower=low,
    n=c(reference=nr, comparison=nc), missing=missing, B=B,
    pearson=obs$pearson,global_p=global_p), class="clinqc_bands")
}

#' @rdname compare_risk_bands
#' @param x Object returned by compare_risk_bands().
#' @param ... Other arguments for the bar plot.
#' @export
plot.clinqc_bands <- function(x, comparison="Comparison", reference="Reference", ...) {
  b <- x$bands
  y <- b$difference_pp
  labs <- paste0("D",b$band)
  if (anyDuplicated(x$cutpoints$risk)) labs <- paste0("B",seq_along(y))
  old <- par(mar=c(4.2,4.8,3.4,1.1),mgp=c(2.8,.75,0))
  on.exit(par(old),add=TRUE)
  lim <- max(abs(y)*1.18,0.1)
  col <- ifelse(y>=0,"#00766F","#B44D26")
  barplot(y,names.arg=labs,col=col,border=NA,ylim=c(-lim,lim),
          ylab="Difference (percentage points)",
          xlab="Reference risk bands, lowest to highest",las=1,
          main=paste(comparison,"minus",reference),...)
  abline(h=0,col="#273D50")
  invisible(x)
}
