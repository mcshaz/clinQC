# Shared by the single-field analysis and the multi-variable report.
# One global test precedes any examination of individual categories.
.category_global <- function(tab, B, seed) {
  if (ncol(tab) == 2L) return(stats::fisher.test(tab))
  expected <- outer(rowSums(tab) / sum(tab), colSums(tab))
  if (any(expected < 5)) {
    return(.with_seed(seed, stats::chisq.test(
      tab, simulate.p.value = TRUE, B = as.integer(B))))
  }
  stats::chisq.test(tab, correct = FALSE)
}

.code_values <- function(x) {
  if (!is.atomic(x) || !is.null(dim(x)) || !length(x))
    stop("Supply a vector with one value per admission.")
  y <- trimws(as.character(x))
  y[is.na(x) | !nzchar(y)] <- NA_character_
  y
}

# Wilson score limits for each proportion, then Newcombe method 10 for
# the difference between independent proportions. Pointwise 95% intervals.
.code_wilson <- function(x, n) {
  z <- stats::qnorm(.975)
  p <- x/n
  centre <- (x + z^2/2)/(n+z^2)
  width <- z*sqrt(x*(1-p)+z^2/4)/(n+z^2)
  list(lo=pmax(0,centre-width), hi=pmin(1,centre+width))
}

#' Compare mutually exclusive clinical categories
#'
#' Each admission has one category, for example PDX or ICU admission source.
#' Pooled admissions receive equal weight. Harmonise coding across time first.
#' NA and blank values are reported separately and excluded from proportions.
#' Inference assumes independent admissions. A pooled peer extract cannot
#' estimate between-unit variation. Use inference = FALSE for descriptive results.
#'
#' @param reference,comparison Vectors of codes in the reference and comparison
#'   groups, respectively. Differences are comparison minus reference.
#' @param top Display the union of the most frequent codes in each group,
#'   including ties. All observed codes enter the tests.
#' @param B Monte Carlo replicates for the global Pearson test when there
#'   are more than two categories and an expected count below five.
#' @param seed Nonnegative integer seed for the Monte Carlo test.
#' @param inference Calculate independent-admission tests and intervals.
#' @param ref_risk,cmp_risk Optional aligned risk vectors for an additional
#'   descriptive analysis of low-risk admissions.
#' @param cutoff A shared upper probability bound, inclusive. Supply with
#'   both risk vectors. Contributions use all valid risks as denominator,
#'   retaining missing codes in a separate row.
#' @return A list with denominators, table, global test, common and all code
#'   summaries, and optional low_risk decomposition. The all table includes
#'   every observed code. The n columns count admissions with that code.
#'   Each valid column gives the non-missing denominator for its cohort.
#'   The ratio is undefined for zero reference frequency. Differences use pointwise 95 percent
#'   Newcombe intervals. Two-sided Fisher tests of each code versus all
#'   others use Holm adjustment. A binary table has one distinct test.
#' @references
#' Agresti A (2007). An Introduction to Categorical Data Analysis,
#' 2nd ed. Wiley. \doi{10.1002/0470114754}.
#'
#' Hope ACA (1968). A simplified Monte Carlo significance test
#' procedure. Journal of the Royal Statistical Society B 30, 582-598.
#' \doi{10.1111/j.2517-6161.1968.tb00759.x}.
#'
#' Newcombe RG (1998). Interval estimation for the difference between
#' independent proportions: comparison of eleven methods. Statistics in Medicine
#' 17, 873-890. \url{https://pubmed.ncbi.nlm.nih.gov/9595617/}.
#'
#' Holm S (1979). A simple sequentially rejective multiple test
#' procedure. Scandinavian Journal of Statistics 6, 65-70.
#' \url{https://www.jstor.org/stable/4615733}.
#' @examples
#' peers <- rep(c(431,432,321),c(40,20,20))
#' unit <- rep(c(431,432,321),c(10,30,40))
#' dx <- compare_categories(peers, unit, top=2)
#' dx$common
#' plot(dx)
#' @export
compare_categories <- function(reference, comparison, top=15L, B=9999L,
                               seed=812L, inference=TRUE, ref_risk=NULL,
                               cmp_risk=NULL, cutoff=NULL) {
  int <- function(x, min=0) is.numeric(x) && length(x)==1L && is.finite(x) &&
    x>=min && x==floor(x) && x < .Machine$integer.max
  if (!int(top,1) || !int(B,1) || !int(seed) || !is.logical(inference) ||
      length(inference)!=1L || is.na(inference)) stop("Check top, B, seed and inference.")
  a <- .code_values(reference)
  b <- .code_values(comparison)
  den <- data.frame(group=c("reference","comparison"), total=c(length(a),length(b)),
                    missing=c(sum(is.na(a)),sum(is.na(b))))
  den$missing_pct <- 100*den$missing/den$total
  den$valid <- den$total-den$missing
  if (any(den$valid==0)) stop("Each group must have at least one recorded value.")
  nr <- den$valid[1]
  nc <- den$valid[2]
  codes <- sort(unique(c(a[!is.na(a)], b[!is.na(b)])))
  K <- length(codes)
  r <- tabulate(match(a,codes),nbins=K)
  q <- tabulate(match(b,codes),nbins=K)
  pr <- r/nr
  pq <- q/nc
  d <- pq-pr
  tab <- rbind(reference=r,comparison=q)
  colnames(tab) <- codes
  res <- data.frame(code=codes,reference_n=r,comparison_n=q,
                    reference_pct=100*pr,comparison_pct=100*pq,
                    difference_pp=100*d,ratio=ifelse(r>0,pq/pr,NA_real_))
  res$reference_valid <- nr
  res$comparison_valid <- nc
  # An unobserved reference category has no finite representation ratio.
  # Show a top code from either group. Include ties, never zero counts.
  res$common <- (r>0 & rank(-r,ties.method="min")<=top) |
                (q>0 & rank(-q,ties.method="min")<=top)
  global <- NULL
  if (inference && K>=2L) {
    wr <- .code_wilson(r,nr)
    wq <- .code_wilson(q,nc)
    res$lower95_pp <- 100*(d-sqrt((pq-wq$lo)^2+(wr$hi-pr)^2))
    res$upper95_pp <- 100*(d+sqrt((wq$hi-pq)^2+(pr-wr$lo)^2))
    global <- .category_global(tab, B, seed)
    # Test every observed code vs the remainder BEFORE filtering for display.
    # For a binary variable there is just one distinct comparison.
    if (K==2L) {
      res$p <- res$p_holm <- rep(global$p.value,2L)
    } else {
      res$p <- vapply(seq_len(K),function(j) {
        x <- rbind(c(q[j],nc-q[j]),c(r[j],nr-r[j]))
        stats::fisher.test(x,conf.int=FALSE)$p.value
      },numeric(1))
      res$p_holm <- stats::p.adjust(res$p,method="holm")
    }
  }
  res <- res[order(-abs(res$difference_pp),res$code),,drop=FALSE]
  rownames(res) <- NULL
  low <- NULL
  if (!is.null(ref_risk) || !is.null(cmp_risk) || !is.null(cutoff))
    low <- .low_risk_by_code(reference,ref_risk,comparison,cmp_risk,cutoff)
  structure(list(low_risk=low,denominators=den,table=tab,global=global,
                 common=res[res$common,,drop=FALSE],all=res),class="clinqc_categories")
}

# Use the optional labels argument for a named vector of PDX descriptions.
# For larger displays, open a tall plot window or a portrait PDF.
#' @rdname compare_categories
#' @usage \method{plot}{clinqc_categories}(x, labels = NULL,
#'     comparison = "Comparison", reference = "Reference", ...)
#' @param x Output of compare_categories().
#' @param labels Optional named vector of display names indexed by code.
#' @param ... Extra arguments for the plot.
#' @export
plot.clinqc_categories <- function(x, labels=NULL, comparison="Comparison",
                                     reference="Reference", ...) {
  d <- x$common
  d <- d[order(d$difference_pp),,drop=FALSE]
  label <- d$code
  if (!is.null(labels)) {
    if (is.null(names(labels))) stop("Supply labels named by code.")
    desc <- unname(as.character(labels[match(label,names(labels))]))
    label <- ifelse(is.na(desc),label,paste(label,desc))
  }
  y <- seq_len(nrow(d))
  ci <- "lower95_pp" %in% names(d)
  span <- 1.09*max(.1,abs(c(d$difference_pp,d$lower95_pp,d$upper95_pp)))
  old <- par(no.readonly=TRUE)
  on.exit(par(old),add=TRUE)
  par(mar=c(4.6,min(19,max(4,1+max(nchar(label))*.47)),3.2,1.5),las=1)
  plot(NA,xlim=c(-span,span),ylim=c(.5,length(y)+.5),yaxt="n",
       ylab="",xlab="Difference in share of admissions (percentage points)",
       main=paste(comparison,"minus",reference),bty="n",...)
  axis(2,at=y,labels=label,tick=FALSE,cex.axis=.8)
  abline(h=y,col="#E5EBEF")
  abline(v=0,col="#526679",lty=2)
  col <- ifelse(d$difference_pp>=0,"#006D70","#A63F1E")
  if (ci) segments(d$lower95_pp,y,d$upper95_pp,y,col=col,lwd=1.7)
  points(d$difference_pp,y,pch=19,col=col)
  if (ci) mtext("Pointwise 95% confidence intervals",side=3,line=.15,cex=.8)
  invisible(x)
}

.low_risk_by_code <- function(ref_code,ref_risk,cmp_code,cmp_risk,cutoff) {
  if (!is.numeric(cutoff) || length(cutoff)!=1L || !is.finite(cutoff) ||
      cutoff<0 || cutoff>1) stop("cutoff must be a probability.")
  select <- function(code,risk) {
    x <- .code_values(code)
    if (!is.numeric(risk) || !is.null(dim(risk)) || length(risk)!=length(x) ||
        !any(!is.na(risk)) || any(risk<0 | risk>1,na.rm=TRUE))
      stop("Use aligned code and probability vectors for each group.")
    ok <- !is.na(risk)
    if (any(x=="<missing code>",na.rm=TRUE)) stop("Reserved label in use.")
    x[is.na(x)] <- "<missing code>"
    list(low=x[ok & risk<=cutoff], n=sum(ok), excluded=sum(!ok))
  }
  r <- select(ref_code,ref_risk)
  c1 <- select(cmp_code,cmp_risk)
  labs <- sort(unique(c(r$low,c1$low)))
  a <- tabulate(match(r$low,labs),nbins=length(labs))
  b <- tabulate(match(c1$low,labs),nbins=length(labs))
  out <- data.frame(code=labs,reference_n=a,comparison_n=b,
                    reference_pct=100*a/r$n,comparison_pct=100*b/c1$n,
                    contribution_pp=100*(b/c1$n-a/r$n))
  list(overall=data.frame(cutoff=cutoff,reference_n=r$n,comparison_n=c1$n,
       reference_missing_risk=r$excluded,comparison_missing_risk=c1$excluded,
       reference_pct=100*sum(a)/r$n,comparison_pct=100*sum(b)/c1$n,
       difference_pp=100*(sum(b)/c1$n-sum(a)/r$n)),
       by_code=out[order(-abs(out$contribution_pp)),,drop=FALSE])
}
