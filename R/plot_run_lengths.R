#' Monthly probabilities of first signal under baseline and increased odds
#'
#' Converts admissions to volume-equivalent months using constant throughput.
#' The last admission of each month belongs to that month. Signals after the
#' stored horizon stay in the denominator and are tabulated separately.
#' Smoothing is only applied to an optional overlay on the monthly bars.
#' Cumulative probabilities are always empirical. The references discuss
#' run length distributions. The conversion to volume-equivalent months
#' and the optional smoothing overlay are choices for this display.
#'
#' @param fit A successful [calibrate_ewma()] or [calibrate_vmask()] fit,
#'   or the result of [simulate_run_lengths()]. Earlier fits are compatible
#'   if they contain both run length vectors (`r0` and `r1` in `run_lengths`)
#'   and the odds ratio in `settings`.
#' @param admissions_per_year Annual admission volume for time conversion.
#' @param months Number of months to tabulate.
#' @param display_months One or two display horizons within months. The
#'   first applies to unchanged odds and the second to increased odds.
#' @param bandwidth Optional positive Gaussian smoothing bandwidth in months,
#'   one per scenario or one shared. The kernel is reflected at zero.
#' @param draw If FALSE, only return the numerical results.
#' @return Invisibly, a list with monthly (counts n0/n1, probability masses
#'   pmf0/pmf1, cumulative probabilities cdf0/cdf1), tail and original run
#'   lengths. Suffix 0 denotes baseline and suffix 1 the alternative.
#' @references
#' Chakraborti S (2007). Quality Engineering 19, 119-127.
#' Discussion of run length distributions and percentiles.
#' \doi{10.1080/08982110701276653}.
#'
#' Knoth S (2015). Run length quantiles of EWMA control charts
#' monitoring normal mean or/and variance.
#' International Journal of Production Research 53, 4629-4647.
#' \doi{10.1080/00207543.2015.1005253}.
#' @examples
#' sims <- simulate_run_lengths(c(.1,.2,.3),lambda=.10,k=2,nsim=80)
#' out <- plot_run_lengths(sims,admissions_per_year=120,months=60,
#'                         display_months=c(60,12))
#' out$monthly[12, ]
#' @export
plot_run_lengths <- function(fit, admissions_per_year=1200, months=1200L,
                             display_months=months, bandwidth=NULL, draw=TRUE) {
  if (!.flag(draw)) stop("draw must be logical.")
  if (!is.list(fit) || !.scalar(fit$settings$odds_ratio))
    stop("Supply a fitted chart or simulated run lengths.")
  if (!is.numeric(admissions_per_year) || length(admissions_per_year)!=1L ||
      !is.finite(admissions_per_year) || admissions_per_year<=0)
    stop("admissions_per_year must be a positive number.")
  if (!is.numeric(months) || length(months)!=1L || !is.finite(months) ||
      months<1 || months!=floor(months) || months>=.Machine$integer.max)
    stop("months must be a positive integer.")
  runs <- fit$run_lengths
  if (is.null(runs$r0) || is.null(runs$r1))
    stop("No confirmation runs available. Check fit$best and the ARL0 tolerance.")
  months <- as.integer(months)
  bin <- function(r) {
    if (!is.numeric(r) || !length(r) || any(!is.finite(r)) ||
        any(r<1 | r!=floor(r))) stop("Need complete first-signal times in admissions.")
    m <- ceiling(12 * as.double(r) / admissions_per_year)
    # tabulate is implemented in compiled code. A separate bin counts the tail.
    counts <- tabulate(as.integer(pmin(m,months+1L)), nbins=months+1L)
    n <- counts[seq_len(months)]
    list(n=n, pmf=n/length(r), cdf=cumsum(n)/length(r),
         late=counts[months+1L], total=length(r))
  }
  a <- bin(runs$r0)
  b <- bin(runs$r1)
  monthly <- data.frame(month=seq_len(months), n0=a$n, pmf0=a$pmf, cdf0=a$cdf,
                       n1=b$n, pmf1=b$pmf, cdf1=b$cdf)
  tail <- data.frame(odds_ratio=c(1,fit$settings$odds_ratio),
                     after_month=months, signals_after=c(a$late,b$late),
                     runs=c(a$total,b$total))
  tail$probability_after <- tail$signals_after/tail$runs
  out <- list(monthly=monthly, tail=tail, admissions_per_year=admissions_per_year,
                 odds_ratio=fit$settings$odds_ratio, run_lengths=runs)
  if (draw) .draw_run_lengths(out,display_months,bandwidth)
  invisible(out)
}

# Optional Gaussian smoothing of the monthly histogram. Place mass at each
# bin centre, reflect at time zero, then integrate each kernel over each month.
# Include mass beyond the visible window. The empirical CDF is never smoothed.
.smooth_mass <- function(r, rate, last, bw) {
  m <- ceiling(12*as.double(r)/rate)
  keep <- m <= last+ceiling(9*bw)+1
  tab <- table(m[keep])
  if (!length(tab)) return(numeric(last))
  mid <- as.numeric(names(tab))-0.5
  weights <- as.numeric(tab)/length(r)
  Fhat <- vapply(0:last, function(t) {
    sum(weights*(stats::pnorm((t-mid)/bw)-stats::pnorm((-t-mid)/bw)))
  }, numeric(1))
  pmax(0,diff(Fhat))
}

# Each row has its own time range. Scalar months/bandwidth applies to both rows.
# bandwidth = NULL (default) draws the empirical results alone.
.draw_run_lengths <- function(x, months, bandwidth) {
  if (!is.numeric(months) || !length(months)%in%c(1L,2L) ||
      any(!is.finite(months)) || any(months<1 | months!=floor(months) |
                                   months>nrow(x$monthly)))
    stop("Choose one or two whole display horizons within the stored months.")
  if (!is.null(bandwidth) && (!is.numeric(bandwidth) ||
      !length(bandwidth)%in%c(1L,2L) || any(!is.finite(bandwidth)) ||
      any(bandwidth<=0))) stop("Use one or two positive bandwidths in months.")
  months <- rep_len(months,2L)
  if (!is.null(bandwidth)) bandwidth <- rep_len(bandwidth,2L)
  old <- par(no.readonly=TRUE)
  on.exit(par(old),add=TRUE)
  par(mfrow=c(2,2), mar=c(3.4,4.5,2.5,0.9), oma=c(1.7,0,0.3,0),
      mgp=c(2,0.55,0),tcl=-0.25,las=1,cex=0.87,fg="#243849",
      col.axis="#354C5B",col.lab="#354C5B",col.main="#172F42")
  colours <- c("#006B72","#A74420")
  labels <- c("Baseline",paste0("OR ",format(x$odds_ratio,trim=TRUE)))
  for (i in 1:2) {
    last <- months[i]
    m <- seq_len(last)
    p <- 100*x$monthly[[paste0("pmf",i-1)]][m]
    f <- 100*x$monthly[[paste0("cdf",i-1)]][m]
    col <- colours[i]
    for (cumulative in c(FALSE,TRUE)) {
      top <- if (cumulative) 100 else if (max(p)>0) max(p)*1.08 else 1
      plot.new()
      plot.window(c(0,last),c(0,top),xaxs="i",yaxs="i")
      yt <- if (cumulative) seq(0,100,25) else pretty(c(0,top),n=4)
      yt <- yt[yt>=0 & yt<=top]
      xt <- pretty(c(0,last),n=5)
      xt <- xt[xt>=0 & xt<=last & xt==floor(xt)]
      abline(h=yt,col="#E1E8EB",lwd=0.8)
      
      if (cumulative) {
        lines(c(0,m),c(0,f),type="s",col=col,lwd=2.1)
        points(last,tail(f,1),pch=16,col=col,cex=.7,xpd=NA)
      } else {
        fill <- if (is.null(bandwidth)) col else grDevices::adjustcolor(col,.4)
        rect(m-1,0,m,p,border=NA,col=fill)
        if (last>150 && is.null(bandwidth)) segments(m-.5,0,m-.5,p,col=fill,lwd=.65)
        if (!is.null(bandwidth)) {
          sm <- .smooth_mass(x$run_lengths[[c("r0","r1")[i]]], x$admissions_per_year,
                             last, bandwidth[i])
          lines(m-.5,100*sm,col=col,lwd=1.7)
        }
      }
      if (last>=12) abline(v=12,col="#526679",lty=3)
      axis(1,at=xt)
      axis(2,at=yt,labels=format(yt,trim=TRUE,scientific=FALSE))
      title(main=paste(labels[i],if (cumulative) " |  Cumulative probability" else " |  Monthly probability"),
            xlab="Months from start", ylab="First signals (%)",adj=0,cex.main=1.05)
    }
  }
  caption <- paste0(format(x$admissions_per_year,big.mark=",",trim=TRUE),
                    " admissions/year")
  if (any(months>=12)) caption <- paste0(caption,"   |   Dotted line at 12 months")
  if (!is.null(bandwidth)) caption <- paste0(caption,"   |   Monthly curves smoothed")
  mtext(caption,side=1,outer=TRUE,line=.25,cex=.75,col="#354C5B")
  invisible(x)
}
