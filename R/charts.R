#' Plot a risk-adjusted EWMA for a binary event
#'
#' Each chart uses completed cases in supplied order, or stable chronological
#' order when dates are given. Both means begin at the same initial value,
#' with zero initial variance. The upper limit equals the smoothed forecast
#' plus k times the conditional standard deviation of the observed EWMA.
#' A crossing marks the start of an excursion above the limit. The series
#' continues through crossings. Only the first crossing is calibrated.
#'
#' @param p Predicted probabilities in the interval from 0 to 1 for the monitored cases.
#' @param outcome Aligned outcome, coded 1 for the adverse event and 0 otherwise.
#' @param died Backward-compatible name for outcome. Supply only one of the two.
#' @param ylab Vertical axis label.
#' @param fit A matching fit from [calibrate_ewma()] or [calibrate_vmask()].
#'   Alternatively supply the explicit chart parameters.
#' @param dates Optional Date, POSIXt or ISO date vector. The horizontal axis
#'   is case sequence. Equal dates retain input order.
#' @param lambda EWMA smoothing constant between zero and one.
#' @param k Positive EWMA threshold multiplier, or nonnegative V-mask slope.
#' @param initial Initial common rate. Defaults to the reference mean in fit.
#'   With explicit parameters, defaults to the monitored cohort mean for
#'   retrospective display. This choice does not change the crossing statistic.
#' @param title Chart title.
#' @param draw Set FALSE to obtain the results without opening a graphics device.
#' @return Invisibly, a data frame with original row indices, cases, dates
#'   when provided, observed and predicted EWMAs, variance, upper limit,
#'   indicators for being above the limit and for entering an excursion.
#'   Rates are returned as proportions and displayed as percentages.
#' @references
#' Cook DA, Coory M, Webster RA (2011). Exponentially weighted moving
#' average charts to compare observed and expected values for monitoring
#' risk-adjusted hospital indicators. BMJ Quality and Safety 20, 469-474.
#' \doi{10.1136/bmjqs.2008.031831}.
#'
#' Koetsier A et al. (2012). Performance of risk-adjusted control charts
#' to monitor in-hospital mortality of intensive care unit patients:
#' a simulation study. Critical Care Medicine 40,
#' 1799-1807. \doi{10.1097/CCM.0b013e31824e0ff9}.
#' @examples
#' p <- rep(.05,12)
#' outcome <- as.integer(seq_along(p) %in% c(5,6,8))
#' chart <- plot_ewma(p,outcome,lambda=.15,k=2,initial=.05)
#' chart[chart$crossing, ]
#' @export
plot_ewma <- function(p, outcome=NULL, fit=NULL, dates=NULL, lambda=NULL, k=NULL,
                      initial=NULL, title="Risk-adjusted event rate", draw=TRUE,
                      ylab="Event rate (%)", died=NULL) {
  info <- .chart_input(p,outcome,dates,draw,died)
  design <- .design(fit,lambda,k,NULL)
  if (design$method!="ewma") stop("Supply an EWMA fit.")
  if (is.null(initial)) initial <- if (is.null(fit)) mean(p) else fit$settings$mean_risk
  if (!.scalar(initial) || initial<0 || initial>1) stop("initial must be a probability.")
  x <- qc_ewma_cpp(info$p,info$y,design$shape,design$limit,initial)
  x <- cbind(data.frame(case=seq_along(p),input_row=info$order),x)
  x$date <- info$dates
  if (draw) {
    old <- par(mar=c(4.3,4.6,4.6,1.1),mgp=c(2.6,.8,0))
    on.exit(par(old))
    colours <- c("#133957","#00776F","#B65220")
    upper <- 100*max(x$upper,x$observed,1e-5)
    plot(x$case,100*x$observed,type="n",ylim=c(0,upper*1.04),
         xlab=info$axis,ylab=ylab,bty="l",xaxt="n",las=1)
    abline(h=pretty(c(0,upper)),col="#E2EAEE")
    .time_axis(info)
    lines(x$case,100*x$upper,col=colours[3],lwd=1.6,lty=2)
    lines(x$case,100*x$predicted,col=colours[2],lwd=1.7)
    lines(x$case,100*x$observed,col=colours[1],lwd=1.9)
    if (nrow(x)==1L) points(rep(1,3),100*c(x$observed,x$predicted,x$upper),
                            col=colours,pch=16)
    points(x$case[x$crossing],100*x$observed[x$crossing],col=colours[3],pch=19)
    .legend_chart(title,c("Observed","Predicted","Upper limit","Crossing"),
                  colours[c(1:3,3)],c(1,1,2,0),c(NA,NA,NA,19))
  }
  invisible(x)
}

#' Plot expected minus observed events with a one-sided V-mask
#'
#' The curve falls when observed events exceed their predicted number.
#' At case i the backwards arm at an earlier case j equals
#' `EO[i] + h + k * (i - j)`. A point on or above the arm signals.
#' The detector resets after a signal. The plotted cumulative curve continues.
#' The latest point with maximum excess over the arm is the anchor. The next
#' admission starts a possible review interval. This retrospective choice
#' of anchor is a package convention. It cannot date a change in case mix.
#'
#' @inheritParams plot_ewma
#' @param h Positive decision interval on the event count scale.
#' @param label_events Add vertical guides at review starts and signals
#'   for up to eight events. Point symbols are always shown.
#' @return Invisibly, a list with cumulative eo including case zero, dates,
#'   ordered input rows, detector distance, alerts, breached_cases and design
#'   parameters. In the alerts data frame observed and expected cover the
#'   interval from review_from_case through signal_case. Case zero has no date.
#' @references
#' Lovegrove J et al. (1997). Monitoring the results of cardiac
#' surgery by variable life-adjusted display. Lancet 350, 1128-1130.
#' \doi{10.1016/S0140-6736(97)06507-0}.
#'
#' Wittenberg P, Gan FF, Knoth S (2018). A simple signaling rule for
#' variable life-adjusted display derived from an equivalent risk-adjusted
#' CUSUM chart. Statistics in Medicine 37,
#' 2455-2473. \doi{10.1002/sim.7647}.
#' @examples
#' p <- rep(.05,20)
#' y <- as.integer(seq_along(p) %in% c(4,5,6,17,18,19))
#' v <- plot_vmask(p,y,k=.02,h=2,dates=as.Date("2020-01-01")+seq_along(p))
#' v$alerts
#' @export
plot_vmask <- function(p, outcome=NULL, fit=NULL, dates=NULL, k=NULL, h=NULL,
                       title="Cumulative expected minus observed events",
                       label_events=TRUE, draw=TRUE,
                       ylab="Expected minus observed events", died=NULL) {
  info <- .chart_input(p,outcome,dates,draw,died)
  if (!.flag(label_events)) stop("label_events must be logical.")
  design <- .design(fit,NULL,k,h)
  if (design$method!="vmask") stop("Supply a V-mask fit.")
  k <- design$shape
  h <- design$limit
  x <- qc_vmask_cpp(info$p,info$y,k,h)
  a <- x$alerts
  a$review_from_case <- a$review_anchor_case+1L
  if (!is.null(info$dates)) {
    a$signal_date <- info$dates[a$signal_case]
    a$first_breach_date <- info$dates[replace(a$first_breach_case,a$first_breach_case==0L,NA_integer_)]
    a$review_from_date <- info$dates[a$review_from_case]
  }
  x$alerts <- a
  x$dates <- info$dates
  x$input_row <- info$order
  x$k <- k
  x$h <- h
  if (draw) {
    n <- length(p)
    pal <- c("#143953","#A75B0A","#00776F","#B33836")
    old <- par(mar=c(4.3,4.7,4.6,1.1),mgp=c(2.6,.8,0))
    on.exit(par(old))
    right <- x$eo[a$signal_case+1L]+h
    yr <- range(x$eo,right)
    if (diff(yr)==0) yr <- yr+c(-.5,.5)
    plot(0:n,x$eo,type="n",ylim=yr,ylab=ylab,
         xlab=info$axis,bty="l",las=1,xaxt="n")
    abline(h=0,col="#95A9B2")
    .time_axis(info)
    if (nrow(a)) {
      if (label_events && nrow(a)<=8L) {
        abline(v=a$review_from_case,col=pal[3],lty=3)
        abline(v=a$signal_case,col=pal[4],lty=3)
      }
      segments(a$mask_start_case,right+k*(a$signal_case-a$mask_start_case),
               a$signal_case,right,col=pal[2],lty=2,lwd=1.5)
    }
    lines(0:n,x$eo,col=pal[1],lwd=1.8)
    at <- unlist(x$breached_cases,use.names=FALSE)
    if (length(at)) points(at,x$eo[at+1L],col=pal[2],pch=1,cex=.8)
    if (nrow(a)) {
      points(a$review_from_case,x$eo[a$review_from_case+1L],col=pal[3],pch=17)
      points(a$signal_case,x$eo[a$signal_case+1L],col=pal[4],pch=19)
    }
    .legend_chart(title,c("E - O","V-mask arm","Review start","Signal"),pal,
                  c(1,2,0,0),c(NA,NA,17,19))
  }
  invisible(x)
}

.chart_input <- function(p,outcome,dates,draw,died) {
  if (!is.null(died)) {
    if (!is.null(outcome)) stop("Supply only one of outcome and died.")
    outcome <- died
  }
  .check_risk(p)
  if (!.flag(draw)) stop("draw must be logical.")
  if ((!is.numeric(outcome) && !is.logical(outcome)) || !is.null(dim(outcome)) ||
      length(outcome)!=length(p) || !all(outcome %in% 0:1))
    stop("Supply one binary outcome (0 or 1) for every probability.")
  ix <- seq_along(p)
  if (!is.null(dates)) {
    if (is.character(dates)) {
      if (!all(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$",dates)))
        stop("Use POSIXct for timestamps or YYYY-MM-DD for character dates.")
      dates <- as.Date(dates,format="%Y-%m-%d")
    }
    if (!inherits(dates,c("POSIXt","Date")) || length(dates)!=length(p) ||
        anyNA(dates) || any(!is.finite(as.numeric(dates))))
      stop("Supply one valid Date or POSIXt per admission.")
    ix <- order(dates,ix)
    dates <- dates[ix]
  }
  list(p=as.numeric(p[ix]),y=as.integer(outcome[ix]),dates=dates,order=ix,
       axis=if (is.null(dates)) "Case sequence" else "Case sequence by supplied date")
}

.time_axis <- function(info) {
  if (is.null(info$dates)) return(axis(1))
  n <- length(info$dates)
  ticks <- max(2L, min(6L, floor(par("pin")[1] / 1.05)))
  at <- unique(round(seq(1,n,length.out=min(ticks,n))))
  axis(1,at=at,labels=format(info$dates[at],"%d %b %Y"),cex.axis=.82)
}
.legend_chart <- function(heading,labels,palette,types,symbols) {
  title(main=heading,line=2.6,adj=0,cex.main=1.12,col.main="#15364B")
  # Place the legend in the top margin in line units for tall or wide plots.
  offset <- 1.7 * par("csi") * par("mex") / par("pin")[2]
  legend("topleft",inset=c(-.015,-offset),legend=labels,col=palette,pch=symbols,
         lty=types,lwd=1.6,horiz=TRUE,bty="n",
         cex=min(.82, par("pin")[1] / 5.1),xpd=NA,seg.len=1.7)
}
