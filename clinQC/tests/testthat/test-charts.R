test_that("EWMA reproduces direct recurrences with a dynamic upper limit", {
  p <- c(.04,.1,.08,.1,.15,.07)
  y <- c(0,1,1,0,0,0)
  z <- plot_ewma(p,y,lambda=.2,k=2,initial=.05,draw=FALSE)
  ew <- function(v) Reduce(function(a,b) .8*a+.2*b,v,init=.05,accumulate=TRUE)[-1]
  v <- Reduce(function(a,b) .8^2*a+.2^2*b,p*(1-p),init=0,accumulate=TRUE)[-1]
  expect_equal(z$observed,ew(y))
  expect_equal(z$predicted,ew(p))
  expect_equal(z$variance,v)
  expect_equal(z$upper,ew(p)+2*sqrt(v))
  expect_equal(z$above,ew(y)>ew(p)+2*sqrt(v))
  expect_equal(z$crossing,z$above & !c(FALSE,head(z$above,-1)))
  expect_false(plot_ewma(.5,1,lambda=.5,k=1,draw=FALSE)$above)
  expect_true(plot_ewma(0,1,lambda=.5,k=1,draw=FALSE)$above)
})

test_that("case order is stable and raw outcome codes are rejected",{
  dates <- as.POSIXct("2026-01-01",tz="UTC")+c(3600,0,0)
  z <- plot_ewma(c(.2,.3,.1),c(1,1,0),dates=dates,lambda=.2,k=2,draw=FALSE)
  expect_equal(z$input_row,c(2L,3L,1L))
  expect_equal(z$date,sort(dates))
  expect_error(plot_vmask(.2,2,k=.1,h=1,draw=FALSE),"binary")
  expect_error(plot_ewma(.2,NA,lambda=.1,k=2,draw=FALSE),"binary")
  expect_error(plot_ewma(.2,1,dates="2020-01-01 12:30",lambda=.2,k=2,draw=FALSE),"POSIXct")
  expect_error(plot_ewma(.2,1,lambda=1,k=2,draw=FALSE),"lambda")
})

test_that("V-mask detects downward departures and preserves cumulative display", {
  p <- rep(.125,6)
  y <- c(1,1,0,0,1,1)
  dates <- as.Date("2020-02-01")+0:5
  x <- plot_vmask(p,y,k=.125,h=1.5,dates=dates,draw=FALSE)
  expect_equal(x$eo,c(0,cumsum(p-y)))
  expect_equal(x$alerts$signal_case,c(2L,6L))
  expect_equal(x$alerts$mask_start_case,c(0,2))
  expect_equal(x$alerts$review_from_case,c(1,5))
  expect_equal(x$alerts$observed,c(2,2))
  expect_equal(x$alerts$expected,c(.25,.25))
  expect_equal(x$alerts$signal_date,dates[c(2,6)])
  expect_true(is.na(x$alerts$first_breach_date[1]))
  expect_length(x$breached_cases,2)
  expect_equal(nrow(plot_vmask(.2,0,k=0,h=2,draw=FALSE)$alerts),0)
})

test_that("linear V-mask matches literal backwards arms and latest anchor", {
  p <- rep(c(1,2,3,4)/16,10)
  y <- as.integer((1:40)%%7 %in% 1:3)
  k <- .03125
  h <- 1.5
  z <- plot_vmask(p,y,k=k,h=h,draw=FALSE)
  last <- 0L
  found <- 0L
  for (i in seq_along(y)) {
    j <- last:(i-1L)
    gap <- z$eo[j+1L] - (z$eo[i+1L]+h+k*(i-j))
    if (all(gap<0)) next
    found <- found+1L
    expect_equal(z$alerts$signal_case[found],i)
    expect_equal(z$breached_cases[[found]],j[gap>=0])
    expect_equal(z$alerts$review_anchor_case[found],max(j[gap==max(gap)]))
    last <- i
  }
  expect_gt(found,1L)
  expect_equal(found,nrow(z$alerts))
})

test_that("month ends, late events and smoothing respect denominators", {
  obj <- list(settings=list(odds_ratio=2),run_lengths=list(
    r0=c(1,100,101,1200,120000,120001),r1=c(2,99,1200,1201,120001,130000)))
  z <- plot_run_lengths(obj,draw=FALSE)
  expect_equal(z$monthly$n0[1:2],c(2,1))
  expect_equal(z$monthly$cdf0[12],4/6)
  expect_equal(z$monthly$cdf1[12],3/6)
  expect_equal(z$monthly$cdf0[1200],5/6)
  expect_equal(z$tail$signals_after,c(1,2))
  expect_equal(sum(z$monthly$pmf0)+z$tail$probability_after[1],1)
  expect_error(plot_run_lengths(obj,months=0),"months")
})

test_that("binary outcomes work under the generic and legacy argument names", {
  p <- c(.1, .2, .1, .2)
  y <- c(0, 1, 0, 1)
  expect_equal(plot_ewma(p, outcome = y, lambda = .1, k = 2, draw = FALSE),
               plot_ewma(p, died = y, lambda = .1, k = 2, draw = FALSE))
  expect_equal(plot_vmask(p, outcome = y, k = .01, h = 2, draw = FALSE),
               plot_vmask(p, died = y, k = .01, h = 2, draw = FALSE))
  expect_error(plot_ewma(p, outcome = y, died = 1-y), "only one")
  expect_error(plot_vmask(p, outcome = y, died = 1-y), "only one")
})
