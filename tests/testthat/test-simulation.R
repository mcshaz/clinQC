test_that("EWMA and V-mask run lengths agree with a geometric special case", {
  # At fixed p=.1 these two designs signal on the first death.
  # Baseline mean 10, doubled odds mean 5.5.
  a <- simulate_run_lengths(.1,lambda=.9,k=1,nsim=4000,horizon=10,seed=55)
  b <- simulate_run_lengths(.1,k=.05,h=.5,nsim=4000,horizon=10,seed=55)
  expect_identical(a$run_lengths,b$run_lengths)
  expect_lt(abs(a$summary$ARL0-10),.9)
  expect_lt(abs(a$summary$ARL1-5.5),.5)
  expect_lt(abs(a$summary$false_positive-(1-.9^10)),.05)
  expect_lt(abs(a$summary$true_positive-(1-(9/11)^10)),.05)
})

test_that("calibration keeps independent confirmation results", {
  p <- c(.01,.05,.09,.18,.26)
  fit <- calibrate_ewma(p,80,lambdas=c(.03,.07),n_cal=200,n_eval=200,
                        n_confirm=225,tolerance=.65,horizon=30,verbose=FALSE)
  expect_true(all(fit$grid$training_ARL0>=80))
  ok <- fit$grid$eligible
  expect_equal(fit$best$ARL1,min(fit$grid$ARL1[ok]))
  expect_length(fit$run_lengths$r0,225)
  expect_equal(fit$confirmation$ARL0,mean(fit$run_lengths$r0))
  expect_equal(fit$confirmation$true_positive,mean(fit$run_lengths$r1<=30))
  expect_equal(plot_run_lengths(fit,30,draw=FALSE)$monthly$cdf0[12],
               fit$confirmation$false_positive)
  expect_error(plot_vmask(p,rep(0,5),fit,draw=FALSE),"V-mask")
  alt <- simulate_run_lengths(p,fit,odds_ratio=1.5,nsim=17L)
  expect_length(alt$run_lengths$r1,17)
  expect_equal(alt$settings$odds_ratio,1.5)
  v <- calibrate_vmask(p,80,n_cal=200,n_eval=200,n_confirm=70,
                       tolerance=.65,horizon=30,verbose=FALSE)
  expect_equal(v$best$k,mean(p)*(1-log(2))/log(2))
  expect_true(v$best$h>0)
  expect_length(v$run_lengths$r1,70)
  expect_equal(plot_vmask(p,rep(0,5),v,draw=FALSE)$h,v$best$h)
  expect_error(plot_ewma(p,rep(0,5),v,draw=FALSE),"EWMA")
})

test_that("impossible designs and capped paths fail explicitly", {
  expect_error(calibrate_ewma(c(.1,NA)),"finite")
  expect_error(calibrate_vmask(1),"strictly")
  expect_error(calibrate_vmask(.5,k=.5),"positive V-mask")
  expect_error(simulate_run_lengths(.2,lambda=.1,k=1,cores=0),"cores")
  expect_error(simulate_run_lengths(.2,lambda=.1,k=1,h=1),"lambda")
  expect_error(simulate_run_lengths(.2,lambda=.1,k=500,max_cases=5,horizon=2),"max_cases")
  expect_error(simulate_run_lengths(.2,k=.1,h=1,odds_ratio=1),"odds_ratio")
  expect_error(simulate_run_lengths(.2,k=.1,h=1,fit=list()),"explicit")
})

test_that("installed two-worker jobs give the same results as serial jobs", {
  skip_if_not(file.exists(system.file("Meta","package.rds",package="clinQC")),
              "PSOCK workers require an installed package")
  p <- c(.01,.05,.09,.18,.26)
  run <- function(n) calibrate_ewma(p,80,lambdas=c(.03,.07),n_cal=100,n_eval=100,
       n_confirm=103,tolerance=.75,horizon=30,cores=n,verbose=FALSE)
  a <- run(1)
  b <- run(2)
  expect_identical(a$grid,b$grid)
  expect_identical(a$run_lengths,b$run_lengths)
  expect_identical(a$confirmation,b$confirmation)
  run_v <- function(n) simulate_run_lengths(p,k=.02,h=1.2,nsim=65,cores=n)
  expect_identical(run_v(1)$run_lengths,run_v(2)$run_lengths)
  band <- function(n) compare_risk_bands((1:100)/110,(1:70)/95,B=73,cores=n)
  expect_identical(band(1),band(2))
})
