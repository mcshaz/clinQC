#' Calibrate one-sided risk-adjusted charts for binary outcomes
#'
#' Tune a threshold for each candidate using baseline simulations. Evaluate
#' each on new runs, select the smallest estimated ARL1 among those whose
#' evaluation ARL0 lies within the tolerance, then confirm once on fresh runs.
#' No parameter is selected when all candidates miss the tolerance.
#'
#' @details
#' This is a finite grid search for a sustained increase in event odds from
#' the first admission. Results depend on the initial state and risk sample.
#' The target is a mean in admissions, not a specified one-year false positive
#' probability. Compare the empirical probability by the chosen horizon.
#'
#' For the EWMA, k is a multiplier of the conditional standard deviation.
#' For the V-mask, k is the slope in events per case and h is the
#' decision interval. With k omitted the approximate slope is
#' `mean(p) * (design_or - 1 - log(design_or)) / log(design_or)`.
#' It is a starting design, not a claim of optimality. Supply a vector
#' of slopes to compare candidates. The grid, optimisation criterion,
#' tolerance, numerical search and fresh confirmation runs are package
#' design choices. The cited papers provide the chart and simulation methods.
#'
#' @inheritParams simulate_run_lengths
#' @param target Target baseline mean admissions to first signal.
#' @param lambdas Candidate EWMA smoothing weights strictly between zero and one.
#' @param odds_ratio Multiplier of event odds for estimating ARL1.
#' @param k Candidate V-mask slope or vector of slopes. NULL uses the formula.
#' @param design_or Odds multiplier used to derive the default V-mask slope.
#' @param n_cal,n_eval,n_confirm Simulation counts for calibration, assessment
#'   of each candidate per scenario, and fresh confirmation per scenario.
#' @param tolerance Relative ARL0 tolerance, e.g. 0.05 for five percent.
#' @param verbose Print progress and boundary notices.
#' @return A list with method, grid, best, confirmation, settings and
#'   run_lengths (r0 and r1 from confirmation). Check confirmation$within_target
#'   before adopting a design. If no design qualifies, best, confirmation and
#'   run_lengths are NULL. Do not round k or h for subsequent calculations.
#' @references
#' Cook DA, Coory M, Webster RA (2011). Exponentially weighted moving
#' average charts to compare observed and expected values for monitoring
#' risk-adjusted hospital indicators. BMJ Quality and Safety 20, 469-474.
#' \doi{10.1136/bmjqs.2008.031831}.
#'
#' Wittenberg P, Gan FF, Knoth S (2018). A simple signaling rule for
#' variable life-adjusted display derived from an equivalent risk-adjusted
#' CUSUM chart. Statistics in Medicine 37,
#' 2455-2473. \doi{10.1002/sim.7647}.
#'
#' Koetsier A et al. (2012). Performance of risk-adjusted control charts
#' to monitor in-hospital mortality of intensive care unit patients:
#' a simulation study. Critical Care Medicine 40,
#' 1799-1807. \doi{10.1097/CCM.0b013e31824e0ff9}.
#'
#' Morris TP, White IR, Crowther MJ (2019). Using simulation
#' studies to evaluate statistical methods. Statistics in Medicine
#' 38, 2074-2102. \doi{10.1002/sim.8086}.
#' @examples
#' # Small synthetic example for checking the interface only.
#' p <- c(.01,.05,.09,.18,.26)
#' e <- calibrate_ewma(p, target=80, lambdas=c(.03,.07),
#'                     n_cal=100, n_eval=100, n_confirm=150,
#'                     tolerance=.6, horizon=30, verbose=FALSE)
#' e$grid
#' v <- calibrate_vmask(p, target=80, n_cal=100, n_eval=100,
#'                      n_confirm=150, tolerance=.6,
#'                      horizon=30, verbose=FALSE)
#' v$confirmation
#' @export
calibrate_ewma <- function(p, target=12000, odds_ratio=2,
                           lambdas=c(1,2,3,5,7.5,10,15,20,30)/1000,
                           n_cal=5000L, n_eval=5000L, n_confirm=20000L,
                           horizon=1200L, tolerance=.05,
                           max_cases=ceiling(50*target), seed=271828L,
                           verbose=TRUE, cores=1L) {
  .check_numeric(lambdas, "lambdas", FALSE)
  if (any(lambdas<=0 | lambdas>=1)) stop("Each lambda must be in (0,1).")
  .calibrate(p, "ewma", lambdas, target, odds_ratio, n_cal, n_eval, n_confirm,
             horizon, tolerance, max_cases, seed, verbose, cores)
}

#' @rdname calibrate_ewma
#' @export
calibrate_vmask <- function(p, target=12000, odds_ratio=2, k=NULL,
                            design_or=odds_ratio, n_cal=5000L, n_eval=5000L,
                            n_confirm=20000L, horizon=1200L, tolerance=.05,
                            max_cases=ceiling(50*target), seed=271828L,
                            verbose=TRUE, cores=1L) {
  .check_risk(p, simulate=TRUE)
  if (!.scalar(design_or) || design_or<=1) stop("design_or must exceed 1.")
  derived <- is.null(k)
  if (derived) {
    a <- log(design_or)
    k <- mean(p)*(expm1(a)-a)/a
  }
  .check_numeric(k, "k", FALSE)
  if (any(k<0)) stop("V-mask slopes must be nonnegative.")
  .possible(p, list(method="vmask",shape=max(k)))
  out <- .calibrate(p, "vmask", k, target, odds_ratio, n_cal, n_eval, n_confirm,
                    horizon, tolerance, max_cases, seed, verbose, cores)
  out$settings$design_or <- if (derived) design_or else NULL
  out
}

.tune_one <- function(i, p, cfg) {
  ew <- cfg$method == "ewma"
  shape <- cfg$candidates[i]
  s <- cfg$seed+3*(i-1)
  cal <- qc_calibrate_cpp(p,ew,shape,cfg$target,cfg$n_cal,s,cfg$max_cases)
  limit <- cal[["threshold"]]
  design <- list(method=cfg$method,shape=shape,limit=limit)
  runs <- .run_batch(1L,p,design,cfg$odds_ratio,cfg$n_eval,s+1,cfg$max_cases)
  params <- if (ew) data.frame(lambda=shape,k=limit) else data.frame(k=shape,h=limit)
  row <- cbind(params,.run_summary(runs,cfg$horizon))
  row$training_ARL0 <- cal[["training_ARL0"]]
  row$eligible <- abs(row$ARL0/cfg$target-1)<=cfg$tolerance
  row
}

.calibrate <- function(p, method, candidates, target, odds, n_cal, n_eval, n_confirm,
                       horizon, tolerance, cap, seed, verbose, cores) {
  .check_risk(p,simulate=TRUE)
  candidates <- sort(unique(candidates))
  if (!.count(n_cal,2L) || !.count(n_eval,2L)) stop("n_cal and n_eval must be integers >= 2.")
  .check_settings(odds,n_confirm,horizon,cap,seed,cores,3*length(candidates))
  if (!.scalar(target) || target<=1 || target>=cap) stop("Use 1 < target < max_cases.")
  if (!.scalar(tolerance) || tolerance<=0 || tolerance>=1 || !.flag(verbose))
    stop("Use 0 < tolerance < 1 and a logical verbose setting.")
  sizes <- .batch_sizes(n_confirm, min(32L,floor(n_confirm/2)))
  cfg <- list(method=method, candidates=candidates, target=target, odds_ratio=odds,
              n_cal=n_cal,n_eval=n_eval,n_confirm=n_confirm, horizon=horizon,
              tolerance=tolerance, max_cases=cap, seed=seed, cores=cores,
              n_reference=length(p), mean_risk=mean(p), confirmation_batches=length(sizes))
  if (method=="ewma") cfg$lambdas <- candidates
  p <- as.numeric(p)
  cl <- .start_workers(cores,max(length(candidates),length(sizes)))
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
  if (verbose) message("Calibrating ",length(candidates)," candidate(s) for ",method,".")
  rows <- .map_jobs(cl,seq_along(candidates),.tune_one,p=p,cfg=cfg)
  grid <- do.call(rbind,rows)
  out <- list(method=method,grid=grid,best=NULL,confirmation=NULL,
              settings=cfg,run_lengths=NULL)
  ok <- which(grid$eligible)
  if (!length(ok)) {
    warning("No candidate met the ARL0 tolerance. Check the grid and simulation counts.")
    return(out)
  }
  j <- ok[which.min(grid$ARL1[ok])]
  best <- grid[j,,drop=FALSE]
  if (verbose && nrow(grid)>1 && j %in% c(1,nrow(grid)))
    message("Selected value lies on a grid boundary.")
  if (verbose) message("Confirming with ",n_confirm," fresh runs per scenario.")
  design <- list(method=method,shape=candidates[j],limit=best[[2L]])
  runs <- .collect(cl,p,design,odds,sizes,seed+3*length(candidates),cap)
  check <- cbind(best[1:2],.run_summary(runs,horizon))
  check$within_target <- abs(check$ARL0/target-1)<=tolerance
  if (!check$within_target)
    warning("Confirmation missed the ARL0 tolerance. Review calibration before use.")
  out$best <- best
  out$confirmation <- check
  out$run_lengths <- runs
  out
}
