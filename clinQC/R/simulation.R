#' Simulate time to first signal for a fixed EWMA or V-mask
#'
#' Each admission independently samples a reference risk with replacement. For
#' baseline probability p and odds multiplier r, the event has probability
#' `r*p/(1-p+r*p)`. Only the outcome uses the modified probability. Both
#' charts retain the original forecast. The change begins on admission one.
#' No patient outcomes are required. These are zero-state run lengths.
#'
#' @param p Nonempty vector of reference probabilities in the interval from 0 to 1, one per
#'   admission. Handle missing predictions before calling.
#' @param fit Result of [calibrate_ewma()] or [calibrate_vmask()]. Alternatively
#'   specify exactly one chart by its two parameters.
#' @param odds_ratio True multiplier of the event odds in the alternative
#'   scenario, greater than one. Defaults to the fit setting or two.
#' @param nsim Number of independent runs per scenario.
#' @param horizon Admissions by which to evaluate the probability of a signal.
#' @param max_cases Safety limit per run. Exceeding it stops the calculation.
#' @param seed Integer starting seed for the C++ generators.
#' @param cores Requested local workers. A value of one runs in the calling
#'   process. Install the package before using more than one worker.
#' @param lambda,k,h EWMA smoothing parameter and positive multiplier k, or
#'   nonnegative V-mask slope k and positive decision interval h.
#' @return A list with method, design, settings, summary and run_lengths.
#'   The vectors r0 and r1 contain uncensored admission counts under baseline
#'   and increased odds. Summary MCSEs measure simulation uncertainty
#'   conditional on the risks and design. Use [plot_run_lengths()] to explore.
#' @references
#' Koetsier A et al. (2012). Performance of risk-adjusted control charts
#' to monitor in-hospital mortality of intensive care unit patients:
#' a simulation study. Critical Care Medicine 40,
#' 1799-1807. \doi{10.1097/CCM.0b013e31824e0ff9}.
#'
#' Morris TP, White IR, Crowther MJ (2019). Using simulation
#' studies to evaluate statistical methods. Statistics in Medicine
#' 38, 2074-2102. \doi{10.1002/sim.8086}.
#' @examples
#' p <- c(.02,.06,.11,.24)
#' sims <- simulate_run_lengths(p, k=.02, h=1.5, nsim=40, horizon=30)
#' sims$summary
#' @export
simulate_run_lengths <- function(p, fit=NULL, odds_ratio=NULL, nsim=10000L,
                                 horizon=1200L, max_cases=NULL, seed=913817L,
                                 cores=1L, lambda=NULL, k=NULL, h=NULL) {
  .check_risk(p, simulate=TRUE)
  design <- .design(fit, lambda, k, h)
  if (is.null(odds_ratio)) odds_ratio <- if (is.null(fit)) 2 else fit$settings$odds_ratio
  if (is.null(max_cases)) max_cases <- if (is.null(fit)) 600000L else fit$settings$max_cases
  .check_settings(odds_ratio, nsim, horizon, max_cases, seed, cores)
  .possible(p, design)
  sizes <- .batch_sizes(nsim)
  cl <- .start_workers(cores, length(sizes))
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
  runs <- .collect(cl, as.numeric(p), design, odds_ratio, sizes, seed, max_cases)
  list(method=design$method, design=design,
       settings=list(odds_ratio=odds_ratio, nsim=nsim, horizon=horizon,
                     max_cases=max_cases, seed=seed, cores=cores),
       summary=.run_summary(runs, horizon), run_lengths=runs)
}

.check_settings <- function(odds, n, horizon, cap, seed, cores, extra=0) {
  if (!.scalar(odds) || odds<=1) stop("odds_ratio must exceed 1.")
  if (!.count(n, 2L)) stop("Supply at least two replications per scenario.")
  if (!.count(horizon) || !.count(cap,2L) || horizon>cap)
    stop("Use positive integer horizon and max_cases with horizon <= max_cases.")
  if (!.count(seed,0) || seed+extra+64 >= .Machine$integer.max)
    stop("Use a nonnegative integer seed with room for all simulation streams.")
  if (!.count(cores)) stop("cores must be a positive integer.")
}

.design <- function(fit=NULL, lambda=NULL, k=NULL, h=NULL) {
  if (!is.null(fit)) {
    if (!is.null(lambda) || !is.null(h) || !is.null(k))
      stop("Specify a fit or explicit parameters, not both.")
    if (!is.list(fit) || is.null(fit$best)) stop("No selected chart in fit.")
    lambda <- fit$best$lambda
    k <- fit$best$k
    h <- fit$best$h
  }
  if (is.null(lambda) == is.null(h)) stop("Supply lambda and k, or k and h.")
  if (!is.null(lambda)) {
    if (!.scalar(lambda) || lambda<=0 || lambda>=1 || !.scalar(k) || k<=0)
      stop("EWMA requires 0 < lambda < 1 and k > 0.")
    return(list(method="ewma", shape=lambda, limit=k))
  }
  if (!.scalar(k) || k<0 || !.scalar(h) || h<=0)
    stop("V-mask requires k >= 0 and h > 0.")
  list(method="vmask", shape=k, limit=h)
}

.possible <- function(p, design) {
  if (design$method == "vmask" && !any(p>0 & p < 1-design$shape))
    stop("No positive V-mask increment is possible with this k and these risks.")
}

.run_summary <- function(runs, horizon) {
  r0 <- runs$r0
  r1 <- runs$r1
  data.frame(ARL0=mean(r0), MCSE0=sd(r0)/sqrt(length(r0)),
             ARL1=mean(r1), MCSE1=sd(r1)/sqrt(length(r1)),
             median0=median(r0), median1=median(r1),
             false_positive=mean(r0<=horizon), true_positive=mean(r1<=horizon))
}

# Batch assignment is fixed before distributing jobs to workers.
.run_batch <- function(i, p, design, odds, sizes, seed, cap) {
  s <- seed+2*(i-1)
  ew <- design$method == "ewma"
  list(r0=qc_runs_cpp(p,ew,design$shape,design$limit,1,sizes[i],s,cap),
       r1=qc_runs_cpp(p,ew,design$shape,design$limit,odds,sizes[i],s+1,cap))
}

.collect <- function(cl,p,design,odds,sizes,seed,cap) {
  jobs <- .map_jobs(cl,seq_along(sizes),.run_batch,p=p,design=design,
                    odds=odds,sizes=sizes,seed=seed,cap=cap)
  # Pool individual counts, including the last partial batch.
  list(r0=unlist(lapply(jobs,"[[","r0"),use.names=FALSE),
       r1=unlist(lapply(jobs,"[[","r1"),use.names=FALSE))
}
