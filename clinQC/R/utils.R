.scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
.count <- function(x, minimum = 1) {
  .scalar(x) && x >= minimum && x < .Machine$integer.max && x == floor(x)
}
.flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)

.check_numeric <- function(x, name, allow_missing = TRUE) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) ||
      any(is.infinite(x)) || all(is.na(x)) || (!allow_missing && anyNA(x)))
    stop(name, " must be a nonempty numeric vector with finite usable values.",
         call. = FALSE)
}

.check_risk <- function(x, allow_missing = FALSE, simulate = FALSE) {
  .check_numeric(x, "Predicted risk", allow_missing)
  if (any(x < 0 | x > 1, na.rm = TRUE))
    stop("Supply probabilities in [0,1]. Divide percentages by 100.", call. = FALSE)
  if (simulate && !any(x > 0 & x < 1))
    stop("Simulation requires at least one probability strictly between 0 and 1.")
  invisible(NULL)
}

# Keep the caller's random number state intact for Monte Carlo tests in R.
.with_seed <- function(seed, expr) {
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old, envir = .GlobalEnv)
  })
  set.seed(seed)
  force(expr)
}

# The worker loads its own package DLL. No Rcpp pointer goes over a socket.
# Use the installed package for multicore jobs, including on Windows.
.worker_init <- function(paths, ver) {
  .libPaths(paths)
  if (!requireNamespace("clinQC", quietly = TRUE))
    stop("Install clinQC in this R library before starting local workers.")
  if (as.character(utils::packageVersion("clinQC")) != ver)
    stop("Worker version differs. Reinstall clinQC and restart R.")
  TRUE
}
environment(.worker_init) <- baseenv()

.start_workers <- function(cores, jobs) {
  if (!.count(cores)) stop("cores must be a positive integer.")
  n <- min(cores, jobs)
  if (n <= 1L) return(NULL)
  path <- getNamespaceInfo(asNamespace("clinQC"), "path")
  if (!file.exists(file.path(path, "Meta", "package.rds")))
    stop("Use cores = 1 with load_all(), or install clinQC and load it in a fresh R session.")
  cl <- parallel::makePSOCKcluster(as.integer(n))
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cl))
  parallel::clusterCall(cl, .worker_init, unique(c(dirname(path), .libPaths())),
                        as.character(utils::packageVersion("clinQC")))
  ready <- TRUE
  cl
}
.map_jobs <- function(cl, tasks, fun, ...) {
  if (is.null(cl)) return(lapply(tasks, fun, ...))
  parallel::parLapplyLB(cl, tasks, fun, ..., chunk.size = 1L)
}

# Fixed batches make streams independent of the number and order of workers.
.batch_sizes <- function(n, maximum = 32L) {
  b <- min(n, maximum)
  as.integer(n %/% b + (seq_len(b) <= n %% b))
}
