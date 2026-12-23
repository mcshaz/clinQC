# The comparison sample is first. U counts comparison wins plus half of ties.
# R computes the normal approximation using the pooled tie-corrected variance.
# Mann & Whitney (1947), Fay & Proschan (2010). See ?compare_distributions.
.rank_job <- function(i, sizes, scores, nc, seed) {
  qc_rank_permute_cpp(scores, nc, sizes[i], seed + i - 1)
}

.rank_result <- function(a, b, rank_test, B, seed, cores, cl = NULL) {
  nr <- length(a)
  nc <- length(b)
  out <- list(U = NA_real_, probability_index = NA_real_, p = NA_real_,
              test = "Descriptive only")
  if (!nr || !nc) {
    out$test <- "No recorded values in a cohort"
    return(out)
  }
  z <- c(b, a)
  ranks <- rank(z, ties.method = "average")
  out$U <- sum(ranks[seq_len(nc)]) - as.double(nc) * (nc + 1) / 2
  out$probability_index <- out$U / (as.double(nr) * nc)
  if (rank_test == "none") return(out)
  if (rank_test == "permutation" && !.count(B))
    stop("Set B to a positive integer for the rank permutation test.")
  if (all(z == z[1L])) {
    out$test <- "Constant recorded value"
    return(out)
  }
  if (rank_test == "asymptotic") {
    out$test <- "Mann-Whitney (normal)"
    out$p <- stats::wilcox.test(b, a, alternative = "two.sided",
        paired = FALSE, exact = FALSE, correct = TRUE)$p.value
  } else {
    out$test <- "Mann-Whitney (permutation)"
    sizes <- .batch_sizes(B)
    if (is.null(cl) && cores > 1L) {
      cl <- .start_workers(cores, length(sizes))
      if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
    }
    parts <- .map_jobs(cl, seq_along(sizes), .rank_job, sizes = sizes,
                       scores = 2 * ranks - (length(z) + 1), nc = nc, seed = seed)
    out$p <- (1 + sum(unlist(parts))) / (B + 1)
  }
  out
}
