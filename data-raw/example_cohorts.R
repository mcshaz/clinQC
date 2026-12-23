# Run from the project root. All records and probabilities are simulated.
set.seed(8471)
cohort <- function(n, missing, zero, thirty, centre, dx_probs) {
  usual <- n - missing - zero - thirty
  sbp <- sample(c(rep(NA_integer_, missing), rep(0L, zero), rep(30L, thirty),
                  pmax(40L, as.integer(round(rnorm(usual, centre, 18))))))
  dx <- sample(c("Asthma", "Bronchiolitis", "Seizures", "Other"), n,
               replace = TRUE, prob = dx_probs)
  # An illustrative binary risk model, independent of registry scoring software.
  severity <- rnorm(n) + ifelse(is.na(sbp), 0, (95 - sbp) / 27)
  risk <- round(plogis(-4.4 + severity), 6)
  data.frame(SBPA = sbp, PDX = dx, risk = risk,
             outcome = rbinom(n, 1, risk))
}
example_cohorts <- list(
  reference  = cohort(1000, 100, 9, 18, 94, c(.16, .25, .18, .41)),
  comparison = cohort(500,   75, 8, 17, 91, c(.10, .27, .24, .39))
)
save(example_cohorts, file = "data/example_cohorts.rda", version = 2, compress = "xz")
