# Synthetic ANZPICR example. The counts were chosen to illustrate a question.
# Install clinQC first. Set workers to 2L to try parallel execution.
library(clinQC)
workers <- 2L
source(system.file("examples", "anzpicr_be.R", package = "clinQC"), local = TRUE)

# Base excess is recorded in 90% of each cohort. Different proportions of the
# samples are venous. Signed medians can agree even when the tails differ.
# The input represents non-COMET coding, with 999 for unmeasured physiology.
# The prediction and outcome vectors below are separate synthetic inputs.
# They are not PIM3 scores calculated from these few illustrative variables.
make_be <- function(positive, zeros, arterial, venous, absent) {
  eligible <- c(-positive, positive, rep(0, zeros))
  n <- length(eligible)
  # Spread arterial and capillary records across the range of values.
  src <- ifelse(((seq_len(n) * 7) %% n) < arterial, 1L, 2L)
  samples <- data.frame(
    BEA = c(eligible, rep_len(c(-5.1, -2.4, 1.5, 3.2, 0), venous), rep(999, absent)),
    BE_SOURCE = c(src, rep(3L, venous), rep(0L, absent))
  )
  # Interleave the source groups without randomising the analysis seed.
  i <- seq_len(nrow(samples))
  samples[order((i * 13) %% length(i)), ]
}
be_ref <- make_be(c(rep(c(1.2, 2.1, 3.3, 4.2), 6), rep(c(6.2, 8.4), 4),
                    10, 11.5, 12.9, 19.2), zeros = 8, arterial = 60,
                  venous = 10, absent = 10)
be_unit <- make_be(c(rep(c(1.2, 2.1, 3.3, 4.2), 2), 5.2, 6, 7, 8.4, 9.3,
                     10, 11.5, 12.9, 16, 19.2), zeros = 4, arterial = 32,
                   venous = 32, absent = 8)
dx_names <- c("431" = "Asthma", "432" = "Bronchiolitis",
              "321" = "Seizures", "809" = "DKA")
dx_codes <- as.integer(names(dx_names))
peers <- data.frame(
  PDX = rep(dx_codes, c(35, 25, 25, 15)),
  IADM_SC = rep(c(2L, 3L, 4L, 5L), c(35, 30, 10, 25)),
  SBPA = rep(c(65, 70, 74, 80, 90, 95, 98, 100, 106, 999), 10),
  be_ref, ROD = (1:100) / 400, row.names = NULL
)
unit <- data.frame(
  PDX = rep(dx_codes, c(10, 20, 30, 20)),
  IADM_SC = rep(c(2L, 3L, 4L, 5L), c(36, 13, 8, 23)),
  SBPA = rep(c(68, 72, 80, 88, 92, 98, 101, 105, 999, 999), 8),
  be_unit, ROD = (.5 + (((1:80) * 13) %% 80)) / 300,
  died = as.integer(1:80 %in% c(8,17,32,41,47,48,50,52,54,69,77)),
  dis_dt = as.Date("2025-01-01") + 0:79, row.names = NULL
)

# All measured BE values, including venous, belong in the data collection
# comparison. BE_SOURCE = 0 is a recorded category. It is not a missing source.
missing_codes <- list(SBPA = 999, BEA = 999)
tabs <- compare_variables(
  reference = peers, comparison = unit,
  categorical = c("PDX", "BE_SOURCE"), continuous = c("SBPA", "BEA"),
  missing_values = missing_codes, adjust = "holm"
)
print(tabs)
print(tabs$tests)
print(tabs$continuous)
# write.csv(tabs$report$missingness, "missingness.csv", row.names = FALSE)
# write.csv(tabs$report$values, "values.csv", row.names = FALSE)
print(assess_missingness(unit, peers, variables = c("SBPA", "BEA"),
                         missing_values = missing_codes))
# Admission source, when wanted, is IADM_SC. It is distinct from BE_SOURCE.
print(compare_categories(peers$IADM_SC, unit$IADM_SC)$all)

# The model uses the magnitude of arterial or capillary BE. Review the source
# proportions first, then compare the signed and absolute measurements.
r <- anzpicr_be_profile(peers)
u <- anzpicr_be_profile(unit)
coverage <- data.frame(group = c("Peers", "Unit"), n = c(r$n, u$n),
                       recorded = c(r$recorded_n, u$recorded_n),
                       arterial_or_capillary = c(r$usable_n, u$usable_n))
print(coverage)
be_signed <- compare_distributions(r$signed, u$signed)
be_abs <- compare_distributions(r$absolute, u$absolute)
print(be_signed$quantiles)
print(be_signed$mann_whitney)
print(be_abs$quantiles)
print(be_abs$mann_whitney)
plot_be_profiles(r, u)


# The comparison functions need no death information.
bands <- compare_risk_bands(peers$ROD,unit$ROD,B=199,
                            low_percentile=20,cores=workers)
print(bands$bands)
print(bands$lower)
plot(bands,comparison="Unit",reference="Peers")
dx <- compare_categories(peers$PDX,unit$PDX,top=3,B=199,
                         ref_risk=peers$ROD,cmp_risk=unit$ROD,
                         cutoff=bands$lower$upper_inclusive)
print(dx$common)
print(dx$low_risk$by_code)
plot(dx, labels=dx_names, comparison="Unit", reference="Peers")

# A short independent reference vector illustrates the chart interfaces.
# The small target, loose tolerance and few runs are for demonstration only.
# For an operational calibration, use the intended reference admissions.
p_ref <- c(.01,.05,.09,.18,.26)
ew <- calibrate_ewma(p_ref,target=80,odds_ratio=2,lambdas=c(.03,.07),
                     n_cal=200,n_eval=200,n_confirm=225,horizon=30,
                     tolerance=.65,cores=workers)
vm <- calibrate_vmask(p_ref,target=80,odds_ratio=2,
                      n_cal=200,n_eval=200,n_confirm=225,horizon=30,
                      tolerance=.65,cores=workers)
print(ew$grid)
print(ew$confirmation)
print(vm$confirmation)
if (is.null(ew$best) || is.null(vm$best))
  stop("The small demonstration did not find a candidate. Increase the simulation counts.")

e <- plot_ewma(unit$ROD,unit$died,fit=ew,dates=unit$dis_dt)
print(e[e$crossing,])
v <- plot_vmask(unit$ROD,unit$died,fit=vm,dates=unit$dis_dt)
print(v$alerts)

# Explore a different true odds ratio using the already selected EWMA design.
more <- simulate_run_lengths(p_ref,fit=ew,odds_ratio=1.5,nsim=300,
                              horizon=30,cores=workers)
print(more$summary)
d <- plot_run_lengths(more,admissions_per_year=120,months=1200,
                      display_months=c(36,12),bandwidth=c(1,.5))
print(d$monthly[1:12,])
print(d$tail)
