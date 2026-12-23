# Simulated data. The small simulation counts below are for demonstration.
library(clinQC)
data(example_cohorts)
ref <- example_cohorts$reference
cmp <- example_cohorts$comparison

bp <- compare_variables(ref, cmp, continuous = "SBPA",
                        special_values = list(SBPA = c(0, 30)))
print(bp$report$table, row.names = FALSE)

diagnoses <- compare_categories(ref$PDX, cmp$PDX)
print(diagnoses$all)
plot(diagnoses)

risk <- compare_risk_bands(ref$risk, cmp$risk, low_percentile = 20, B = 999)
print(risk$lower)
plot(risk)

# Replace risk and outcome with aligned probabilities and binary outcomes
# from your model. Set cores above 1 on a machine with multiple cores.
cores <- 1L
ew <- calibrate_ewma(ref$risk, target = 1000, odds_ratio = 2,
                     lambdas = c(.01, .02, .04), cores = cores,
                     n_cal = 500, n_eval = 500, n_confirm = 1000,
                     horizon = 500, tolerance = .2)
vm <- calibrate_vmask(ref$risk, target = 1000, odds_ratio = 2, cores = cores,
                      n_cal = 500, n_eval = 500, n_confirm = 1000,
                      horizon = 500, tolerance = .2)
print(ew$confirmation)
print(vm$confirmation)
if (!isTRUE(ew$confirmation$within_target) || !isTRUE(vm$confirmation$within_target))
  stop("Inspect the calibration grids and confirmations before plotting.")

e <- plot_ewma(cmp$risk, cmp$outcome, fit = ew)
v <- plot_vmask(cmp$risk, cmp$outcome, fit = vm)
print(v$alerts)

more <- simulate_run_lengths(ref$risk, fit = ew, odds_ratio = 1.5,
                             nsim = 1000, horizon = 500, cores = cores)
d <- plot_run_lengths(more, admissions_per_year = 1200, months = 1200,
                      display_months = c(36, 12))
