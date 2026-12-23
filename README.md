# clinQC

An R package for comparing clinical cohorts, calibrating one-sided mortality charts and examining the time to first signal.

[Illustrated examples](docs/clinQC_examples.pdf) · [Function reference](docs/clinQC_reference.pdf) · [Runnable R script](inst/examples/workflow.R)

## Start here

Open `clinQC.Rproj` in RStudio. Install Rcpp and use **Build → Install** to compile the package. The source requires R 4.1 or later and a C++ toolchain. On Windows use Rtools matching your release of R. On macOS use the Xcode command line tools.

Alternatively, from the directory containing the supplied source archive, run

```r
install.packages("Rcpp")  # once, if needed
install.packages("clinQC_0.3.0.tar.gz", repos = NULL, type = "source")
library(clinQC)
```

After installation the following example runs all eleven functions and produces two comparison tables and six plots using invented admissions. It uses small simulation counts to demonstrate the interface. Its thresholds have no clinical interpretation.

```r
library(clinQC)
source(system.file("examples", "workflow.R", package = "clinQC"))
?clinQC
?calibrate_ewma
```

The example is editable in [inst/examples/workflow.R](inst/examples/workflow.R). Set `workers <- 2L` there to try parallel execution. The examples below extend it to larger studies. They assume that you have defined the indicated cohorts and are not run during installation.

## Applying the ANZPICR dictionary

The [field guide](inst/extdata/ANZPICR_fields_2026.csv) summarises 88 current entries, 11 derived centrally and 7 retired in the [January 2026 dictionary, v3.0](https://www.anzics.org/public/311/files/PDFs/CORE/ANZPICR-Data-Dictionary-1.pdf). The [lookup file](inst/extdata/anzpicr_codes_2026.csv) contains Appendix A transfer codes and Appendix B diagnosis and procedure codes, with page numbers. Check eligibility, timing and field dependencies in the applicable edition. These files are reference material. No registry rules are applied automatically by the general comparison functions.

- Check changes in definitions before comparing years. For example, the January 2026 dictionary changed the definition for septic shock under `PIM3_HR` code 5 to the Phoenix criteria (pp. 63–64). The same integer can have a different meaning across years.
- `SBPA` accepts whole numbers from 0 to 300 mmHg. Zero denotes cardiac arrest and 30 is used for unmeasurably low pressure in shock. A value of 30 alone cannot identify all such cases unambiguously. COMET flags 0–29 and 201–300 for review (p. 69). The synthetic example uses 999 for missing non-COMET measurements of SBPA and BEA. COMET specifies a blank. Verify how ANZICS supplied the extract.
- `BEA` is signed, in mmol/L to one decimal place. The range on p. 73 is strictly between −49.9 and +49.9. The COMET warning table includes the endpoints in the amber bands. The example asks for review at either endpoint. A measured zero remains a result.
- `BE_SOURCE` is 0 for no measurement, 1 for arterial, 2 for capillary and 3 for venous (p. 74). `IADM_SC` is the ICU admission source. `ROD` and `died` in this example are invented inputs supplied independently of the physiology. They do not represent a fitted or reconstructed risk model.

### What a missingness table can miss

The first table counts all measured base excess results including venous samples. The [worked example](inst/examples/anzpicr_be.R) then compares the sources across all admissions. Of 100 peer admissions, 90 have a result and 80 have an arterial or capillary result. Of 80 unit admissions, 72 have a result and 40 have an arterial or capillary result. This gives identical recording rates of 90% but different proportions with a result usable by PIM3 (80% and 50%). A source difference alone cannot establish its cause or its effect on mortality.

For the arterial and capillary results, both signed medians are zero and the two-sided Mann–Whitney p-value is 1. The [PIM3-anz15 formula](https://www.anzics.org/public/311/files/PDFs/CORE/ANZPICR-PIM2-PIM3-Information-Booklet.pdf#page=15) uses the absolute value. Median absolute base excess is 3.3 versus 4.7 mmol/L. The proportion with an absolute value of at least 10 mmol/L is 8/80 (10%) versus 10/40 (25%). The cutpoint illustrates a difference in spread and has no role in registry validation. See the [sample counts](docs/tables/be_coverage.csv) and [absolute values by band](docs/tables/be_magnitude.csv). Only the result recorded for the registry window is used. Do not search for a later sample to replace a recorded venous result.

The optional cumulative distribution plot in `compare_distributions()` gives the proportion at or below each measurement. Its vertical gap shows the difference between cohorts at a given value, including in the tails. For example, both cohorts have a median SBPA of 90 mmHg. Among recorded pressures, 20/90 (22.2%) in peers and 8/64 (12.5%) in the unit are at or below 70 mmHg. This cutpoint is illustrative. Admission order plays no role.

```r
p1 <- with(peers, SBPA[!is.na(SBPA) & SBPA != 999])
p2 <- with(unit, SBPA[!is.na(SBPA) & SBPA != 999])
c(peers = mean(p1 <= 70), unit = mean(p2 <= 70))
```

## Comparing many fields in one call

`compare_variables()` produces separate tables for missingness and recorded values. The call below works with the invented `peers` and `unit` from the example above. The synthetic records use non-COMET missing codes for SBPA and BEA. Check the conventions in your extract before specifying missing codes. Specify the field types to keep integer diagnosis codes categorical. Values declared missing are removed consistently from both cohorts without changing the input data.

```r
tabs <- compare_variables(
  reference = peers,
  comparison = unit,
  categorical = c("PDX", "BE_SOURCE"),
  continuous = c("SBPA", "BEA"),
  missing_values = list(SBPA = 999, BEA = 999),
  adjust = "holm"
)
print(tabs)
tabs$report$missingness
tabs$report$values
```

See the formatted [missingness](docs/tables/missingness.csv) and [recorded value](docs/tables/values.csv) tables from the demonstration. The numeric results in [docs/tables](docs/tables) retain precision for further calculations.

| Numeric data frame | Contents |
| --- | --- |
| `tabs$missingness` | Every selected field, both missing counts and percentages, denominators, percentage-point difference, raw and adjusted p-values |
| `tabs$categorical` | Every observed code, counts, non-missing denominators, percentages and differences |
| `tabs$continuous` | Per-group counts, medians and quartiles, Mann–Whitney U, probability index, raw and adjusted p-values |
| `tabs$tests` | One overall test of recorded values per field, with test name and both p-values |

### Reading the tables

- **Missingness.** The denominator is all admissions in each cohort. A two-sided Fisher test compares missing versus recorded counts for each field. For example, the unit has 16 missing systolic blood pressures in 80 admissions. Both cohorts have 10% missing base excess.
- **Categories.** Percentages use the admissions with a recorded value for that field. All 80 unit admissions have a specimen source code. Eight have code 0 (no base excess) and 32 have code 3 (venous). Both codes count as recorded source values. The overall row contains one p-value for the category distribution. For per-code contrasts and pointwise intervals, use `compare_categories()`.
- **Continuous variables.** The display shows the median, first and third quartiles and number of observations. The two-sided Mann–Whitney test uses average ranks for ties, a tie-adjusted variance and continuity correction. A rank difference can reflect more than a shift in medians. The probability index is the fraction of cross-cohort pairs in which the comparison value is higher, assigning half credit to ties.
- **Multiplicity.** The default Holm–Bonferroni adjustment is applied to two separate families. The first contains all missingness comparisons. The second contains one overall comparison of recorded values per variable, categorical and continuous together. A field with a constant missing indicator or no informative recorded-value comparison has `NA` for the respective test and retains its place in that family's size. The two families have separate error control. Choose `adjust = "none"` for raw p-values or `adjust = "bonferroni"` for the simple Bonferroni method. Use `inference = FALSE` for descriptive tables.
- **Assumptions.** Tests treat admissions as independent. Repeated admissions, site clustering or temporal dependence can affect inference. Permutation tests require exchangeable group labels under the null. The reported tests do not attribute a difference to coding, data collection or case mix.

For small or heavily tied samples, set `rank_test = "permutation"` to randomly reallocate the pooled ranks while preserving ties and group sizes. The calculation compares the absolute departure of U from its null mean with the corresponding departures under random allocation. It uses the Monte Carlo estimate (exceedances + 1)/(B + 1).

```r
perm <- compare_variables(peers, unit, categorical = c("PDX", "BE_SOURCE"),
                          continuous = c("SBPA", "BEA"),
                          missing_values = list(SBPA = 999, BEA = 999),
                          rank_test = "permutation", B = 9999, cores = 2)
perm$tests

# Formatted tables for a report
write.csv(tabs$report$missingness, "missingness.csv", row.names = FALSE)
write.csv(tabs$report$values, "recorded_values.csv", row.names = FALSE)
# Numeric results for further analysis
write.csv(tabs$tests, "tests.csv", row.names = FALSE)
```

Every public function has method references in its R help page, including the two calibration functions on their shared page. See `?compare_variables`, `?assess_missingness` and `?compare_distributions` for details.


## Examining individual fields

Use one row per admission. Supply `reference` first to each `compare_*` function. A positive percentage-point difference always means a larger proportion in the comparison cohort. For `assess_missingness()`, use named arguments to distinguish the primary data frame from its optional reference. None of these four functions needs an observed outcome.

| Function | Results to inspect |
| --- | --- |
| `assess_missingness()` | Missing counts and percentages, two-sided Fisher tests and optional Holm or Bonferroni adjustment |
| `compare_distributions()` | Quantiles, empirical cumulative distributions, their maximum separation, and a separate Mann–Whitney test |
| `compare_risk_bands()` | Reference cutpoints, proportions in each group, representation ratios and an optional lower-tail comparison |
| `compare_categories()` | Global comparison, common and all codes, differences, pointwise intervals and optional low-risk contributions by code |

The following column names are examples. Map them to the fields in your extract. Recode designated unknowns to `NA` consistently before comparing values. For a completeness check, `missing_values` can also specify additional codes by field without modifying either input. Zero is retained by default.

```r
assess_missingness(data = unit, reference = peers,
                   variables = c("PDX", "SBPA", "BEA"),
                   missing_values = list(SBPA = 999, BEA = 999))

source(system.file("examples", "anzpicr_be.R", package = "clinQC"))
r <- anzpicr_be_profile(peers)
u <- anzpicr_be_profile(unit)
be_signed <- compare_distributions(r$signed, u$signed)
be_abs <- compare_distributions(r$absolute, u$absolute, B = 9999, cores = 4)
be_signed$mann_whitney
be_abs$quantiles
be_abs$mann_whitney
plot_be_profiles(r, u)

bands <- compare_risk_bands(peers$ROD, unit$ROD, low_percentile = 20,
                            B = 9999, cores = 4)
bands$cutpoints
bands$bands
bands$lower
plot(bands, reference = "Pooled peers", comparison = "Unit")

dx <- compare_categories(peers$PDX, unit$PDX, top = 15, B = 99999,
                         ref_risk = peers$ROD, cmp_risk = unit$ROD,
                         cutoff = bands$lower$upper_inclusive)
dx$common
dx$low_risk$by_code
plot(dx, labels = dx_names, reference = "Pooled peers", comparison = "Unit")
```

- The band cutpoints come from the reference distribution. Both groups use the same cutpoints. Ties stay together, so each reference band may contain more or less than 10%. The optional lower-tail contrast includes all observations at its upper boundary.
- The optional PDX decomposition uses **all admissions with valid predicted risk** as the denominator in each cohort. Contributions, including the missing-code row, sum to the overall lower-tail difference.
- `B` counts resamples. For risk bands, `B = 0` gives descriptive results. In `compare_distributions()`, `B = 0` omits the Kolmogorov–Smirnov p-value. Also set `rank_test = "none"` to suppress the rank test. The KS p-value is in `be_abs$p_value` and the rank p-value in `be_abs$mann_whitney$p`. Each risk-band permutation estimates fresh reference cutpoints. The global test, the maximum-gap comparisons across bands and the single prespecified lower-tail contrast answer distinct questions.
- For categorical variables the global comparison uses Fisher's exact test for two categories and Pearson's test for larger tables. If any expected count in a larger table is below five, `B` controls the Monte Carlo precision of the latter test. Code-specific Fisher tests use Holm adjustment across all codes. The `top` argument affects display only.
- Pooling weights each admission equally. Repeated admissions and site or time clustering can undermine the inferential assumptions. Use `inference = FALSE` for descriptive category tables. With anonymised pooled peers it is not possible to estimate between-unit variability.

## Calibrating the charts

Supply a vector of baseline predicted probabilities between zero and one. The supplied sample defines the empirical risk distribution. For example, if there are 1,200 admissions per year, baseline mean run lengths of 10 and 25 years correspond to 12,000 and 30,000 admissions. Replace the volume with your own estimate. The following calls can be computationally expensive.

```r
p_ref <- baseline$ROD
annual <- 1200L
workers <- 4L

fit_pair <- function(years) {
  target <- years * annual
  list(
    ewma = calibrate_ewma(p_ref, target = target, odds_ratio = 2,
                          horizon = annual, cores = workers),
    vmask = calibrate_vmask(p_ref, target = target, odds_ratio = 2,
                            horizon = annual, cores = workers)
  )
}
fit10 <- fit_pair(10)
fit25 <- fit_pair(25)
fit10$ewma$grid
fit10$ewma$best
fit10$ewma$confirmation
fit10$vmask$confirmation
```

Each simulated admission samples one reference probability with replacement. Under increased odds, the event probability becomes `r * p / (1 - p + r * p)`. The chart continues to use the original prediction `p`. The alternative begins at the first admission. The simulation assumes independent admissions and treats the supplied probabilities as correct under baseline conditions.

For each EWMA smoothing weight (or candidate V-mask slope), the package tunes a threshold, evaluates it on separate runs, then confirms the selected design using fresh runs. The EWMA grid is supplied through `lambdas`. V-mask calibration uses a single approximate slope by default. Supply several values of `k` to compare slopes.

- Selection minimises the estimated mean time to signal under increased odds among candidates within the specified baseline tolerance. This ranks the candidates supplied. When none qualifies, `best` and `confirmation` are `NULL`.
- Inspect `confirmation$within_target`, both mean run lengths (`ARL0`, `ARL1`) and their Monte Carlo standard errors (`MCSE0`, `MCSE1`). A warning flags an unsuccessful confirmation. Keep the fitted parameters at full precision.
- `false_positive` and `true_positive` are the fractions of runs with a first signal by `horizon` admissions. A baseline mean of 10 years does not specify the probability of a signal in year one. Estimates apply to each chart separately. Acting on either chart changes the combined probability.
- `max_cases` is a safety limit. When reached without a signal the calculation stops to prevent bias from silently truncated runs.

## Plotting and reusing a design

Pass complete aligned vectors for the monitored admissions. Use the appropriate registry outcome definition to create a 0/1 event indicator. The code makes no assumptions about raw registry codes. Without dates the input order is preserved. With dates the rows are sorted chronologically and ties retain their input order. Sort ties by the registry sequence number beforehand if required.

```r
ew <- fit10$ewma
vm <- fit10$vmask
stopifnot(isTRUE(ew$confirmation$within_target),
          isTRUE(vm$confirmation$within_target))

e <- plot_ewma(unit$ROD, unit$died, fit = ew, dates = unit$dis_dt)
e[e$crossing, ]
v <- plot_vmask(unit$ROD, unit$died, fit = vm, dates = unit$dis_dt)
v$alerts

# Reuse the confirmation results without running any new simulations.
d <- plot_run_lengths(ew, admissions_per_year = annual, months = 1200,
                      display_months = c(300, 36), bandwidth = c(2, 0.6))
d$monthly[12, ]
d$tail

# Evaluate a different odds multiplier at the same threshold.
s <- simulate_run_lengths(p_ref, fit = vm, odds_ratio = 1.5,
                          nsim = 10000, horizon = annual, cores = workers)
s$summary
plot_run_lengths(s, admissions_per_year = annual, display_months = c(300, 36))
```

- `plot_ewma()` shows the observed and predicted moving averages with a changing upper limit. A crossing is an entry into a period above the limit. The chart continues through crossings.
- `plot_vmask()` shows cumulative expected minus observed deaths. Excess deaths move the curve **downwards**. After each signal the V-mask search restarts and the displayed curve continues. The suggested review interval is a retrospective guide. It cannot establish a change in case mix or its cause.
- `plot_run_lengths()` returns monthly counts, probability masses, empirical cumulative probabilities and the fraction signalling beyond the final month. Conversion assumes constant admission volume. Optional smoothing affects the monthly overlay alone.
- All three functions return the plotted data invisibly. Set `draw = FALSE` to obtain tables without drawing.

## Parallel processing and development

The default is one core. The installed package uses local PSOCK workers for independent parameter candidates, confirmation batches, fixed-design simulations and continuous or risk-band permutation batches. One candidate's threshold search is sequential. Each worker loads the package DLL. Batch seeds are assigned before scheduling so changing the worker count preserves results on the same build. Different C++ standard libraries can generate different random streams. Save the fitted object and `sessionInfo()` with the analysis.

| Location | Purpose |
| --- | --- |
| `R/` | Public R functions, checks, plots and roxygen2 source |
| `src/detectors.h` | Shared chart updates and boundary rules |
| `src/ewma.cpp`, `src/vmask.cpp` | Ordered chart calculations and event locations |
| `src/simulation.cpp` | Risk resampling, threshold search and time to signal |
| `src/permutation.cpp` | Permutation calculations for distributions and bands |
| `src/rank_sum.cpp` | Permutation calculations for tied rank sums |
| `tests/testthat/` | Tests of numerical results, edge cases, parallel reproducibility and the complete example |
| `man/` | Generated help pages |

For development, run these commands in the project root. Rcpp generates the two RcppExports files. roxygen2 generates the help pages and NAMESPACE.

```r
install.packages(c("Rcpp", "roxygen2", "testthat", "devtools"))
Rcpp::compileAttributes()
roxygen2::roxygenise()
devtools::test()
devtools::check()
```

Use one core with `load_all()`. For multicore work install the package and load it in a fresh R session. The installed-package check exercises both serial and two-worker calculations.

This development version uses a placeholder maintainer address. Set the maintainer details and choose licensing terms before public distribution.
