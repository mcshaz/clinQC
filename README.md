# clinQC

Compare data completeness and case mix, then monitor mortality or another binary outcome using predicted probabilities from your model.

Install from the project root with `R CMD INSTALL .` (requires Rcpp and a C++ compiler).

## Documentation

[Function reference (PDF)](docs/clinQC_reference.pdf)

After installation, browse the documentation in R using
`help(package = "clinQC")` or access individual functions
with `?compare_variables`.

## Compare two cohorts

The package includes simulated ANZPICR-style data.

```r
library(clinQC)
ref <- example_cohorts$reference
cmp <- example_cohorts$comparison

bp <- compare_variables(ref, cmp, continuous = "SBPA",
                        special_values = list(SBPA = c(0, 30)))
bp$report$table
```

| Measure | Reference | Comparison | p | Holm p |
|---|---:|---:|---:|---:|
| SBPA missing | 100/1000 (10.0%) | 75/500 (15.0%) | 0.0062 | 0.0062 |
| SBPA = 0 | 9/900 (1.0%) | 8/425 (1.9%) | 0.1964 | 0.1964 |
| SBPA = 30 | 18/900 (2.0%) | 17/425 (4.0%) | 0.0427 | 0.1110 |
| Remaining SBPA, median [Q1, Q3] | 94 [82, 106] (n=873) | 92 [80, 103] (n=400) | 0.0370 | 0.1110 |

Fisher’s exact test compares each proportion. The Mann–Whitney test excludes missing readings, 0 and 30. Holm adjustment covers the three tests on recorded pressures. Missingness is tested separately.

## Export to Word

```r
library(flextable)
bp$report$table |>
  flextable() |>
  theme_booktabs(bold_header = TRUE) |>
  align(j = 2:5, align = "right", part = "all") |>
  autofit() |>
  fit_to_width(max_width = 6.2) |>
  save_as_docx(path = "blood-pressure.docx")
```

[Formatted blood pressure and diagnosis tables](docs/clinQC_tables.docx) · [R script](inst/examples/tables.R)

## Monitor outcomes

Supply one probability and one outcome (1 for an event, 0 otherwise) per case in chronological order. These small simulation settings are illustrative.

```r
fit <- calibrate_ewma(ref$risk, target = 1000, odds_ratio = 2,
                      lambdas = c(.01, .02, .04), horizon = 500,
                      n_cal = 500, n_eval = 500, n_confirm = 1000, tolerance = .2)
fit$confirmation
plot_ewma(cmp$risk, cmp$outcome, fit = fit)
```

![Observed and predicted event rates with the EWMA upper limit for 500 simulated cases](docs/ewma.png)

[Risk bands, EWMA, VLAD with V-mask and time to signal](inst/examples/workflow.R) · [Function reference](docs/clinQC_reference.pdf)

## Licence

[GNU General Public License v3.0](LICENSE.md) (`GPL-3.0-only`).
