#' Two simulated cohorts for comparing clinical data and monitoring outcomes
#'
#' An ANZPICR-style example with invented measurements, probabilities and
#' outcomes. The data contain no registry records. Risks come from a simple
#' simulation in data-raw/example_cohorts.R, not a clinical scoring system.
#'
#' @format A list with reference (1,000 cases) and comparison (500 cases)
#'   data frames. Both have four columns in case order.
#' \describe{
#'   \item{SBPA}{Systolic blood pressure in mmHg, with NA for missing values.}
#'   \item{PDX}{A diagnostic group label.}
#'   \item{risk}{Predicted event probability.}
#'   \item{outcome}{Binary event indicator, 1 for an event and 0 otherwise.}
#' }
#' @source Simulated. For real data, consult the
#'   \href{https://www.anzics.org/advocacy/core-icu-registries/registry-datasets/australian-and-new-zealand-paediatric-intensive-care-registry-anzpicr/}{ANZPICR documentation}.
#' @examples
#' data(example_cohorts)
#' with(example_cohorts, compare_variables(reference, comparison,
#'      continuous = "SBPA", special_values = list(SBPA = c(0, 30))))$report$table
"example_cohorts"
