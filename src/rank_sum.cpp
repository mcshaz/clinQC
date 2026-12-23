#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

// A conditional two-sided randomisation test. Twice the centred midrank is
// integral even with ties. Compare absolute deviations from the permutation
// mean, with no floating-point tolerance needed for ordinary cohort sizes.
// Each batch returns exceedances. R applies the Monte Carlo correction once
// to their sum (Phipson and Smyth, 2010, doi:10.2202/1544-6115.1585).
// [[Rcpp::export(rng = false)]]
int qc_rank_permute_cpp(Rcpp::NumericVector scores, int nc, int reps, int seed) {
    const int n = scores.size();
    if (nc < 1 || nc >= n || reps < 1) Rcpp::stop("Invalid permutation sizes.");
    std::vector<double> z(scores.begin(), scores.end());
    double observed = 0.0;
    for (int i = 0; i < nc; ++i) observed += z[i];
    observed = std::abs(observed);
    if (observed == 0.0) return reps;
    std::mt19937_64 rng(seed);
    const int take = std::min(nc, n - nc);
    // Scores sum to zero, so the smaller group has the same absolute sum.
    int exceed = 0;
    for (int b = 0; b < reps; ++b) {
        std::shuffle(z.begin(), z.end(), rng);
        double value = 0.0;
        for (int j = 0; j < take; ++j) value += z[j];
        if (std::abs(value) >= observed) ++exceed;
        if ((b & 63) == 0) Rcpp::checkUserInterrupt();
    }
    return exceed;
}
