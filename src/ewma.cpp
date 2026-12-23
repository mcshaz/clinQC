#include <Rcpp.h>
#include "detectors.h"

// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame qc_ewma_cpp(Rcpp::NumericVector p, Rcpp::IntegerVector y,
                            double lambda, double k, double initial) {
    const int n = p.size();
    if (y.size() != n) Rcpp::stop("Length mismatch.");
    Rcpp::NumericVector obs(n), pred(n), variance(n), ucl(n);
    Rcpp::LogicalVector above(n), crossing(n);
    clinqc::Ewma state;
    double expected = initial;
    for (int i=0; i<n; ++i) {
        const double z = state.update(p[i],y[i],lambda);
        expected = (1.0-lambda)*expected + lambda*p[i];
        pred[i] = expected;
        obs[i] = expected + state.difference;
        variance[i] = state.variance;
        ucl[i] = expected + k*std::sqrt(variance[i]);
        above[i] = state.hit(z,k);
        crossing[i] = above[i] && (i == 0 || !above[i-1]);
    }
    return Rcpp::DataFrame::create(Rcpp::Named("observed")=obs,
                                   Rcpp::Named("predicted")=pred,
                                   Rcpp::Named("variance")=variance,
                                   Rcpp::Named("upper")=ucl,
                                   Rcpp::Named("above")=above,
                                   Rcpp::Named("crossing")=crossing);
}
