#include <Rcpp.h>
#include "detectors.h"
#include <vector>

// [[Rcpp::export(rng = false)]]
Rcpp::List qc_vmask_cpp(Rcpp::NumericVector p, Rcpp::IntegerVector y,
                        double k, double h) {
    const int n = p.size();
    if (y.size() != n) Rcpp::stop("Length mismatch.");
    Rcpp::NumericVector eo(n+1), distances(n);
    std::vector<int> starts, anchors, signals, first, deaths;
    std::vector<double> expected;
    std::vector<std::vector<int> > breaches;
    clinqc::VMask state;
    int anchor = 0, start = 0, count = 0;
    double sum = 0.0;
    // Track the latest maximiser. Scan the disjoint interval for other
    // breached points only when a signal occurs, keeping total time linear.
    for (int i=1; i<=n; ++i) {
        const double delta = p[i-1] - y[i-1];
        eo[i] = eo[i-1] + delta;
        const double d = state.update(p[i-1], y[i-1], k);
        distances[i-1] = d;
        count += y[i-1];
        sum += p[i-1];
        if (d == 0.0) { anchor=i; count=0; sum=0; }
        if (!state.hit(d,h)) continue;
        std::vector<int> at;
        for (int j=start; j<i; ++j)
            if (j == anchor || eo[j] >= eo[i] + h + k*(i-j)) at.push_back(j);
        starts.push_back(start);
        anchors.push_back(anchor);
        first.push_back(at.front());
        signals.push_back(i);
        deaths.push_back(count);
        expected.push_back(sum);
        breaches.push_back(at);
        start=anchor=i;
        count=0;
        sum=0;
        state.distance=0.0;
    }
    Rcpp::DataFrame alarms=Rcpp::DataFrame::create(
        Rcpp::Named("mask_start_case")=starts, Rcpp::Named("signal_case")=signals,
        Rcpp::Named("first_breach_case")=first, Rcpp::Named("review_anchor_case")=anchors,
        Rcpp::Named("observed")=deaths, Rcpp::Named("expected")=expected);
    return Rcpp::List::create(Rcpp::Named("eo")=eo,Rcpp::Named("distance")=distances,
                              Rcpp::Named("alerts")=alarms,Rcpp::Named("breached_cases")=breaches);
}
