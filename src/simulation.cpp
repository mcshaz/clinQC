#include <Rcpp.h>
#include "detectors.h"
#include <random>
#include <queue>
#include <vector>
#include <functional>
#include <utility>

namespace {
using namespace clinqc;

template<class Detector>
struct Path { Detector state; int t = 0; };

// Each call owns a generator. Job seeds come from R, never from worker IDs.
template<class Detector>
class Simulation {
    std::vector<double> p, q;
    const double shape;
    const int cap;
    std::mt19937_64 rng;
    std::uniform_int_distribution<int> index;
    std::uniform_real_distribution<double> unif;
public:
    Simulation(Rcpp::NumericVector risks, double tuning, double odds, int seed, int limit)
        : p(risks.begin(), risks.end()), q(p.size()), shape(tuning), cap(limit),
          rng(seed), index(0, std::max(0, int(p.size())-1)), unif(0.0,1.0) {
        if (cap < 1 || !std::isfinite(odds) || odds < 1 || !std::isfinite(shape))
            Rcpp::stop("Invalid simulation parameters.");
        bool possible = false;
        for (size_t i = 0; i < p.size(); ++i) {
            const double x = p[i];
            if (!(x >= 0 && x <= 1)) Rcpp::stop("Invalid risk.");
            possible |= x > 0 && x < 1;
            q[i] = odds == 1.0 ? x : odds*x / ((1.0-x) + odds*x);
        }
        if (!possible) Rcpp::stop("No variable outcomes.");
    }

    double advance(Path<Detector>& path, double limit) {
        while (path.t < cap) {
            // Sample one actual reference risk with replacement. The odds ratio
            // affects the Bernoulli draw, never the chart's prediction.
            const int j = index(rng);
            const double y = unif(rng) < q[j] ? 1.0 : 0.0;
            const double z = path.state.update(p[j], y, shape);
            ++path.t;
            if ((path.t & 65535) == 0) Rcpp::checkUserInterrupt();
            if (Detector::hit(z, limit)) return z;
        }
        Rcpp::stop("A path reached max_cases. Check the design or increase max_cases.");
        return 0.0;
    }

    Rcpp::IntegerVector runs(double limit, int n) {
        if (n < 1 || !std::isfinite(limit) || limit <= 0)
            Rcpp::stop("Invalid threshold or replication count.");
        Rcpp::IntegerVector out(n);
        for (int i = 0; i < n; ++i) {
            Path<Detector> path;
            advance(path, limit);
            out[i] = path.t;
            if ((i & 63) == 0) Rcpp::checkUserInterrupt();
        }
        return out;
    }

    // Invert the empirical first-passage curve. Each path is stopped at its
    // first crossing of the current limit. Raising that limit past the smallest
    // crossing only requires advancing the paths whose previous hits are lost.
    Rcpp::NumericVector calibrate(double target, int n) {
        if (n < 2 || !(target > 1 && target < cap)) Rcpp::stop("Invalid calibration size.");
        using Hit = std::pair<double,int>;
        std::priority_queue<Hit,std::vector<Hit>,std::greater<Hit> > hits;
        std::vector<Path<Detector> > paths(n);
        double total = 0.0, limit = Detector::above(0.0);
        for (int i=0; i<n; ++i) {
            double z = advance(paths[i], limit);
            hits.emplace(z, i);
            total += paths[i].t;
            if ((i & 511)==0) Rcpp::checkUserInterrupt();
        }
        if (total >= target*n)
            Rcpp::stop("Target too short for these risks and chart settings.");
        unsigned int step = 0;
        while (total < target*n) {
            const double lowest = hits.top().first;
            limit = Detector::above(lowest);
            do {
                const int i = hits.top().second;
                hits.pop();
                const int previous = paths[i].t;
                const double z = advance(paths[i], limit);
                hits.emplace(z, i);
                total += paths[i].t - previous;
                if ((++step & 255) == 0) Rcpp::checkUserInterrupt();
            } while (hits.top().first == lowest);
        }
        return Rcpp::NumericVector::create(Rcpp::Named("threshold")=limit,
                                          Rcpp::Named("training_ARL0")=total/n);
    }
};
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector qc_calibrate_cpp(Rcpp::NumericVector p, bool ewma, double shape,
                                    double target, int n, int seed, int cap) {
    if (ewma) return Simulation<clinqc::Ewma>(p,shape,1,seed,cap).calibrate(target,n);
    return Simulation<clinqc::VMask>(p,shape,1,seed,cap).calibrate(target,n);
}

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector qc_runs_cpp(Rcpp::NumericVector p, bool ewma, double shape,
                               double limit, double odds, int n, int seed, int cap) {
    if (ewma) return Simulation<clinqc::Ewma>(p,shape,odds,seed,cap).runs(limit,n);
    return Simulation<clinqc::VMask>(p,shape,odds,seed,cap).runs(limit,n);
}
