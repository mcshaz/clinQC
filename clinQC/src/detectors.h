#ifndef CLINQC_DETECTORS_H
#define CLINQC_DETECTORS_H
#include <algorithm>
#include <cmath>
#include <limits>

namespace clinqc {
// Chart-specific state, shared by calibration, simulation and observed charts.
// Difference of two EWMAs with the same initial value. No reflection at zero.
struct Ewma {
    double difference = 0.0, variance = 0.0;
    double update(double p, double y, double lambda) {
        const double a = 1.0 - lambda;
        difference = a * difference + lambda * (y - p);
        variance = a * a * variance + lambda * lambda * p * (1.0 - p);
        return variance > 0.0 ? difference / std::sqrt(variance) :
            (difference > 0.0 ? std::numeric_limits<double>::infinity() : 0.0);
    }
    static bool hit(double z, double k) { return z > k; }
    static double above(double z) { return z; }
};

// Maximum vertical excess over the backwards-looking deterioration arm.
// A signal here is a fall on the displayed cumulative E minus O chart.
struct VMask {
    double distance = 0.0;
    double update(double p, double y, double k) {
        distance = std::max(0.0, distance + (y - p) - k);
        return distance;
    }
    static bool hit(double z, double h) { return z >= h; }
    static double above(double z) {
        return std::nextafter(z, std::numeric_limits<double>::infinity());
    }
};
}
#endif
