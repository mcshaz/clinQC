#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

// Shared permutation engine for the two-sample CDF distance and risk bands.
// Each integer in the shuffled array is an index into the sorted unique values.
// The first nr positions are the resampled reference, preserving all ties.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector qc_permute_cpp(Rcpp::IntegerVector group, int nr, int nvalues,
                                   Rcpp::IntegerVector ranks, double observed,
                                   Rcpp::NumericVector gaps, double low,
                                   int reps, int seed) {
    const int n = group.size(), nc = n - nr;
    const bool bands = ranks.size() != 0;
    if (nr<1 || nc<1 || nvalues<1 || reps<1 ||
        (bands && ((ranks.size()!=9 && ranks.size()!=10) || gaps.size()!=10)))
        Rcpp::stop("Invalid permutation settings.");
    std::vector<int> labels(group.begin(),group.end()), pooled(nvalues), ref(nvalues);
    for (int& x : labels) {
        if (x<1 || x>nvalues) Rcpp::stop("Bad risk index.");
        ++pooled[--x];
    }
    for (int r : ranks) if (r<1 || r>nr) Rcpp::stop("Invalid percentile rank.");
    for (int j=1; j<nvalues; ++j) pooled[j]+=pooled[j-1];
    std::mt19937_64 rng(seed);
    Rcpp::NumericVector exceed(12);
    for (int b=0; b<reps; ++b) {
        std::shuffle(labels.begin(),labels.end(),rng);
        std::fill(ref.begin(),ref.end(),0);
        for (int j=0; j<nr; ++j) ++ref[labels[j]];
        double stat = 0;
        for (int j=0; j<nvalues; ++j) {
            if (j>0) ref[j]+=ref[j-1];
            if (!bands)
                stat=std::max(stat,std::abs(ref[j]/double(nr)-(pooled[j]-ref[j])/double(nc)));
        }
        if (bands) {
            int prevR=0,prevC=0;
            double maxgap=0;
            for (int j=0; j<10; ++j) {
                const int ix = j<9 ? int(std::lower_bound(ref.begin(),ref.end(),ranks[j])-ref.begin())
                                    : nvalues-1;
                const int r=ref[ix], c=pooled[ix]-r;
                const double dr=r-prevR, dc=c-prevC;
                if (dr+dc>0) {
                    const double diff=nr*dc-nc*dr;
                    stat+=diff*diff/(double(nr)*nc*(dr+dc));
                    maxgap=std::max(maxgap,100*std::abs(dc/nc-dr/nr));
                }
                prevR=r; prevC=c;
            }
            for (int j=0;j<10;++j)
                if (maxgap+1e-12>=std::abs(gaps[j])) ++exceed[j+1];
            if (ranks.size()==10) {
                const int ix=std::lower_bound(ref.begin(),ref.end(),ranks[9])-ref.begin();
                const double gap=100*((pooled[ix]-ref[ix])/double(nc)-ref[ix]/double(nr));
                if (std::abs(gap)+1e-12>=std::abs(low)) ++exceed[11];
            }
        }
        if (stat+1e-12*std::max(1.0,observed)>=observed) ++exceed[0];
        if ((b & 31)==0) Rcpp::checkUserInterrupt();
    }
    return exceed;
}
