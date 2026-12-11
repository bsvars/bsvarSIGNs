#include <RcppArmadillo.h>

#include "utils_bsvarsigns.h"
#include "compute.h"

using namespace Rcpp;
using namespace arma;


// If matches narrative sign restrictions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
bool match_sign_narrative(
    const arma::mat&  Epsilon,
    const arma::mat&  sign_narrative,
    const arma::cube& irf
) {
  
  bool is_greater;
  
  int type, var_i, shock_j, t, h, N = Epsilon.n_rows;
  
  vec hd;
  double hd_j;
  
  for (int k=0; k<sign_narrative.n_rows; k++) {
    
    // sign_narrative: | type | sign | var_i | shock_j | start | horizons |
    type        = sign_narrative(k, 0);
    is_greater  = sign_narrative(k, 1) == 1;
    shock_j     = sign_narrative(k, 3) - 1;
    t           = sign_narrative(k, 4) - 1;
    h           = sign_narrative(k, 5);
    
    if (type == 1) {
      // narrative sign restrictions on structural shocks in periods t, ..., t + h
      for (int s=t; s<=t+h; s++) {
        if (( is_greater && !(Epsilon(shock_j, s) > 0)) ||
            (!is_greater && !(Epsilon(shock_j, s) < 0))) {
          return false;
        }
      }
    } else {
      // narrative sign restrictions on historical decomposition: the cumulative
      // contribution of each shock to var_i from period t to t + h (ADRR, 2018, eq. 6-9)
      // H_{i,j,t,t+h} = sum_{l=0}^{h} irf_l(i, j) * epsilon_{j, t+h-l}
      var_i = sign_narrative(k, 2) - 1;  // NA for type S, so only read here
      hd = zeros(N);
      for (int l=0; l<=h; l++) {
        hd += irf.slice(l).row(var_i).t() % Epsilon.col(t + h - l);
      }
      hd   = abs(hd);
      hd_j = hd(shock_j);
      hd.shed_row(shock_j);
      
      if (type == 2) {
        // type A: most (least) important contributor
        if ( is_greater && !(hd_j > hd.max())) return false;
        if (!is_greater && !(hd_j < hd.min())) return false;
      } else {
        // type B: overwhelming (negligible) contributor
        if ( is_greater && !(hd_j > accu(hd))) return false;
        if (!is_greater && !(hd_j < accu(hd))) return false;
      }
    }
  }
  return true;
}


// approximate importance weight for narrative restrictions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
double log_weight_narrative(
    const int&                    T,
    arma::mat                     sign_narrative,
    const arma::cube&             irf
) {
  
  const int M         = 1e+3;  // number of draws to approximate normal distribution
  
  double    n_success = 1e-6;
  
  // the restrictions depend only on the shocks in periods first, ..., last,
  // so simulate those and keep the dates of the restrictions relative to each other
  // (ADRR, 2018, simulate the shocks of the whole sample)
  vec       first     = sign_narrative.col(4);
  vec       last      = sign_narrative.col(4) + sign_narrative.col(5);
  sign_narrative.col(4) -= first.min() - 1;
  
  cube      Z(irf.n_rows, last.max() - first.min() + 1, M, fill::randn);
  
  for (int m=0; m<M; m++) {
    if (match_sign_narrative(Z.slice(m), sign_narrative, irf)) {
      n_success++;
    }
  }
  return std::log(M / n_success);
}
