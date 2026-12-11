
#include <RcppArmadillo.h>

#include "utils_bsvarsigns.h"
#include "restrictions_narrative.h"
#include "restrictions_zero.h"
#include "compute.h"

using namespace Rcpp;
using namespace arma;


// If matches traditional sign restrictions on impulse response functions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
bool match_sign_irf(
    const arma::mat&  Q,
    const arma::cube& sign_irf,
    const arma::cube& irf
) {
  
  int h = sign_irf.n_slices;
  for (int t=0; t<h; t++) {
    if ( !match_sign(irf.slice(t) * Q, sign_irf.slice(t)) ) {
      return false;
    }
  }
  return true;
}


// Sample rotation matrix Q and updates importance weight by reference
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::field<arma::mat> sample_Q(    
    const int&                    p,
    const arma::mat&              Y,
    const arma::mat&              X,
    arma::mat&                    B,
    arma::mat&                    h_invp,
    arma::mat&                    chol_Sigma,
    const Rcpp::List&             prior,
    const arma::cube&             sign_irf,
    const arma::mat&              sign_narrative,
    const arma::mat&              sign_B,
    const arma::field<arma::mat>& Z,
    const int&                    Nf,
    const int&                    max_tries
) {
  
  const int N          = Y.n_cols;
  const int T          = Y.n_rows;
  
  int    n_tries       = 0;
  int    h             = sign_narrative.col(5).max(); // maximum horizon
  if (h < sign_irf.n_slices - 1) {h = sign_irf.n_slices - 1;}
  
  bool   has_narrative = sign_narrative(0, 0) != 0;
  bool   has_zero      = Z.n_elem > 0;
  
  mat    Q(N, N);
  mat    lt_shocks     = h_invp * (Y - X * B).t();  // lower triangular identified shocks
  
  cube   irf           = ir1_cpp(B, chol_Sigma, h, p);  // reduced-form irf
  
  mat    F;  // stacked impulse responses up to the last zero-restricted horizon
  if (has_zero) F = stacked_irf(Z, B, chol_Sigma, p);
  
  bool   success       = false;
  mat    shocks;
  cube   irf_Q;  // structural irf, irf.slice(h) * Q, used by narrative restrictions
  while (n_tries < max_tries && !success) {
    if (has_zero) {
      Q = rzeroQ(Z, F);
    } else {
      if (Nf == 0) {
        Q = rortho_cpp(N);
      } else {
        int Nd = N - Nf;
        mat Qf = rortho_cpp(Nf);
        mat Qd = rortho_cpp(Nd);
        Q = arma::zeros(N, N);
        Q.submat(0, 0, Nf - 1, Nf - 1) = Qf;
        Q.submat(Nf, Nf, N - 1, N - 1) = Qd;
      }
    }
    
    shocks = Q.t() * lt_shocks;
    
    if (match_sign_irf(Q, sign_irf, irf) && match_sign(Q.t() * h_invp, sign_B)) {
      if (!has_narrative) {
        success = true;
      } else {
        // historical decompositions combine structural shocks with structural irfs
        irf_Q = irf;
        irf_Q.each_slice([&Q](mat& irf_h) { irf_h = irf_h * Q; });
        success = match_sign_narrative(shocks, sign_narrative, irf_Q);
      }
    }
    
    n_tries++;
  }
  
  double log_w_out = 0;
  if (!success) {
    log_w_out = -arma::datum::inf;
  } else {
    double log_w = 0;
    if (has_narrative) {
      log_w += log_weight_narrative(T, sign_narrative, irf_Q);
    }
    if (has_zero) {
      // includes the SOE block zeros, which get_Z() adds to Z when Nf > 0
      log_w += log_weight_zero(Z, B, h_invp, Q, p);
    } else if (Nf > 0) {
      // SOE block exogeneity Theta0[f, d] = 0 as ARRW zero restrictions:
      // relative to Q uniform on O(Nf) x O(Nd) the weight is
      // |Sigma_{d.f}|^{Nf/2} = det(L_dd)^Nf, L = chol_Sigma
      vec diag_L = chol_Sigma.diag();
      log_w += Nf * accu(log(diag_L.subvec(Nf, N - 1)));
    }
    log_w_out = log_w;
  }
  
  field<mat> result(3);
  result(0) = Q;
  result(1) = shocks;
  result(2) = log_w_out;
  
  return result;
}

