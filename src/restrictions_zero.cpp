
#include <RcppArmadillo.h>
#include <random>

#include "utils_bsvarsigns.h"
#include "compute.h"

using namespace Rcpp;
using namespace arma;


// Z_j * irf_0
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::field<arma::mat> ZIRF(
    const arma::field<arma::mat>& Z,
    const arma::mat&              irf_0
) {
  
  arma::field<arma::mat> ZIRF(Z.n_elem);
  
  for (int j=0; j<Z.n_elem; j++) {
    ZIRF(j) = Z(j) * irf_0;
  }
  
  return ZIRF;
}


// Zero restrictions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::colvec zero_restrictions(
    const arma::field<arma::mat>& Z,
    const arma::colvec            vec_structural
) {
  int N  = Z(0).n_cols;

  mat A0 = reshape(vec_structural.rows(0, N * N - 1), N, N);
  
  arma::field<arma::mat> ZF = ZIRF(Z, inv(A0.t()));
  
  vec z;
  for (int j=0; j<ZF.n_elem; j++) {
    mat ZF_j = ZF(j);
    if (ZF_j.n_rows > 0) z = join_vert(z, ZF_j.col(j));
  }
  
  return z;
}


// rows whose null space contains q_j: q_1, ..., q_{j-1} and Z_j * irf_0
arma::mat M_j_rows(
    const arma::field<arma::mat>& ZF,
    const arma::mat&              Q,
    const int                     j
) {
  if (j == 0) return ZF(0);
  return join_horiz(Q.cols(0, j-1), ZF(j).t()).t();
}


// Fixed matrix W_j of ARRW (2018, Supplement, ff_h; Appendix A.3): s x N with
// generic entries, generated from a seeded mt19937 so that it is identical in
// every call, thread and platform without touching R's or Armadillo's RNG
arma::mat W_j_fixed(
    const int s,
    const int N,
    const int j
) {
  std::mt19937 gen(20180301 + j);
  mat W(s, N);
  for (uword i=0; i<W.n_elem; i++) {
    W(i) = 2.0 * gen() / 4294967295.0 - 1.0;  // uniform on [-1, 1]
  }
  return W;
}


// g ∘ f_h, following ff_h in ARRW (2018, Supplement): the basis K_j of
// null(M_j) is the last s columns of the QR decomposition of [M_j; W_j]'
// normalised to diag(R) > 0. This basis is unique and smooth in (A0, Aplus),
// as required by the numerical Jacobian in log_volume_element(); null() is not
// (it may rotate the null space arbitrarily under tiny perturbations).
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::colvec g_fh(
    const arma::field<arma::mat>& Z,
    const arma::mat&              A0,
    const arma::mat&              Aplus
) {
  int N     = A0.n_rows;
  mat B     = Aplus * inv(A0);
  mat Sigma = inv_sympd(A0 * A0.t());
  mat irf_0 = chol(Sigma, "lower");
  mat Q     = irf_0.t() * A0;
  
  arma::field<arma::mat> ZF = ZIRF(Z, irf_0);
  
  colvec out = join_vert(vectorise(B), vectorise(Sigma));
  
  int    s;
  mat    M_j, K, R, K_j;
  colvec w_j;
  for (int j=0; j<ZF.n_elem; j++) {
    M_j = M_j_rows(ZF, Q, j);
    s   = N - M_j.n_rows;
    
    qr(K, R, join_vert(M_j, W_j_fixed(s, N, j)).t());
    for (int i=0; i<N; i++) {
      if (R(i, i) < 0) K.col(i) *= -1;
    }
    
    K_j = K.cols(N - s, N - 1);
    w_j = K_j.t() * Q.col(j);
    out = join_vert(out, w_j);
  }
  
  return out;
}


// g ∘ f_h with vectorized input
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::colvec g_fh_vec(
    const arma::field<arma::mat>& Z,
    const arma::colvec            vec_structural
) {
  int N = Z(0).n_cols;
  int M = vec_structural.n_rows;
  int K = (M - N*N)/N;
  
  mat A0    = reshape(vec_structural.rows(0, N*N-1), N, N);
  mat Aplus = reshape(vec_structural.rows(N*N, M-1), K, N);
  
  return g_fh(Z, A0, Aplus);
}


// log volume element
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
double log_volume_element(
    const arma::field<arma::mat>& Z,
    const arma::mat&              A0,
    const arma::mat&              Aplus
) {
  colvec vec_structural = join_vert(vectorise(A0), vectorise(Aplus));
  
  mat Dz  = Df([Z](const colvec& x) { return zero_restrictions(Z, x); }, vec_structural);
  mat Dgf = Df([Z](const colvec& x) { return g_fh_vec(Z, x); }, vec_structural);
  
  mat DN  = Dgf * null(Dz);
  
  return 0.5 * log_det(DN.t() * DN).real();
}


// importance weight for zero restrictions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
double log_weight_zero(
    const arma::field<arma::mat>& Z,
    const arma::mat&              B,
    const arma::mat&              h_invp,
    const arma::mat&              Q
) {
  int K     = B.n_rows;
  int N     = Q.n_cols;

  // h_invp = (h(Sigma)^{-1})', so A0 = h(Sigma)^{-1} Q = h_invp' Q (ARRW, 2018)
  mat A0    = h_invp.t() * Q;
  mat Aplus = B * A0;
  
  double log_ve_f   = -(2*N+K+1) * log_det(A0).real();
  double log_ve_gfz = log_volume_element(Z, A0, Aplus);
  
  return log_ve_f - log_ve_gfz;
}


// draw Q conditional on zero restrictions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::mat rzeroQ(
    const arma::field<arma::mat>& Z,
    const arma::mat&              irf_0
) {
  // Algorithm 2 in ARRW (2018)
  int N = irf_0.n_rows;
  
  int    z_j;
  colvec x_j, w_j, q_j;
  mat    Q, Z_j, M_j, K_j;
  
  arma::field<arma::mat> ZF = ZIRF(Z, irf_0);
  
  for (int j=0; j<Z.n_elem; j++) {
    z_j = Z(j).n_rows;
    
    x_j = colvec(N-j-z_j, fill::randn);
    w_j = x_j / sqrt(sum(square(x_j)));
    
    M_j = join_horiz(Q, (ZF(j).t())).t();
    K_j = null(M_j);
    q_j = K_j * w_j;
    Q   = join_horiz(Q, q_j);
  }
  
  return Q;
}