
#include <RcppArmadillo.h>
#include <random>

#include "utils_bsvarsigns.h"
#include "compute.h"

using namespace Rcpp;
using namespace arma;


// Z_j * F, F the stacked impulse responses
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::field<arma::mat> ZIRF(
    const arma::field<arma::mat>& Z,
    const arma::mat&              F
) {
  
  arma::field<arma::mat> ZIRF(Z.n_elem);
  
  for (int j=0; j<Z.n_elem; j++) {
    ZIRF(j) = Z(j) * F;
  }
  
  return ZIRF;
}


// Stacked impulse responses F = [Theta_0; Theta_1; ...; Theta_H] given the
// reduced-form B and the impact Theta_0, where H + 1 = Z_j.n_cols / N
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::mat stacked_irf(
    const arma::field<arma::mat>& Z,
    const arma::mat&              B,
    const arma::mat&              Theta0,
    const int                     p
) {
  int  N   = Theta0.n_cols;
  int  H   = Z(0).n_cols / N - 1;
  
  cube irf = ir1_cpp(B, Theta0, H, p);
  
  mat  F(N * (H + 1), N);
  for (int h=0; h<=H; h++) {
    F.rows(h * N, (h + 1) * N - 1) = irf.slice(h);
  }
  
  return F;
}


// Zero restrictions Z_j F(A0, Aplus) e_j, j = 1, ..., N (ARRW, 2018)
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::colvec zero_restrictions(
    const arma::field<arma::mat>& Z,
    const arma::mat&              A0,
    const arma::mat&              Aplus,
    const int                     p
) {
  mat B = Aplus * inv(A0);
  mat F = stacked_irf(Z, B, inv(A0.t()), p);
  
  arma::field<arma::mat> ZF = ZIRF(Z, F);
  
  vec z;
  for (int j=0; j<ZF.n_elem; j++) {
    mat ZF_j = ZF(j);
    if (ZF_j.n_rows > 0) z = join_vert(z, ZF_j.col(j));
  }
  
  return z;
}


// Order in which the shocks are processed by rzeroQ() and g_fh(): by number
// of zero restrictions, most first (stable), so that the k-th processed shock
// has at most N - k restrictions (ARRW, 2018). This is the identity when the
// shocks are already ordered this way.
arma::uvec zero_order(
    const arma::field<arma::mat>& Z
) {
  vec z(Z.n_elem);
  for (uword j=0; j<Z.n_elem; j++) z(j) = Z(j).n_rows;
  return stable_sort_index(z, "descend");
}


// rows whose null space contains q_j: the already processed columns of Q
// (indices done) and Z_j * F
arma::mat M_j_rows(
    const arma::field<arma::mat>& ZF,
    const arma::mat&              Q,
    const arma::uvec&             done,
    const int                     j
) {
  if (done.n_elem == 0) return ZF(j);
  return join_horiz(Q.cols(done), ZF(j).t()).t();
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
    const arma::mat&              Aplus,
    const int                     p
) {
  int N     = A0.n_rows;
  mat B     = Aplus * inv(A0);
  mat Sigma = inv_sympd(A0 * A0.t());
  mat irf_0 = chol(Sigma, "lower");
  mat Q     = irf_0.t() * A0;
  
  arma::field<arma::mat> ZF = ZIRF(Z, stacked_irf(Z, B, irf_0, p));
  
  colvec out = join_vert(vectorise(B), vectorise(Sigma));
  
  uvec   order = zero_order(Z);
  int    s, j;
  mat    M_j, K, R, K_j;
  colvec w_j;
  for (uword k=0; k<order.n_elem; k++) {
    j   = order(k);
    M_j = M_j_rows(ZF, Q, order.head(k), j);
    s   = N - M_j.n_rows;
    
    qr(K, R, join_vert(M_j, W_j_fixed(s, N, k)).t());
    for (int i=0; i<N; i++) {
      if (R(i, i) < 0) K.col(i) *= -1;
    }
    
    K_j = K.cols(N - s, N - 1);
    w_j = K_j.t() * Q.col(j);
    out = join_vert(out, w_j);
  }
  
  return out;
}


// log volume element
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
double log_volume_element(
    const arma::field<arma::mat>& Z,
    const arma::mat&              A0,
    const arma::mat&              Aplus,
    const int                     p
) {
  int N = A0.n_rows;
  int K = Aplus.n_rows;
  
  colvec vec_structural = join_vert(vectorise(A0), vectorise(Aplus));
  
  // return mat explicitly: an Armadillo expression returned via auto would
  // reference the temporary x.rows() after it is destroyed
  auto A0_of    = [N](const colvec& x) -> mat { return reshape(x.rows(0, N*N-1), N, N); };
  auto Aplus_of = [N, K](const colvec& x) -> mat { return reshape(x.rows(N*N, N*N+K*N-1), K, N); };
  
  mat Dz  = Df([&](const colvec& x) { return zero_restrictions(Z, A0_of(x), Aplus_of(x), p); }, vec_structural);
  mat Dgf = Df([&](const colvec& x) { return g_fh(Z, A0_of(x), Aplus_of(x), p); }, vec_structural);
  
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
    const arma::mat&              Q,
    const int                     p
) {
  int K     = B.n_rows;
  int N     = Q.n_cols;

  // h_invp = (h(Sigma)^{-1})', so A0 = h(Sigma)^{-1} Q = h_invp' Q (ARRW, 2018)
  mat A0    = h_invp.t() * Q;
  mat Aplus = B * A0;
  
  double log_ve_f   = -(2*N+K+1) * log_det(A0).real();
  double log_ve_gfz = log_volume_element(Z, A0, Aplus, p);
  
  return log_ve_f - log_ve_gfz;
}


// draw Q conditional on zero restrictions
// [[Rcpp::interfaces(cpp)]]
// [[Rcpp::export]]
arma::mat rzeroQ(
    const arma::field<arma::mat>& Z,
    const arma::mat&              F
) {
  // Algorithm 2 in ARRW (2018), F = F(B, Sigma, I) the stacked impulse responses
  int N = F.n_cols;
  
  int    z_j, j;
  colvec x_j, w_j;
  mat    Q(N, N, fill::zeros), M_j, K_j;
  
  arma::field<arma::mat> ZF = ZIRF(Z, F);
  uvec   order = zero_order(Z);
  
  for (uword k=0; k<order.n_elem; k++) {
    j   = order(k);
    z_j = Z(j).n_rows;
    
    x_j = colvec(N-k-z_j, fill::randn);
    w_j = x_j / sqrt(sum(square(x_j)));
    
    M_j = M_j_rows(ZF, Q, order.head(k), j);
    K_j = null(M_j);
    Q.col(j) = K_j * w_j;
  }
  
  return Q;
}