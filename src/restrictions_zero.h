#ifndef _RESTRICTIONS_ZERO_H_
#define _RESTRICTIONS_ZERO_H_

#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;


double log_weight_zero(
    const arma::field<arma::mat>& Z,
    const arma::mat&              B,
    const arma::mat&              h_invp,
    const arma::mat&              Q,
    const int                     p
);

arma::mat rzeroQ(
    const arma::field<arma::mat>& Z,
    const arma::mat&              F
);

arma::mat stacked_irf(
    const arma::field<arma::mat>& Z,
    const arma::mat&              B,
    const arma::mat&              Theta0,
    const int                     p
);

#endif  // _RESTRICTIONS_ZERO_H_