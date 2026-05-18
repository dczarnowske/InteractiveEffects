#define ARMA_NO_DEBUG
#include <RcppArmadillo.h>


// [[Rcpp::export(name = "pseudo_inverse")]]
arma::mat pseudo_inverse(
    const arma::mat& tL,
    const arma::mat& tF,
    const arma::imat& delta
) {
  // auxiliary variables (fixed)
  const int R = tL.n_rows;
  const int N = tL.n_cols;
  const int T = tF.n_cols;
  
  // auxiliary variables
  arma::vec l_i(R);
  arma::vec f_t(R);
  arma::mat Phi_i(R, R);
  arma::mat Psi_t(R, R);
  
  // precompute \Phi_{i}^{- 1} for each i
  arma::cube Phi_inv(R, R, N);
  for (int i = 0; i < N; ++i) {
    Phi_i.zeros();
    for (int tt = 0; tt < T; ++tt) {
      if (delta(i, tt) == 1) {
        Phi_i += tF.col(tt) * tF.col(tt).t();
      }
    }
    Phi_inv.slice(i) = arma::inv_sympd(Phi_i, arma::inv_opts::allow_approx);
  }
  
  // precompute \Psi_{t}^{- 1} for each t
  arma::cube Psi_inv(R, R, T);
  for (int t = 0; t < T; ++t) {
    Psi_t.zeros();
    for (int i = 0; i < N; ++i) {
      if (delta(i, t) == 1) {
        Psi_t += tL.col(i) * tL.col(i).t();
      }
    }
    Psi_inv.slice(t) = arma::inv_sympd(Psi_t, arma::inv_opts::allow_approx);
  }
  
  // compute approximate pseudo inverse
  arma::mat Xi(N, T, arma::fill::zeros);
  for (int t = 0; t < T; ++t) {
    f_t = tF.col(t);
    for (int i = 0; i < N; ++i) {
      if (delta(i, t) == 1) {
        l_i = tL.col(i);
        Xi(i, t) = arma::dot(Psi_inv.slice(t) * l_i, Phi_inv.slice(i) * f_t);
      }
    }
  }
  
  return Xi;
}