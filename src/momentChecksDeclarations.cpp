// Shared declarations for the solver translation units.
// The package compiles their definitions once, in src/momentChecks.cpp.

#ifndef SMOOTHEMPLIK_MOMENT_CHECKS_DECLARATIONS
#define SMOOTHEMPLIK_MOMENT_CHECKS_DECLARATIONS

#include <RcppArmadillo.h>

namespace moments {

enum class Sign { positive, nonnegative, signed_weights };

arma::vec columnUnits(const arma::mat& centred);
arma::vec binaryUnits(const arma::vec& magnitudes);
bool illConditioned(const arma::mat& Z);
double massError(const arma::vec& p, Sign sign);

// The scaled columns and hint help find a plane. Its signs are verified on z and mu.
bool hullInfeasible(const Rcpp::NumericMatrix& z, const Rcpp::NumericVector& mu, const arma::mat& Z,
                    const arma::vec& units, const arma::vec& hint, bool require_positive);

// A rank loss among the numerically visible rows signals uncertainty about a full-support fit.
bool supportRankAmbiguous(const arma::mat& Z, const arma::vec& p, const arma::vec& units,
                          const arma::mat& X, const arma::rowvec& target, double tol);

} // namespace moments

#endif
