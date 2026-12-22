// Declarations shared by the solver translation units: the moment checks
// (momentChecks.cpp) and the damped Newton method (dampedNewton.cpp), which
// the Cressie--Read fits (CR.cpp) and the public R optimiser use.

#ifndef SMOOTHEMPLIK_MOMENT_CHECKS_DECLARATIONS
#define SMOOTHEMPLIK_MOMENT_CHECKS_DECLARATIONS

#include <RcppArmadillo.h>
#include <functional>
#include <tuple>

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


// A fit supplies its own objective and starting point. All fits share the same
// line search, SVD step, and stopping rules, including the public R optimiser.
using NewtonValue = std::tuple<double, arma::vec, arma::mat>;

struct NewtonControl {
  double thresh;
  int itermax;
  bool verbose;
  double alpha, beta, backeps, grad_tol, step_tol, f_tol;
  int stallmax;
  Rcpp::List minimise(const arma::vec& start, const std::function<NewtonValue(const arma::vec&)>& objective) const;
};

#endif
