// Declarations shared by the solver translation units: the moment checks
// (momentChecks.cpp) and the damped Newton method (dampedNewton.cpp), which
// the Cressie--Read fits (CR.cpp) and the public R optimiser use.

#ifndef SMOOTHEMPLIK_MOMENT_CHECKS_DECLARATIONS
#define SMOOTHEMPLIK_MOMENT_CHECKS_DECLARATIONS

#include <RcppArmadillo.h>
#include <functional>

namespace moments {

enum class Sign { positive, nonnegative, signed_weights };

arma::vec columnUnits(const arma::mat& centred);
arma::vec binaryUnits(const arma::vec& magnitudes);
bool illConditioned(const arma::mat& Z);
double massError(const arma::vec& p, Sign sign);

// The scaled columns and hint help find a plane. Its signs are verified on z and mu.
bool hullInfeasible(const Rcpp::NumericMatrix& z, const Rcpp::NumericVector& mu, const arma::mat& Z,
                    const arma::vec& units, const arma::vec& hint, bool require_positive);

// A direction certifies infeasibility if its plane, verified on z and mu, separates the target.
bool separatesDirection(const Rcpp::NumericMatrix& z, const Rcpp::NumericVector& mu, const arma::mat& Z,
                        const arma::vec& units, const arma::vec& direction, bool require_positive);

// A rank loss among the numerically visible rows signals uncertainty about a full-support fit.
bool supportRankAmbiguous(const arma::mat& Z, const arma::vec& p, const arma::vec& units,
                          const arma::mat& X, const arma::rowvec& target, double tol);

} // namespace moments


// A fit supplies its own objective and starting point. All fits share the same
// line search, SVD step, and stopping rules, including the public R optimiser.
// The objective receives the trial point and whether its Hessian is needed: the
// line search needs only values and gradients, so Hessians are formed at accepted points.
// An objective's value, gradient and, on request, Hessian at a point. The scales are the sizes
// of the terms summed into the value and the gradient (the norm of the column sums of absolute
// terms for the latter). Rounding errors are of order eps times these, so they set the levels
// below which a change cannot be resolved. A zero scale means that it is unknown.
struct NewtonValue {
  double value;
  arma::vec gradient;
  arma::mat hessian;
  double value_scale = 0.0;
  double gradient_scale = 0.0;
};
using NewtonObjective = std::function<NewtonValue(const arma::vec&, bool)>;
// An optional test after each accepted step. A fit uses it to stop as soon as its
// iterate certifies infeasibility; the search then reports convergence code 5.
using NewtonStop = std::function<bool(const arma::vec&)>;

struct NewtonControl {
  double thresh;
  int itermax;
  bool verbose;
  double alpha, beta, backeps, grad_tol, step_tol, f_tol;
  int stallmax;
  Rcpp::List minimise(const arma::vec& start, const NewtonObjective& objective, const NewtonStop& stop = nullptr) const;
};

#endif
