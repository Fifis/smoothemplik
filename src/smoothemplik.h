// Internal declarations shared by the translation units: the moment checks (momentChecks.cpp),
// the damped Newton method (dampedNewton.cpp), the least-squares solver (svdlm.cpp), Brent's
// root finder (brent.cpp), and the extended logarithm (logTaylor.cpp), which the Cressie--Read
// fits (CR.cpp) and the R interface use.

#ifndef SMOOTHEMPLIK_H
#define SMOOTHEMPLIK_H

#include <RcppArmadillo.h>
#include <functional>

namespace moments {

enum class Sign { positive, signed_weights };

// Power-of-two column units near the 90% quantile of the non-zero magnitudes of each column.
arma::vec columnUnits(const arma::mat& centred);
bool illConditioned(const arma::mat& Z);
// Remove the directions of the scaled moments Z that hold only the rounding errors of z and mu. Returns the rank.
arma::uword removeRounding(arma::mat& Z, const Rcpp::NumericMatrix& z, const Rcpp::NumericVector& mu,
                           const arma::vec& units);
double massError(const arma::vec& p, Sign sign);

// The power-of-two units of the columns and the hint help find a plane. Its signs are verified on z and mu.
bool hullInfeasible(const Rcpp::NumericMatrix& z, const Rcpp::NumericVector& mu, const arma::vec& units,
                    const arma::vec& hint, bool require_positive);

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
  // Whether to follow a flat direction if the gradient along it exceeds its rounding error. The dual is almost flat
  // across a face of the convex hull, but if the target lies just inside, its minimum is far in that direction.
  bool keep_flat = false;
  // The result explains its convergence code in `message`: 0 for success, 1 for an exhausted budget, 2 for a
  // stalled line search, 4 for a failed matrix operation, and 5 for a stop on request. It always holds the last iterate.
  Rcpp::List minimise(const arma::vec& start, const NewtonObjective& objective, const NewtonStop& stop = nullptr) const;
};

// Least-squares coefficients of y on x through the Moore--Penrose inverse from the SVD, discarding
// singular values below max(rel_tol * largest, abs_tol), with pinv and ridge fallbacks. A small singular value
// above round-off is kept if the component of y along its direction exceeds noise, the rounding error of y.
arma::vec svdlmSolve(const arma::mat& x, const arma::vec& y, double rel_tol, double abs_tol, double noise = R_PosInf);

// The der-th derivative at x of the logarithm, continued below lower and above upper by its Taylor
// polynomial of the given order about that cutoff. A missing (NA) or negative order selects the plain
// logarithm everywhere.
double logTaylorDerivative(double x, double lower, double upper, int der, int order);

// Brent's root finder, optionally extending the initial bracket until the signs differ.
enum ExtendIntMode { EXT_NO = 0, EXT_YES, EXT_DOWN, EXT_UP, EXT_RIGHT, EXT_LEFT };
struct BrentRoot {
  double root, f_root, estim_prec;
  int iter, init_it, exitcode;  // init_it is NA_INTEGER when no extension step was taken
};
BrentRoot brentZeroCore(const std::function<double(double)>& f, double lower, double upper, double f_lower,
                        double f_upper, ExtendIntMode mode, double tol, int maxiter, int trace);

#endif
