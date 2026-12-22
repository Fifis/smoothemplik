// Shared declarations for the solver translation units.
// Numerical implementations are compiled separately in their respective .cpp files.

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

struct GELInput {
  Rcpp::NumericMatrix z;
  Rcpp::NumericVector ct, mu, lambda_init;
  bool return_weights, deriv;
  NewtonControl control;
};

// Fit-local data survive from preparation through certification. In particular,
// nested fits cannot overwrite another fit's centred matrix or callback.
struct GELProblem : GELInput {
  explicit GELProblem(const GELInput& input);
  virtual ~GELProblem() = default;
  Rcpp::List solve();
  virtual NewtonValue evaluate(const arma::vec& par) const = 0;
  virtual Rcpp::List finish(const Rcpp::List& opt) = 0;

  int n, d;
  arma::vec counts, start;
  double N;
  arma::rowvec target;
  arma::mat Z;
  NewtonControl stopping;
  Rcpp::List early;  // A coordinate face can settle ordinary EL before Newton.
};

Rcpp::List fitPower(const GELInput& input, double gamma);
Rcpp::List fitQuartic(const GELInput& input);
Rcpp::List fitEuclidean(const arma::mat& z, const arma::vec& mu, const arma::vec& ct, const arma::vec& vt,
                        bool return_weights, bool verbose);

#endif
