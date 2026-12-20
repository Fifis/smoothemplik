#include "momentChecksDeclarations.cpp"
#include <algorithm>
#include <cmath>
#include <limits>

using namespace Rcpp;

List dampedNewtonCPP(Function fn, NumericVector par, double thresh, int itermax, bool verbose,
                     double alpha, double beta, double backeps, double grad_tol, double step_tol,
                     double f_tol, int stallmax);
bool crRefineMultiplier(arma::vec& lambda, const arma::mat& Z, const arma::vec& w, double gamma,
                        double grad_tol, int itermax, double& certified);

struct HDTilt {
  arma::vec s;
  arma::vec reciprocal;
  arma::vec mass;
  double objective;
};

static bool hdTilt(const arma::vec& lambda, const arma::mat& Z, const arma::vec& w, HDTilt& tilt) {
  // The reciprocal branch is defined only for positive denominators on the retained support.
  tilt.s = Z * lambda;
  if (!tilt.s.is_finite() || arma::any(tilt.s >= 2.0)) return false;

  tilt.reciprocal = 1.0 / (1.0 - 0.5 * tilt.s);
  const arma::vec weighted_reciprocal = w % tilt.reciprocal;
  tilt.mass = weighted_reciprocal % tilt.reciprocal;

  // Evaluate 2(A - 1) as sum(w * s / u) to retain precision near the weighted mean.
  tilt.objective = arma::dot(w, tilt.s % tilt.reciprocal);
  return std::isfinite(tilt.objective);
}

static arma::mat hdHessian(const arma::mat& Z, const HDTilt& tilt) {
  // The derivative of w/u^2 contributes w/u^3 to the uncentred Gram matrix.
  const arma::vec curvature = tilt.mass % tilt.reciprocal;
  return Z.t() * (Z.each_col() % curvature);
}

static List hdObjective(const arma::vec& lambda, const arma::mat& Z, const arma::vec& w) {
  HDTilt tilt;
  const bool valid = hdTilt(lambda, Z, w, tilt);
  double fn = R_PosInf;
  arma::vec gradient(Z.n_cols);
  arma::mat hessian(Z.n_cols, Z.n_cols);

  // Invalid trials are rejected by the shared backtracking line search.
  if (valid) {
    fn = tilt.objective;
    gradient = Z.t() * tilt.mass;
    hessian = hdHessian(Z, tilt);
  } else {
    gradient.fill(NA_REAL);
    hessian.fill(NA_REAL);
  }

  NumericVector gradient_r(gradient.begin(), gradient.end());
  NumericMatrix hessian_r(hessian.n_rows, hessian.n_cols);
  std::copy(hessian.begin(), hessian.end(), hessian_r.begin());
  return List::create(_["fn"] = fn, _["gradient"] = gradient_r, _["Hessian"] = hessian_r);
}

// Rcpp's function-pointer callback takes only lambda. Keep its data local to the current
// thread and restore the previous context when this solve returns or throws.
class HDCallback {
public:
  HDCallback(const arma::mat& Z, const arma::vec& w) : Z(Z), w(w), previous(current) {
    current = this;
  }
  ~HDCallback() { current = previous; }
  HDCallback(const HDCallback&) = delete;
  HDCallback& operator=(const HDCallback&) = delete;

  static SEXP evaluate(SEXP value) {
    NumericVector lambda_r(value);
    const arma::vec lambda(lambda_r.begin(), lambda_r.size(), /*copy_aux_mem =*/ false);
    return hdObjective(lambda, current->Z, current->w);
  }

private:
  const arma::mat& Z;
  const arma::vec& w;
  const HDCallback* previous;
  static thread_local const HDCallback* current;
};

thread_local const HDCallback* HDCallback::current = nullptr;

// [[Rcpp::export]]
List HDCPP(NumericMatrix z, NumericVector ct, NumericVector mu, NumericVector lambda_init, bool return_weights,
           bool deriv = false, double thresh = 1e-30, int itermax = 100, bool verbose = false,
           double alpha = 0.3, double beta = 0.8, double backeps = 0.0, double grad_tol = 1e-12,
           double step_tol = 0.0, double f_tol = 0.0, int stallmax = 5) {
  const int n = z.nrow();
  const int d = z.ncol();

  // Validate dimensions before constructing Armadillo views of the arguments.
  if (n == 0 || d == 0) stop("HDCPP: z must not be empty.");
  if (ct.size() != n) stop("HDCPP: The length of ct must match the number of rows in z.");
  if (mu.size() != d) stop("HDCPP: The length of mu must match the number of columns in z.");
  if (lambda_init.size() != d) stop("HDCPP: The length of lambda_init must match the number of columns in z.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0)
    stop("HDCPP: Invalid iteration limit or gradient tolerance.");

  // Work with a probability measure, but keep the total count for the reported score and derivatives.
  const arma::vec counts(ct.begin(), n, /*copy_aux_mem =*/ false);
  const double N = arma::accu(counts);
  if (!counts.is_finite() || arma::any(counts <= 0.0))
    stop("HDCPP: Only finite, strictly positive weights are expected.");
  if (!std::isfinite(N) || N <= 0.0) stop("HDCPP: Total weight must be finite and positive.");
  const arma::vec w = counts / N;

  arma::mat Z(z.begin(), n, d, /*copy_aux_mem =*/ true);
  const arma::rowvec target(mu.begin(), d, /*copy_aux_mem =*/ false);
  Z.each_row() -= target;
  if (!Z.is_finite()) stop("HDCPP: Non-finite centred observations.");

  // Equilibrate moment columns before the SVD-based Newton solve. Scaling lambda by the
  // same factors preserves every projection and keeps moment units out of the SVD cutoff.
  const arma::vec units = moments::columnUnits(Z);
  Z.each_row() /= units.t();

  // The zero multiplier is always admissible. Use a warm start only if it improves on zero.
  arma::vec start(lambda_init.begin(), d, /*copy_aux_mem =*/ true);
  if (!start.is_finite()) stop("HDCPP: Non-finite lambda_init.");
  start %= units;
  HDTilt tilt;
  if (!start.is_finite() || (arma::any(start != 0.0) && (!hdTilt(start, Z, w, tilt) || tilt.objective > 0.0)))
    start.zeros();

  // Pass the scalar objective, gradient, and Hessian to the same optimiser used by EL and ET.
  // Its gradient is the moment residual multiplied by the mass of the unnormalised tilt.
  // Use a tighter stopping tolerance here and check the normalised residual at the end.
  List opt;
  {
    HDCallback context(Z, w);
    InternalFunction objective(&HDCallback::evaluate);
    opt = dampedNewtonCPP(Function((SEXP)objective), NumericVector(start.begin(), start.end()), thresh, itermax,
                          verbose, alpha, beta, backeps, 0.125 * grad_tol, step_tol, f_tol, stallmax);
  }

  NumericVector par = opt["par"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem =*/ true);
  int exitcode = opt["convergence"];
  // The stopping gradient is S times the normalised residual tested below, and near the hull boundary
  // backtracking cannot resolve the remaining decrease of the objective. Certify the stopping point by
  // the residual, refining it with an exact line search on the directional derivative if necessary.
  double certified = 0.0;
  if (exitcode <= 1 && lambda.is_finite() && crRefineMultiplier(lambda, Z, w, -0.5, grad_tol, itermax, certified)) exitcode = 0;
  arma::vec original_lambda = lambda / units;
  double score = R_NegInf;
  double gradnorm = NA_REAL;
  double root_A = NA_REAL;
  arma::vec p;

  // Check the normalised mass and moments, and flag a potentially degenerate tilt.
  const double resolution = std::sqrt(std::numeric_limits<double>::epsilon());
  const bool valid_tilt = hdTilt(lambda, Z, w, tilt);
  const double S = valid_tilt ? arma::accu(tilt.mass) : 0.0;
  const bool valid = std::isfinite(S) && S > 0.0;
  bool near_face = false;
  if (valid) {
    p = tilt.mass / S;
    const arma::vec moment = Z.t() * p;
    // Test the residual in the same equilibrated coordinates as the Newton solve.
    // Report the residual in the original units for interpreting the fitted moments.
    const double residual = arma::norm(moment, 2);
    near_face = p.min() <= resolution || residual > resolution;
    gradnorm = arma::norm(moment % units, 2);
    const double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
    const double moment_scale = arma::norm(arma::abs(Z).t() * p, 2);
    const double tol = std::max({grad_tol, roundoff * std::max(1.0, moment_scale), certified});
    const double min_s = tilt.s.min();
    const double max_s = tilt.s.max();
    const bool one_sided = (min_s < 0.0 && max_s <= 0.0) || (min_s >= 0.0 && max_s > 0.0);
    const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
    if (exitcode == 0 && (one_sided || !original_lambda.is_finite() || !std::isfinite(gradnorm) || residual > tol ||
                          moments::massError(p, moments::Sign::positive) > resolution ||
                          moments::supportRankAmbiguous(Z, p, units, X, target, tol))) {
      exitcode = 3;
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // A verified supporting plane rules out positive Hellinger weights.
  if ((exitcode != 0 || near_face || moments::illConditioned(Z)) &&
      moments::hullInfeasible(z, mu, Z, units, lambda, true)) {
    exitcode = 5;
    original_lambda.fill(NA_REAL);
    gradnorm = NA_REAL;
    if (verbose) warning("HD: A separating plane rules out a finite full-support tilt.");
  }

  // At stationarity the exact score per unit count is 4(sqrt(A) - 1).
  // Rationalising the difference allows reuse of the centred objective.
  if (exitcode == 0) {
    root_A = std::sqrt(arma::dot(w, tilt.reciprocal));
    score = N * (2.0 * tilt.objective / (1.0 + root_A));
    if (!std::isfinite(score)) {
      exitcode = 3;
      score = R_NegInf;
    }
  }
  if (verbose && exitcode == 3) warning("HD: Could not verify the probability mass and moment constraints.");

  RObject wts = R_NilValue;
  if (return_weights) {
    if (exitcode == 5) wts = NumericVector(n);
    else if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // Differentiate the profiled exact score along the ray from the weighted mean to the target.
  RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL;
    double second = NA_REAL;
    if (exitcode == 0) {
      // Form the physical ray length, then divide its unit direction by the equilibration factors.
      arma::vec direction = -Z.t() * w;
      // Round-off in the scaled weighted sum can leave a residual at the mean.
      constexpr double roundoff = 8.0 * std::numeric_limits<double>::epsilon();
      const arma::vec magnitude = arma::abs(Z).t() * w;
      const double length = arma::all(arma::abs(direction) <= roundoff * magnitude) ? 0.0 : arma::norm(direction % units, 2);
      if (length == 0.0) {
        first = second = 0.0;
      } else {
        direction /= length;
        const double slope = arma::dot(lambda, direction);
        first = -N * (root_A * slope);

        const arma::mat hessian = hdHessian(Z, tilt);
        arma::vec solved;
        if (arma::solve(solved, hessian, direction, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) {
          const double half_slope = 0.5 * slope;
          const double curvature = root_A * root_A * arma::dot(direction, solved) + half_slope * half_slope;
          second = -N * (root_A * curvature);
        } else if (verbose) {
          warning("HDCPP: Could not compute the second directional derivative.");
        }
      }
    }
    derivs = NumericVector::create(first, second);
  }

  const NumericVector lambda_r(original_lambda.begin(), original_lambda.end());
  return List::create(_["logelr"] = score, _["lam"] = lambda_r, _["wts"] = wts, _["deriv"] = derivs,
                      _["exitcode"] = exitcode, _["iter"] = opt["counts"], _["ndec"] = opt["ndec"],
                      _["gradnorm"] = gradnorm);
}
