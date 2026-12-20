#include "momentChecksDeclarations.cpp"
#include <algorithm>
#include <cmath>
#include <limits>
using namespace Rcpp;
using namespace arma;

// Forward declaration from dampedNewton.cpp
List dampedNewtonCPP(Function fn, NumericVector par, double thresh, int itermax,
                     bool verbose, double alpha, double beta, double backeps,
                     double grad_tol, double step_tol, double f_tol, int stallmax);


// Log-partition function and implied probabilities (log-sum-exp).
// Z contains centred observations; ct contains normalised weights.
static bool ETtilt(const arma::vec& lambda, const arma::mat& Z,
                   const arma::vec& ct, const arma::vec& logct,
                   double& fn, arma::vec& p) {
  arma::vec s = Z * lambda;
  if (!s.is_finite()) return false;

  arma::vec a = logct + s;
  const double amax = a.max();
  if (!std::isfinite(amax)) return false;

  arma::vec u = arma::exp(a - amax);
  const double su = arma::accu(u);
  p = u / su;
  fn = amax + std::log(su);

  // Near lambda = 0, avoid cancellation in log(sum(ct * exp(s))).
  if (arma::abs(s).max() < 0.5) {
    double delta = 0.0;
    for (arma::uword j = 0; j < s.n_elem; ++j)
      delta += ct[j] * std::expm1(s[j]);
    fn = std::log1p(delta);
  }

  return std::isfinite(fn) && p.is_finite();
}


// Covariance matrix under the implied probabilities
static arma::mat ETcov(const arma::mat& Z, const arma::vec& p,
                       const arma::vec& m) {
  arma::mat Zc = Z.each_row() - m.t();
  return Zc.t() * (Zc.each_col() % p);
}


// Weighted ET objective and its derivatives w.r.t. lambda
static List wET(const arma::vec& lambda,
                const arma::mat& Z,
                const arma::vec& ct,
                const arma::vec& logct) {
  double fn;
  arma::vec p;
  arma::vec g(Z.n_cols);
  arma::mat h(Z.n_cols, Z.n_cols);

  if (ETtilt(lambda, Z, ct, logct, fn, p)) {
    g = Z.t() * p;          // Tilted mean
    h = ETcov(Z, p, g);     // Tilted covariance
  } else {
    fn = R_PosInf;
    g.fill(NA_REAL);
    h.fill(NA_REAL);       // Let line search reject this trial
  }

  NumericVector gR(g.begin(), g.end());
  NumericMatrix hR(h.n_rows, h.n_cols);
  std::copy(h.begin(), h.end(), hR.begin());

  return List::create(_["fn"] = fn, _["gradient"] = gR, _["Hessian"] = hR);
}


// Shared file-wide static variables: the optimiser expects a function of one argument.
static arma::mat g_Z;
static arma::vec g_ct;
static arma::vec g_logct;


// Wrapper for the optimiser
static SEXP wETlambda(SEXP lambdaSEXP) {
  NumericVector lamR(lambdaSEXP);
  arma::vec lambda(lamR.begin(), lamR.size(), false);
  return wET(lambda, g_Z, g_ct, g_logct);
}


// [[Rcpp::export]]
List ETCPP(NumericMatrix z, NumericVector ct, NumericVector mu,
           NumericVector lambda_init, bool return_weights,
           bool deriv = false,
           double thresh = 1e-16, int itermax = 100, bool verbose = false,
           double alpha = 0.3, double beta = 0.8, double backeps = 0.0,
           double grad_tol = 1e-12, double step_tol = 1e-12,
           double f_tol = 1e-14, int stallmax = 5) {
  const int n = z.nrow();
  const int d = z.ncol();

  // Defensive dimension checks before accessing R memory
  if (n == 0 || d == 0) stop("ETCPP: z must not be empty.");
  if (ct.size() != n) stop("ETCPP: The length of ct must match the number of rows in z.");
  if (mu.size() != d) stop("ETCPP: The length of mu must match the number of columns in z.");
  if (lambda_init.size() != d) stop("ETCPP: The length of lambda_init must match the number of columns in z.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0)
    stop("ETCPP: Invalid iteration limit or gradient tolerance.");

  // Observation weights: already processed in R
  const arma::vec counts(ct.begin(), n, /*copy_aux_mem =*/ false);
  const double N = arma::accu(counts);

  if (!counts.is_finite() || arma::any(counts <= 0.0))
    stop("ETCPP: Only finite, strictly positive weights are expected.");
  if (!std::isfinite(N) || N <= 0.0)
    stop("ETCPP: Total weight must be finite and positive.");

  // Normalised weights for the log-partition function
  g_ct = counts / N;
  g_logct = arma::log(counts) - std::log(N);

  // Centre by the hypothesised mean
  g_Z = arma::mat(z.begin(), n, d, /*copy_aux_mem =*/ true);
  arma::rowvec muA(mu.begin(), d, /*copy_aux_mem =*/ false);
  g_Z.each_row() -= muA;
  if (!g_Z.is_finite()) stop("ETCPP: Non-finite centred observations.");

  // Direction of the ray: v = (mu - wm) / ||mu - wm||
  arma::vec v(d, arma::fill::zeros);
  if (deriv) {
    v = -g_Z.t() * g_ct;
    const double nn = arma::norm(v, 2);
    if (nn > 0.0) v /= nn;
  }

  // Decide the starting lambda: use zero if the proposed value is worse
  arma::vec lam(lambda_init.begin(), d, /*copy_aux_mem =*/ true);
  if (!lam.is_finite()) stop("ETCPP: Non-finite lambda_init.");

  if (arma::any(lam != 0.0)) {
    double f1;
    arma::vec p1;
    if (!ETtilt(lam, g_Z, g_ct, g_logct, f1, p1) || f1 > 0.0) lam.zeros();
  }

  // Damped Newton in lambda -- the heart of ET estimation
  Rcpp::InternalFunction objFunInternal(&wETlambda);
  Rcpp::Function objFun((SEXP)objFunInternal);
  List opt = dampedNewtonCPP(objFun, NumericVector(lam.begin(), lam.end()), thresh,
                             itermax, verbose, alpha, beta, backeps,
                             grad_tol, step_tol, f_tol, stallmax);

  NumericVector par = opt["par"];
  const int it = opt["counts"];
  int exitcode = opt["convergence"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem =*/ false);

  // Evaluate the log-partition function and probabilities at the solution
  double phi;
  arma::vec p, m;
  const bool valid = ETtilt(lambda, g_Z, g_ct, g_logct, phi, p);

  double logelr = R_NegInf;
  double gradnorm = NA_REAL;
  const double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
  const double resolution = std::sqrt(std::numeric_limits<double>::epsilon());
  const arma::vec units = moments::columnUnits(g_Z);
  const arma::mat Z = g_Z.each_row() / units.t();
  bool near_face = false;

  if (valid) {
    m = g_Z.t() * p;
    gradnorm = arma::norm(m, 2);

    // Keep the optimiser tolerance in its original units and also check the
    // moments in comparable units, so a small column cannot hide an imbalance.
    const double tol = std::max(grad_tol, roundoff * std::max(1.0, arma::norm(arma::abs(g_Z).t() * p, 2)));
    const double scaled_tol = std::max(grad_tol, roundoff * std::max(1.0, arma::norm(arma::abs(Z).t() * p, 2)));
    const double residual = arma::norm(Z.t() * p, 2);
    near_face = p.min() <= resolution || residual > resolution;

    if (exitcode == 0) {
      if (!std::isfinite(gradnorm) || gradnorm > tol || residual > scaled_tol ||
          moments::massError(p, moments::Sign::positive) > resolution) {
        exitcode = 3;
      } else if (p.min() <= resolution) {
        const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
        if (moments::supportRankAmbiguous(Z, p, units, X, muA, std::max(roundoff, 8.0 * residual))) exitcode = 3;
      }
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Tiny residuals can occur on a proper face or in a nearly dependent moment
  // direction. Only the original observations can verify a separating plane.
  if ((exitcode != 0 || near_face || moments::illConditioned(Z)) &&
      moments::hullInfeasible(z, mu, Z, units, lambda % units, true)) {
    exitcode = 5;
    par = NumericVector(d, NA_REAL);
    gradnorm = NA_REAL;
    if (verbose) warning("ET: A separating plane rules out a finite full-support tilt.");
  }
  if (exitcode == 0) {
    logelr = N * phi;
    if (!std::isfinite(logelr)) {
      logelr = R_NegInf;
      exitcode = 3;
    }
  }
  if (verbose && exitcode == 3) warning("ET: Could not verify the probability mass and moment constraints.");

  // Implied probabilities if asked for
  Rcpp::RObject wts = R_NilValue;
  if (return_weights) {
    if (exitcode == 5) wts = NumericVector(n);
    else if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // Directional derivatives of the profiled log-ETR
  Rcpp::RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL, second = NA_REAL;

    if (exitcode == 0) {
      if (arma::norm(v, 2) == 0.0) {
        first = second = 0.0;
      } else {
        first = -N * arma::dot(lambda, v);

        arma::mat H = ETcov(g_Z, p, m);
        arma::vec Hv;
        if (arma::solve(Hv, H, v, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
          second = -N * arma::dot(v, Hv);
        else if (verbose)
          warning("ETCPP: Could not compute the second directional derivative.");
      }
    }

    derivs = NumericVector::create(first, second);
  }

  return List::create(
    _["logelr"] = logelr, _["lam"] = par, _["wts"] = wts,
    _["deriv"] = derivs,
    _["exitcode"] = exitcode, _["iter"] = it,
    _["ndec"] = opt["ndec"], _["gradnorm"] = gradnorm
  );
}
