#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
using namespace Rcpp;
using namespace arma;

// Forward declaration from dampedNewton.cpp
List dampedNewtonCPP(Function fn, NumericVector par, double thresh, int itermax,
                     bool verbose, double alpha, double beta, double backeps,
                     double grad_tol, double step_tol, double f_tol, int stallmax);

// Quartic empirical likelihood (Corcoran, 1998; Owen, 2013, Section 5).
// -log(x) in the primal EL problem is replaced by its fourth-order Taylor polynomial about 1:
//   phi(x) = -(y - y^2/2 + y^3/3 - y^4/4),  y = x - 1,
// which is strictly convex on the real line: phi''(x) = 1 - 2y + 3y^2 > 0.
// With u_i = 1 + eta + lambda'Z_i, the implied probabilities are p_i = ct_i x_i / N, where
// phi'(x_i) = -u_i. For EL, phi'(x) = -1/x gives x_i = 1/u_i, and eta = 0 at the optimum;
// for the quartic, eta cannot be eliminated (Owen, 2013, Section 5.2) and plays the role of
// EL1's `shift`. The multipliers minimise the convex dual
//   F(eta, lambda) = N (1 + eta) + sum_i ct_i phi*(-u_i),
// and logelr = min F <= 0, exactly as min_lambda -sum_i ct_i log(u_i) for EL.

// x solving phi'(x) = -u, i.e. y^3 - y^2 + y - 1 + u = 0 with y = x - 1.
// With y = t + 1/3: t^3 + P t + Q = 0, P = 2/3 > 0 (unique real root), Q = u - 20/27.
// Stable Cardano form t = w - P/(3w), then two Newton polishing steps.
double qelDeviation(double u) {
  const double P = 2.0 / 3.0;
  const double P3 = P * P * P / 27.0;
  const double h = -(u - 20.0 / 27.0) / 2.0;
  const double r = h + (h >= 0.0 ? 1.0 : -1.0) * std::sqrt(h * h + P3);
  const double w = std::cbrt(r);
  double y = w - P / (3.0 * w) + 1.0 / 3.0;
  for (int k = 0; k < 2; ++k)
    y -= (((y - 1.0) * y + 1.0) * y - 1.0 + u) / ((3.0 * y - 2.0) * y + 1.0);
  return y;
}

static arma::vec QELx(const arma::vec& u) {
  arma::vec x(u.n_elem);
  for (arma::uword i = 0; i < u.n_elem; ++i) x[i] = 1.0 + qelDeviation(u[i]);
  return x;
}

// Objective, implied x_i, and curvature weights 1/phi''(x_i) at the given multipliers.
// G = [1, Zc] with column-scaled centred data; lin carries the hypothesised mean.
static bool QELeval(const arma::vec& theta, const arma::mat& G, const arma::vec& ct,
                    const arma::vec& lin, double& fn, arma::vec& x, arma::vec& w2) {
  arma::vec u = 1.0 + G * theta;
  if (!u.is_finite()) return false;
  x = QELx(u);
  arma::vec y = x - 1.0;
  arma::vec phi = -(y - y % y / 2.0 + y % y % y / 3.0 - y % y % y % y / 4.0);
  w2 = 1.0 / (1.0 - 2.0 * y + 3.0 * y % y);
  // F = N (1 + eta) + sum ct_i phi*(-u_i) with phi*(-u) = -u x - phi(x); lin[0] = N
  fn = lin[0] + arma::dot(lin, theta) + arma::dot(ct, -u % x - phi);
  return std::isfinite(fn) && x.is_finite() && w2.is_finite();
}

// Shared storage of file-wide static variables because the optimiser still expects
// a function of one argument (parameter vector)
static arma::mat g_G;    // n x (d+1): [1, (z - wm) / sc]
static arma::vec g_ct;   // n counts
static arma::vec g_lin;  // d+1: N * (1, (mu - wm) / sc)

// Wrapper for the optimiser
static SEXP wQELtheta(SEXP thetaSEXP) {
  NumericVector thR(thetaSEXP);
  arma::vec theta(thR.begin(), thR.size(), false);
  double fn;
  arma::vec x, w2;
  const int k = g_G.n_cols;
  if (!QELeval(theta, g_G, g_ct, g_lin, fn, x, w2)) {
    return List::create(_["fn"] = R_PosInf, _["gradient"] = NumericVector(k, NA_REAL),
                        _["Hessian"] = NumericMatrix(k, k));
  }
  arma::vec g = g_lin - g_G.t() * (g_ct % x);                 // gradient
  arma::mat h = g_G.t() * (g_G.each_col() % (g_ct % w2));     // Hessian

  NumericVector gR(g.begin(), g.end());
  NumericMatrix hR(h.n_rows, h.n_cols);
  std::copy(h.begin(), h.end(), hR.begin());
  return List::create(_["fn"] = fn, _["gradient"] = gR, _["Hessian"] = hR);
}

// [[Rcpp::export]]
List QELCPP(NumericMatrix z, NumericVector ct, NumericVector mu,
            NumericVector lambda_init, bool return_weights, bool deriv = false,
            double thresh = 1e-16, int itermax = 100, bool verbose = false,
            double alpha = 0.3, double beta = 0.8, double backeps = 0.0,
            double grad_tol = 1e-12, double step_tol = 1e-12,
            double f_tol = 1e-14, int stallmax = 5) {
  const int n = z.nrow();
  const int d = z.ncol();

  // Defensive dimension checks before accessing R memory
  if (n == 0 || d == 0) stop("QELCPP: z must not be empty.");
  if (ct.size() != n) stop("QELCPP: The length of ct must match the number of rows in z.");
  if (mu.size() != d) stop("QELCPP: The length of mu must match the number of columns in z.");
  if (lambda_init.size() != d) stop("QELCPP: The length of lambda_init must match the number of columns in z.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0)
    stop("QELCPP: Invalid iteration limit or gradient tolerance.");

  // Observation weights: already processed in R
  g_ct = arma::vec(ct.begin(), n, /*copy_aux_mem =*/ true);
  const double N = arma::accu(g_ct);
  if (!g_ct.is_finite() || arma::any(g_ct <= 0.0))
    stop("QELCPP: Only finite, strictly positive weights are expected.");
  if (!std::isfinite(N) || N <= 0.0)
    stop("QELCPP: Total weight must be finite and positive.");

  // Centre by the hypothesised mean (for the moment residuals and the output)
  arma::mat Z(z.begin(), n, d, /*copy_aux_mem =*/ true);
  arma::rowvec muA(mu.begin(), d, /*copy_aux_mem =*/ false);
  Z.each_row() -= muA;
  if (!Z.is_finite()) stop("QELCPP: Non-finite centred observations.");

  // Unlike EL, the dual is defined for every hypothesised mean, including distant ones, where the
  // columns of [1, z - mu] are nearly collinear. The optimiser therefore works with the data centred
  // at the weighted mean wm and scaled column-wise, and mu enters only through the linear term:
  //   u_i = 1 + eta + lambda'(z_i - mu) = 1 + etat + lambdat'(z_i - wm)/sc,
  //   etat = eta + lambda'(wm - mu),  lambdat = lambda % sc.
  // Newton steps are affine-invariant, so this changes only the rounding.
  arma::rowvec wm = (g_ct.t() * Z) / N;                     // wm - mu
  arma::mat Zc = Z.each_row() - wm;                         // z - wm
  arma::rowvec sc = arma::max(arma::abs(Zc), 0);
  sc.transform([](double s) { return s > 0.0 ? s : 1.0; });
  g_G = arma::join_horiz(arma::ones<arma::vec>(n), Zc.each_row() / sc);
  g_lin = N * arma::join_vert(arma::vec{1.0}, -(wm / sc).t());

  // Direction of the ray: v = (mu - wm) / ||mu - wm||
  arma::vec v(d, arma::fill::zeros);
  if (deriv) {
    v = -wm.t();
    const double nn = arma::norm(v, 2);
    if (nn > 0.0) v /= nn;
  }

  // Decide the starting multipliers: eta = 0 and the supplied lambda, or zero if it is worse
  arma::vec lam(lambda_init.begin(), d, /*copy_aux_mem =*/ true);
  if (!lam.is_finite()) stop("QELCPP: Non-finite lambda_init.");
  arma::vec theta(d + 1, arma::fill::zeros);
  if (arma::any(lam != 0.0)) {
    theta[0] = arma::dot(lam, wm.t());
    theta.tail(d) = lam % sc.t();
    double f1;
    arma::vec x1, w1;
    if (!QELeval(theta, g_G, g_ct, g_lin, f1, x1, w1) || f1 > 0.0) theta.zeros();
  }

  // Damped Newton in (eta, lambda) -- the heart of QEL
  Rcpp::InternalFunction objFunInternal(&wQELtheta);
  Rcpp::Function objFun((SEXP)objFunInternal);
  List opt = dampedNewtonCPP(objFun, NumericVector(theta.begin(), theta.end()), thresh,
                             itermax, verbose, alpha, beta, backeps,
                             grad_tol, step_tol, f_tol, stallmax);

  NumericVector par = opt["par"];
  const int it = opt["counts"];
  int exitcode = opt["convergence"];
  theta = arma::vec(par.begin(), d + 1, /*copy_aux_mem =*/ true);

  // The relative-change stopping rules of the optimiser can stop before the constraints hold
  // when the statistic is very large; a few undamped Newton steps restore them.
  double fn;
  arma::vec x, w2;
  bool valid = QELeval(theta, g_G, g_ct, g_lin, fn, x, w2);
  auto relres = [&](const arma::vec& xx) {
    arma::vec p = g_ct % xx / N;
    const double sp = std::max(1.0, arma::accu(arma::abs(p)));
    const double r0 = std::abs(arma::accu(p) - 1.0) / sp;
    const double r1 = arma::abs(Z.t() * p).max() / (sp * arma::abs(Z).max());  // Moments about mu
    return std::max(r0, r1);
  };
  if (valid) {
    for (int k = 0; k < 3 && relres(x) > 1e-10; ++k) {
      arma::vec g = g_lin - g_G.t() * (g_ct % x);
      arma::mat h = g_G.t() * (g_G.each_col() % (g_ct % w2));
      arma::vec step;
      if (!arma::solve(step, h, -g, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) break;
      double fn1;
      arma::vec x1, w1;
      if (!QELeval(theta + step, g_G, g_ct, g_lin, fn1, x1, w1) || relres(x1) >= relres(x)) break;
      theta += step; fn = fn1; x = x1; w2 = w1;
    }
  }

  // Back to the original multipliers
  arma::vec lambda = theta.tail(d) / sc.t();
  const double eta = theta[0] - arma::dot(lambda, wm.t());

  double logelr = R_NegInf;
  double gradnorm = NA_REAL;
  arma::vec p;

  if (valid) {
    p = g_ct % x / N;
    arma::vec m = arma::join_vert(arma::vec{arma::accu(p) - 1.0}, Z.t() * p);
    gradnorm = arma::norm(m, 2);

    // Check the final residuals, allowing for floating-point error
    if (exitcode == 0 && relres(x) > std::sqrt(std::numeric_limits<double>::epsilon())) {
      exitcode = 3;
      if (verbose) warning("QELCPP: Optimiser stopped before satisfying the constraints.");
    }

    if (exitcode == 0) {
      logelr = fn;
      if (!std::isfinite(logelr)) {
        logelr = R_NegInf;
        exitcode = 3;
      }
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Implied probabilities if asked for (they may be negative)
  Rcpp::RObject wts = R_NilValue;
  if (return_weights) {
    if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // Directional derivatives of the profiled log-ELR along the ray towards mu.
  // First (envelope theorem): d logelr / d mu = S0 lambda, S0 = sum ct_i x_i = N, as in EL.
  // Second: with omega_i = ct_i / phi''(x_i), S1 = sum omega_i, T1 = sum omega_i Z_i,
  // T2 = sum omega_i Z_i Z_i', the Hessian of F in (eta, lambda) is H = [S1, T1'; T1, T2], and
  // the implicit-function theorem gives d(eta, lambda)/dmu v = -H^{-1} (-S1 lamv; S0 v - lamv T1).
  Rcpp::RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL, second = NA_REAL;

    if (exitcode == 0) {
      if (arma::norm(v, 2) == 0.0) {
        first = second = 0.0;
      } else {
        arma::vec wd2 = g_ct % w2;
        const double S0 = arma::dot(g_ct, x);
        const double S1 = arma::accu(wd2);
        arma::vec T1 = Z.t() * wd2;
        arma::mat T2 = Z.t() * (Z.each_col() % wd2);
        const double lamv = arma::dot(lambda, v);
        first = S0 * lamv;

        arma::mat H(d + 1, d + 1);
        H(0, 0) = S1;
        H.submat(1, 0, d, 0) = T1;
        H.submat(0, 1, 0, d) = T1.t();
        H.submat(1, 1, d, d) = T2;
        arma::vec Cv = arma::join_vert(arma::vec{-S1 * lamv}, S0 * v - lamv * T1);
        arma::vec dth;
        if (arma::solve(dth, H, Cv, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
          second = -S0 * arma::dot(v, dth.tail(d));
        else if (verbose)
          warning("QELCPP: Could not compute the second directional derivative.");
      }
    }

    derivs = NumericVector::create(first, second);
  }

  return List::create(
    _["logelr"] = logelr, _["lam"] = NumericVector(lambda.begin(), lambda.end()),
    _["eta"] = eta, _["wts"] = wts,
    _["deriv"] = derivs,
    _["exitcode"] = exitcode, _["iter"] = it,
    _["ndec"] = opt["ndec"], _["gradnorm"] = gradnorm
  );
}
