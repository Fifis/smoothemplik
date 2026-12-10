#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// Forward declarations in other functions
SEXP logTaylorCPP(const NumericVector& x, NumericVector lower, NumericVector upper,
                  IntegerVector der, int order);

List dampedNewtonCPP(Function fn, NumericVector par, double thresh, int itermax,
                     bool verbose, double alpha, double beta, double backeps,
                     double grad_tol, double step_tol, double f_tol, int stallmax);

// Taylor-expanded log-likelihood and its derivatives
List wEL(const arma::vec& lambda,
         const arma::mat& Z,         // n*d centred data
         const arma::vec& ct,        // n weights
         const double shift,
         const NumericVector& lower,  // n
         const NumericVector& upper,  // n
         const int taylorOrd) {
  IntegerVector ders = IntegerVector::create(0, 1, 2);
  arma::vec s = 1.0 + Z * lambda + shift;
  NumericVector sR(s.begin(), s.end());

  NumericMatrix LT = as<NumericMatrix>(logTaylorCPP(sR, lower, upper, ders, taylorOrd));
  const arma::mat LTm( LT.begin(), LT.nrow(), LT.ncol(), /*copy_aux_mem*/ false );
  arma::vec v0 = -LTm.col(0);  // Negative (possibly extrapolated) logarithm
  arma::vec v1 = -LTm.col(1);  // -1/(1+l'Z) or its first derivative
  arma::vec v2 = -LTm.col(2);  //  1/(1+l'Z)^2 or its second derivative

  double fn     = dot(ct, v0);                  // objective
  arma::vec g   = Z.t() * (ct % v1);            // gradient
  arma::mat h   = Z.t() * (Z.each_col() % (ct % v2));   // Hessian

  NumericVector gR(g.begin(), g.end());
  NumericMatrix hR(h.n_rows, h.n_cols);
  std::copy(h.begin(), h.end(), hR.begin());

  return List::create(_["fn"] = fn, _["gradient"] = gR, _["Hessian"]  = hR);
}


// Shared storage of file-wide static variables because the optimiser still expects
// a function of one argument (parameter vector)
static arma::mat      g_Z;
static arma::vec      g_ct;
static double         g_shift;
static NumericVector  g_lower;
static NumericVector  g_upper;
static int            g_order;

// Wrapper for the optimiser
static SEXP wELlambda(SEXP lambdaSEXP) {
  NumericVector lamR(lambdaSEXP);
  arma::vec lambda(lamR.begin(), lamR.size(), false);
  return wEL(lambda, g_Z, g_ct, g_shift, g_lower, g_upper, g_order);
}

// [[Rcpp::export]]
List ELCPP(NumericMatrix z, NumericVector ct, NumericVector mu, double shift,
           NumericVector lambda_init, bool return_weights, NumericVector lower, NumericVector upper,
           int order, bool deriv = false,
           double thresh = 1e-16, int itermax = 100, bool verbose = false,
           double alpha = 0.3, double beta = 0.8, double backeps = 0.0,
           double grad_tol = 1e-12, double step_tol = 1e-12,
           double f_tol = 1e-14, int stallmax = 5) {
  const int n = z.nrow();
  const int d = z.ncol();

  // Defensive dimension checks before accessing R memory
  if (n == 0 || d == 0) stop("ELCPP: z must not be empty.");
  if (ct.size() != n) stop("ELCPP: The length of ct must match the number of rows in z.");
  if (mu.size() != d) stop("ELCPP: The length of mu must match the number of columns in z.");
  if (lambda_init.size() != d) stop("ELCPP: The length of lambda_init must match the number of columns in z.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0)
    stop("ELCPP: Invalid iteration limit or gradient tolerance.");

  // Converting to Armadillo objects
  g_Z = arma::mat(z.begin(), n, d, /*copy_aux_mem =*/ true);
  g_ct = arma::vec(ct.begin(), n, /*copy_aux_mem =*/ true);
  g_shift = shift;
  const double N = arma::accu(g_ct);

  if (!g_ct.is_finite() || arma::any(g_ct <= 0.0))
    stop("ELCPP: Only finite, strictly positive weights are expected.");
  if (!std::isfinite(N) || N <= 0.0)
    stop("ELCPP: Total weight must be finite and positive.");

  // Centre by the hypothesised mean
  arma::rowvec muA(mu.begin(), d, /*copy_aux_mem =*/ true);
  g_Z.each_row() -= muA;

  // Direction of the ray: v = (mu - wm) / ||mu - wm||
  arma::vec v(d, arma::fill::zeros);
  if (deriv) {
    v = -g_Z.t() * (g_ct / N);
    const double nn = arma::norm(v, 2);
    if (nn > 0.0) v /= nn;
  }

  // Taylor expansion cut-offs -- already processed in R;
  g_lower = lower;
  g_upper = upper;
  g_order = order;  // >= 2 or NA

  // Rcpp::Rcout << "Set the main variables" << std::endl;

  // Decide the starting lambda
  arma::vec lam(lambda_init.begin(), d, /*copy_aux_mem =*/ true);

  if (arma::any(lam != 0.0)) {
    IntegerVector der0 = IntegerVector::create(0);
    NumericVector one_l0(n, 1.0 + g_shift);  // Objective at lambda = 0
    arma::vec one_lambdaZ = 1.0 + g_Z * lam + g_shift;  // Objective at the user-supplied lambda
    NumericVector one_lz(one_lambdaZ.begin(), one_lambdaZ.end());

    NumericVector lt0 = as<NumericVector>(logTaylorCPP(one_l0, g_lower, g_upper, der0, g_order));
    NumericVector lt1 = as<NumericVector>(logTaylorCPP(one_lz, g_lower, g_upper, der0, g_order));
    const double f0 = -arma::dot(g_ct, arma::vec(lt0.begin(), n, false));
    const double f1 = -arma::dot(g_ct, arma::vec(lt1.begin(), n, false));

    if (!std::isfinite(f1) || (std::isfinite(f0) && f0 < f1)) lam.zeros();
  }

  // Rcpp::Rcout << "Chose lambda" << std::endl;

  // Damped Newton in lambda -- THE HEART OF EL
  Rcpp::InternalFunction objFunInternal(&wELlambda);
  Rcpp::Function objFun( (SEXP)objFunInternal );
  List opt = dampedNewtonCPP(objFun, NumericVector(lam.begin(), lam.end()), thresh,
                             itermax, verbose, alpha, beta, backeps,
                             grad_tol, step_tol, f_tol, stallmax);

  // Rcpp::Rcout << "Found lambda" << std::endl;

  double logelr = opt["value"];
  NumericVector par = opt["par"];  // This stays a NumericVector
  int it  = opt["counts"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem=*/ false);  // Reference without copy

  // Probabilities if asked for
  // Implied probabilities and directional derivatives
  Rcpp::RObject wts = R_NilValue;
  Rcpp::RObject derivs = R_NilValue;

  if (return_weights || deriv) {
    arma::vec u = 1.0 + g_Z * lambda + g_shift;
    NumericVector uR(u.begin(), u.end());

    IntegerVector ders = deriv ?
    IntegerVector::create(1, 2) :
      IntegerVector::create(1);

    // The result is a matrix when two derivative orders are requested,
    // and a vector when only one derivative order is requested
    arma::vec dl1, dl2;
    if (deriv) {
      NumericMatrix LT = as<NumericMatrix>(logTaylorCPP(uR, g_lower, g_upper, ders, g_order));
      arma::mat LTm(LT.begin(), n, 2, /*copy_aux_mem =*/ false);
      dl1 = LTm.col(0);
      dl2 = LTm.col(1);
    } else {
      NumericVector LT = as<NumericVector>(logTaylorCPP(uR, g_lower, g_upper, ders, g_order));
      dl1 = arma::vec(LT.begin(), n, /*copy_aux_mem =*/ true);
    }

    // Implied probabilities
    if (return_weights) {
      arma::vec wtsA = (g_ct / N) % dl1;
      wts = NumericVector(wtsA.begin(), wtsA.end());
    }

    // Directional derivatives of the profiled log-ELR
    if (deriv) {
      const double S0 = arma::dot(g_ct, dl1);
      arma::vec wd2 = -(g_ct % dl2);

      const double S1 = arma::accu(wd2);
      arma::vec T1 = g_Z.t() * wd2;
      arma::mat T2 = g_Z.t() * (g_Z.each_col() % wd2);

      const double lamv = arma::dot(lambda, v);
      arma::vec wv = S0 * v - lamv * T1;

      // Solve the linear system rather than inverting T2
      arma::vec T2wv;
      bool ok = arma::solve(T2wv, T2, wv, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);
      if (!ok) T2wv = arma::pinv(T2) * wv;

      const double first = S0 * lamv;
      const double second = lamv * lamv * S1 - arma::dot(wv, T2wv);

      derivs = NumericVector::create(first, second);
    }
  }


  // Final sanity check: if the convex-hull condition is violated, the procedure will never converge
  const int exitcode = opt["convergence"];
  if (exitcode != 0 || !std::isfinite(logelr)) logelr = R_NegInf;

  return List::create(
    _["logelr"] = logelr, _["lam"] = par, _["wts"] = wts,
    _["deriv"] = derivs,
    _["exitcode"] = exitcode, _["iter"] = it,
    _["ndec"] = opt["ndec"], _["gradnorm"]  = opt["gradnorm"]
  );
}
