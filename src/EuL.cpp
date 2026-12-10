#include <RcppArmadillo.h>

using namespace Rcpp;

// Weighted Euclidean likelihood: the C++ implementation is ~4 times faster than the R one

#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;

// Weighted Euclidean likelihood with analytical solution.
// ct and vt have already been processed and normalised in R.
// All variance weights must be strictly positive.

// [[Rcpp::export]]
List EuLCPP(const arma::mat& z, const arma::vec& mu,
            const arma::vec& ct, const arma::vec& vt,
            const bool return_weights = false,
            const bool verbose = false) {
  const arma::uword n = z.n_rows;
  const arma::uword k = z.n_cols;

  // Defensive dimension checks
  if (n == 0 || k == 0)
    stop("EuLCPP: z must not be empty.");
  if (mu.n_elem != k)
    stop("EuLCPP: The length of mu must match the number of columns in z.");
  if (ct.n_elem != n || vt.n_elem != n)
    stop("EuLCPP: The lengths of ct and vt must match the number of rows in z.");

  // Centre by the hypothesised mean
  arma::mat zz = z.each_row() - mu.t();

  // Default output in case of failure
  double logelr = R_NegInf;
  arma::vec lam(k, arma::fill::value(arma::datum::inf));

  Rcpp::RObject wts = R_NilValue;
  if (return_weights) wts = NumericVector(n, NA_REAL);

  double f_root = NA_REAL;
  int exitcode = 2;

  // Heart of EuL: compute lambda and the Euclidean discrepancy
  if (n <= k) {
    exitcode = 1;
  } else {
    arma::vec m = zz.t() * ct;    // Count-weighted mean
    arma::vec mv = zz.t() * vt;   // Variance-weighted mean

    // Weighted covariance matrix
    arma::mat zcv = zz.each_row() - mv.t();
    arma::mat Omega = zcv.t() * (zcv.each_col() % vt);

    arma::vec sol;
    bool solver_ok = arma::solve(sol, Omega, m,  // Boolean-returning overload
                                 arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);

    if (solver_ok && sol.is_finite()) {
      lam = -sol;

      // Implied weights
      arma::vec zlam = zcv * lam;
      arma::vec wvec = ct + vt % zlam;

      // Negative weighted Euclidean discrepancy
      logelr = -0.5 * arma::dot(vt, arma::square(zlam));

      // Moment residual
      f_root = arma::abs(zz.t() * wvec).max();

      if (return_weights)
        wts = NumericVector(wvec.begin(), wvec.end());

      exitcode = 0;
    }
  }

  const char* msgs[] = {
    "successful solution of the Euclidean likelihood equations",
    "more than ncol(z) observations with positive variance weights are needed",
    "could not solve the linear system (quasi-collinear moment functions)"
  };

  if (verbose && exitcode > 0) warning("%s", msgs[exitcode]);

  return List::create(
    _["logelr"] = logelr,
    _["lam"] = NumericVector(lam.begin(), lam.end()),
    _["wts"] = wts,
    _["iter"] = 1L,
    _["bracket"] = NumericVector::create(R_NegInf, R_PosInf),
    _["f.root"] = f_root,
    _["exitcode"] = exitcode,
    _["message"] = msgs[exitcode]
  );
}
