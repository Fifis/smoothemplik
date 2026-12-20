#include "momentChecksDeclarations.cpp"
#include <cmath>
#include <limits>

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
    // Work relative to an observation so a distant target cannot erase
    // variation when computing the covariance of the sample.
    const arma::rowvec anchor = z.row(0);
    const arma::mat centred = z.each_row() - anchor;
    const arma::vec target = mu - anchor.t();
    const arma::vec m = centred.t() * ct - target;
    const arma::vec mv = centred.t() * vt;
    const arma::mat zcv = centred.each_row() - mv.t();
    arma::mat Omega = zcv.t() * (zcv.each_col() % vt);

    arma::vec sol;
    bool solver_ok = arma::solve(sol, Omega, m,  // Boolean-returning overload
                                 arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);

    if (solver_ok && sol.is_finite()) {
      lam = -sol;

      // Implied weights
      arma::vec zlam = zcv * lam;
      arma::vec wvec = ct + vt % zlam;

      // Check the signed weights in comparable moment units. Report the
      // residual in the original units alongside the fitted multiplier.
      const arma::vec units = moments::columnUnits(centred.each_row() - target.t());
      const arma::mat scaled = centred.each_row() / units.t();
      f_root = arma::norm(centred.t() * wvec - target, "inf");
      const double tolerance = std::sqrt(std::numeric_limits<double>::epsilon());
      const double residual = arma::norm(scaled.t() * wvec - target / units, "inf");
      const double score = -0.5 * arma::dot(vt, arma::square(zlam));
      if (std::isfinite(score) && std::isfinite(f_root) && residual <= tolerance &&
          moments::massError(wvec, moments::Sign::signed_weights) <= tolerance) {
        exitcode = 0;
        logelr = score;
      } else {
        exitcode = 3;
      }

      if (return_weights)
        wts = NumericVector(wvec.begin(), wvec.end());
    }
  }

  const char* msgs[] = {
    "successful solution of the Euclidean likelihood equations",
    "more than ncol(z) observations with positive variance weights are needed",
    "could not solve the linear system (quasi-collinear moment functions)",
    "could not verify the signed weights, moment constraints, and score"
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
