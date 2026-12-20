#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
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

namespace {

// For the ordinary logarithm, the unnormalised dual masses themselves must be probabilities.
// Check the mass and moments, in units comparable across columns, before accepting the objective.
double elPrimalError(const arma::mat& Z, const arma::vec& w, const arma::vec& u, arma::vec& p) {
  p = w / u;
  if (!u.is_finite() || arma::any(u <= 0.0) || !p.is_finite() || arma::any(p <= 0.0))
    return std::numeric_limits<double>::infinity();
  return std::max(std::abs(arma::accu(p) - 1.0), arma::norm(Z.t() * p, "inf"));
}

// An objective-based stopping rule can lose the normal direction of a narrow hull face.
// Polish such fits using the unsquared, weighted design and improvements in the primal residual.
void elRefine(const arma::mat& Z, const arma::vec& w, arma::vec& lambda, arma::vec& u,
              arma::vec& p, double& error, double tolerance, int& iter, int itermax) {
  const arma::vec roots = arma::sqrt(w);
  for (int end = std::min(iter + 24, itermax); iter < end && error > tolerance; ++iter) {
    if (!u.is_finite() || arma::any(u <= 0.0)) break;
    const arma::mat design = Z.each_col() % (roots / u);
    arma::vec step;
    if (!design.is_finite() || !arma::solve(step, design, roots, arma::solve_opts::fast + arma::solve_opts::no_approx)) {
      arma::mat inverse;
      if (!design.is_finite() || !arma::pinv(inverse, design)) break;
      step = inverse * roots;
    }

    bool improved = false;
    for (double fraction = 1.0; fraction >= std::ldexp(1.0, -20); fraction *= 0.5) {
      const arma::vec trial = lambda + fraction * step;
      if (arma::all(trial == lambda)) break;
      const arma::vec trial_u = 1.0 + Z * trial;
      arma::vec trial_p;
      const double trial_error = elPrimalError(Z, w, trial_u, trial_p);
      if (trial_error >= error) continue;
      lambda = trial;
      u = trial_u;
      p = trial_p;
      error = trial_error;
      improved = true;
      break;
    }
    if (!improved) break;
  }
}

// TwoSum recovers the rounding error of a representable addition. Together with
// the fused product residual it lets us check signs on the original observations.
long double elAddError(long double a, long double b, long double sum) {
  const long double tail = sum - a;
  return (a - (sum - tail)) + (b - tail);
}

bool elVerifyPlane(const NumericMatrix& z, const NumericVector& mu, const std::vector<long double>& normal) {
  const int d = z.ncol();
  const long double eps = std::numeric_limits<long double>::epsilon();
  const long double safe_product = std::numeric_limits<long double>::min() / eps;
  bool positive = false, negative = false;
  for (int i = 0; i < z.nrow(); ++i) {
    long double projection = 0.0L, error = 0.0L;
    for (int j = 0; j < d; ++j) {
      if (normal[j] == 0.0L) continue;
      const long double x = z(i, j), target = mu[j], difference = x - target;
      if (difference == 0.0L) continue;
      const long double term = normal[j] * difference;
      if (!std::isfinite(term) || std::abs(term) < safe_product) return false;
      const long double next = projection + term;
      const long double centre_error = elAddError(x, -target, difference);
      const long double centre_product = centre_error * normal[j];
      if (centre_error != 0.0L && std::abs(centre_product) < safe_product) return false;
      error += std::abs(centre_product) +
        std::abs(std::fma(normal[j], difference, -term)) + std::abs(elAddError(projection, term, next));
      projection = next;
    }
    // Round the accumulated error outwards. A computed zero only counts when
    // every term and addition in this projection was exact.
    error *= 1.0L + 8.0L * eps * (d + 1.0L);
    if (!std::isfinite(projection) || !std::isfinite(error)) return false;
    if (projection > error) positive = true;
    else if (projection < -error) negative = true;
    else if (projection != 0.0L || error != 0.0L) return false;
    if (positive && negative) return false;
  }
  // An all-zero projection is an affine restriction and leaves relative interiors intact.
  return positive || negative;
}

bool elSeparate(const NumericMatrix& z, const NumericVector& mu, const arma::mat& Z,
                const arma::vec& units, const arma::vec& lambda) {
  const arma::uword d = Z.n_cols;
  auto verify = [&](const arma::vec& direction) {
    const double scale = arma::norm(direction, "inf");
    if (!std::isfinite(scale) || scale == 0.0) return false;
    const arma::vec projection = Z * (direction / scale);
    const double rounding = 64.0 * std::numeric_limits<double>::epsilon() * d;
    if (projection.min() < -rounding && projection.max() > rounding) return false;
    int exponent;
    std::frexp(scale, &exponent);
    std::vector<long double> normal(d);
    for (arma::uword j = 0; j < d; ++j) normal[j] = std::ldexp(static_cast<long double>(direction[j]), 1 - exponent) / units[j];
    return elVerifyPlane(z, mu, normal);
  };

  if (d == 2) {
    // A separating half-plane leaves a gap of at least pi between consecutive
    // rays. Try the orthogonal to each end of the largest gap, even at a face.
    std::vector<std::pair<double, int>> angles;
    angles.reserve(Z.n_rows);
    for (int i = 0; i < z.nrow(); ++i)
      if (Z(i, 0) != 0.0 || Z(i, 1) != 0.0) angles.emplace_back(std::atan2(Z(i, 1), Z(i, 0)), i);
    if (angles.empty()) return false;
    std::sort(angles.begin(), angles.end());
    std::size_t start = angles.size() - 1;
    double gap = angles.front().first - angles.back().first + 2.0 * std::acos(-1.0);
    for (std::size_t i = 0; i + 1 < angles.size(); ++i) {
      if (angles[i + 1].first - angles[i].first <= gap) continue;
      gap = angles[i + 1].first - angles[i].first;
      start = i;
    }
    for (std::size_t j : {start, (start + 1) % angles.size()}) {
      const int i = angles[j].second;
      if (elVerifyPlane(z, mu, {static_cast<long double>(z(i, 1)) - mu[1], static_cast<long double>(mu[0]) - z(i, 0)}))
        return true;
    }
  }

  // The mean and the fitted multiplier suggest normals. When neither suffices,
  // search independently for the closest point of the hull to the target by
  // moving mass between vertices. Only a verified plane can certify failure.
  const arma::vec mean = arma::mean(Z, 0).t();
  if (verify(mean) || verify(lambda)) return true;
  if (d <= 2) return false;

  // An approximate normal can miss an exact face. Use it to order candidate
  // vertices, then reconstruct a candidate normal from the face differences.
  auto facet = [&](const arma::vec& hint) {
    const double scale = arma::norm(hint, "inf");
    if (!std::isfinite(scale) || scale == 0.0) return false;
    arma::vec projection = Z * (hint / scale);
    if (projection.max() < -projection.min()) projection = -projection;
    const arma::uvec nearest = arma::sort_index(projection);
    const arma::uword pivot = arma::index_max(arma::abs(hint));
    const arma::uvec columns = arma::find(arma::regspace<arma::uvec>(0, d - 1) != pivot);
    arma::mat face(d - 1, d), basis(d - 1, d - 1);
    arma::uword used = 0;
    for (arma::uword i = 1; i < nearest.n_elem && used < d - 1; ++i) {
      arma::rowvec difference(d);
      for (arma::uword j = 0; j < d; ++j)
        difference[j] = (static_cast<long double>(z(nearest[i], j)) - z(nearest[0], j)) / units[j];
      arma::vec direction = difference.elem(columns);
      if (used > 0) direction -= basis.cols(0, used - 1) * (basis.cols(0, used - 1).t() * direction);
      const double length = arma::norm(direction, 2);
      if (length <= 64.0 * std::numeric_limits<double>::epsilon() * d * arma::norm(difference, 2)) continue;
      face.row(used) = difference;
      basis.col(used++) = direction / length;
    }
    if (used != d - 1) return false;
    arma::vec components, normal(d);
    if (!arma::solve(components, face.cols(columns), -face.col(pivot), arma::solve_opts::fast + arma::solve_opts::no_approx))
      return false;
    normal.elem(columns) = components;
    normal[pivot] = 1.0;
    return verify(normal);
  };
  if (facet(lambda) || facet(mean)) return true;

  arma::vec mass(Z.n_rows, arma::fill::zeros);
  const arma::vec norms = arma::sum(arma::square(Z), 1);
  mass[norms.index_min()] = 1.0;
  for (int i = 0; i < 96; ++i) {
    const arma::vec closest = Z.t() * mass;
    if (verify(closest)) return true;
    const arma::vec projection = Z * closest;
    const arma::uword toward = projection.index_min();
    const arma::uvec active = arma::find(mass > 0.0);
    const arma::vec active_projection = projection.elem(active);
    const arma::uword away = active[active_projection.index_max()];
    const double gain = projection[away] - projection[toward];
    if (gain <= 0.0) break;
    const double step = std::min(mass[away], gain / arma::accu(arma::square(Z.row(away) - Z.row(toward))));
    if (!(step > 0.0)) break;
    mass[away] -= step;
    mass[toward] += step;
  }
  return false;
}

} // namespace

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

  const bool ordinary = shift == 0.0 && order == NA_INTEGER && g_Z.is_finite();
  const double eps = std::numeric_limits<double>::epsilon();
  const double primal_tol = std::sqrt(eps);
  arma::vec units(d, arma::fill::ones), singular;
  arma::mat scaled, rotation, to_original;
  arma::uword rank = d;
  if (ordinary) {
    const arma::rowvec lower_moment = arma::min(g_Z, 0), upper_moment = arma::max(g_Z, 0);
    const arma::uvec face = arma::find((lower_moment >= 0.0 && upper_moment > 0.0) ||
                                      (upper_moment <= 0.0 && lower_moment < 0.0));
    if (!face.is_empty()) {
      if (verbose) warning("EL1: A coordinate plane rules out strictly positive probabilities on the eligible support.");
      return List::create(_["logelr"] = R_NegInf, _["lam"] = NumericVector(d, NA_REAL),
                          _["wts"] = return_weights ? RObject(NumericVector(n)) : RObject(R_NilValue),
                          _["deriv"] = deriv ? RObject(NumericVector(2, NA_REAL)) : RObject(R_NilValue),
                          _["exitcode"] = 5, _["iter"] = 0, _["ndec"] = NA_REAL, _["gradnorm"] = NA_REAL);
    }

    // Power-of-two scaling preserves the centred values. Only factor a poorly
    // conditioned design, so cancellations between moments cannot hide a residual.
    for (int j = 0; j < d; ++j) {
      int exponent;
      if (std::frexp(std::max(-lower_moment[j], upper_moment[j]), &exponent) != 0.0) units[j] = std::ldexp(1.0, exponent - 1);
    }
    g_Z.each_row() /= units.t();
    scaled = g_Z;
    if (d > 1 && arma::rcond(scaled.t() * scaled) < primal_tol) {
      arma::mat left, right;
      if (arma::svd_econ(left, singular, right, scaled)) {
        rank = arma::accu(singular > std::max(n, d) * eps * singular[0]);
        if (rank > 0) {
          singular = singular.head(rank).eval() / std::sqrt(static_cast<double>(n));
          rotation = right.cols(0, rank - 1);
          to_original = rotation.each_row() / singular.t();
          g_Z = left.cols(0, rank - 1) * std::sqrt(static_cast<double>(n));
        }
      }
    }
  }

  // Direction of the ray: v = (mu - wm) / ||mu - wm||
  arma::vec v(g_Z.n_cols, arma::fill::zeros);
  if (deriv) {
    const arma::vec w = g_ct / N;
    arma::vec original_ray = (ordinary ? scaled : g_Z).t() * w;
    if (ordinary) original_ray %= units;
    const double nn = arma::norm(original_ray, 2);
    if (nn > 0.0) v = -(g_Z.t() * w) / nn;
  }

  // Taylor expansion cut-offs -- already processed in R;
  g_lower = lower;
  g_upper = upper;
  g_order = order;  // >= 2 or NA

  // Rcpp::Rcout << "Set the main variables" << std::endl;

  // Decide the starting lambda
  arma::vec lam(lambda_init.begin(), d, /*copy_aux_mem =*/ true);
  if (ordinary) {
    lam %= units;
    if (!rotation.is_empty()) lam = singular % (rotation.t() * lam);
    if (!lam.is_finite()) lam.zeros();
  }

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
  NumericVector par = opt["par"];
  int it = opt["counts"], exitcode = opt["convergence"];
  double gradnorm = opt["gradnorm"];
  arma::vec lambda(par.begin(), par.size(), /*copy_aux_mem=*/ true);

  // Certify ordinary EL even when the caller requests only the score.
  Rcpp::RObject wts = R_NilValue;
  Rcpp::RObject derivs = R_NilValue;
  arma::vec u, p;
  if (ordinary) {
    const arma::vec w = g_ct / N;
    u = 1.0 + g_Z * lambda;
    double error = elPrimalError(g_Z, w, u, p);
    arma::vec scaled_lambda = to_original.is_empty() ? lambda : to_original * lambda;
    bool separated = false;
    if (exitcode != 0 || error > primal_tol || p.min() < primal_tol || rank < static_cast<arma::uword>(d))
      separated = elSeparate(z, mu, scaled, units, scaled_lambda);

    if (!separated && exitcode == 0) {
      // Respect the total iteration budget. A loose optimiser tolerance cannot
      // waive the absolute probability-mass and scaled-moment checks.
      elRefine(g_Z, w, lambda, u, p, error, std::min(primal_tol, std::max(64.0 * eps, grad_tol)), it, itermax);
      scaled_lambda = to_original.is_empty() ? lambda : to_original * lambda;
      const double residual = arma::norm(scaled.t() * p, "inf");
      if (error <= primal_tol && residual <= primal_tol) {
        const double resolution = std::max(64.0 * eps, 8.0 * std::max(error, residual));
        const arma::uvec visible = arma::find(p > resolution);
        if (visible.n_elem < p.n_elem) {
          // A fit supported numerically by a lower-dimensional subset is ambiguous
          // unless a plane has been certified. Do not equate rank loss to infeasibility.
          const double rank_tol = std::max(n, d) * eps * arma::norm(g_Z, "fro");
          if (arma::rank(g_Z.rows(visible), rank_tol) < arma::rank(g_Z, rank_tol)) exitcode = 3;
        }
      } else {
        exitcode = 3;
      }
      logelr = -arma::dot(g_ct, arma::log(u));
      gradnorm = arma::norm((scaled.t() * p) % units, 2) * N;
    }

    const arma::vec original_lambda = scaled_lambda / units;
    par = NumericVector(original_lambda.begin(), original_lambda.end());
    if (separated) {
      exitcode = 5;
      par = NumericVector(d, NA_REAL);
      p.zeros();
      if (verbose) warning("EL1: A separating plane rules out strictly positive probabilities on the eligible support.");
    } else if (exitcode == 0 && (!original_lambda.is_finite() || !std::isfinite(logelr))) {
      exitcode = 3;
    }
    if (verbose && exitcode == 3) warning("EL1: Could not verify the probability mass and moment constraints.");
    if (return_weights) wts = NumericVector(p.begin(), p.end());
    if (deriv && exitcode != 0) derivs = NumericVector(2, NA_REAL);
  }

  // The shifted and Taylor-log objectives retain their own implied-weight
  // conventions. For ordinary EL, derivatives require a certified fit.
  if ((!ordinary && (return_weights || deriv)) || (ordinary && deriv && exitcode == 0)) {
    if (!ordinary) u = 1.0 + g_Z * lambda + g_shift;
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
    if (return_weights && !ordinary) {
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


  if (exitcode != 0 || !std::isfinite(logelr)) logelr = R_NegInf;

  return List::create(
    _["logelr"] = logelr, _["lam"] = par, _["wts"] = wts,
    _["deriv"] = derivs,
    _["exitcode"] = exitcode, _["iter"] = it,
    _["ndec"] = opt["ndec"], _["gradnorm"] = gradnorm
  );
}
