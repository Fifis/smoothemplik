#include "momentChecksDeclarations.cpp"
#include <algorithm>
#include <cmath>
#include <limits>
using namespace Rcpp;
using namespace arma;

// Forward declarations in other functions
SEXP logTaylorCPP(const NumericVector& x, NumericVector lower, NumericVector upper,
                  IntegerVector der, int order);

List dampedNewtonCPP(Function fn, NumericVector par, double thresh, int itermax,
                     bool verbose, double alpha, double beta, double backeps,
                     double grad_tol, double step_tol, double f_tol, int stallmax);

double qelDeviation(double u);  // Shared quartic inverse in QEL.cpp.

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
  if (!u.is_finite() || arma::any(u <= 0.0))
    return std::numeric_limits<double>::infinity();
  return std::max(moments::massError(p, moments::Sign::positive), arma::norm(Z.t() * p, "inf"));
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

// Minimise eta + sum(q * max_{L <= r <= U}(-X * theta * r - h(r))).
// The intercept enforces total mass. Only ratios between their bounds contribute
// curvature, and the same two calibration equations apply to every discrepancy.
struct BoundedGEL {
  const arma::mat& X;
  const arma::vec &q, &v, &lower, &upper;
  const double gamma;
  const bool quartic, euclidean;
  arma::vec low_slope, high_slope, low_loss, high_loss, low_mass, high_mass;

  // Evaluate (r^power - 1)/power from log(r), including its limit at power zero.
  static double powerDifference(double log_r, double power) {
    const double exponent = power * log_r;
    return exponent == 0.0 ? log_r : std::expm1(exponent) / power;
  }

  double loss(double r, double log_r) const {
    const double y = r - 1.0;
    if (quartic) return y * y * (0.5 - y / 3.0 + 0.25 * y * y);
    if (r == 0.0) return gamma > -1.0 ? 1.0 / (1.0 + gamma) : R_PosInf;
    // Expand the centred loss when subtracting its two linear terms would
    // dominate the value. Else use the quotient away from its singular limit.
    const double a = (gamma - 1.0) * y;
    if (std::abs(y) + std::abs(a) < 1e-4)
      return y * y * (0.5 + a * (1.0 / 6.0 + (a - y) * (1.0 / 24.0 + (a - 2.0 * y) / 120.0)));
    if (gamma < -0.5) return (powerDifference(log_r, gamma + 1.0) - y) / gamma;
    return (r * powerDifference(log_r, gamma) - y) / (1.0 + gamma);
  }

  BoundedGEL(const arma::mat& X, const arma::vec& q, const arma::vec& v, const arma::vec& lower, const arma::vec& upper,
             double gamma, bool quartic)
    : X(X), q(q), v(v), lower(lower), upper(upper), gamma(gamma), quartic(quartic), euclidean(!v.is_empty()),
      low_slope(q.n_elem), high_slope(q.n_elem), low_loss(q.n_elem), high_loss(q.n_elem),
      low_mass(q % lower), high_mass(q % upper) {
    auto endpoint = [&](arma::uword i, double r, double& slope, double& discrepancy) {
      if (euclidean) {
        const double change = q[i] * (r - 1.0);
        slope = change / v[i];
        discrepancy = 0.5 * (slope * change);
      } else {
        const double log_r = std::log(r);
        const double y = r - 1.0;
        if (quartic) slope = y * (1.0 + y * (y - 1.0));
        else if (r == 0.0) slope = gamma > 0.0 ? -1.0 / gamma : R_NegInf;
        else if (gamma == -1.0) slope = 1.0 - 1.0 / r;
        else slope = powerDifference(log_r, gamma);
        discrepancy = q[i] * loss(r, log_r);
      }
    };
    for (arma::uword i = 0; i < q.n_elem; ++i) {
      endpoint(i, lower[i], low_slope[i], low_loss[i]);
      endpoint(i, upper[i], high_slope[i], high_loss[i]);
    }
  }

  // Compare slopes before inverting them. A saturated branch has a precomputed
  // probability and loss, including the continuous limit at a fixed zero.
  void tilt(const arma::vec& offset, arma::vec& p, arma::vec* curvature = nullptr, double* value = nullptr,
            bool* knot = nullptr) const {
    p.set_size(q.n_elem);
    if (curvature) curvature->set_size(q.n_elem);
    for (arma::uword i = 0; i < q.n_elem; ++i) {
      const double s = -offset[i];
      const bool capped = s >= high_slope[i], floored = s <= low_slope[i] || lower[i] == upper[i];
      if (knot && lower[i] != upper[i]) {
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(s));
        *knot |= std::abs(s - high_slope[i]) <= tolerance || std::abs(s - low_slope[i]) <= tolerance;
      }
      if (capped || floored) {
        p[i] = capped ? high_mass[i] : low_mass[i];
        if (curvature) (*curvature)[i] = 0.0;
        if (value) *value += s * p[i] - (capped ? high_loss[i] : low_loss[i]);
        continue;
      }
      if (euclidean) {
        const double change = v[i] * s;
        p[i] = q[i] + change;
        if (curvature) (*curvature)[i] = v[i];
        if (value) *value += s * (q[i] + 0.5 * change);
        continue;
      }

      // Special powers use elementary inverses. The general power uses log1p
      // near gamma = 0 and a fused sum when the power base nears its cutoff.
      double r, log_r = 0.0, base;
      if (quartic) {
        const double y = qelDeviation(1.0 - s);
        r = 1.0 + y;
        base = 1.0 + y * (3.0 * y - 2.0);
      } else if (gamma == -1.0 || gamma == -0.5) {
        base = 1.0 + gamma * s;
        r = 1.0 / base;
        if (gamma == -0.5) r *= r;
        if (value && gamma == -1.0)
          log_r = (std::abs(s) < 1e-4 ? std::log1p(gamma * s) : std::log(base)) / gamma;
      } else if (gamma == 0.0) {
        base = 1.0;
        r = std::exp(s);
        log_r = s;
      } else {
        const double x = gamma * s;
        base = 1.0 + x;
        if (base < 1e-8) base = std::fma(gamma, s, 1.0);
        log_r = x == 0.0 ? s : (std::abs(x) < 0.5 ? std::log1p(x) : std::log(base)) / gamma;
        r = std::exp(log_r);
      }
      p[i] = q[i] * r;
      if (curvature) (*curvature)[i] = (quartic ? q[i] : p[i]) / base;
      if (value) {
        if (quartic) *value += s * p[i] - q[i] * loss(r, log_r);
        else if (gamma == -1.0) *value += q[i] * log_r;
        else if (gamma == -0.5) *value += s * (q[i] / base);
        else if (gamma == 0.0) *value += q[i] * (std::abs(s) < 1e-4 ? std::expm1(s) : r - 1.0);
        else if ((1.0 + gamma) * log_r > 0.5) *value += (p[i] * base - q[i]) / (1.0 + gamma);
        else *value += q[i] * powerDifference(log_r, 1.0 + gamma);
      }
    }
  }

  double score(const arma::vec& p) const {
    double discrepancy = 0.0;
    for (arma::uword i = 0; i < p.n_elem; ++i) {
      if (euclidean) {
        const double change = p[i] - q[i];
        discrepancy += 0.5 * change * (change / v[i]);
      } else {
        const double r = p[i] / q[i];
        discrepancy += q[i] * loss(r, quartic ? 0.0 : std::log(r));
      }
    }
    return -discrepancy;
  }

  arma::vec gradient(const arma::vec& p) const {
    arma::vec g = -X.t() * p;
    g[0] += 1.0;
    return g;
  }

  List objective(const arma::vec& theta) const {
    arma::vec p, curvature;
    double value = theta[0];
    tilt(X * theta, p, &curvature, &value);
    return List::create(_["fn"] = value, _["gradient"] = wrap(gradient(p)),
                        _["Hessian"] = wrap(arma::mat(X.t() * (X.each_col() % curvature))));
  }
};

// Rcpp's Newton callback is synchronous. Restore the previous context on exit,
// including on an exception or a nested R call.
const BoundedGEL* boundedGELContext = nullptr;

List boundedGELNewton(const BoundedGEL& fit, const arma::vec& theta, double thresh, int itermax, bool verbose,
                     double alpha, double beta, double backeps, double grad_tol, double step_tol, double f_tol, int stallmax) {
  struct RestoreContext {
    const BoundedGEL* previous;
    ~RestoreContext() { boundedGELContext = previous; }
  } restore{boundedGELContext};
  boundedGELContext = &fit;
  Rcpp::InternalFunction objective(+[](SEXP thetaSEXP) -> SEXP {
    NumericVector par(thetaSEXP);
    return boundedGELContext->objective(arma::vec(par.begin(), par.size(), false));
  });
  return dampedNewtonCPP(Rcpp::Function((SEXP)objective), NumericVector(theta.begin(), theta.end()), thresh,
                        itermax, verbose, alpha, beta, backeps, grad_tol, step_tol, f_tol, stallmax);
}

// Polish premature objective stops with a line search on the directional gradient.
// Doubling the step can leave a region of constant curvature when many rows are clipped.
void refineBoundedGEL(const BoundedGEL& fit, arma::vec& theta, arma::vec& p, arma::vec& curvature, arma::vec& g,
                     double tolerance, int& iter, int itermax) {
  arma::vec offset = fit.X * theta;
  arma::vec trial_p;
  for (; iter < itermax && arma::norm(g, "inf") > tolerance; ++iter) {
    const arma::mat H = fit.X.t() * (fit.X.each_col() % curvature);
    arma::vec step;
    if (!H.is_finite() || !arma::solve(step, H, -g, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) {
      // Avoid squaring the condition number when a few free rows carry almost
      // all the curvature. Keep the gradient in discarded directions as well.
      arma::mat U, V;
      arma::vec singular;
      const arma::mat design = fit.X.each_col() % arma::sqrt(curvature);
      if (design.is_finite() && arma::svd_econ(U, singular, V, design) && singular[0] > 0.0) {
        const double cutoff = std::sqrt(std::numeric_limits<double>::epsilon()) * singular[0];
        const arma::vec coordinates = V.t() * g;
        const arma::vec denominators = arma::square(arma::clamp(singular, cutoff, R_PosInf));
        step = -V * (coordinates / denominators) - (g - V * coordinates);
      } else {
        step = -g;
      }
    }
    if (!step.is_finite() || arma::dot(step, g) >= 0.0) step = -g;
    const arma::vec direction = fit.X * step;
    auto slope = [&](double distance) {
      fit.tilt(offset + distance * direction, trial_p);
      return step[0] - arma::dot(direction, trial_p);
    };

    // A full Newton step usually suffices near the solution. If the moment residual
    // remains large, bracket the minimum along the chosen descent direction.
    const double error = arma::norm(g, "inf");
    double right = 1.0, left = 0.0;
    double derivative = slope(right);
    arma::vec trial_g = fit.gradient(trial_p);
    if (arma::norm(trial_g, "inf") > std::max(tolerance, 0.25 * error)) {
      for (int j = 0; derivative < 0.0 && j < 32; ++j) {
        left = right;
        right *= 2.0;
        derivative = slope(right);
      }
      if (!std::isfinite(derivative) || derivative < 0.0) break;
      for (int j = 0; j < 56; ++j) {
        const double middle = left + 0.5 * (right - left);
        if (middle == left || middle == right) break;
        if (slope(middle) < 0.0) left = middle; else right = middle;
      }
      right = left + 0.5 * (right - left);
      slope(right);
      trial_g = fit.gradient(trial_p);
    }
    // The dual decreases along the exact line search. The largest residual can
    // temporarily grow when the step changes which observations are clipped.
    const arma::vec trial = theta + right * step;
    if (!trial_g.is_finite() || !trial.is_finite() || arma::all(trial == theta)) break;
    if (arma::norm(trial - theta, "inf") <= 4.0 * std::numeric_limits<double>::epsilon() *
        std::max(1.0, arma::norm(theta, "inf")) && arma::norm(trial_g, "inf") >= 0.75 * error) break;
    theta = trial;
    offset = fit.X * theta;
    fit.tilt(offset, p, &curvature);
    g = fit.gradient(p);
  }
}

// Near a CR pole a few ulps in X * theta can move an appreciable probability.
// Invert both limits of that round-off interval, then find exact calibration
// inside the resulting probability intervals. The corrected probabilities
// satisfy the bounded KKT conditions to the same precision as the dual scores.
bool calibrateRoundedGEL(const BoundedGEL& fit, const arma::vec& theta, arma::vec& p, arma::vec& g, double tolerance) {
  const double eps = std::numeric_limits<double>::epsilon();
  const arma::vec offset = fit.X * theta;
  const arma::vec margin = (16.0 * eps) * (1.0 + arma::abs(fit.X) * arma::abs(theta));
  arma::vec lo, hi;
  fit.tilt(offset + margin, lo);
  fit.tilt(offset - margin, hi);
  if (!lo.is_finite() || !hi.is_finite() || arma::any(lo > hi) ||
      arma::accu(lo) > 1.0 + tolerance || arma::accu(hi) < 1.0 - tolerance) return false;

  const arma::vec width = hi - lo;
  const double largest = width.max();
  if (largest == 0.0) return false;
  arma::vec centre = arma::max(p, hi * eps);
  centre.elem(arma::find(hi == 0.0)) = fit.q.elem(arma::find(hi == 0.0));
  arma::vec variance = width / largest;
  variance.elem(arma::find(variance == 0.0)).ones();  // Fixed rows contribute no curvature.
  const arma::vec lower = lo / centre, upper = hi / centre;
  const BoundedGEL projection(fit.X, centre, variance, lower, upper, 1.0, false);
  arma::vec par(fit.X.n_cols, arma::fill::zeros), corrected, curvature;
  projection.tilt(fit.X * par, corrected, &curvature);
  arma::vec residual = fit.gradient(corrected);
  int iter = 0;
  refineBoundedGEL(projection, par, corrected, curvature, residual, tolerance, iter, 24);
  if (!residual.is_finite() || arma::norm(residual, "inf") > tolerance ||
      arma::any(corrected < (1.0 - 64.0 * eps) * lo) || arma::any(corrected > (1.0 + 64.0 * eps) * hi)) return false;
  p = corrected;
  g = residual;
  return true;
}

// A direction separates the target if even its smallest attainable centred mean
// is positive. Find that minimum by filling capacity in increasing score order.
// If the multiplier is inconclusive, try directions from a closest-point search.
bool boundedGELSeparated(const arma::mat& Z, const arma::vec& lower, const arma::vec& upper, const arma::vec& lambda) {
  const double spare = std::max(0.0, 1.0 - arma::accu(lower));
  const arma::vec capacity = upper - lower;
  const double total_capacity = arma::accu(capacity);
  arma::vec start = lower;
  if (total_capacity > 0.0) start += std::min(1.0, spare / total_capacity) * capacity;
  arma::vec closest = Z.t() * start;
  for (int j = -1; j < 40; ++j) {
    const arma::vec& direction = j < 0 ? lambda : closest;
    const double scale = arma::norm(direction, "inf");
    if (!direction.is_finite() || scale == 0.0) {
      if (j < 0) continue;
      break;
    }
    const arma::vec projection = Z * (direction / scale);
    const arma::uvec order = arma::sort_index(projection);
    arma::vec p = lower;
    double remaining = spare, threshold = projection[order[0]];
    for (arma::uword i : order) {
      threshold = projection[i];
      if (remaining <= capacity[i]) { p[i] += remaining; break; }
      p[i] = upper[i];
      remaining -= capacity[i];
    }

    // This lower bound is valid for any threshold, even if the last fill rounded.
    long double minimum = threshold;
    for (arma::uword i = 0; i < lower.n_elem; ++i) {
      const long double delta = static_cast<long double>(projection[i]) - threshold;
      minimum += delta * (delta < 0.0L ? upper[i] : lower[i]);
    }
    const double rounding = 128.0 * std::numeric_limits<double>::epsilon() * Z.n_cols;
    if (minimum > rounding) return true;
    if (j < 0) continue;

    // Move towards the extreme point by the exact minimiser on the segment.
    const arma::vec step = Z.t() * p - closest;
    const double square = arma::dot(step, step);
    if (square == 0.0) break;
    const double fraction = std::min(1.0, -arma::dot(closest, step) / square);
    if (fraction <= rounding) break;
    closest += fraction * step;
  }
  return false;
}

List fitBoundedGEL(NumericMatrix z, const NumericVector& mu, const arma::vec& q, double N, const arma::vec& v,
                   const arma::vec& lower, const arma::vec& upper, double gamma, bool quartic, bool scalar,
                   const NumericVector& lambda_init, bool return_weights, bool deriv,
                   double thresh, int itermax, bool verbose, double alpha, double beta, double backeps,
                   double grad_tol, double step_tol, double f_tol, int stallmax) {
  const arma::uword d = z.ncol();
  arma::mat X(z.nrow(), d + 1);
  X.col(0).ones();
  const arma::mat observations(z.begin(), z.nrow(), d, false, true);
  const arma::rowvec target(mu.begin(), d);
  arma::mat Z(X.colptr(1), X.n_rows, d, false, true);
  Z = observations.each_row() - target;
  if (!Z.is_finite()) stop("Bounded GEL needs finite centred moments.");
  const double eps = std::numeric_limits<double>::epsilon();
  const double tolerance = std::min(std::sqrt(eps), std::max(64.0 * eps, grad_tol));
  const bool require_positive = gamma <= -1.0 && !quartic && v.is_empty();
  const double multiplier_sign = ((require_positive && gamma == -1.0) || quartic) ? 1.0 : -1.0;
  NumericVector lam(d, NA_REAL);
  RObject wts = R_NilValue;
  RObject derivs = deriv ? RObject(NumericVector(2, NA_REAL)) : RObject(R_NilValue);
  int iter = 0;
  double ndec = NA_REAL, gradnorm = NA_REAL, score = R_NegInf, eta = NA_REAL;

  // The mass constraint implies p <= 1, even for an infinite user cap. This
  // redundant cap keeps the clipped conjugate finite at an inverse's pole.
  arma::vec capped_upper = arma::min(upper, 1.0 / q);
  const arma::rowvec minimum = arma::min(Z, 0), maximum = arma::max(Z, 0);
  const bool exterior = arma::any(minimum > 0.0 || maximum < 0.0);
  for (arma::uword j = 0; j < d; ++j) {
    // On an exact coordinate face, every row off the face must have zero mass.
    // This also handles infinite endpoint slopes for the entropy and HD losses.
    if (minimum[j] == 0.0 && maximum[j] > 0.0) capped_upper.elem(arma::find(Z.col(j) > 0.0)).zeros();
    if (maximum[j] == 0.0 && minimum[j] < 0.0) capped_upper.elem(arma::find(Z.col(j) < 0.0)).zeros();
  }
  const arma::vec mass_lower = q % lower, mass_upper = q % capped_upper;
  bool infeasible = exterior || (require_positive && arma::any(capped_upper == 0.0)) || arma::any(lower > capped_upper) ||
    arma::accu(mass_lower) > 1.0 + 64.0 * eps || arma::accu(mass_upper) < 1.0 - 64.0 * eps;
  bool valid = false;
  double f_root = NA_REAL;
  arma::vec p;
  if (!infeasible) {
    // Use the same binary column units as ordinary EL. Keep the intercept in
    // probability units and convert only the moment multipliers on return.
    const arma::vec units = moments::binaryUnits(arma::max(-minimum, maximum).t());
    Z.each_row() /= units.t();
    const BoundedGEL fit(X, q, v, lower, capped_upper, gamma, quartic);
    arma::vec theta(d + 1, arma::fill::zeros);
    theta.tail(d) = multiplier_sign * arma::vec(lambda_init.begin(), d) % units;
    if (arma::any(theta != 0.0)) {
      const double initial = fit.objective(theta)["fn"], origin = fit.objective(arma::zeros(d + 1))["fn"];
      if (!std::isfinite(initial) || initial > origin) theta.zeros();
    }
    // Reserve room for directional refinement. At steep power cutoffs it can
    // progress after an Armijo search exhausts its objective resolution.
    const int initial_budget = gamma < -1.0 ? std::min(16, itermax) : itermax - std::min(24, itermax / 3);
    List opt = boundedGELNewton(fit, theta, thresh, initial_budget, verbose, alpha, beta, backeps, grad_tol, step_tol, f_tol, stallmax);
    iter = opt["counts"];
    ndec = opt["ndec"];
    NumericVector par = opt["par"];
    theta = arma::vec(par.begin(), par.size(), false);
    arma::vec curvature;
    fit.tilt(X * theta, p, &curvature);
    arma::vec g = fit.gradient(p);

    if (g.is_finite() && arma::norm(g, "inf") > tolerance)
      refineBoundedGEL(fit, theta, p, curvature, g, tolerance, iter, itermax);

    const bool corrected = !quartic && v.is_empty() && (gamma < -1.0 || gamma > 1.0) && itermax > 1 &&
      g.is_finite() && arma::norm(g, "inf") > tolerance && calibrateRoundedGEL(fit, theta, p, g, tolerance);

    // A small decrement or a stationary objective is insufficient. Verify the
    // returned probabilities directly before reporting a likelihood value.
    valid = theta.is_finite() && p.is_finite() && (require_positive ? arma::all(p > 0.0) : arma::all(p >= 0.0)) &&
      arma::all(p >= (1.0 - 64.0 * eps) * mass_lower) && arma::all(p <= (1.0 + 64.0 * eps) * mass_upper) &&
      g.is_finite() && arma::norm(g, "inf") <= tolerance;
    if (!valid)
      infeasible = boundedGELSeparated(Z, mass_lower, mass_upper, theta.tail(d));
    if ((!valid || (require_positive && p.min() < 64.0 * eps)) && !infeasible)
      infeasible = moments::hullInfeasible(z, mu, Z, units, theta.tail(d), require_positive);

    const arma::vec lambda = multiplier_sign * theta.tail(d) / units;
    const arma::vec residual = g.tail(d) % units;
    gradnorm = arma::norm(residual, 2);
    if (require_positive && gamma == -1.0) gradnorm *= N;
    if (quartic) gradnorm = std::hypot(gradnorm, g[0]);
    if (scalar) f_root = -N * residual[0];
    if (!v.is_empty()) f_root = arma::norm(residual, "inf");
    if (valid && !infeasible && lambda.is_finite()) {
      score = N * fit.score(p);
      valid = std::isfinite(score);
      if (valid) {
        lam = NumericVector(lambda.begin(), lambda.end());
        eta = theta[0];
      }
      if (valid && deriv && !corrected) {
        bool knot = false;
        arma::vec trial;
        fit.tilt(X * theta, trial, nullptr, nullptr, &knot);
        const arma::vec ray = -Z.t() * q;
        const double length = scalar ? units[0] : arma::norm(ray % units, 2);
        if (!scalar && arma::norm(ray, "inf") <= 64.0 * eps) {
          derivs = NumericVector::create(0.0, 0.0);
        } else {
          // The intercept absorbs the translation of the centred design.
          // The radial curvature is minus the inverse free-row Hessian along the ray.
          arma::vec direction(d + 1, arma::fill::zeros), solved;
          if (scalar) direction[1] = 1.0 / length; else direction.tail(d) = ray / length;
          const arma::mat H = X.t() * (X.each_col() % curvature);
          if (direction.is_finite() && H.is_finite() &&
              arma::solve(solved, H, direction, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
            derivs = NumericVector::create(N * arma::dot(theta, direction),
                                          knot ? NA_REAL : -N * arma::dot(direction, solved));
        }
      }
    } else {
      valid = false;
    }
  }

  const int exitcode = infeasible ? 6 : (valid ? 0 : (iter == itermax ? 1 : 3));
  if (verbose && exitcode == 6) warning("The target has no finite GEL fit under the supplied ratio bounds.");
  if (verbose && exitcode == 3) warning("Could not verify the mass, moments, and ratio bounds.");
  if (return_weights)
    wts = infeasible ? NumericVector(z.nrow()) : NumericVector(p.begin(), p.end());
  List result = List::create(_["logelr"] = valid ? score : R_NegInf, _["lam"] = lam, _["wts"] = wts, _["deriv"] = derivs,
                             _["exitcode"] = exitcode, _["iter"] = iter, _["ndec"] = ndec, _["gradnorm"] = infeasible ? NA_REAL : gradnorm);
  if (scalar || !v.is_empty()) result["f.root"] = infeasible ? NA_REAL : f_root;
  if (quartic) result["eta"] = eta;
  return result;
}

} // namespace

// One bounded native entry point for all R wrappers. Return NULL for explicitly
// vacuous bounds so callers can take their original specialised paths.
// [[Rcpp::export]]
SEXP boundedGELCPP(NumericMatrix z, NumericVector ct, NumericVector mu, NumericVector lambda_init, bool return_weights,
                   Nullable<NumericVector> ratio_lower, Nullable<NumericVector> ratio_upper, double gamma,
                   bool quartic, bool scalar, bool ordinary, Nullable<NumericVector> vt, bool deriv,
                   double thresh, int itermax, bool verbose, double alpha, double beta, double backeps,
                   double grad_tol, double step_tol, double f_tol, int stallmax) {
  const int n = z.nrow(), d = z.ncol();
  const NumericVector lo = ratio_lower.isNotNull() ? NumericVector(ratio_lower) : NumericVector::create(0.0);
  const NumericVector hi = ratio_upper.isNotNull() ? NumericVector(ratio_upper) : NumericVector::create(R_PosInf);
  if ((lo.size() != 1 && lo.size() != n) || (hi.size() != 1 && hi.size() != n))
    stop("Ratio bounds must be scalars or match the number of retained observations.");
  arma::vec L(n), U(n);
  bool restricted = false;
  for (int i = 0; i < n; ++i) {
    L[i] = lo[lo.size() == 1 ? 0 : i];
    U[i] = hi[hi.size() == 1 ? 0 : i];
    if (!std::isfinite(L[i]) || L[i] < 0.0 || std::isnan(U[i]) || U[i] < L[i])
      stop("Ratio bounds must satisfy 0 <= lower <= upper, with finite lower.");
    restricted |= L[i] != 0.0 || std::isfinite(U[i]);
  }
  if (!restricted) return R_NilValue;
  if (!ordinary) stop("Ratio bounds require the ordinary, unshifted EL logarithm.");
  if (n == 0 || d == 0 || ct.size() != n || mu.size() != d || lambda_init.size() != d || (scalar && d != 1))
    stop("Bounded GEL: Inconsistent data, counts, target, or initial multiplier dimensions.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0 || !std::isfinite(gamma))
    stop("Bounded GEL: Invalid iteration limit, gradient tolerance, or power.");
  const arma::vec counts(ct.begin(), n, false);
  const double N = arma::accu(counts);
  if (!std::isfinite(N) || N <= 0.0 || !counts.is_finite() || arma::any(counts <= 0.0))
    stop("Bounded GEL requires finite positive counts on its retained support.");
  const arma::vec q = counts / N;
  if (arma::any(q == 0.0)) stop("Some positive counts underflowed during bounded GEL normalisation.");
  arma::vec v;
  if (vt.isNotNull()) {
    v = as<arma::vec>(NumericVector(vt));
    if (v.n_elem != static_cast<arma::uword>(n) || !v.is_finite() || arma::any(v <= 0.0))
      stop("Bounded Euclidean likelihood requires positive variance weights on its retained support.");
  }
  return fitBoundedGEL(z, mu, q, N, v, L, U, gamma, quartic, scalar, lambda_init, return_weights, deriv, thresh,
                       itermax, verbose, alpha, beta, backeps, grad_tol, step_tol, f_tol, stallmax);
}

// [[Rcpp::export]]
List ELCPP(NumericMatrix z, NumericVector ct, NumericVector mu, double shift,
           NumericVector lambda_init, bool return_weights, NumericVector lower, NumericVector upper,
           int order, bool deriv = false,
           double thresh = 1e-16, int itermax = 100, bool verbose = false,
           double alpha = 0.3, double beta = 0.8, double backeps = 0.0,
           double grad_tol = 1e-12, double step_tol = 1e-12,
           double f_tol = 1e-14, int stallmax = 5,
           Nullable<NumericVector> ratio_lower = R_NilValue, Nullable<NumericVector> ratio_upper = R_NilValue) {
  const int n = z.nrow();
  const int d = z.ncol();

  // Defensive dimension checks before accessing R memory
  if (n == 0 || d == 0) stop("ELCPP: z must not be empty.");
  if (ct.size() != n) stop("ELCPP: The length of ct must match the number of rows in z.");
  if (mu.size() != d) stop("ELCPP: The length of mu must match the number of columns in z.");
  if (lambda_init.size() != d) stop("ELCPP: The length of lambda_init must match the number of columns in z.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0)
    stop("ELCPP: Invalid iteration limit or gradient tolerance.");

  // Preserve the internal bounded EL entry point from the prototype.
  if (ratio_lower.isNotNull() || ratio_upper.isNotNull()) {
    RObject fit = boundedGELCPP(z, ct, mu, lambda_init, return_weights, ratio_lower, ratio_upper, -1.0,
                                false, false, shift == 0.0 && order == NA_INTEGER, R_NilValue, deriv, thresh,
                                itermax, verbose, alpha, beta, backeps, grad_tol, step_tol, f_tol, stallmax);
    if (!fit.isNULL()) return as<List>(fit);
  }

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
    units = moments::binaryUnits(arma::max(-lower_moment, upper_moment).t());
    g_Z.each_row() /= units.t();
    scaled = g_Z;
    if (moments::illConditioned(scaled)) {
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
      separated = moments::hullInfeasible(z, mu, scaled, units, scaled_lambda, true);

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
