#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>

using namespace Rcpp;

List dampedNewtonCPP(Function fn, NumericVector par, double thresh, int itermax, bool verbose,
                     double alpha, double beta, double backeps, double grad_tol, double step_tol,
                     double f_tol, int stallmax);

namespace {

struct CRData {
  const arma::mat& Z;
  const arma::vec& w;
  const arma::vec& log_w;
  const arma::vec& face_projection;
  double gamma;
};

struct CRTilt {
  arma::vec s;
  arma::vec mass;
  arma::vec curvature;
  arma::vec log_power;
  double objective;
  bool at_knot;
};

bool crTilt(const arma::vec& lambda, const CRData& data, CRTilt& tilt) {
  const double gamma = data.gamma;
  const double power = gamma + 1.0;
  tilt.s = data.Z * lambda;
  if (!tilt.s.is_finite()) return false;
  tilt.mass.set_size(tilt.s.n_elem);
  tilt.curvature.set_size(tilt.s.n_elem);
  tilt.log_power.set_size(tilt.s.n_elem);
  tilt.at_knot = false;
  long double objective = 0.0;

  for (arma::uword i = 0; i < tilt.s.n_elem; ++i) {
    const double s = tilt.s[i];
    const double x = gamma * s;
    const double u = std::fma(gamma, s, 1.0);

    // On the clipped branch the conjugate is constant. Use the inactive one-sided
    // curvature at its cutoff. A known hull face forces zero mass off that face.
    const bool off_face = data.face_projection[i] < 0.0;
    if (off_face || u <= 0.0) {
      if (gamma < 0.0) return false;
      tilt.mass[i] = tilt.curvature[i] = 0.0;
      tilt.log_power[i] = R_NegInf;
      tilt.at_knot = tilt.at_knot || (!off_face && u == 0.0);
      objective -= static_cast<long double>(data.w[i]) / power;
      continue;
    }

    // Compute the tilt and curvature in log scale. Near gamma=0 the log1p ratio
    // also preserves s when gamma*s is so small that the product underflows.
    const double log_u = std::abs(x) < 0.5 ? std::log1p(x) :
      (std::isfinite(u) ? std::log(u) : std::log(std::abs(gamma)) + std::log(std::abs(s)));
    const double log_tilt = std::abs(x) < 1e-8 ? s * (x == 0.0 ? 1.0 : log_u / x) : log_u / gamma;
    const double log_mass = data.log_w[i] + log_tilt;
    tilt.mass[i] = std::exp(log_mass);
    tilt.curvature[i] = std::exp(log_mass - log_u);

    // The centred objective can be evaluated smoothly near either limiting power.
    // For a large exponent combine it with the reference mass before exponentiating.
    const double exponent = power * log_tilt;
    tilt.log_power[i] = data.log_w[i] + exponent;
    if (std::abs(exponent) < 0.5) {
      const double ratio = exponent == 0.0 ? 1.0 : std::expm1(exponent) / exponent;
      objective += static_cast<long double>(data.w[i]) * log_tilt * ratio;
    } else if (exponent < 650.0 && data.w[i] > 0.0) {
      objective += static_cast<long double>(data.w[i]) * std::expm1(exponent) / power;
    } else {
      objective += std::copysign(std::exp(tilt.log_power[i] - std::log(std::abs(power))), power) - data.w[i] / power;
    }
  }

  tilt.objective = objective;
  return std::isfinite(tilt.objective) && tilt.mass.is_finite() && tilt.curvature.is_finite();
}

arma::mat crHessian(const arma::mat& Z, const CRTilt& tilt) {
  return Z.t() * (Z.each_col() % tilt.curvature);
}

List crObjective(const arma::vec& lambda, const CRData& data) {
  CRTilt tilt;
  double fn = R_PosInf;
  arma::vec gradient(data.Z.n_cols);
  arma::mat hessian(data.Z.n_cols, data.Z.n_cols);

  // The shared backtracking routine rejects trials outside the negative-power domain.
  if (crTilt(lambda, data, tilt)) {
    fn = tilt.objective;
    gradient = data.Z.t() * tilt.mass;
    hessian = crHessian(data.Z, tilt);
    if (data.gamma > 0.0 && arma::any(tilt.mass == 0.0)) {
      // Clipping can leave a gradient in directions the SVD would drop with
      // the active Hessian alone. A small ridge lets backtracking move there.
      hessian.diag() += 2e-9 * arma::norm(hessian, "inf");
    }
  } else {
    gradient.fill(NA_REAL);
    hessian.fill(NA_REAL);
  }

  NumericVector gradient_r(gradient.begin(), gradient.end());
  NumericMatrix hessian_r(hessian.n_rows, hessian.n_cols);
  std::copy(hessian.begin(), hessian.end(), hessian_r.begin());
  return List::create(_["fn"] = fn, _["gradient"] = gradient_r, _["Hessian"] = hessian_r);
}

// Keep the one-argument R callback's data local to the current solve and thread.
class CRCallback {
public:
  explicit CRCallback(const CRData& data) : data(data), previous(current) { current = this; }
  ~CRCallback() { current = previous; }
  CRCallback(const CRCallback&) = delete;
  CRCallback& operator=(const CRCallback&) = delete;

  static SEXP evaluate(SEXP value) {
    NumericVector lambda_r(value);
    const arma::vec lambda(lambda_r.begin(), lambda_r.size(), /*copy_aux_mem =*/ false);
    return crObjective(lambda, current->data);
  }

private:
  const CRData& data;
  const CRCallback* previous;
  static thread_local const CRCallback* current;
};

thread_local const CRCallback* CRCallback::current = nullptr;

double crLogA(const CRTilt& tilt, double power) {
  // Near the weighted mean the centred criterion retains the deviation from A=1.
  // Away from it, sum the powered tilts in log space, including clipped zeros.
  const double delta = power * tilt.objective;
  if (std::abs(delta) < 0.5) return std::log1p(delta);
  const double peak = tilt.log_power.max();
  return std::isfinite(peak) ? peak + std::log(arma::accu(arma::exp(tilt.log_power - peak))) : peak;
}

double crScore(double log_a, double gamma, double N) {
  if (log_a == 0.0) return 0.0;
  const double power = gamma + 1.0;
  const double exponent = -gamma * log_a;
  const double quotient = log_a / power;

  // Factor the two removable differences rather than forming gamma*(gamma+1).
  if (std::abs(exponent) < 0.5) {
    const double ratio = exponent == 0.0 ? 1.0 : std::expm1(exponent) / exponent;
    const double score = N * (quotient * ratio);
    if (std::isfinite(score) && score != 0.0) return score;
    const double magnitude = std::exp(std::log(N) + std::log(std::abs(log_a)) - std::log(std::abs(power)) + std::log(ratio));
    return std::copysign(magnitude, quotient);
  }

  const double difference = std::expm1(exponent);
  const double score = -N * ((difference / power) / gamma);
  if (std::isfinite(score) && score != 0.0) return score;
  const double log_difference = exponent > 650.0 ? exponent : std::log(std::abs(difference));
  const double magnitude = std::exp(std::log(N) + log_difference - std::log(std::abs(power)) - std::log(std::abs(gamma)));
  return std::copysign(magnitude, quotient);
}

bool crCrossesFace(const arma::mat& Z, const arma::vec& p, const arma::vec& direction, double grad_tol) {
  const double eps = 64.0 * std::numeric_limits<double>::epsilon();
  const arma::uvec active = arma::find(p > std::max(grad_tol, eps));
  if (active.is_empty() || active.n_elem == p.n_elem) return false;

  // Residual-sized masses suggest a candidate face, but the original moments
  // must still certify its supporting hyperplane before declaring the ray invalid.
  const arma::mat support = Z.rows(active);
  arma::mat inverse;
  if (!arma::pinv(inverse, support)) return false;
  const arma::vec normal = direction - inverse * (support * direction);
  const double norm = arma::norm(normal, 2);
  if (norm <= std::sqrt(std::numeric_limits<double>::epsilon()) * arma::norm(direction, 2)) return false;

  const arma::vec projected = Z * (normal / norm);
  const double tolerance = eps * std::max(1.0, std::sqrt(static_cast<double>(Z.n_cols)));
  if (arma::abs(projected.elem(active)).max() > tolerance) return false;
  const double lower = projected.min();
  const double upper = projected.max();
  return (lower < -tolerance && upper <= tolerance) || (lower >= -tolerance && upper > tolerance);
}

// Tolerance of the final moment test: round-off in the moment sums, and the change in the masses
// caused by rounding u_i = 1 + gamma*s_i. For gamma > 1 the mass u^(1/gamma) is not Lipschitz at a
// clipping knot, so no representable multiplier resolves a nearby mass better than this bound.
// The score is second order in the residual, so cap such relaxations at the cube root of epsilon.
double crResolutionCap(const CRData& data, const CRTilt& tilt, double S) {
  const double moment_scale = arma::norm(arma::abs(data.Z).t() * tilt.mass, 2) / S;
  return std::cbrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, moment_scale);
}

double crTolerance(const CRData& data, const CRTilt& tilt, double S, double grad_tol) {
  const double eps = std::numeric_limits<double>::epsilon();
  const double gamma = data.gamma;
  const arma::mat magnitude = arma::abs(data.Z);
  arma::vec change(data.Z.n_rows, arma::fill::zeros);
  for (arma::uword i = 0; i < change.n_elem; ++i) {
    if (data.face_projection[i] < 0.0) continue;  // Off-face masses are zero by feasibility.
    const double u = std::fma(gamma, tilt.s[i], 1.0);
    const double delta = 4.0 * eps * (1.0 + std::abs(gamma * tilt.s[i]));
    const double perturbed = gamma > 0.0 ? std::max(u + delta, 0.0) : u + delta;
    change[i] = std::abs(data.w[i] * std::pow(perturbed, 1.0 / gamma) - tilt.mass[i]);
  }
  const double moment_scale = arma::norm(magnitude.t() * tilt.mass, 2) / S;
  const double resolution = arma::norm(magnitude.t() * change, 2) / S;
  return std::max({grad_tol, 64.0 * eps * std::max(1.0, moment_scale),
                   std::min(resolution, crResolutionCap(data, tilt, S))});
}

// Refine a multiplier until it passes the final moment test, and return the tolerance it met. The
// optimiser stops on its gradient, which is S times the normalised residual, so a small tilt mass S
// near the hull boundary leaves the test unmet. Near the solution the decrease of the objective also
// falls below its rounding error, and for gamma > 1 the dual is only once differentiable at a clipping
// knot, with unbounded curvature inside and none outside, so backtracking can stall. The directional
// derivative of the convex dual is continuous and non-decreasing in the step length, and an exact line
// search on its sign relies neither on objective differences nor on the curvature model.
bool crRefine(arma::vec& lambda, const CRData& data, double grad_tol, int itermax, double& certified) {
  const double eps = std::numeric_limits<double>::epsilon();
  CRTilt tilt, trial;
  auto slope = [&](const arma::vec& direction, double length, double& value) {
    if (!crTilt(lambda + length * direction, data, trial)) return false;
    value = arma::dot(data.Z.t() * trial.mass, direction);
    return std::isfinite(value);
  };

  for (int iter = 0; ; ++iter) {
    if (!crTilt(lambda, data, tilt)) return false;
    const double S = arma::accu(tilt.mass);
    if (!std::isfinite(S) || S <= 0.0) return false;
    const arma::vec gradient = data.Z.t() * tilt.mass;
    const double residual = arma::norm(gradient, 2) / S;
    const double tol = crTolerance(data, tilt, S, grad_tol);
    if (residual <= tol) {
      certified = tol;
      return true;
    }
    if (iter >= itermax) return false;

    // Use a Newton direction when it is a clear descent direction, and steepest descent otherwise.
    arma::mat hessian = crHessian(data.Z, tilt);
    if (data.gamma > 0.0 && arma::any(tilt.mass == 0.0)) hessian.diag() += 2e-9 * arma::norm(hessian, "inf");
    arma::vec step;
    const bool solved = arma::solve(step, hessian, -gradient, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);
    if (!solved || !step.is_finite() ||
        arma::dot(gradient, step) >= -1e-12 * arma::norm(gradient, 2) * arma::norm(step, 2))
      step = -gradient;

    // Bracket the sign change of the directional derivative, which is negative at zero. Trials
    // outside the domain of a negative power lie beyond the minimum along the line.
    double lower = 0.0, upper = 1.0, value = 0.0;
    bool bracketed = false;
    for (int i = 0; i < 64; ++i) {
      if (!slope(step, upper, value) || value >= 0.0) {
        bracketed = true;
        break;
      }
      lower = upper;
      upper *= 2.0;
    }
    if (!bracketed) return false;
    while (lower == 0.0 && upper > 0.0) {
      const double half = 0.5 * upper;
      if (slope(step, half, value) && value < 0.0) lower = half; else upper = half;
    }
    while (upper - lower > eps * upper) {
      const double middle = 0.5 * (lower + upper);
      if (middle <= lower || middle >= upper) break;
      if (slope(step, middle, value) && value <= 0.0) lower = middle; else upper = middle;
      if (value == 0.0 && lower == middle) break;
    }

    // Near the solution the steps are driven by rounding. Accept the multiplier as stationary to
    // working precision if the step is negligible and rounding s_i = z_i'lambda by a few ulps
    // explains the residual.
    const arma::vec reach = arma::abs(data.Z) * arma::abs(lambda);
    const double floor = 4.0 * (data.Z.n_cols + 1.0) * eps *
      arma::norm(arma::abs(data.Z).t() * (tilt.curvature % reach), 2) / S;
    const double moved = lower * arma::norm(step, 2);
    if (residual <= std::min(floor, crResolutionCap(data, tilt, S)) &&
        moved <= std::pow(eps, 2.0 / 3.0) * std::max(1.0, arma::norm(lambda, 2))) {
      certified = floor;
      return true;
    }
    const arma::vec next = lambda + lower * step;
    if (arma::all(next == lambda)) return false;
    lambda = next;
  }
}

} // namespace

// For a negative power, a target on a hull face admits no finite multiplier, yet a diverging one can drive
// the moment residual below any tolerance. Rows whose moment contribution is below the tolerance are
// invisible to the residual test. If the visible rows, centred at the target, have a lower rank than all
// rows, up to the rounding of the centring, the target lies on a face of the hull.
bool crOnHullFace(const arma::mat& Z, const arma::vec& p, const arma::vec& units, const arma::mat& X,
                  const arma::rowvec& target, double tol) {
  const arma::uvec visible = arma::find(p % arma::max(arma::abs(Z), 1) > tol);
  if (visible.n_elem == Z.n_rows) return false;
  const arma::vec reach = (arma::max(arma::abs(X), 0) + arma::abs(target)).t() / units;
  const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * arma::norm(reach, 2);
  auto rank = [&](const arma::mat& rows) {
    arma::vec sigma;
    if (rows.n_rows == 0) return arma::uword(0);
    if (!arma::svd(sigma, rows)) return arma::uword(rows.n_cols);
    return arma::uword(arma::accu(sigma > std::sqrt(double(rows.n_rows)) * rounding));
  };
  return rank(Z.rows(visible)) < rank(Z);
}

// The Hellinger tilt of HD.cpp is the Cressie-Read tilt with gamma = -1/2, so HD shares this refinement.
bool crRefineMultiplier(arma::vec& lambda, const arma::mat& Z, const arma::vec& w, double gamma,
                        double grad_tol, int itermax, double& certified) {
  const arma::vec log_w = arma::log(w);
  const arma::vec face_projection(Z.n_rows, arma::fill::zeros);
  const CRData data = {Z, w, log_w, face_projection, gamma};
  return crRefine(lambda, data, grad_tol, itermax, certified);
}

// [[Rcpp::export]]
List CRCPP(NumericMatrix z, NumericVector ct, NumericVector mu, double gamma, NumericVector lambda_init,
           bool return_weights, bool deriv = false, double thresh = 1e-30, int itermax = 100, bool verbose = false,
           double alpha = 0.3, double beta = 0.8, double backeps = 0.0, double grad_tol = 1e-12,
           double step_tol = 0.0, double f_tol = 0.0, int stallmax = 5) {
  const int n = z.nrow();
  const int d = z.ncol();

  // Check dimensions before constructing views of R memory.
  if (n == 0 || d == 0) stop("CRCPP: z must not be empty.");
  if (ct.size() != n) stop("CRCPP: The length of ct must match the number of rows in z.");
  if (mu.size() != d) stop("CRCPP: The length of mu must match the number of columns in z.");
  if (lambda_init.size() != d) stop("CRCPP: The length of lambda_init must match the number of columns in z.");
  if (!std::isfinite(gamma) || gamma == 0.0 || gamma == -1.0) stop("CRCPP: gamma must be finite and different from -1 and 0.");
  if (itermax < 1 || !std::isfinite(grad_tol) || grad_tol < 0.0)
    stop("CRCPP: Invalid iteration limit or gradient tolerance.");

  // Normalise the counts for the inner problem and keep their total for the exact score.
  const arma::vec counts(ct.begin(), n, /*copy_aux_mem =*/ false);
  const double N = arma::accu(counts);
  if (!counts.is_finite() || arma::any(counts <= 0.0))
    stop("CRCPP: Only finite, strictly positive weights are expected.");
  if (!std::isfinite(N) || N <= 0.0) stop("CRCPP: Total weight must be finite and positive.");
  const arma::vec w = counts / N;
  arma::vec log_w(n);
  const double log_N = std::log(N);
  for (int i = 0; i < n; ++i)
    log_w[i] = w[i] >= std::numeric_limits<double>::min() ? std::log(w[i]) : std::log(counts[i]) - log_N;

  // Equilibrate centred moment columns as in HD, leaving exact zero columns alone.
  arma::mat Z(z.begin(), n, d, /*copy_aux_mem =*/ true);
  const arma::rowvec target(mu.begin(), d, /*copy_aux_mem =*/ false);
  Z.each_row() -= target;
  if (!Z.is_finite()) stop("CRCPP: Non-finite centred observations.");
  arma::vec units = arma::max(arma::abs(Z), 0).t();
  units.elem(arma::find(units == 0.0)).ones();
  Z.each_row() /= units.t();

  // At a coordinate hull face, feasibility fixes every off-face probability at
  // zero. Optimise on the face directly, keeping the original reference masses.
  arma::vec face_normal(d, arma::fill::zeros);
  if (gamma > 0.0) {
    for (int j = 0; j < d; ++j) {
      const double lower = Z.col(j).min();
      const double upper = Z.col(j).max();
      if (lower == 0.0 && upper > 0.0) face_normal[j] = -1.0;
      if (lower < 0.0 && upper == 0.0) face_normal[j] = 1.0;
    }
  }
  const arma::vec face_projection = Z * face_normal;
  const CRData data = {Z, w, log_w, face_projection, gamma};
  const bool on_face = arma::any(face_projection < 0.0);
  const double face_mass = on_face ? arma::accu(w.elem(arma::find(face_projection == 0.0))) : 1.0;

  // Keep the requested start only when admissible and no worse than the zero multiplier.
  arma::vec start(lambda_init.begin(), d, /*copy_aux_mem =*/ true);
  if (!start.is_finite()) stop("CRCPP: Non-finite lambda_init.");
  start %= units;
  CRTilt tilt;
  const double initial_objective = on_face ? -arma::accu(w.elem(arma::find(face_projection < 0.0))) / (gamma + 1.0) : 0.0;
  if (!start.is_finite() ||
      (arma::any(start != 0.0) && (!crTilt(start, data, tilt) || tilt.objective > initial_objective)))
    start.zeros();

  // The shared optimiser uses the unnormalised moment gradient. Check the actual
  // probability-weighted moment residual after the line search has finished.
  // Disable zero relative tolerances, so equality after rounding cannot stop a fit
  // while a small positive mass is being driven to a cutoff.
  const double step_stop = step_tol == 0.0 ? -1.0 : step_tol;
  const double fn_stop = f_tol == 0.0 ? -1.0 : f_tol;
  List opt;
  {
    CRCallback context(data);
    InternalFunction objective(&CRCallback::evaluate);
    opt = dampedNewtonCPP(Function((SEXP)objective), NumericVector(start.begin(), start.end()), thresh * face_mass, itermax,
                          verbose, alpha, beta, backeps, 0.125 * grad_tol * face_mass, step_stop, fn_stop, stallmax);
  }

  NumericVector par = opt["par"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem =*/ true);
  int exitcode = opt["convergence"];
  // Certify the stopping point by the moment residual, refining it if necessary.
  double certified = 0.0;
  if (exitcode <= 1 && lambda.is_finite()) {
    arma::vec refined = lambda;
    if (crRefine(refined, data, grad_tol, itermax, certified)) {
      lambda = refined;
      exitcode = 0;
    }
  }
  if (on_face) {
    // Recover a full-problem multiplier by moving along the supporting normal.
    // The shift leaves the face's tilts unchanged and clips all its excluded rows.
    const arma::vec projected = Z * lambda;
    const double cutoff = -1.0 / gamma;
    const double eps = 32.0 * std::numeric_limits<double>::epsilon();
    double shift = 0.0;
    for (arma::uword i = 0; i < projected.n_elem; ++i) {
      if (face_projection[i] < 0.0) {
        const double margin = eps * std::max(std::abs(projected[i]), std::abs(cutoff));
        shift = std::max(shift, (projected[i] - cutoff + margin) / -face_projection[i]);
      }
    }
    if (std::isfinite(shift)) lambda += shift * face_normal;
    else lambda.fill(NA_REAL);
  }
  const arma::vec original_lambda = lambda / units;
  double score = R_NegInf;
  double gradnorm = NA_REAL;
  arma::vec p;

  const bool valid_tilt = crTilt(lambda, data, tilt);
  const double S = valid_tilt ? arma::accu(tilt.mass) : 0.0;
  const bool valid = std::isfinite(S) && S > 0.0;
  if (valid) {
    p = tilt.mass / S;
    const arma::vec moment = Z.t() * p;
    gradnorm = arma::norm(moment % units, 2);
    const double tol = std::max(crTolerance(data, tilt, S, grad_tol), certified);

    // A weakly separating projection rules out a full-support fit. Positive
    // powers may place all mass on its zero face, so require strict separation there.
    const double min_s = tilt.s.min();
    const double max_s = tilt.s.max();
    const bool separated = min_s > 0.0 || max_s < 0.0 ||
      (gamma < 0.0 && ((min_s < 0.0 && max_s == 0.0) || (min_s == 0.0 && max_s > 0.0)));
    const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
    if (exitcode == 0 && (separated || !original_lambda.is_finite() ||
                          !std::isfinite(gradnorm) || arma::norm(moment, 2) > tol ||
                          (gamma < 0.0 && crOnHullFace(Z, p, units, X, target, tol)))) {
      exitcode = 3;
      if (verbose) warning("CRCPP: Optimiser stopped before satisfying the moment constraint.");
    }

    // At stationarity A=sum(w*t^(gamma+1)) equals S=sum(w*t). Applying the
    // dual value transformation to A keeps the small score near the weighted mean.
    if (exitcode == 0) {
      score = crScore(crLogA(tilt, gamma + 1.0), gamma, N);
      if (!std::isfinite(score)) {
        exitcode = 3;
        score = R_NegInf;
      }
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  RObject wts = R_NilValue;
  if (return_weights) {
    if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // The exact moment multiplier is S^(-gamma)*lambda. Its derivative follows
  // from eliminating the mass multiplier in the two constraint equations.
  RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL;
    double second = NA_REAL;
    if (exitcode == 0) {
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
        const double log_S = std::log(S);

        // A ray directed across a hull face has no two-sided derivative.
        // The clipped optimum can have a non-unique normal moment multiplier there.
        bool crosses_face = (on_face && arma::dot(direction, face_normal) != 0.0) ||
          (gamma > 0.0 && crCrossesFace(Z, p, direction, grad_tol));

        const arma::mat hessian = crHessian(Z, tilt);
        arma::vec solved;
        const bool available = !crosses_face &&
          arma::solve(solved, hessian, direction, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);
        if (!crosses_face && !available && gamma > 0.0 && arma::any(tilt.mass == 0.0)) {
          // For an oblique face, check that the ray lies in the span of the active moments.
          arma::mat inverse;
          if (arma::pinv(inverse, hessian)) {
            const double residual = arma::norm(hessian * (inverse * direction) - direction, 2);
            crosses_face = residual > std::sqrt(std::numeric_limits<double>::epsilon()) * arma::norm(direction, 2);
          }
        }
        if (!crosses_face) first = -N * (std::exp(-gamma * log_S) * slope);
        if (available && !(gamma > 1.0 && tilt.at_knot)) {
          const double correction = gamma * slope;
          const double curvature = arma::dot(direction, solved) + correction * correction / S;
          second = -N * (std::exp((1.0 - gamma) * log_S) * curvature);
        } else if (verbose) {
          warning("CRCPP: Could not compute the second directional derivative.");
        }
        if (!std::isfinite(first)) first = NA_REAL;
        if (!std::isfinite(second)) second = NA_REAL;
      }
    }
    derivs = NumericVector::create(first, second);
  }

  const NumericVector lambda_r(original_lambda.begin(), original_lambda.end());
  return List::create(_["logelr"] = score, _["lam"] = lambda_r, _["wts"] = wts, _["deriv"] = derivs,
                      _["exitcode"] = exitcode, _["iter"] = opt["counts"], _["ndec"] = opt["ndec"],
                      _["gradnorm"] = gradnorm);
}
