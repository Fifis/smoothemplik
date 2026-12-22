#include "momentChecksDeclarations.cpp"
#include <algorithm>
#include <cmath>
#include <limits>

using namespace Rcpp;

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
  arma::vec reciprocal, log_power;
  double objective;
  bool at_knot = false;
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


// HD evaluates the same power tilt with reciprocal products. This retains its
// small centred objective and the operation order of its weights and curvature.
bool hdTilt(const arma::vec& lambda, const CRData& data, CRTilt& tilt) {
  // The reciprocal branch is defined only for positive denominators on the retained support.
  tilt.s = data.Z * lambda;
  if (!tilt.s.is_finite() || arma::any(tilt.s >= 2.0)) return false;

  tilt.reciprocal = 1.0 / (1.0 - 0.5 * tilt.s);
  const arma::vec weighted_reciprocal = data.w % tilt.reciprocal;
  tilt.mass = weighted_reciprocal % tilt.reciprocal;

  tilt.curvature = tilt.mass % tilt.reciprocal;

  // Evaluate 2(A - 1) as sum(w * s / u) to retain precision near the weighted mean.
  tilt.objective = arma::dot(data.w, tilt.s % tilt.reciprocal);
  return std::isfinite(tilt.objective);
}

using TiltFunction = decltype(&crTilt);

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

// ET profiles out total mass at each trial. Its Hessian is the covariance about
// the tilted mean, whereas the power tilt below uses an uncentred Gram matrix.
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

struct ExponentialFit final : GELProblem {
  explicit ExponentialFit(const GELInput& input);
  NewtonValue evaluate(const arma::vec& lambda) const override;
  List finish(const List& opt) override;
  arma::vec w, log_w, v;
};

NewtonValue ExponentialFit::evaluate(const arma::vec& lambda) const {
  double fn;
  arma::vec p;
  arma::vec g(Z.n_cols);
  arma::mat h(Z.n_cols, Z.n_cols);

  if (ETtilt(lambda, Z, w, log_w, fn, p)) {
    g = Z.t() * p;          // Tilted mean
    h = ETcov(Z, p, g);     // Tilted covariance
  } else {
    fn = R_PosInf;
    g.fill(NA_REAL);
    h.fill(NA_REAL);       // Let line search reject this trial
  }

  return {fn, std::move(g), std::move(h)};
}

ExponentialFit::ExponentialFit(const GELInput& input)
  : GELProblem(input), w(counts / N), log_w(arma::log(counts) - std::log(N)), v(d, arma::fill::zeros) {
  if (!Z.is_finite()) stop("ETCPP: Non-finite centred observations.");

  // Direction of the ray: v = (mu - wm) / ||mu - wm||
  if (deriv) {
    v = -Z.t() * w;
    const double nn = arma::norm(v, 2);
    if (nn > 0.0) v /= nn;
  }

  // Decide the starting lambda: use zero if the proposed value is worse
  if (!start.is_finite()) stop("ETCPP: Non-finite lambda_init.");

  if (arma::any(start != 0.0)) {
    double f1;
    arma::vec p1;
    if (!ETtilt(start, Z, w, log_w, f1, p1) || f1 > 0.0) start.zeros();
  }
}

List ExponentialFit::finish(const List& opt) {
  NumericVector par = opt["par"];
  const int it = opt["counts"];
  int exitcode = opt["convergence"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem =*/ false);

  // Evaluate the log-partition function and probabilities at the solution
  double phi;
  arma::vec p, m;
  const bool valid = ETtilt(lambda, Z, w, log_w, phi, p);

  double logelr = R_NegInf;
  double gradnorm = NA_REAL;
  const double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
  const double resolution = std::sqrt(std::numeric_limits<double>::epsilon());
  const arma::vec units = moments::columnUnits(Z);
  const arma::mat scaled = Z.each_row() / units.t();
  bool near_face = false;

  if (valid) {
    m = Z.t() * p;
    gradnorm = arma::norm(m, 2);

    // Keep the optimiser tolerance in its original units and also check the
    // moments in comparable units, so a small column cannot hide an imbalance.
    const double tol = std::max(control.grad_tol, roundoff * std::max(1.0, arma::norm(arma::abs(Z).t() * p, 2)));
    const double scaled_tol = std::max(control.grad_tol, roundoff * std::max(1.0, arma::norm(arma::abs(scaled).t() * p, 2)));
    const double residual = arma::norm(scaled.t() * p, 2);
    near_face = p.min() <= resolution || residual > resolution;

    if (exitcode == 0) {
      if (!std::isfinite(gradnorm) || gradnorm > tol || residual > scaled_tol ||
          moments::massError(p, moments::Sign::positive) > resolution) {
        exitcode = 3;
      } else if (p.min() <= resolution) {
        const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
        if (moments::supportRankAmbiguous(scaled, p, units, X, target, std::max(roundoff, 8.0 * residual))) exitcode = 3;
      }
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Tiny residuals can occur on a proper face or in a nearly dependent moment
  // direction. Only the original observations can verify a separating plane.
  if ((exitcode != 0 || near_face || moments::illConditioned(scaled)) &&
      moments::hullInfeasible(z, mu, scaled, units, lambda % units, true)) {
    exitcode = 5;
    par = NumericVector(d, NA_REAL);
    gradnorm = NA_REAL;
    if (control.verbose) warning("ET: A separating plane rules out a finite full-support tilt.");
  }
  if (exitcode == 0) {
    logelr = N * phi;
    if (!std::isfinite(logelr)) {
      logelr = R_NegInf;
      exitcode = 3;
    }
  }
  if (control.verbose && exitcode == 3) warning("ET: Could not verify the probability mass and moment constraints.");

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

        arma::mat H = ETcov(Z, p, m);
        arma::vec Hv;
        if (arma::solve(Hv, H, v, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
          second = -N * arma::dot(v, Hv);
        else if (control.verbose)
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

struct PowerFit final : GELProblem {
  PowerFit(const GELInput& input, double gamma);
  NewtonValue evaluate(const arma::vec& lambda) const override;
  List finish(const List& opt) override;
  const double gamma;
  const bool hellinger;
  const TiltFunction compute;
  arma::vec w, log_w, units, face_normal, face_projection;
  CRData data;
  bool on_face;
};

NewtonValue PowerFit::evaluate(const arma::vec& lambda) const {
  CRTilt tilt;
  double fn = R_PosInf;
  arma::vec gradient(Z.n_cols);
  arma::mat hessian(Z.n_cols, Z.n_cols);

  // The shared backtracking routine rejects trials outside the negative-power domain.
  if (compute(lambda, data, tilt)) {
    fn = tilt.objective;
    gradient = Z.t() * tilt.mass;
    hessian = crHessian(Z, tilt);
    if (gamma > 0.0 && arma::any(tilt.mass == 0.0)) {
      // Clipping can leave a gradient in directions the SVD would drop with
      // the active Hessian alone. A small ridge lets backtracking move there.
      hessian.diag() += 2e-9 * arma::norm(hessian, "inf");
    }
  } else {
    gradient.fill(NA_REAL);
    hessian.fill(NA_REAL);
  }

  return {fn, std::move(gradient), std::move(hessian)};
}

PowerFit::PowerFit(const GELInput& input, double gamma)
  : GELProblem(input), gamma(gamma), hellinger(gamma == -0.5), compute(hellinger ? hdTilt : crTilt),
    w(counts / N), log_w(n), face_normal(d, arma::fill::zeros), data{Z, w, log_w, face_projection, gamma} {
  if (!Z.is_finite()) stop("Non-finite centred observations.");
  if (!start.is_finite()) stop("Non-finite lambda_init.");
  // HD also uses the general power evaluation during residual refinement.
  if (hellinger) log_w = arma::log(w);
  else {
    const double log_N = std::log(N);
    for (int i = 0; i < n; ++i)
      log_w[i] = w[i] >= std::numeric_limits<double>::min() ? std::log(w[i]) : std::log(counts[i]) - log_N;
  }
  units = moments::columnUnits(Z);
  Z.each_row() /= units.t();
  // At a coordinate hull face, feasibility fixes every off-face probability at
  // zero. Optimise on the face directly, keeping the original reference masses.
  if (gamma > 0.0) {
    for (int j = 0; j < d; ++j) {
      const double lower = Z.col(j).min();
      const double upper = Z.col(j).max();
      if (lower == 0.0 && upper > 0.0) face_normal[j] = -1.0;
      if (lower < 0.0 && upper == 0.0) face_normal[j] = 1.0;
    }
  }
  face_projection = Z * face_normal;
  on_face = arma::any(face_projection < 0.0);
  const double face_mass = on_face ? arma::accu(w.elem(arma::find(face_projection == 0.0))) : 1.0;
  start %= units;
  CRTilt tilt;
  const double initial_objective = on_face ? -arma::accu(w.elem(arma::find(face_projection < 0.0))) / (gamma + 1.0) : 0.0;
  if (!start.is_finite() ||
      (arma::any(start != 0.0) && (!compute(start, data, tilt) || tilt.objective > initial_objective)))
    start.zeros();

  // Keep the tighter residual target and the original relative stopping rules.
  stopping.thresh *= face_mass;
  stopping.grad_tol = 0.125 * control.grad_tol * face_mass;
  if (!hellinger) {
    if (stopping.step_tol == 0.0) stopping.step_tol = -1.0;
    if (stopping.f_tol == 0.0) stopping.f_tol = -1.0;
  }
}

List PowerFit::finish(const List& opt) {
  CRTilt tilt;
  NumericVector par = opt["par"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem =*/ true);
  int exitcode = opt["convergence"];
  // Certify the stopping point by the moment residual, refining it if necessary.
  double certified = 0.0;
  if (exitcode <= 1 && lambda.is_finite()) {
    // HD retains a partial refinement. General powers require certification
    // before replacing the multiplier returned by Newton.
    arma::vec refined = lambda;
    const bool success = crRefine(refined, data, control.grad_tol, control.itermax, certified);
    if (success || hellinger) lambda = refined;
    if (success) exitcode = 0;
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
  arma::vec original_lambda = lambda / units;
  double score = R_NegInf, root_A = NA_REAL;
  double gradnorm = NA_REAL;
  arma::vec p;

  const bool valid_tilt = compute(lambda, data, tilt);
  const double S = valid_tilt ? arma::accu(tilt.mass) : 0.0;
  const bool valid = std::isfinite(S) && S > 0.0;
  const bool require_positive = gamma < 0.0;
  const double resolution = std::sqrt(std::numeric_limits<double>::epsilon());
  bool near_face = false;
  if (valid) {
    p = tilt.mass / S;
    const arma::vec moment = Z.t() * p;
    const double residual = arma::norm(moment, 2);
    gradnorm = arma::norm(moment % units, 2);
    const double tol = hellinger
      ? std::max({control.grad_tol, 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, arma::norm(arma::abs(Z).t() * p, 2)), certified})
      : std::max(crTolerance(data, tilt, S, control.grad_tol), certified);

    // A rounded projection or a loss of visible rank signals a possible face.
    // Only the independent geometry check can turn this into a hull diagnosis.
    const double min_s = tilt.s.min();
    const double max_s = tilt.s.max();
    const bool one_sided = min_s > 0.0 || max_s < 0.0 ||
      (require_positive && ((min_s < 0.0 && max_s == 0.0) || (min_s == 0.0 && max_s > 0.0)));
    const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
    const bool tiny_mass = p.min() <= resolution;
    const bool ambiguous = (require_positive || tiny_mass) && moments::supportRankAmbiguous(Z, p, units, X, target, tol);
    near_face = residual > resolution || (require_positive ? tiny_mass : ambiguous);
    const moments::Sign sign = require_positive ? moments::Sign::positive : moments::Sign::nonnegative;
    if (exitcode == 0 && (one_sided || !original_lambda.is_finite() || !std::isfinite(gradnorm) ||
                          residual > tol || moments::massError(p, sign) > resolution || (require_positive && ambiguous))) {
      exitcode = 3;
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Clipped fits can use zero masses on a supporting face. Require strict
  // separation to certify infeasibility for that branch.
  if ((exitcode != 0 || near_face || moments::illConditioned(Z)) &&
      moments::hullInfeasible(z, mu, Z, units, lambda, require_positive)) {
    exitcode = 5;
    original_lambda.fill(NA_REAL);
    gradnorm = NA_REAL;
    if (control.verbose) warning("%s", hellinger ? "HD: A separating plane rules out a finite full-support tilt." : "CR: A separating plane rules out a feasible fit.");
  }

  // At stationarity A=sum(w*t^(gamma+1)) equals S=sum(w*t). Applying the
  // dual value transformation to A keeps the small score near the weighted mean.
  if (exitcode == 0) {
    if (hellinger) {
      root_A = std::sqrt(arma::dot(w, tilt.reciprocal));
      score = N * (2.0 * tilt.objective / (1.0 + root_A));
    } else score = crScore(crLogA(tilt, gamma + 1.0), gamma, N);
    if (!std::isfinite(score)) {
      exitcode = 3;
      score = R_NegInf;
    }
  }
  if (control.verbose && exitcode == 3) warning("%s: Could not verify the probability mass and moment constraints.", hellinger ? "HD" : "CR");

  RObject wts = R_NilValue;
  if (return_weights) {
    if (exitcode == 5) wts = NumericVector(n);
    else if (valid) wts = NumericVector(p.begin(), p.end());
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
          (gamma > 0.0 && crCrossesFace(Z, p, direction, control.grad_tol));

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
        if (hellinger) first = -N * (root_A * slope);
        else if (!crosses_face) first = -N * (std::exp(-gamma * log_S) * slope);
        if (available && !(gamma > 1.0 && tilt.at_knot)) {
          if (hellinger) {
            const double half_slope = 0.5 * slope;
            const double curvature = root_A * root_A * arma::dot(direction, solved) + half_slope * half_slope;
            second = -N * (root_A * curvature);
          } else {
            const double correction = gamma * slope;
            const double curvature = arma::dot(direction, solved) + correction * correction / S;
            second = -N * (std::exp((1.0 - gamma) * log_S) * curvature);
          }
        } else if (control.verbose) {
          warning("%s: Could not compute the second directional derivative.", hellinger ? "HDCPP" : "CRCPP");
        }
        if (!hellinger) {
          if (!std::isfinite(first)) first = NA_REAL;
          if (!std::isfinite(second)) second = NA_REAL;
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

} // namespace

List fitPower(const GELInput& input, double gamma) {
  if (gamma == 0.0) return ExponentialFit(input).solve();
  return PowerFit(input, gamma).solve();
}
