// Cressie--Read (CR) family of generalised empirical likelihood fits for a mean.
//
// With normalised counts w_i, implied probabilities p_i and ratios r_i = p_i / w_i,
// a member minimises sum_i w_i h(r_i) subject to sum_i p_i = 1 and
// sum_i p_i (z_i - mu) = 0, where for the power gamma
//   h(r) = [r^(gamma + 1) - 1 - (gamma + 1)(r - 1)] / [gamma (gamma + 1)],
// read as its limits at gamma = 0 and -1 (Newey and Smith, 2004; Schennach, 2007).
// The dual tilts the counts by a power of an affine function of the multipliers.
// CRCPP() is the only entry. It selects a dedicated dual for the special cases:
//   ratio bounds  joint mass and moment dual for every member (BoundedGEL);
//   gamma =  1    Euclidean likelihood: the probabilities are linear in lambda,
//                 so the fit solves one linear system (fitEuclidean);
//   gamma = -1    empirical likelihood: the logarithmic dual, optionally with a
//                 Taylor-extended logarithm below a cutoff, which keeps the dual
//                 finite outside the hull; the quartic extension is also
//                 self-concordant (Owen, 2013) (EmpiricalFit);
//                 quartic = true replaces -log x by its quartic Taylor polynomial
//                 about one, so the mass multiplier joins lambda (QuarticFit);
//   gamma =  0    exponential tilting: the log-sum-exp dual (ExponentialFit);
//   otherwise     the power tilt, with a dedicated form at gamma = -1/2 (PowerFit).

#include "smoothemplik.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

using namespace Rcpp;

namespace {

const char* const boundary_message =
  "The target is on a boundary of the positive-weight support, so no strictly positive probabilities satisfy the moment conditions.";

struct GELInput {
  NumericMatrix z;
  NumericVector ct, mu, lambda_init;
  bool return_weights, deriv;
  NewtonControl control;
};

// A Newton-based fit supplies its objective and certification. Fit-local data survive
// from preparation through certification, so nested fits cannot overwrite each other.
struct GELProblem : GELInput {
  explicit GELProblem(const GELInput& input);
  virtual ~GELProblem() = default;
  List solve();
  virtual NewtonValue evaluate(const arma::vec& par, bool hessian) const = 0;
  // A fit whose dual is unbounded outside the hull stops as soon as its iterate
  // certifies a separating plane (a theorem of the alternative for the weights).
  virtual bool separated(const arma::vec&) const { return false; }
  virtual List finish(const List& opt) = 0;

  int n, d;
  arma::vec counts, start;
  double N;
  arma::rowvec target;
  arma::mat Z;
  NewtonControl stopping;
  bool certifies_primal = true;
  bool full_support = true;  // Whether the hull check rules out strictly positive probabilities only
};

GELProblem::GELProblem(const GELInput& input)
  : GELInput(input), n(z.nrow()), d(z.ncol()), counts(ct.begin(), n, false), start(lambda_init.begin(), d),
    N(arma::accu(counts)), target(mu.begin(), d), Z(z.begin(), n, d), stopping(control) {
  if (!counts.is_finite() || arma::any(counts <= 0.0)) stop("Only finite, strictly positive weights are expected.");
  if (!std::isfinite(N) || N <= 0.0) stop("Total weight must be finite and positive.");
  Z.each_row() -= target;
  if (!Z.is_finite()) stop("Non-finite centred observations.");
}

List GELProblem::solve() {
  List opt = stopping.minimise(start, [&](const arma::vec& par, bool hessian) { return evaluate(par, hessian); },
                               [&](const arma::vec& par) { return separated(par); });
  // Ordinary GEL members have an independent mass and moment certificate in finish().
  // Let that certificate decide a stalled iterate. A shifted or Taylor log has its own dual.
  if (as<int>(opt["convergence"]) == 2 && certifies_primal) opt["convergence"] = 0;
  List fit = finish(opt);

  // The optimiser explains the codes that it sets (1, 2, and 4). The certificate decides the others.
  const int exitcode = fit["exitcode"];
  std::string message = opt["message"];
  if (exitcode == 0) {
    message = "Successful convergence.";
  } else if (exitcode == 3) {
    message = "Could not verify the probability mass and moment constraints.";
  } else if (exitcode == 5 && full_support) {
    message = "A separating plane shows that the target is not in the relative interior of the convex hull of the observations, "
              "so no strictly positive probabilities satisfy the moment conditions.";
  } else if (exitcode == 5) {
    message = "A separating plane shows that the target is outside the convex hull of the observations, "
              "so no probabilities satisfy the moment conditions.";
  }
  fit.push_back(message, "message");
  return fit;
}

// The unit ray from the weighted mean towards the target, in working columns equal to the
// centred moments divided by units, scaled to unit length in the original units. A ray within
// rounding of zero has no direction: the target is the weighted mean, and both directional
// derivatives are zero by convention.
bool targetRay(const arma::mat& Z, const arma::vec& w, const arma::vec& units, arma::vec& direction) {
  direction = -Z.t() * w;
  const arma::vec magnitude = arma::abs(Z).t() * w;
  const double rounding = std::max<double>(8, Z.n_rows) * std::numeric_limits<double>::epsilon();
  if (arma::all(arma::abs(direction) <= rounding * magnitude)) return false;
  direction /= arma::norm(direction % units, 2);
  return true;
}

// Second directional derivative of a profiled score l(t) = min_theta F(theta; t), where moving
// the target by t along the ray lowers every linear predictor X_i theta by t d'theta. With row
// terms phi_i, mass_i = -phi_i' and curvature_i = phi_i'', the envelope theorem gives the first
// derivative M d'theta, M = sum(mass), and the implicit-function theorem gives
//   l'' = S1 (d'theta)^2 - r'H^{-1}r,  r = M d - (d'theta) X'curvature,
// with S1 = sum(curvature) and H = X'diag(curvature)X. In a joint dual, X has a leading column
// of ones and d a zero there, so X'curvature = H e_1 and l'' = -M^2 d'H^{-1}d. Every member is
// an instance: EL in lambda alone, the others in the joint mass and moment multipliers.
// The pseudo-inverse option keeps EL's minimum-norm answer for a singular Hessian.
bool raySecondDerivative(const arma::mat& X, const arma::vec& curvature, double mass, double slope,
                         const arma::vec& d, double& second, bool pseudo_inverse = false) {
  const arma::mat H = X.t() * (X.each_col() % curvature);
  const arma::vec r = mass * d - slope * (X.t() * curvature);
  arma::vec solved;
  bool ok = arma::solve(solved, H, r, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx);
  if (!ok && pseudo_inverse) {
    arma::mat inverse;
    ok = arma::pinv(inverse, H);
    if (ok) solved = inverse * r;
  }
  if (ok) second = arma::accu(curvature) * slope * slope - arma::dot(r, solved);
  return ok;
}


// ---- General powers: exponential tilting (gamma = 0) and power tilts ----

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
  // In any order, the rounding error of a sum of n terms is at most n eps times the sum of their sizes (Higham,
  // 2002, Section 3.1). It approaches this bound if equal observations follow one another, as in grouped data.
  return std::max({grad_tol, std::max<double>(64, magnitude.n_rows) * eps * std::max(1.0, moment_scale),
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

  // A small value cancels between amax, which carries log(ct), and log(su), even when some tilts
  // are large. Sum its deviation from zero directly: |fn| < 1 bounds every ct * exp(s) by e.
  if (std::abs(fn) < 1.0) {
    double delta = 0.0;
    for (arma::uword j = 0; j < s.n_elem; ++j)
      delta += ct[j] * std::expm1(s[j]);
    if (std::isfinite(delta)) fn = std::log1p(delta);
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
  NewtonValue evaluate(const arma::vec& lambda, bool hessian) const override;
  bool separated(const arma::vec& lambda) const override;
  List finish(const List& opt) override;
  arma::vec w, log_w, units;
};

NewtonValue ExponentialFit::evaluate(const arma::vec& lambda, bool hessian) const {
  double fn;
  arma::vec p;
  arma::vec g(Z.n_cols);
  arma::mat h;
  double gradient_scale = 0.0;

  if (ETtilt(lambda, Z, w, log_w, fn, p)) {
    g = Z.t() * p;                   // Tilted mean
    if (hessian) {
      h = ETcov(Z, p, g);            // Tilted covariance
      gradient_scale = arma::norm(arma::abs(Z).t() * p, 2);
    }
  } else {
    fn = R_PosInf;                   // Let line search reject this trial
    g.fill(NA_REAL);
    if (hessian) h.set_size(Z.n_cols, Z.n_cols).fill(NA_REAL);
  }

  return {fn, std::move(g), std::move(h), 0.0, gradient_scale};
}

ExponentialFit::ExponentialFit(const GELInput& input)
  : GELProblem(input), w(counts / N), log_w(arma::log(counts) - std::log(N)), units(moments::columnUnits(Z)) {
  // Newton steps are affine-invariant, but the pseudo-inverse of the Hessian discards relatively small
  // singular values, so the multiplier works in comparable column units.
  Z.each_row() /= units.t();
  moments::removeRounding(Z, z, mu, units);
  stopping.keep_flat = true;
  start %= units;
  // Decide the starting lambda: use zero if the proposed value is worse
  if (arma::any(start != 0.0)) {
    double f1;
    arma::vec p1;
    if (!ETtilt(start, Z, w, log_w, f1, p1) || f1 > 0.0) start.zeros();
  }
}

bool ExponentialFit::separated(const arma::vec& lambda) const {
  return moments::separatesDirection(z, mu, Z, units, lambda, true);
}

List ExponentialFit::finish(const List& opt) {
  NumericVector par = opt["par"];
  const int it = opt["counts"];
  int exitcode = opt["convergence"];
  const arma::vec lambda(par.begin(), d);

  // Evaluate the log-partition function and probabilities at the solution
  double phi;
  arma::vec p;
  const bool valid = ETtilt(lambda, Z, w, log_w, phi, p);

  double logelr = R_NegInf;
  double gradnorm = NA_REAL;
  const double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
  const double resolution = std::sqrt(std::numeric_limits<double>::epsilon());
  bool near_face = false;

  if (valid) {
    const arma::vec m = Z.t() * p;
    gradnorm = arma::norm(m % units, 2);

    // As in the optimiser, check the moments in the comparable column units, so a small column
    // cannot hide an imbalance. Report the gradient in the original units. The rounding error of s = Z lambda
    // is proportional to |Z| |lambda|, because large terms may cancel, and the mass exp(s) inherits it. That of
    // a sum grows with the number of its terms.
    const double terms = std::max(1.0, n / 64.0);
    const arma::vec sensitivity = terms + arma::abs(Z) * arma::abs(lambda);
    const double tol = std::max(control.grad_tol,
                                roundoff * std::max(terms, arma::norm(arma::abs(Z).t() * (p % sensitivity), 2)));
    const double residual = arma::norm(m, 2);
    near_face = p.min() <= resolution || residual > resolution;

    // The probabilities are normalised exponentials, so only the moments need a check. Close to a face,
    // probabilities can underflow to zero, and the rank test decides whether the others suffice.
    if (exitcode == 0) {
      if (!std::isfinite(gradnorm) || residual > tol) {
        exitcode = 3;
      } else if (p.min() <= resolution) {
        const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
        if (moments::supportRankAmbiguous(Z, p, units, X, target, tol)) exitcode = 3;
      }
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Tiny residuals can occur on a proper face or in a nearly dependent moment
  // direction. Only the original observations can verify a separating plane.
  if (exitcode == 5 || ((exitcode != 0 || near_face || moments::illConditioned(Z)) &&
                        moments::hullInfeasible(z, mu, units, lambda, true))) {
    exitcode = 5;
    par = NumericVector(d, NA_REAL);
    gradnorm = NA_REAL;
  } else {
    const arma::vec original_lambda = lambda / units;
    par = NumericVector(original_lambda.begin(), original_lambda.end());
  }
  if (valid && exitcode != 5) logelr = N * phi;
  if (!std::isfinite(logelr)) {
    logelr = R_NegInf;
    if (exitcode == 0) exitcode = 3;
  }

  // Implied probabilities if asked for
  Rcpp::RObject wts = R_NilValue;
  if (return_weights) {
    if (exitcode == 5) wts = NumericVector(n);
    else if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // In the joint dual, ET has the moment multiplier -lambda and the curvature p.
  Rcpp::RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL, second = NA_REAL;
    arma::vec direction;
    if (exitcode == 0 && !targetRay(Z, w, units, direction)) {
      first = second = 0.0;
    } else if (exitcode == 0) {
      const double slope = -arma::dot(lambda, direction);
      first = N * slope;
      const arma::mat X = arma::join_horiz(arma::ones<arma::vec>(n), Z);
      if (raySecondDerivative(X, p, 1.0, slope, arma::join_vert(arma::vec{0.0}, direction), second)) second *= N;
      else if (control.verbose) warning("ET: Could not compute the second directional derivative.");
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

// Every other power, including the Hellinger distance at gamma = -1/2, uses the power tilt.
struct PowerFit final : GELProblem {
  PowerFit(const GELInput& input, double gamma);
  NewtonValue evaluate(const arma::vec& lambda, bool hessian) const override;
  bool separated(const arma::vec& lambda) const override;
  List finish(const List& opt) override;
  const double gamma;
  const char* label;
  arma::vec w, log_w, units, face_normal, face_projection;
  CRData data;
  bool on_face;
};

NewtonValue PowerFit::evaluate(const arma::vec& lambda, bool hessian) const {
  CRTilt tilt;
  double fn = R_PosInf;
  arma::vec gradient(Z.n_cols);
  arma::mat H;
  double gradient_scale = 0.0;

  // The shared backtracking routine rejects trials outside the negative-power domain.
  if (crTilt(lambda, data, tilt)) {
    fn = tilt.objective;
    gradient = Z.t() * tilt.mass;
    if (hessian) {
      gradient_scale = arma::norm(arma::abs(Z).t() * arma::abs(tilt.mass), 2);
      H = crHessian(Z, tilt);
      // Clipping can leave a gradient in directions the SVD would drop with
      // the active Hessian alone. A small ridge lets backtracking move there.
      if (gamma > 0.0 && arma::any(tilt.mass == 0.0)) H.diag() += 2e-9 * arma::norm(H, "inf");
    }
  } else {
    gradient.fill(NA_REAL);
    if (hessian) H.set_size(Z.n_cols, Z.n_cols).fill(NA_REAL);
  }

  return {fn, std::move(gradient), std::move(H), 0.0, gradient_scale};
}

PowerFit::PowerFit(const GELInput& input, double gamma)
  : GELProblem(input), gamma(gamma), label(gamma == -0.5 ? "HD" : "CR"), w(counts / N), log_w(n),
    face_normal(d, arma::fill::zeros), data{Z, w, log_w, face_projection, gamma} {
  full_support = gamma < 0.0;  // Positive powers clip the tilt, so their probabilities can be zero
  const double log_N = std::log(N);
  for (int i = 0; i < n; ++i)
    log_w[i] = w[i] >= std::numeric_limits<double>::min() ? std::log(w[i]) : std::log(counts[i]) - log_N;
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
  moments::removeRounding(Z, z, mu, units);  // Only now, because the search for a face relies on exact zeros
  const double face_mass = on_face ? arma::accu(w.elem(arma::find(face_projection == 0.0))) : 1.0;
  start %= units;
  CRTilt tilt;
  const double initial_objective = on_face ? -arma::accu(w.elem(arma::find(face_projection < 0.0))) / (gamma + 1.0) : 0.0;
  if (!start.is_finite() ||
      (arma::any(start != 0.0) && (!crTilt(start, data, tilt) || tilt.objective > initial_objective)))
    start.zeros();

  // Keep the tighter residual target. The default zero step and objective tolerances end
  // the search only when an iterate stalls exactly, which happens at the solution and on a
  // hull face, where the multiplier diverges ever more slowly. The final moment test
  // refines and certifies whatever multiplier the optimiser returns.
  stopping.thresh *= face_mass;
  stopping.grad_tol = 0.125 * control.grad_tol * face_mass;
}

bool PowerFit::separated(const arma::vec& lambda) const {
  return !on_face && moments::separatesDirection(z, mu, Z, units, lambda, full_support);
}

List PowerFit::finish(const List& opt) {
  CRTilt tilt;
  NumericVector par = opt["par"];
  arma::vec lambda(par.begin(), d, /*copy_aux_mem =*/ true);
  int exitcode = opt["convergence"];
  // Certify the stopping point by the moment residual, refining it if necessary.
  // A refinement replaces the multiplier returned by Newton only once certified.
  double certified = 0.0;
  if (exitcode <= 1 && lambda.is_finite()) {
    arma::vec refined = lambda;
    if (crRefine(refined, data, control.grad_tol, control.itermax, certified)) {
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
  arma::vec original_lambda = lambda / units;
  double score = R_NegInf;
  double gradnorm = NA_REAL;
  arma::vec p;

  const bool valid_tilt = crTilt(lambda, data, tilt);
  const double S = valid_tilt ? arma::accu(tilt.mass) : 0.0;
  const bool valid = std::isfinite(S) && S > 0.0;
  const double resolution = std::sqrt(std::numeric_limits<double>::epsilon());
  bool near_face = false;
  if (valid) {
    p = tilt.mass / S;
    const arma::vec moment = Z.t() * p;
    const double residual = arma::norm(moment, 2);
    gradnorm = arma::norm(moment % units, 2);
    const double tol = std::max(crTolerance(data, tilt, S, control.grad_tol), certified);

    // A rounded projection or a loss of visible rank signals a possible face.
    // Only the independent geometry check can turn this into a hull diagnosis.
    const double min_s = tilt.s.min();
    const double max_s = tilt.s.max();
    const bool one_sided = min_s > 0.0 || max_s < 0.0 ||
      (full_support && ((min_s < 0.0 && max_s == 0.0) || (min_s == 0.0 && max_s > 0.0)));
    const arma::mat X(z.begin(), n, d, /*copy_aux_mem =*/ false);
    const bool tiny_mass = p.min() <= resolution;
    const bool ambiguous = (full_support || tiny_mass) && moments::supportRankAmbiguous(Z, p, units, X, target, tol);
    near_face = residual > resolution || (full_support ? tiny_mass : ambiguous);
    if (exitcode == 0 && (one_sided || !original_lambda.is_finite() || !std::isfinite(gradnorm) ||
                          residual > tol || (full_support && ambiguous))) {
      exitcode = 3;
    }
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Clipped fits can use zero masses on a supporting face. Require strict
  // separation to certify infeasibility for that branch.
  if (exitcode == 5 || ((exitcode != 0 || near_face || moments::illConditioned(Z)) &&
                        moments::hullInfeasible(z, mu, units, lambda, full_support))) {
    exitcode = 5;
    original_lambda.fill(NA_REAL);
    gradnorm = NA_REAL;
  }

  // At stationarity A=sum(w*t^(gamma+1)) equals S=sum(w*t). Applying the
  // dual value transformation to A keeps the small score near the weighted mean.
  if (valid && exitcode != 5) score = crScore(crLogA(tilt, gamma + 1.0), gamma, N);
  if (!std::isfinite(score)) {
    score = R_NegInf;
    if (exitcode == 0) exitcode = 3;
  }

  RObject wts = R_NilValue;
  if (return_weights) {
    if (exitcode == 5) wts = NumericVector(n);
    else if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // In the joint dual the moment multiplier is -S^(-gamma) lambda and the curvature is
  // S^(gamma - 1) times that of the power tilt, with normalised masses.
  RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL;
    double second = NA_REAL;
    arma::vec direction;
    if (exitcode == 0 && !targetRay(Z, w, units, direction)) {
      first = second = 0.0;
    } else if (exitcode == 0) {
      const double log_S = std::log(S);
      const double slope = -std::exp(-gamma * log_S) * arma::dot(lambda, direction);
      const arma::mat X = arma::join_horiz(arma::ones<arma::vec>(n), Z);
      const arma::vec curvature = std::exp((gamma - 1.0) * log_S) * tilt.curvature;
      const arma::vec joint_direction = arma::join_vert(arma::vec{0.0}, direction);

      // A ray directed across a hull face has no two-sided derivative.
      // The clipped optimum can have a non-unique normal moment multiplier there.
      bool crosses_face = (on_face && arma::dot(direction, face_normal) != 0.0) ||
        (gamma > 0.0 && crCrossesFace(Z, p, direction, control.grad_tol));
      const bool available = !crosses_face && raySecondDerivative(X, curvature, 1.0, slope, joint_direction, second);
      if (!crosses_face && !available && gamma > 0.0 && arma::any(tilt.mass == 0.0)) {
        // For an oblique face, check that the ray lies in the span of the active moments.
        const arma::mat hessian = X.t() * (X.each_col() % curvature);
        arma::mat inverse;
        if (arma::pinv(inverse, hessian)) {
          const double residual = arma::norm(hessian * (inverse * joint_direction) - joint_direction, 2);
          crosses_face = residual > std::sqrt(std::numeric_limits<double>::epsilon()) * arma::norm(direction, 2);
        }
      }
      if (!crosses_face) first = N * slope;
      if (available && !(gamma > 1.0 && tilt.at_knot)) {
        second *= N;
      } else {
        second = NA_REAL;
        if (control.verbose) warning("%s: Could not compute the second directional derivative.", label);
      }
      if (!std::isfinite(first)) first = NA_REAL;
      if (!std::isfinite(second)) second = NA_REAL;
    }
    derivs = NumericVector::create(first, second);
  }

  const NumericVector lambda_r(original_lambda.begin(), original_lambda.end());
  return List::create(_["logelr"] = score, _["lam"] = lambda_r, _["wts"] = wts, _["deriv"] = derivs,
                      _["exitcode"] = exitcode, _["iter"] = opt["counts"], _["ndec"] = opt["ndec"],
                      _["gradnorm"] = gradnorm);
}


// ---- Euclidean likelihood (gamma = 1) ----

// Weighted Euclidean likelihood with analytical solution.
// ct and vt have already been processed and normalised in R.
// All variance weights must be strictly positive.

List fitEuclidean(const arma::mat& z, const arma::vec& mu, const arma::vec& ct, const arma::vec& vt,
                  bool return_weights) {
  const arma::uword n = z.n_rows, k = z.n_cols;
  if (vt.n_elem != n) stop("The length of vt must match the number of rows in z.");

  // Default output in case of failure
  double logelr = R_NegInf;
  arma::vec lam(k, arma::fill::value(arma::datum::inf));

  Rcpp::RObject wts = R_NilValue;
  if (return_weights) wts = NumericVector(n, NA_REAL);

  double f_root = NA_REAL;
  int exitcode = 3;

  // Heart of EuL: compute lambda and the Euclidean discrepancy.
  // Work relative to an observation so a distant target cannot erase
  // variation when computing the covariance of the sample.
  const arma::rowvec anchor = z.row(0);
  const arma::mat centred = z.each_row() - anchor;
  const arma::vec target = mu - anchor.t();
  const arma::vec m = centred.t() * ct - target;
  const arma::vec mv = centred.t() * vt;
  const arma::mat zcv = centred.each_row() - mv.t();

  // The multiplier of the moments X solves a linear system with their covariance matrix. Squaring the
  // moments halves the number of correct digits, so a poorly conditioned matrix is not trusted.
  const double eps = std::numeric_limits<double>::epsilon();
  arma::vec sol, zlam;
  auto solveMoments = [&](arma::mat X, const arma::vec& shift) {
    X.each_row() -= vt.t() * X;  // The first centring leaves rounding errors, which a large multiplier magnifies
    const arma::mat Omega = X.t() * (X.each_col() % vt);
    sol.zeros(Omega.n_cols);
    if (!Omega.is_empty() && (arma::rcond(Omega) < std::sqrt(eps) ||
        !arma::solve(sol, Omega, shift, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))) return false;
    zlam = -X * sol;
    return true;
  };

  // Balance the covariance by the power-of-two units of the spread of each column on its support: unlike the
  // distance to a remote target, the spread sets the scale of the covariance. The division is exact.
  const arma::vec spread = moments::columnUnits(zcv.rows(arma::find(vt != 0.0)));
  arma::vec error(k, arma::fill::zeros);
  if (solveMoments(zcv.each_row() / spread.t(), m / spread)) {
    lam = -sol / spread;
  } else {
    // Linearly dependent moments leave directions in which the observations vary only by rounding errors. As in
    // moments::removeRounding(), these errors move no singular value by more than the noise if each column is
    // divided by its own error. The other directions suffice, because every generalised inverse of the covariance
    // matrix gives the same criterion (Newey and Smith, 2004, equation 2.3 and the proof of Theorem 2.1).
    arma::rowvec rounding = 8.0 * eps * (arma::max(arma::abs(z), 0) + arma::abs(anchor + mv.t()));
    rounding.replace(0.0, 1.0);
    const arma::mat measured = zcv.each_row() / rounding;
    const arma::vec shift = m / rounding.t();
    arma::mat left, right;
    arma::vec singular;
    if (arma::svd_econ(left, singular, right, measured.each_col() % arma::sqrt(vt), "right")) {
      const double noise = std::sqrt(static_cast<double>(k)) + n * eps * singular[0];
      const arma::uword rank = arma::accu(singular > noise);
      const arma::mat varying = right.head_cols(rank);
      const arma::mat whitening = varying.each_row() / singular.head(rank).t();
      // Weights that sum to one preserve a combination of moments that is constant in the sample, so the target must
      // have the same constant, up to the rounding errors of the mean and of the target, which can itself be a
      // computed mean. The errors of the data also tilt the directions, which matters in proportion to the
      // distance of the target.
      const double beside = arma::norm(shift - varying * (varying.t() * shift));
      const double distance = arma::norm(whitening.t() * shift);
      const arma::rowvec target_error = eps * (arma::sum(arma::abs(z), 0) + n * arma::abs(mu.t())) / rounding;
      const double allowance = noise * (arma::norm(ct, 1) + distance) + arma::norm(target_error);
      error = allowance * rounding.t();
      if (beside > allowance) {
        exitcode = n > k ? 2 : 1;
      } else if (solveMoments(measured * whitening, whitening.t() * shift)) {
        lam = -(whitening * sol) / rounding.t();
      }
    }
  }

  if (lam.is_finite()) {
    // Implied weights
    const arma::vec wvec = ct + vt % zlam;

    // Check the signed weights in comparable moment units. Rounding errors are proportional to the
    // size of the weights, which is one unless some of them are negative. Report the residual in the
    // original units alongside the fitted multiplier.
    const arma::vec units = moments::columnUnits(centred.each_row() - target.t());
    const arma::vec residual = centred.t() * wvec - target;
    f_root = arma::norm(residual, "inf");
    const double tolerance = std::sqrt(eps) * arma::norm(wvec, 1);
    const double score = -0.5 * arma::dot(vt, arma::square(zlam));
    if (std::isfinite(score)) logelr = score;
    if (std::isfinite(score) && std::isfinite(f_root) && arma::all(arma::abs(residual) <= tolerance * units + error) &&
        moments::massError(wvec, moments::Sign::signed_weights) <= tolerance) {
      exitcode = 0;
    }

    if (return_weights)
      wts = NumericVector(wvec.begin(), wvec.end());
  }

  const char* msgs[] = {
    "successful solution of the Euclidean likelihood equations",
    "more than ncol(z) observations with positive variance weights are needed to attain mu",
    "the moments are constant or linearly dependent, but mu does not satisfy the same restriction",
    "could not verify the signed weights, moment constraints, and score"
  };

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


// ---- Quartic empirical likelihood (gamma = -1, quartic) ----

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

// The deviation y = x - 1 solving phi'(x) = -u with u = 1 + w, i.e. y^3 - y^2 + y + w = 0.
// Taking w rather than u keeps a small deviation to full relative precision.
// With y = t + 1/3: t^3 + P t + Q = 0, P = 2/3 > 0 (unique real root), Q = w + 7/27.
// Stable Cardano form t = c - P/(3c), then two Newton polishing steps.
double qelDeviation(double w) {
  const double P = 2.0 / 3.0;
  const double P3 = P * P * P / 27.0;
  const double h = -(w + 7.0 / 27.0) / 2.0;
  const double r = h + (h >= 0.0 ? 1.0 : -1.0) * std::sqrt(h * h + P3);
  const double c = std::cbrt(r);
  double y = c - P / (3.0 * c) + 1.0 / 3.0;
  for (int k = 0; k < 2; ++k)
    y -= (((y - 1.0) * y + 1.0) * y + w) / ((3.0 * y - 2.0) * y + 1.0);
  return y;
}

// Objective, implied deviations y_i = x_i - 1, and curvature weights 1/phi''(x_i) at the given
// multipliers. G = [1, Zc] holds the column-scaled data centred at their weighted mean, so the
// deviations w = G theta of u from one have the weighted sum N theta[0], and the terms of order N
// in F cancel exactly. Since phi*(-u) = -u x - phi(x) and the cubic gives w y = -y^2 + y^3 - y^4,
//   F = lin'theta + sum_i ct_i y_i^2 (1/2 - 2 y_i / 3 + 3 y_i^2 / 4),  lin = N (0, -wm/sc),
// whose sum has only positive terms and keeps its relative precision near the weighted mean.
static bool QELeval(const arma::vec& theta, const arma::mat& G, const arma::vec& ct,
                    const arma::vec& lin, double& fn, arma::vec& y, arma::vec& w2, double* value_scale = nullptr) {
  const arma::vec w = G * theta;
  if (!w.is_finite()) return false;
  y.set_size(w.n_elem);
  for (arma::uword i = 0; i < w.n_elem; ++i) y[i] = qelDeviation(w[i]);
  const arma::vec y2 = y % y;
  w2 = 1.0 / (1.0 - 2.0 * y + 3.0 * y2);
  fn = arma::dot(lin, theta) + arma::dot(ct, y2 % (0.5 - y * (2.0 / 3.0) + 0.75 * y2));
  if (value_scale) *value_scale = arma::dot(arma::abs(lin), arma::abs(theta)) + arma::dot(ct, y2 % (0.5 + arma::abs(y) * (2.0 / 3.0) + 0.75 * y2));
  return std::isfinite(fn) && y.is_finite() && w2.is_finite();
}

struct QuarticFit final : GELProblem {
  explicit QuarticFit(const GELInput& input);
  NewtonValue evaluate(const arma::vec& theta, bool hessian) const override;
  List finish(const List& opt) override;
  arma::mat G;
  arma::vec lin;
  arma::rowvec wm, sc;
};

NewtonValue QuarticFit::evaluate(const arma::vec& theta, bool hessian) const {
  double fn, value_scale = 0.0, gradient_scale = 0.0;
  arma::vec y, w2;
  const int k = G.n_cols;
  if (!QELeval(theta, G, counts, lin, fn, y, w2, hessian ? &value_scale : nullptr)) {
    return {R_PosInf, arma::vec(k, arma::fill::value(NA_REAL)), hessian ? arma::mat(k, k, arma::fill::zeros) : arma::mat()};
  }
  // dF/dw_i = -ct_i y_i, so the gradient carries no terms of order N either.
  arma::vec g = lin - G.t() * (counts % y);
  arma::mat h;
  if (hessian) {
    h = G.t() * (G.each_col() % (counts % w2));
    gradient_scale = arma::norm(arma::abs(lin) + arma::abs(G).t() * arma::abs(counts % y), 2);
  }

  return {fn, std::move(g), std::move(h), value_scale, gradient_scale};
}

QuarticFit::QuarticFit(const GELInput& input) : GELProblem(input) {

  // Unlike EL, the dual is defined for every hypothesised mean, including distant ones, where the
  // columns of [1, z - mu] are nearly collinear. The optimiser therefore works with the data centred
  // at the weighted mean wm and scaled column-wise, and mu enters only through the linear term:
  //   u_i = 1 + eta + lambda'(z_i - mu) = 1 + etat + lambdat'(z_i - wm)/sc,
  //   etat = eta + lambda'(wm - mu),  lambdat = lambda % sc.
  // Newton steps are affine-invariant, so this changes only the rounding.
  wm = (counts.t() * Z) / N;                     // wm - mu
  arma::mat Zc = Z.each_row() - wm;                         // z - wm
  sc = moments::columnUnits(Zc).t();
  G = arma::join_horiz(arma::ones<arma::vec>(n), Zc.each_row() / sc);
  lin = N * arma::join_vert(arma::vec{0.0}, -(wm / sc).t());

  // Decide the starting multipliers: eta = 0 and the supplied lambda, or zero if it is worse
  const arma::vec lam = start;
  start.zeros(d + 1);
  arma::vec& theta = start;
  if (arma::any(lam != 0.0)) {
    theta[0] = arma::dot(lam, wm.t());
    theta.tail(d) = lam % sc.t();
    double f1;
    arma::vec y1, w1;
    if (!QELeval(theta, G, counts, lin, f1, y1, w1) || f1 > 0.0) theta.zeros();
  }
}

List QuarticFit::finish(const List& opt) {
  NumericVector par = opt["par"];
  const int it = opt["counts"];
  int exitcode = opt["convergence"];
  arma::vec theta(par.begin(), d + 1, /*copy_aux_mem =*/ true);

  // The relative-change stopping rules of the optimiser can stop before the constraints hold
  // when the statistic is very large; a few undamped Newton steps restore them.
  double fn;
  arma::vec y, w2;
  bool valid = QELeval(theta, G, counts, lin, fn, y, w2);
  auto relres = [&](const arma::vec& deviation) {
    arma::vec p = counts % (1.0 + deviation) / N;
    const double sp = std::max(1.0, arma::accu(arma::abs(p)));
    const double r0 = std::abs(arma::accu(p) - 1.0) / sp;
    const double r1 = arma::abs(Z.t() * p).max() / (sp * arma::abs(Z).max());  // Moments about mu
    return std::max(r0, r1);
  };
  if (valid) {
    for (int k = 0; k < 3 && relres(y) > 1e-10; ++k) {
      arma::vec g = lin - G.t() * (counts % y);
      arma::mat h = G.t() * (G.each_col() % (counts % w2));
      arma::vec step;
      if (!arma::solve(step, h, -g, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) break;
      double fn1;
      arma::vec y1, w1;
      if (!QELeval(theta + step, G, counts, lin, fn1, y1, w1) || relres(y1) >= relres(y)) break;
      theta += step; fn = fn1; y = y1; w2 = w1;
    }
  }

  // Back to the original multipliers
  arma::vec lambda = theta.tail(d) / sc.t();
  const double eta = theta[0] - arma::dot(lambda, wm.t());

  double logelr = R_NegInf;
  double gradnorm = NA_REAL;
  arma::vec p;

  if (valid) {
    p = counts % (1.0 + y) / N;
    arma::vec m = arma::join_vert(arma::vec{arma::accu(p) - 1.0}, Z.t() * p);
    gradnorm = arma::norm(m, 2);

    // Check the final residuals, allowing for floating-point error
    if (exitcode == 0 && !(p.is_finite() && std::isfinite(gradnorm) && relres(y) <= std::sqrt(std::numeric_limits<double>::epsilon()))) {
      exitcode = 3;
    }
    logelr = fn;
  } else if (exitcode == 0) {
    exitcode = 3;
  }

  // Implied probabilities if asked for (they may be negative)
  Rcpp::RObject wts = R_NilValue;
  if (return_weights) {
    if (valid) wts = NumericVector(p.begin(), p.end());
    else wts = NumericVector(n, NA_REAL);
  }

  // The quartic dual is joint in (eta, lambda), with masses p and curvature w / phi''(x).
  Rcpp::RObject derivs = R_NilValue;
  if (deriv) {
    double first = NA_REAL, second = NA_REAL;
    arma::vec direction;
    const arma::vec w = counts / N;
    if (exitcode == 0 && !targetRay(Z, w, arma::ones<arma::vec>(d), direction)) {
      first = second = 0.0;
    } else if (exitcode == 0) {
      const double mass = arma::accu(p);
      const double slope = arma::dot(lambda, direction);
      first = N * mass * slope;
      const arma::mat X = arma::join_horiz(arma::ones<arma::vec>(n), Z);
      if (raySecondDerivative(X, w % w2, mass, slope, arma::join_vert(arma::vec{0.0}, direction), second)) second *= N;
      else if (control.verbose) warning("QEL: Could not compute the second directional derivative.");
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


// ---- Empirical likelihood (gamma = -1) and ratio-bounded fits ----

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
        const double y = qelDeviation(-s);
        r = 1.0 + y;
        base = 1.0 + y * (3.0 * y - 2.0);
      } else if (gamma == -1.0 || gamma == -0.5) {
        base = 1.0 + gamma * s;
        r = 1.0 / base;
        if (gamma == -0.5) r *= r;
        if (value && gamma == -1.0) log_r = std::log1p(gamma * s) / gamma;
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
        else if (gamma == 0.0) *value += q[i] * std::expm1(s);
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

  NewtonValue objective(const arma::vec& theta, bool hessian) const {
    arma::vec p, curvature;
    double value = theta[0];
    tilt(X * theta, p, &curvature, &value);
    if (!hessian) return {value, gradient(p), arma::mat()};
    arma::vec magnitude = arma::abs(X).t() * arma::abs(p);
    magnitude[0] += 1.0;
    return {value, gradient(p), arma::mat(X.t() * (X.each_col() % curvature)), 0.0, arma::norm(magnitude, 2)};
  }
};

// Polish premature objective stops with a line search on the directional gradient.
// Doubling the step can leave a region of constant curvature when many rows are clipped.
void refineBoundedGEL(const BoundedGEL& fit, arma::vec& theta, arma::vec& offset, arma::vec& p, arma::vec& curvature,
                     arma::vec& g, double tolerance, int& iter, int itermax) {
  const double eps = std::numeric_limits<double>::epsilon();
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
        const double cutoff = std::sqrt(eps) * singular[0];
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
    const double change = arma::norm(right * step, "inf"), size = std::max(1.0, arma::norm(theta, "inf"));
    if (!trial_g.is_finite() || !std::isfinite(change)) break;
    if (change <= 4.0 * eps * size && arma::norm(trial_g, "inf") >= 0.75 * error) break;
    theta += right * step;
    // If the observations form a thin cloud, large terms of X * theta cancel, and a double cannot store theta precisely
    // enough. The offsets are small, so they keep the effect of a small change that is lost in theta.
    if (change <= std::sqrt(eps) * size) offset += right * direction; else offset = fit.X * theta;
    fit.tilt(offset, p, &curvature);
    g = fit.gradient(p);
  }
}

// Near a CR pole a few ulps in X * theta can move an appreciable probability.
// Invert both limits of that round-off interval, then find exact calibration
// inside the resulting probability intervals. The corrected probabilities
// satisfy the bounded KKT conditions to the same precision as the dual scores.
bool calibrateRoundedGEL(const BoundedGEL& fit, const arma::vec& theta, const arma::vec& offset, arma::vec& p,
                         arma::vec& g, double tolerance) {
  const double eps = std::numeric_limits<double>::epsilon();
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
  arma::vec par(fit.X.n_cols, arma::fill::zeros), shift(p.n_elem, arma::fill::zeros), corrected, curvature;
  projection.tilt(shift, corrected, &curvature);
  arma::vec residual = fit.gradient(corrected);
  int iter = 0;
  refineBoundedGEL(projection, par, shift, corrected, curvature, residual, tolerance, iter, 24);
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
  // Scaled columns may exceed one in magnitude, and the rounding of a projection grows with them.
  const double magnitude = std::max({1.0, Z.max(), -Z.min()});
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
    const double rounding = std::numeric_limits<double>::epsilon() * std::max<double>(128 * Z.n_cols, Z.n_rows);
    if (minimum > rounding * magnitude) return true;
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
                   const NewtonControl& control) {
  const arma::uword d = z.ncol();
  arma::mat X(z.nrow(), d + 1);
  X.col(0).ones();
  const arma::mat observations(z.begin(), z.nrow(), d, false, true);
  const arma::rowvec target(mu.begin(), d);
  arma::mat Z(X.colptr(1), X.n_rows, d, false, true);
  Z = observations.each_row() - target;
  if (!Z.is_finite()) stop("Non-finite centred observations.");
  const double eps = std::numeric_limits<double>::epsilon();
  const double rounding = std::max<double>(64, X.n_rows) * eps;  // Of the sums over the observations
  const double tolerance = std::min(std::sqrt(eps), std::max(rounding, control.grad_tol));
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
    arma::accu(mass_lower) > 1.0 + rounding || arma::accu(mass_upper) < 1.0 - rounding;
  bool valid = false;
  std::string failure;
  double f_root = NA_REAL;
  arma::vec p;
  if (!infeasible) {
    // Use the same column units as the unbounded fits. Keep the intercept in
    // probability units and convert only the moment multipliers on return.
    const arma::vec units = moments::columnUnits(Z);
    Z.each_row() /= units.t();
    moments::removeRounding(Z, z, mu, units);
    const BoundedGEL fit(X, q, v, lower, capped_upper, gamma, quartic);
    arma::vec theta(d + 1, arma::fill::zeros);
    theta.tail(d) = multiplier_sign * arma::vec(lambda_init.begin(), d) % units;
    if (arma::any(theta != 0.0)) {
      const double initial = fit.objective(theta, false).value, origin = fit.objective(arma::zeros(d + 1), false).value;
      if (!std::isfinite(initial) || initial > origin) theta.zeros();
    }
    // Reserve room for directional refinement after the initial Newton solve.
    NewtonControl stopping = control;
    stopping.itermax = gamma < -1.0 ? std::min(16, control.itermax) : control.itermax - std::min(24, control.itermax / 3);
    List opt = stopping.minimise(theta, [&](const arma::vec& trial, bool hessian) { return fit.objective(trial, hessian); });
    iter = opt["counts"];
    ndec = opt["ndec"];
    // The refinement below solves its own equations, so it can still complete a search whose Newton step failed.
    if (as<int>(opt["convergence"]) == 4) failure = as<std::string>(opt["message"]);
    const NumericVector par = opt["par"];
    theta = arma::vec(par.begin(), par.size());  // A copy, because the refinement works in place
    arma::vec curvature, offset = X * theta;
    fit.tilt(offset, p, &curvature);
    arma::vec g = fit.gradient(p);

    if (g.is_finite() && arma::norm(g, "inf") > tolerance)
      refineBoundedGEL(fit, theta, offset, p, curvature, g, tolerance, iter, control.itermax);

    const bool corrected = !quartic && v.is_empty() && (gamma < -1.0 || gamma > 1.0) && control.itermax > 1 &&
      g.is_finite() && arma::norm(g, "inf") > tolerance && calibrateRoundedGEL(fit, theta, offset, p, g, tolerance);

    // A small decrement or a stationary objective is insufficient. Verify the
    // returned probabilities directly before reporting a likelihood value.
    valid = theta.is_finite() && p.is_finite() && (require_positive ? arma::all(p > 0.0) : arma::all(p >= 0.0)) &&
      arma::all(p >= (1.0 - 64.0 * eps) * mass_lower) && arma::all(p <= (1.0 + 64.0 * eps) * mass_upper) &&
      g.is_finite() && arma::norm(g, "inf") <= tolerance;
    if (!valid)
      infeasible = boundedGELSeparated(Z, mass_lower, mass_upper, theta.tail(d));
    if ((!valid || (require_positive && p.min() < 64.0 * eps)) && !infeasible)
      infeasible = moments::hullInfeasible(z, mu, units, theta.tail(d), require_positive);
    if (!valid && !infeasible && !failure.empty()) {
      // The refinement could not complete the search either, and it may have diverged. Return to the last Newton iterate.
      theta = arma::vec(par.begin(), par.size());
      fit.tilt(X * theta, p);
      g = fit.gradient(p);
    }

    const arma::vec lambda = multiplier_sign * theta.tail(d) / units;
    const arma::vec residual = g.tail(d) % units;
    gradnorm = arma::norm(residual, 2);
    if (require_positive && gamma == -1.0) gradnorm *= N;
    if (quartic) gradnorm = std::hypot(gradnorm, g[0]);
    if (scalar) f_root = -N * residual[0];
    if (!v.is_empty()) f_root = arma::norm(residual, "inf");
    valid = valid && !infeasible && lambda.is_finite();
    if (!infeasible) {
      score = N * (valid ? fit.score(p) : fit.objective(theta, false).value);
      lam = NumericVector(lambda.begin(), lambda.end());
      eta = theta[0];
      if (!std::isfinite(score)) {
        score = R_NegInf;
        valid = false;
      }
    }
    if (valid && deriv && !corrected) {
      bool knot = false;
      arma::vec trial, ray;
      fit.tilt(X * theta, trial, nullptr, nullptr, &knot);
      // The scalar interface differentiates along its target coordinate, the others along the ray.
      if (!scalar && !targetRay(Z, q, units, ray)) {
        derivs = NumericVector::create(0.0, 0.0);
      } else {
        // The intercept absorbs the translation of the centred design.
        // The radial curvature is minus the inverse free-row Hessian along the ray.
        arma::vec direction(d + 1, arma::fill::zeros);
        if (scalar) direction[1] = 1.0 / units[0]; else direction.tail(d) = ray;
        const double slope = arma::dot(theta, direction);
        double second = NA_REAL;
        if (raySecondDerivative(X, curvature, 1.0, slope, direction, second))
          derivs = NumericVector::create(N * slope, knot ? NA_REAL : N * second);
      }
    }
  }

  int exitcode = 3;
  std::string message = "Could not verify the mass, moments, and ratio bounds.";
  if (infeasible) {
    exitcode = 6;
    message = "The target has no finite fit under the ratio bounds.";
  } else if (valid) {
    exitcode = 0;
    message = "Successful bounded GEL fit.";
  } else if (!failure.empty()) {
    exitcode = 4;
    message = failure;
  } else if (iter == control.itermax) {
    exitcode = 1;
    message = "Bounded GEL exhausted the iteration budget (itermax).";
  }
  if (return_weights)
    wts = infeasible ? NumericVector(z.nrow()) : NumericVector(p.begin(), p.end());
  List result = List::create(_["logelr"] = score, _["lam"] = lam, _["wts"] = wts, _["deriv"] = derivs,
                             _["exitcode"] = exitcode, _["iter"] = iter, _["ndec"] = ndec, _["gradnorm"] = infeasible ? NA_REAL : gradnorm);
  if (scalar || !v.is_empty()) result["f.root"] = infeasible ? NA_REAL : f_root;
  if (quartic) result["eta"] = eta;
  result["message"] = message;
  return result;
}


// The der-th derivative (der = 0, 1, 2) of the possibly Taylor-extended logarithm at u = 1 + s. Near
// the weighted mean the EL objective is of order N s^2, while rounding u = 1 + s costs eps in every
// term, so on the exact branch log1p of the deviation keeps the relative error near eps.
// Keep common shifts and cutoffs scalar. The plain logarithm never reads a cutoff.
struct ELLog {
  NumericVector shift, lower, upper;
  int order;
  // A scalar has stride zero. Record the strides once, outside Brent's and Newton's inner loops.
  int shift_stride = shift.size() > 1, lower_stride = lower.size() > 1, upper_stride = upper.size() > 1;

  double offset(int i) const { return shift[i * shift_stride]; }
  bool unshifted() const { return std::all_of(shift.begin(), shift.end(), [](double x) { return x == 0.0; }); }
  // Without an upper cutoff, the logarithm grows without bound. If a plane separates the target from the
  // observations, the dual of every variant then decreases without bound along its normal, which gives -Inf.
  bool unbounded() const {
    return order == NA_INTEGER || std::all_of(upper.begin(), upper.end(), [](double x) { return x == R_PosInf; });
  }
  double evaluate(double s, int i, int der) const {
    const double u = 1.0 + s;
    if (order != NA_INTEGER) {
      const double lo = lower[i * lower_stride], hi = upper[i * upper_stride];
      if (u < lo || u > hi) return logTaylorDerivative(u, lo, hi, der, order);
    }
    if (der == 0) return std::log1p(s);
    return der == 1 ? 1.0 / u : -1.0 / (u * u);
  }
};

struct EmpiricalFit final : GELProblem {
  EmpiricalFit(const GELInput& input, const ELLog& log);
  NewtonValue evaluate(const arma::vec& lambda, bool hessian) const override;
  bool separated(const arma::vec& lambda) const override;
  List finish(const List& opt) override;

  ELLog log;
  bool ordinary;
  arma::vec units;
  arma::mat scaled, to_original;
  arma::uword rank;
};

// The objective is -sum(ct * log(1 + lambda'Z + shift)), with the possibly Taylor-extended logarithm.
NewtonValue EmpiricalFit::evaluate(const arma::vec& lambda, bool hessian) const {
  const arma::vec deviation = Z * lambda;
  arma::vec value(n), slope(n), curvature(hessian ? n : 0);
  for (int i = 0; i < n; ++i) {
    value[i] = log.evaluate(deviation[i] + log.offset(i), i, 0);
    slope[i] = counts[i] * log.evaluate(deviation[i] + log.offset(i), i, 1);
    if (hessian) curvature[i] = counts[i] * log.evaluate(deviation[i] + log.offset(i), i, 2);
  }
  const double fn = -arma::dot(counts, value);
  arma::vec g = -Z.t() * slope;
  if (!hessian) return {fn, std::move(g), arma::mat()};

  // The logarithms of order s cancel near the solution, which leaves rounding errors of order eps sum(ct |log u|).
  // Those of s = Z lambda add eps sum(|slope| |Z| |lambda|), which dominates near a face, where lambda is large.
  const arma::vec gradient_size = arma::abs(Z).t() * arma::abs(slope);
  const double value_size = arma::dot(counts, arma::abs(value)) + arma::dot(gradient_size, arma::abs(lambda));
  return {fn, std::move(g), -Z.t() * (Z.each_col() % curvature), value_size, arma::norm(gradient_size, 2)};
}

bool EmpiricalFit::separated(const arma::vec& lambda) const {
  if (!log.unbounded()) return false;
  // Only ordinary EL scales, and possibly whitens, the centred design.
  return moments::separatesDirection(z, mu, scaled, units, to_original.is_empty() ? lambda : arma::vec(to_original * lambda), true);
}

EmpiricalFit::EmpiricalFit(const GELInput& input, const ELLog& log)
  : GELProblem(input), log(log),
    ordinary(log.order == NA_INTEGER && log.unshifted()),
    units(d, arma::fill::ones), rank(d) {
  certifies_primal = ordinary;
  arma::vec singular;
  arma::mat rotation;
  // Power-of-two scaling preserves the centred values. Only factor a poorly conditioned
  // ordinary design, so cancellations between moments cannot hide a residual.
  units = moments::columnUnits(Z);
  Z.each_row() /= units.t();
  rank = moments::removeRounding(Z, z, mu, units);
  stopping.keep_flat = true;
  scaled = Z;
  if (ordinary && moments::illConditioned(scaled)) {
    arma::mat left, right;
    if (arma::svd_econ(left, singular, right, scaled)) {
      const double tol = std::max(n, d) * std::numeric_limits<double>::epsilon() * singular[0];
      rank = std::min<arma::uword>(rank, arma::accu(singular > tol));
      if (rank > 0) {
        singular = singular.head(rank).eval() / std::sqrt(static_cast<double>(n));
        rotation = right.cols(0, rank - 1);
        to_original = rotation.each_row() / singular.t();
        Z = left.cols(0, rank - 1) * std::sqrt(static_cast<double>(n));
      }
    }
  }

  start %= units;
  if (!rotation.is_empty()) start = singular % (rotation.t() * start);
  if (!start.is_finite()) start.zeros();

  // Keep a user-supplied start only if it improves on lambda = 0.
  if (arma::any(start != 0.0)) {
    const double f0 = evaluate(arma::zeros<arma::vec>(start.n_elem), false).value;
    const double f1 = evaluate(start, false).value;
    if (!std::isfinite(f1) || (std::isfinite(f0) && f0 < f1)) start.zeros();
  }
}

List EmpiricalFit::finish(const List& opt) {
  const double eps = std::numeric_limits<double>::epsilon(), primal_tol = std::sqrt(eps);
  double logelr = opt["value"];
  NumericVector par = opt["par"];
  int it = opt["counts"], exitcode = opt["convergence"];
  double gradnorm = opt["gradnorm"];
  arma::vec lambda(par.begin(), par.size(), /*copy_aux_mem=*/ true);

  // Certify ordinary EL even when the caller requests only the score.
  Rcpp::RObject wts = R_NilValue;
  Rcpp::RObject derivs = R_NilValue;
  if (deriv) derivs = NumericVector(2, NA_REAL);
  arma::vec u, p;
  if (ordinary) {
    const arma::vec w = counts / N;
    u = 1.0 + Z * lambda;
    double error = elPrimalError(Z, w, u, p);
    arma::vec scaled_lambda = to_original.is_empty() ? lambda : to_original * lambda;
    // Code 5 from the optimiser means that an iterate already certified a separating plane.
    bool infeasible = exitcode == 5;
    if (!infeasible && (exitcode != 0 || error > primal_tol || p.min() < primal_tol || rank < static_cast<arma::uword>(d)))
      infeasible = moments::hullInfeasible(z, mu, units, scaled_lambda, true);

    if (!infeasible && exitcode == 0) {
      // Respect the total iteration budget. A loose optimiser tolerance cannot
      // waive the absolute probability-mass and scaled-moment checks.
      elRefine(Z, w, lambda, u, p, error, std::min(primal_tol, std::max(64.0 * eps, control.grad_tol)), it, control.itermax);
      scaled_lambda = to_original.is_empty() ? lambda : to_original * lambda;
      const double residual = arma::norm(scaled.t() * p, "inf");
      if (error <= primal_tol && residual <= primal_tol) {
        const double resolution = std::max(64.0 * eps, 8.0 * std::max(error, residual));
        const arma::uvec visible = arma::find(p > resolution);
        if (visible.n_elem < p.n_elem) {
          // A fit supported numerically by a lower-dimensional subset is ambiguous
          // unless a plane has been certified. Do not equate rank loss to infeasibility.
          // An unknown rank leaves the fit unverified, too.
          const double rank_tol = std::max(n, d) * eps * arma::norm(Z, "fro");
          arma::uword visible_rank = 0, full_rank = 0;
          const bool known = arma::rank(visible_rank, Z.rows(visible), rank_tol) && arma::rank(full_rank, Z, rank_tol);
          if (!known || visible_rank < full_rank) exitcode = 3;
        }
      } else {
        exitcode = 3;
      }
      // Near the weighted mean the score is of order N s^2, while rounding 1 + s costs eps in every
      // term. Taking log1p of s computed directly keeps the relative error near eps.
      const arma::vec s = Z * lambda;
      logelr = 0.0;
      for (arma::uword i = 0; i < s.n_elem; ++i) logelr -= counts[i] * std::log1p(s[i]);
    }

    // The optimiser measures the gradient in its own units.
    gradnorm = arma::norm((scaled.t() * p) % units, 2) * N;
    const arma::vec original_lambda = scaled_lambda / units;
    par = NumericVector(original_lambda.begin(), original_lambda.end());
    if (infeasible) {
      exitcode = 5;
      par = NumericVector(d, NA_REAL);
      gradnorm = NA_REAL;
      p.zeros();
    } else if (exitcode == 0 && (!original_lambda.is_finite() || !std::isfinite(logelr))) {
      exitcode = 3;
    }
    if (return_weights) wts = NumericVector(p.begin(), p.end());
  }

  if (!ordinary && exitcode == 5) {
    par = NumericVector(d, NA_REAL);
    gradnorm = NA_REAL;
    if (return_weights) wts = NumericVector(n);
  }

  // The shifted and Taylor-log objectives retain their own implied-weight conventions, even if unfinished.
  // The derivatives of the profile assume the optimal multiplier, so only a successful fit has them.
  const bool profiled = deriv && exitcode == 0;
  if ((!ordinary && exitcode != 5) || profiled) {
    const arma::vec deviation = Z * lambda;
    arma::vec dl1(n), dl2(profiled ? n : 0);
    for (int i = 0; i < n; ++i) {
      dl1[i] = log.evaluate(deviation[i] + log.offset(i), i, 1);
      if (profiled) dl2[i] = log.evaluate(deviation[i] + log.offset(i), i, 2);
    }

    if (!ordinary) {
      // Report the multiplier and the gradient -Z'(ct % dl1) in the original units.
      const arma::vec original_lambda = lambda / units;
      par = NumericVector(original_lambda.begin(), original_lambda.end());
      gradnorm = arma::norm((Z.t() * (counts % dl1)) % units, 2);
      if (return_weights) {
        const arma::vec implied = (counts / N) % dl1;
        wts = NumericVector(implied.begin(), implied.end());
      }
    }

    // Directional derivatives of the profiled log-ELR. The extended logarithm is not a
    // Cressie--Read discrepancy, so all variants use the form in lambda alone.
    if (profiled) {
      double first = 0.0, second = 0.0;
      arma::vec direction;
      if (targetRay(scaled, counts / N, units, direction)) {
        if (!to_original.is_empty()) direction = to_original.t() * direction;
        const double S0 = arma::dot(counts, dl1);
        const double slope = arma::dot(lambda, direction);
        first = S0 * slope;
        if (!raySecondDerivative(Z, -(counts % dl2), S0, slope, direction, second, true)) second = NA_REAL;
      }
      derivs = NumericVector::create(first, second);
    }
  }

  if (exitcode == 5 || !std::isfinite(logelr)) logelr = R_NegInf;

  return List::create(
    _["logelr"] = logelr, _["lam"] = par, _["wts"] = wts,
    _["deriv"] = derivs,
    _["exitcode"] = exitcode, _["iter"] = it,
    _["ndec"] = opt["ndec"], _["gradnorm"] = gradnorm
  );
}

// ---- One-dimensional empirical likelihood by root finding (EL0) ----

// In one dimension the dual derivative
//   g(lambda) = sum_i ct_i z_i log'(1 + lambda z_i + shift_i)
// is non-increasing, because log' decreases on its domain and an even-order Taylor extension keeps
// it decreasing. Brent's method therefore finds the root within Owen's (2013) bracket, on which
// every 1 + lambda z_i + shift_i stays above ct_i / N, without a start or a Hessian. Outside the hull,
// or on its boundary, a root exists only if the logarithm is extended above for a non-zero z_i.
// The search runs in the power-of-two unit of z, so the absolute tolerance eps of the root finder
// is relative to the scale of lambda. Exit codes 1-12 are those of the R interface.
List fitEL0(const NumericMatrix& z, const NumericVector& ct, double mu, const ELLog& log, bool return_weights, bool deriv,
            double boundary_tolerance, bool verbose) {
  const double eps = std::numeric_limits<double>::epsilon();
  const int n = z.nrow();
  const arma::vec counts(ct.begin(), n);
  const double N = arma::accu(counts);
  if (!counts.is_finite() || arma::any(counts <= 0.0) || !std::isfinite(N))
    stop("Only finite, strictly positive weights are expected.");
  const arma::vec centred = arma::vec(z.begin(), n) - mu;
  if (!centred.is_finite()) stop("Non-finite centred observations.");
  const double unit = moments::columnUnits(centred)[0];
  const arma::vec Z = centred / unit;
  const double z1 = Z.min(), zn = Z.max();
  const bool spanning = z1 <= 0.0 && zn >= 0.0;
  const bool plain = log.order == NA_INTEGER;
  // Unless mu lies strictly between two observations, one direction of lambda raises every 1 + lambda z_i with
  // z_i != 0, so the dual falls without bound. A finite upper cutoff of any such observation prevents this.
  bool capped = false;
  if (!plain) {
    for (int i = 0; i < n; ++i) capped = capped || (Z[i] != 0.0 && std::isfinite(log.upper[i * log.upper_stride]));
  }

  // Without a search, the result reports a target outside the hull (code 5).
  double logelr = R_NegInf, lam = R_PosInf, scaled_lambda = NA_REAL, estim_prec = NA_REAL, f_root = NA_REAL;
  int iter = NA_INTEGER, exitcode = 5;
  std::string failure;
  arma::vec bracket = {R_NegInf, R_PosInf}, wvec;
  if (n < 2) {
    exitcode = 6;
  } else if (z1 == 0.0 && zn == 0.0) {
    exitcode = 8;  // All observations equal mu: the sample is degenerate
  } else if ((z1 == 0.0 || zn == 0.0) && !capped) {
    lam = estim_prec = f_root = 0.0;
    iter = 0;
    bracket.zeros();
    exitcode = 7;
  } else if (spanning || capped) {
    double min_lambda = R_NegInf, max_lambda = R_PosInf;
    for (int i = 0; i < n; ++i) {
      if (Z[i] > 0.0) min_lambda = std::max(min_lambda, (counts[i] / N - 1.0 - log.offset(i)) / Z[i]);
      if (Z[i] < 0.0) max_lambda = std::min(max_lambda, (counts[i] / N - 1.0 - log.offset(i)) / Z[i]);
    }
    if (!std::isfinite(min_lambda)) min_lambda = -max_lambda;
    if (!std::isfinite(max_lambda)) max_lambda = -min_lambda;
    bracket = {min_lambda + 2.0 * eps * std::abs(min_lambda), max_lambda - 2.0 * eps * std::abs(max_lambda)};

    // R's sum() accumulates in long double, which keeps the sign change of g clean near the root.
    const auto slope = [&](double lambda) {
      long double sum = 0.0L;
      for (int i = 0; i < n; ++i) sum += counts[i] * Z[i] * log.evaluate(Z[i] * lambda + log.offset(i), i, 1);
      return static_cast<double>(sum);
    };
    // Outside a strict two-sided span the root may lie beyond the bracket of the extended logarithm.
    const ExtendIntMode mode = (z1 < 0.0 && zn > 0.0) ? EXT_NO : EXT_YES;
    bool found = true;
    BrentRoot root{};
    try {
      root = brentZeroCore(slope, bracket[0], bracket[1], slope(bracket[0]), slope(bracket[1]), mode, eps, 100, verbose ? 2 : 0);
      // An extension that gives up, as with an enormous upper cutoff, returns its last end-point, not a root.
      if (mode == EXT_YES && root.exitcode == 1) stop("No sign change was found.");
    } catch (const std::exception& error) {
      found = false;
      failure = error.what();
    }

    if (found) {
      scaled_lambda = root.root;
      lam = scaled_lambda / unit;
      wvec.set_size(n);
      long double score = 0.0L, mass = 0.0L;
      for (int i = 0; i < n; ++i) {
        const double s = Z[i] * scaled_lambda + log.offset(i);
        wvec[i] = counts[i] / N * log.evaluate(s, i, 1);
        score -= counts[i] * log.evaluate(s, i, 0);
        mass += wvec[i] * (1.0 + log.offset(i));
      }
      logelr = static_cast<double>(score);
      estim_prec = root.estim_prec / unit;
      f_root = root.f_root * unit;
      iter = root.iter;
      exitcode = 0;
      if (std::abs(root.f_root) > std::sqrt(eps)) exitcode = 1;
      const double width = max_lambda - min_lambda;
      if (std::min(std::abs(scaled_lambda - max_lambda), std::abs(scaled_lambda - min_lambda)) < boundary_tolerance * width)
        exitcode += 2;
      // Without convergence, negative weights can come with a positive criterion, which must not attract an optimiser.
      if (exitcode != 0 && logelr > 0.0 && arma::any(wvec < 0.0)) logelr = -logelr;
      // A converged solution reports where mu lies and whether the extension was needed. The first-order
      // condition implies sum(wvec * (1 + shift)) = 1 wherever the exact logarithm is used.
      if (exitcode == 0) {
        if (!spanning) {
          exitcode = 10;
        } else if (z1 == 0.0 || zn == 0.0) {
          exitcode = 9;
        } else if (std::abs(static_cast<double>(mass) - 1.0) > 1e-6 || arma::any(wvec < 0.0)) {
          exitcode = 11;
        }
      }
      if (!wvec.is_finite()) exitcode = 12;
    } else {
      exitcode = 4;
    }
    bracket /= unit;
  }

  // Derivatives with respect to mu itself, as in the bounded EL0 fit, along the unit direction.
  RObject derivs = R_NilValue;
  if (deriv) {
    NumericVector values(2, NA_REAL);
    if (std::isfinite(lam) && std::isfinite(logelr)) {
      arma::vec dl1(n), curvature(n);
      for (int i = 0; i < n; ++i) {
        const double s = Z[i] * scaled_lambda + log.offset(i);
        dl1[i] = log.evaluate(s, i, 1);
        curvature[i] = -counts[i] * log.evaluate(s, i, 2);
      }
      const double S0 = arma::dot(counts, dl1);
      double second;
      if (raySecondDerivative(arma::mat(centred), curvature, S0, lam, arma::vec{1.0}, second))
        values = NumericVector::create(S0 * lam, second);
    }
    derivs = values;
  }

  RObject wts = R_NilValue;
  if (return_weights) wts = wvec.is_empty() ? NumericVector(n) : NumericVector(wvec.begin(), wvec.end());
  const char* msgs[] = {
    "successful convergence within the first-order-condition tolerance",
    "FOC not met: |d/dlambda(EL)| > sqrt(Mach.eps)!",
    "Lambda is very close to the boundary! (May happen with extremely small weights.)",
    "Lambda is very close to the boundary and FOC not met: |d/dlambda(EL)| > sqrt(Mach.eps)!",
    "Root finder returned an error!",
    "mu is not strictly in the convex hull of z, and no Taylor expansion with a finite upper limit is used.",
    "At least two points are needed for meaningful EL computations.",
    "mu lies exactly on the boundary of the convex hull, log ELR(mu) := -Inf.",
    "Observations with substantial counts are identical and equal to mu (degenerate sample).",
    "mu lies exactly on the convex hull boundary, approximation used to obtain ELR(mu) > 0.",
    "mu lies outside the convex hull, approximation used to obtain ELR(mu) > 0.",
    "mu is strictly in the convex hull of z, sum(weights) != 1 and/or weights < 0.",
    "Lambda search succeeded but some probabilities are not finite (division by zero?)"
  };
  std::string message = msgs[exitcode];
  if (!failure.empty()) message += " " + failure;
  return List::create(_["logelr"] = logelr, _["lam"] = lam, _["wts"] = wts, _["iter"] = iter,
                      _["bracket"] = NumericVector(bracket.begin(), bracket.end()), _["estim.prec"] = estim_prec,
                      _["f.root"] = f_root, _["deriv"] = derivs, _["exitcode"] = exitcode,
                      _["message"] = message);
}

// ---- Dispatch shared by single and batched fits ----

// The Newton settings prepared by R's newtonControls().
NewtonControl readNewtonControl(const List& newton_control) {
  const NewtonControl control{newton_control["thresh"], newton_control["itermax"], newton_control["verbose"],
    newton_control["alpha"], newton_control["beta"], newton_control["backeps"], newton_control["grad_tol"],
    newton_control["step_tol"], newton_control["f_tol"], newton_control["stallmax"]};
  if (control.itermax < 1 || !std::isfinite(control.grad_tol) || control.grad_tol < 0.0)
    stop("Invalid iteration limit or gradient tolerance.");
  return control;
}

// The coordinate box of the retained support can settle a fit before Newton. No probability vector has a
// mean outside the box. A mean on a face of a varying coordinate forces zero masses, which the powers
// gamma <= 0 never assign, so their fit is infeasible there; the positive powers reach the face in their
// own way. Equality in a constant column is an affine restriction that proves nothing, and signed counts
// or non-finite data leave the question to the fit. An empty list means that the box is inconclusive.
List coordinateBoxFailure(const GELInput& input, double gamma) {
  const NumericMatrix& z = input.z;
  const int n = z.nrow(), d = z.ncol();
  for (const double count : input.ct) {
    if (!(count > 0.0)) return List();
  }
  bool exterior = false, face = false;
  for (int j = 0; j < d; ++j) {
    double lowest = R_PosInf, highest = R_NegInf;
    for (int i = 0; i < n; ++i) {
      const double value = z(i, j);
      if (!std::isfinite(value)) return List();
      lowest = std::min(lowest, value);
      highest = std::max(highest, value);
    }
    const double target = input.mu[j];
    if (!std::isfinite(target)) return List();
    exterior = exterior || target < lowest || target > highest;
    face = face || (lowest < highest && (target == lowest || target == highest));
  }
  if (!exterior && !(face && gamma <= 0.0)) return List();
  const char* message = exterior ? "The target is strictly outside the coordinate bounds of the positive-weight support."
                                 : boundary_message;
  RObject wts = R_NilValue, derivs = R_NilValue;
  if (input.return_weights) wts = NumericVector(n);
  if (input.deriv) derivs = NumericVector(2, NA_REAL);
  return List::create(_["logelr"] = R_NegInf, _["lam"] = NumericVector(d, NA_REAL), _["wts"] = wts,
                      _["deriv"] = derivs, _["exitcode"] = 5, _["iter"] = 0, _["ndec"] = NA_REAL,
                      _["gradnorm"] = NA_REAL, _["message"] = message);
}

// The fits without ratio bounds or Euclidean closed form. Only ordinary EL reads the logarithm
// cutoffs and the shift, and the plain logarithm (order NA) ignores the cutoffs.
List fitUnbounded(const GELInput& input, double gamma, bool quartic, bool scalar, const ELLog& log, double boundary_tolerance) {
  if (!quartic && !scalar && log.unbounded()) {
    const List failure = coordinateBoxFailure(input, gamma);
    if (failure.size()) return failure;
  }
  if (gamma == -1.0) {
    // The quartic logarithm is finite everywhere, so its normalisation multiplier
    // cannot be profiled out and is fitted with lambda.
    if (quartic) return QuarticFit(input).solve();
    // One-dimensional EL finds its multiplier by Brent's method rather than Newton's.
    if (scalar) return fitEL0(input.z, input.ct, input.mu[0], log,
                              input.return_weights, input.deriv, boundary_tolerance, input.control.verbose);
    return EmpiricalFit(input, log).solve();
  }
  if (gamma == 0.0) return ExponentialFit(input).solve();
  return PowerFit(input, gamma).solve();
}

} // namespace

// A constant moment, such as an intercept, restricts nothing if its target is that constant. If the target is the
// computed mean of n observations, rounding errors can add up to n eps, so a target this close becomes the constant.
// [[Rcpp::export]]
NumericVector alignTargetCPP(const NumericMatrix& z, const NumericVector& mu) {
  if (z.nrow() == 0 || mu.size() != z.ncol()) stop("Inconsistent data or target dimensions.");
  const double tolerance = std::max(8, z.nrow()) * std::numeric_limits<double>::epsilon();
  NumericVector aligned = clone(mu);
  for (int j = 0; j < z.ncol(); ++j) {
    const double constant = z(0, j);
    if (!(std::abs(constant - mu[j]) <= tolerance * std::abs(constant))) continue;
    const NumericMatrix::ConstColumn moment = z.column(j);
    if (std::all_of(moment.begin(), moment.end(), [constant](double value) { return value == constant; }))
      aligned[j] = constant;
  }
  return aligned;
}

// Every member enters here after the R interface has selected the eligible observations. A fit returns its exit code
// with an explanation in `message`. An unfinished or unverified Newton-based fit (codes 1 to 4) returns its last
// iterate, where `logelr` is the dual value, an upper bound of the log-ratio. gelNativeFit() and SGEL() in R then
// report -Inf, an error, or, if forced, the iterate itself. Code 5 certifies that no admissible probabilities satisfy
// the moment conditions. Only positive powers admit zeros, so for -1 < gamma <= 0 and a target on a hull face, a finite
// fit can still exist, and a ratio box admits it. Code 6 certifies that no finite fit exists under the ratio bounds.
// The R callers pass quartic = true only with gamma = -1, and a non-zero shift or a
// Taylor order only to ordinary EL. A non-vacuous ratio box selects the joint dual. Without
// one, scalar = true selects the one-dimensional EL root finder of EL0.
// [[Rcpp::export]]
List CRCPP(NumericMatrix z, NumericVector ct, NumericVector mu, NumericVector lambda_init, bool return_weights,
           double gamma, List newton_control, bool deriv = false, bool quartic = false, bool scalar = false,
           Nullable<NumericVector> vt = R_NilValue, Nullable<NumericVector> ratio_lower = R_NilValue,
           Nullable<NumericVector> ratio_upper = R_NilValue, NumericVector shift = NumericVector::create(0.0),
           int order = NA_INTEGER, Nullable<NumericVector> log_lower = R_NilValue,
           Nullable<NumericVector> log_upper = R_NilValue, double total_count = NA_REAL,
           double boundary_tolerance = 1e-9) {
  const int n = z.nrow(), d = z.ncol();
  if (n == 0 || d == 0) stop("z must not be empty.");
  if (ct.size() != n || mu.size() != d || lambda_init.size() != d || (scalar && d != 1))
    stop("Inconsistent data, counts, target, or initial multiplier dimensions.");
  mu = alignTargetCPP(z, mu);
  if (!std::isfinite(gamma)) stop("gamma must be finite.");
  if (shift.size() != 1 && shift.size() != n) stop("shift must have length one or the number of retained observations.");
  if (!std::all_of(shift.begin(), shift.end(), [](double x) { return std::isfinite(x); })) stop("shift must be finite.");
  bool bounded = false;
  arma::vec L, U;
  if (ratio_lower.isNotNull() || ratio_upper.isNotNull()) {
    // Validate the box on its retained support while broadcasting scalar endpoints.
    const NumericVector lo = ratio_lower.isNotNull() ? NumericVector(ratio_lower) : NumericVector::create(0.0);
    const NumericVector hi = ratio_upper.isNotNull() ? NumericVector(ratio_upper) : NumericVector::create(R_PosInf);
    if ((lo.size() != 1 && lo.size() != n) || (hi.size() != 1 && hi.size() != n))
      stop("Ratio bounds must be scalars or match the number of retained observations.");
    L.set_size(n);
    U.set_size(n);
    for (int i = 0; i < n; ++i) {
      L[i] = lo[lo.size() == 1 ? 0 : i];
      U[i] = hi[hi.size() == 1 ? 0 : i];
      if (!std::isfinite(L[i]) || L[i] < 0.0 || std::isnan(U[i]) || U[i] < L[i])
        stop("Ratio bounds must satisfy 0 <= lower <= upper, with finite lower.");
      bounded |= L[i] != 0.0 || std::isfinite(U[i]);
    }
  }
  // gamma = 1: the signed Euclidean fit has a closed form and needs no Newton controls.
  // Preserve the count total computed by R and use the count measure itself when vt is unspecified.
  const bool euclidean = gamma == 1.0;
  if (euclidean && !bounded) {
    const arma::vec counts(ct.begin(), n, false);
    const double total = NumericVector::is_na(total_count) ? arma::accu(counts) : total_count;
    const arma::vec q = counts / total;
    const arma::vec v = vt.isNull() ? q : as<arma::vec>(NumericVector(vt));
    List result = fitEuclidean(as<arma::mat>(z), as<arma::vec>(mu), q, v, return_weights);
    result["logelr"] = total * as<double>(result["logelr"]);
    return result;
  }

  const NewtonControl control = readNewtonControl(newton_control);
  if (bounded) {
    if (order != NA_INTEGER || std::any_of(shift.begin(), shift.end(), [](double x) { return x != 0.0; })) stop("Ratio bounds require the ordinary, unshifted EL logarithm.");
    const arma::vec counts(ct.begin(), n, false);
    const double N = arma::accu(counts);
    if (!std::isfinite(N) || N <= 0.0 || !counts.is_finite() || arma::any(counts <= 0.0))
      stop("Bounded GEL requires finite positive counts on its retained support.");
    const arma::vec q = counts / N;
    if (arma::any(q == 0.0)) stop("Some positive counts underflowed during bounded GEL normalisation.");
    arma::vec v;
    if (euclidean) {
      v = vt.isNull() ? q : as<arma::vec>(NumericVector(vt));
      if (v.n_elem != static_cast<arma::uword>(n) || !v.is_finite() || arma::any(v <= 0.0))
        stop("Bounded Euclidean likelihood requires positive variance weights on its retained support.");
    }
    return fitBoundedGEL(z, mu, q, N, v, L, U, gamma, quartic, scalar, lambda_init, return_weights, deriv, control);
  }

  NumericVector lo, hi;
  if (gamma == -1.0 && !quartic && order != NA_INTEGER) {
    if (log_lower.isNull() || log_upper.isNull()) stop("Taylor EL requires lower and upper logarithm cutoffs.");
    lo = log_lower;
    hi = log_upper;
    if ((lo.size() != 1 && lo.size() != n) || (hi.size() != 1 && hi.size() != n))
      stop("The logarithm cutoffs must be scalar or match the number of retained observations.");
  }
  return fitUnbounded(GELInput{z, ct, mu, lambda_init, return_weights, deriv, control}, gamma, quartic, scalar,
                      ELLog{shift, lo, hi, order}, boundary_tolerance);
}

// The public R weight processor and the sparse local fits use the same truncation rule and extended-precision
// totals. The fitted probabilities depend only on the ratios of the counts, so the default threshold is relative
// to the largest count, which therefore always survives. Neither pass changes a caller's count vector.
namespace {
struct CountSummary {
  double threshold, total;
  bool negative, truncated;
  bool small(double x) const { return x > 0.0 && x < threshold; }
};

CountSummary summariseCounts(const double* counts, R_xlen_t size, bool allow_negative, double tolerance, double floor) {
  double largest = 0.0;
  bool negative = false;
  long double total = 0.0L;
  for (R_xlen_t k = 0; k < size; ++k) {
    const double x = counts[k];
    if (!std::isfinite(x)) stop("Non-finite weights (NA, NaN, Inf) are not welcome.");
    negative |= x < 0.0;
    largest = std::max(largest, x);
    total += x;
  }
  if (negative && !allow_negative) stop("Negative weights are not allowed.");
  if (!std::isfinite(static_cast<double>(total)) || total <= 0.0L)
    stop("The total sum of observation weights must be finite and positive.");
  CountSummary result{std::isnan(tolerance) ? largest * std::sqrt(std::numeric_limits<double>::epsilon()) : tolerance,
                      static_cast<double>(total), negative, false};
  if (result.threshold > 0.0) {
    long double adjusted = 0.0L;
    for (R_xlen_t k = 0; k < size; ++k) {
      const bool small = result.small(counts[k]);
      result.truncated |= small;
      adjusted += small ? floor : counts[k];
    }
    result.total = static_cast<double>(adjusted);
    if (!std::isfinite(result.total) || result.total <= 0.0)
      stop("The total sum of observation weights after truncation must be finite and positive.");
  }
  return result;
}
} // namespace

// [[Rcpp::export]]
List countSummaryCPP(NumericVector ct, bool allow_negative, double tolerance, double truncate_to) {
  const CountSummary result = summariseCounts(ct.begin(), ct.size(), allow_negative, tolerance, truncate_to);
  return List::create(_["threshold"] = result.threshold, _["total"] = result.total,
                      _["negative"] = result.negative, _["truncated"] = result.truncated);
}

// SGEL fits one unbounded GEL per kernel row, with the plain logarithm, no shift, and a zero start.
// Column j of the compressed sparse column (CSC) matrix (p, i, x) holds the 0-based rows of z and the
// counts of the j-th local fit. The counts are processed as GEL processes them in R (processWeights()
// with renormalise = FALSE): non-finite counts and, unless allowed, negative ones are errors, positive
// counts below the tolerance (NA: max(counts) sqrt(eps)) become truncate_to, the total must stay
// finite and positive, and renormalise then divides the counts by it. Sums accumulate in long double,
// as R's sum() does, so that the processed counts agree with R's. A row with a zero count never enters
// its fit, so only the retained rows must index z. The weights are aligned with the entries of the column.
// [[Rcpp::export]]
List localGELCPP(NumericMatrix z, NumericVector mu, IntegerVector p, IntegerVector i, NumericVector x, double gamma,
                 bool quartic, bool scalar, List newton_control, bool allow_negative, double tolerance,
                 double truncate_to, bool renormalise, bool return_weights) {
  const int n = z.nrow(), d = z.ncol(), fits = p.size() - 1;
  if (n == 0 || d == 0 || mu.size() != d || fits < 0 || p[0] != 0 || p[fits] != x.size() || i.size() != x.size() ||
      (scalar && d != 1))
    stop("Inconsistent data, target, or sparse count dimensions.");
  const NewtonControl control = readNewtonControl(newton_control);
  NumericVector logelr(fits), nabla(fits), total(fits);
  IntegerVector exitcode(fits);
  CharacterVector message(fits);
  NumericMatrix lam(d, fits);
  List wts(return_weights ? fits : 0);
  const ELLog plain{NumericVector::create(0.0), NumericVector(), NumericVector(), NA_INTEGER};
  const NumericVector start(d);
  for (int j = 0; j < fits; ++j) {
    if (j % 256 == 0) checkUserInterrupt();
    const int begin = p[j], size = p[j + 1] - p[j];
    if (size < 0) stop("The column pointers of the sparse counts must not decrease.");
    if (begin < 0 || p[j + 1] > x.size()) stop("Invalid sparse column pointers.");
    std::vector<double> counts(x.begin() + begin, x.begin() + begin + size);
    const CountSummary summary = summariseCounts(counts.data(), size, allow_negative, tolerance, truncate_to);
    long double normalised_total = 0.0L;
    for (double& count : counts) {
      if (summary.truncated && summary.small(count)) count = truncate_to;
      if (renormalise) {
        count /= summary.total;
        normalised_total += count;
      }
    }
    const double sum = renormalise ? static_cast<double>(normalised_total) : summary.total;

    std::vector<int> retained;
    for (int k = 0; k < size; ++k) {
      if (counts[k] != 0.0) retained.push_back(k);
    }
    if (retained.empty()) stop("No valid observations remain in the sample.");
    const int m = retained.size();
    NumericMatrix local(m, d);
    NumericVector local_counts(m);
    for (int r = 0; r < m; ++r) {
      const int row = i[begin + retained[r]];
      if (row < 0 || row >= n) stop("Non-finite observations (NA, NaN, Inf) are not welcome.");
      local_counts[r] = counts[retained[r]];
      for (int c = 0; c < d; ++c) local(r, c) = z(row, c);
    }

    const GELInput input{local, local_counts, mu, start, return_weights, false, control};
    const List fit = fitUnbounded(input, gamma, quartic, scalar, plain, 1e-9);
    logelr[j] = as<double>(fit["logelr"]);
    exitcode[j] = as<int>(fit["exitcode"]);
    message[j] = as<CharacterVector>(fit["message"])[0];
    const NumericVector multiplier = fit["lam"];
    for (int c = 0; c < d; ++c) lam(c, j) = multiplier[c];
    // SGEL's nabla is the gradient norm of a Newton fit and the dual derivative of a root finder.
    nabla[j] = as<double>(fit.containsElementNamed("gradnorm") ? fit["gradnorm"] : fit["f.root"]);
    total[j] = sum;
    if (return_weights) {
      const SEXP fitted = fit["wts"];
      if (!Rf_isNull(fitted)) {
        const NumericVector probabilities(fitted);
        NumericVector aligned(size);
        for (int r = 0; r < m; ++r) aligned[retained[r]] = probabilities[r];
        wts[j] = aligned;
      }
    }
  }
  return List::create(_["logelr"] = logelr, _["exitcode"] = exitcode, _["message"] = message, _["lam"] = lam,
                      _["nabla"] = nabla, _["total"] = total,
                      _["wts"] = return_weights ? RObject(wts) : RObject(R_NilValue));
}
