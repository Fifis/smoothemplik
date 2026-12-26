#include "smoothemplik.h"
#include <limits>
#include <algorithm>
#include <cmath>
#include <string>

using namespace Rcpp;
using namespace arma;

List NewtonControl::minimise(const arma::vec& start, const NewtonObjective& objective, const NewtonStop& stop) const {
  const double eps = std::numeric_limits<double>::epsilon();
  arma::vec x = start;
  NewtonValue current = objective(x, true);

  bool converged = false;
  bool separated = false, stalled = false;
  std::string failure;  // Explains a failed matrix operation
  int iter = 0;
  double ndec = NA_REAL;
  double gradnorm = arma::norm(current.gradient, 2);

  double f_prev = current.value;
  arma::vec x_prev = x;
  int stall = 0;

  // Guards against infinite backtracking
  const double t_min = 1e-12;
  const int max_backtracks = 200;

  while (!converged && iter < itermax) {
    ++iter;
    const arma::vec g = current.gradient;
    const double gradient_noise = 64.0 * eps * current.gradient_scale;  // Rounding errors accumulate in long sums

    // Newton step (pseudo-inverse if singular); steepest descent if it is not a descent direction
    arma::vec step;
    try {
      // If the moments are redundant, the gradient along a flat direction is only a rounding error
      step = svdlmSolve(current.hessian, -g, 1e-9, 1e-100, keep_flat ? gradient_noise : R_PosInf);
    } catch (const std::exception& error) {
      // The search ends here, but its last iterate remains, and the caller decides whether to use it.
      failure = std::string("Could not compute the Newton step") +
        (current.hessian.is_finite() ? "" : ", because the Hessian is not finite") + " (" + error.what() + ")";
      break;
    }
    double gTp = arma::dot(g, step);
    const bool newton = step.is_finite() && std::isfinite(gTp) && gTp < 0.0;
    if (!newton) {
      step = -g;
      gTp = -arma::dot(g, g);
    }
    ndec = std::sqrt(std::max(0.0, -gTp));
    gradnorm = arma::norm(g, 2);

    // Rounding errors of the objective are of order eps times its size, and grow with the number of its terms.
    // They hide a decrease below value_noise, and they blur all the small differences near the minimum.
    const double value_size = std::max({1.0, std::abs(current.value), current.value_scale});
    const double value_noise = 8.0 * eps * value_size;
    const double near_minimum = std::sqrt(eps) * value_size;
    double t = 1.0;
    bool moved = false;
    if (newton && -gTp <= near_minimum) {
      // Values locate a minimum only to the square root of machine precision, but gradients locate it to full
      // precision. So the gradient judges the full step here, much as in the approximate Wolfe conditions of
      // Hager and Zhang (2005). With so small a squared decrement, twice the predicted decrease, this step
      // shrinks the gradient by orders of magnitude in exact arithmetic. The value must only not rise grossly.
      NewtonValue trial = objective(x + step, true);
      if (std::isfinite(trial.value) && trial.gradient.is_finite() && trial.hessian.is_finite() &&
          trial.value <= current.value + near_minimum && arma::norm(trial.gradient, 2) <= 0.5 * gradnorm) {
        x += step;
        current = std::move(trial);
        moved = true;
      }
    }
    if (!moved && (!newton || -gTp > value_noise)) {
      // Backtracking with the Armijo condition. Only an accepted point needs the Hessian.
      for (int n_back = 0; n_back < max_backtracks && t >= t_min; ++n_back, t *= beta) {
        // The Armijo test needs only the value, but the full step is usually accepted, and in these
        // duals the transcendental terms dominate the cost of the value, gradient, and Hessian alike.
        // So the full step is evaluated once with its Hessian, and a shorter one only after acceptance.
        const arma::vec x_trial = x + t * step;
        if (arma::all(x_trial == x)) break;  // Further shortening cannot change this iterate.
        NewtonValue trial = objective(x_trial, n_back == 0);
        if (!std::isfinite(trial.value) || trial.value > current.value + alpha * t * gTp + backeps) continue;
        if (n_back > 0) trial = objective(x_trial, true);
        if (!trial.gradient.is_finite() || !trial.hessian.is_finite()) continue;
        x = x_trial;
        current = std::move(trial);
        moved = true;
        break;
      }
    }
    // No step is left to take. The point is a solution only if it passes a first-order stopping rule, with each
    // tolerance no tighter than rounding permits. GEL can also certify the fit in primal units.
    if (!moved) {
      // The length of the full step relative to x, measured as rel_step is after an accepted step.
      const double rel_full_step = arma::norm(step, 2) / std::max(1.0, arma::norm(x, 2));
      converged = std::isfinite(current.value) && std::isfinite(gradnorm) &&
        (gradnorm <= std::max(grad_tol, gradient_noise) ||
         (newton && (-gTp <= std::max(thresh, value_noise) || rel_full_step <= std::max(step_tol, eps))));
      stalled = !converged;
      if (stalled && verbose) Rcout << "Line search stalled before convergence.\n";
      break;
    }

    gradnorm = arma::norm(current.gradient, 2);
    const double rel_step = arma::norm(x - x_prev, 2) / std::max(1.0, arma::norm(x, 2));
    const double rel_f = std::abs(current.value - f_prev) / std::max(1.0, std::abs(current.value));

    if (verbose) Rcout << "Iter " << iter << "  f=" << current.value << "  |grad|=" << gradnorm
                       << "  decr=" << ndec << "  shrink=" << t
                       << "  g'p=" << gTp
                       << "  trace(H)=" << arma::trace(current.hessian)
                       << "  rel_step=" << rel_step
                       << "  rel_f=" << rel_f
                       << (newton ? "" : "  (steepest)")
                       << "\n";

    // Stall counting
    if (rel_f < f_tol && rel_step < step_tol) ++stall; else stall = 0;
    // Remember previous state
    f_prev = current.value;
    x_prev = x;

    // Multiple stop criteria. A gradient no larger than eps times the size of its terms
    // is indistinguishable from zero in double precision.
    converged = (ndec * ndec <= thresh) || (gradnorm <= std::max(grad_tol, eps * current.gradient_scale)) ||
      (rel_step <= step_tol) || (rel_f <= f_tol) || (stall >= stallmax);

    // A certified infeasibility ends the search: no further step can satisfy the constraints.
    if (!converged && stop && stop(x)) {
      separated = true;
      break;
    }
  }

  int convergence = 1;
  std::string message = "The iteration limit (itermax) was reached before convergence.";
  if (!failure.empty()) {
    convergence = 4;
    message = failure;
  } else if (separated) {
    convergence = 5;
    message = "The last point certifies that no solution exists.";
  } else if (stalled) {
    convergence = 2;
    message = "The line search stalled before convergence.";
  } else if (converged) {
    convergence = 0;
    message = "Successful convergence.";
  }

  return List::create(
    _["par"]       = NumericVector(x.begin(), x.end()),
    _["value"]     = current.value, _["counts"]    = iter, _["convergence"] = convergence,
    _["ndec"]      = ndec, _["gradnorm"]  = gradnorm, _["message"] = message
  );
}

// [[Rcpp::export]]
List dampedNewtonCPP(Function fn, NumericVector par,
                  double thresh = 1e-16, int itermax = 100, bool verbose = false,
                  double alpha = 0.3, double beta = 0.8, double backeps = 0.0,
                  double grad_tol = 1e-12, double step_tol = 1e-12,
                  double f_tol = 1e-14, int stallmax = 5) {
  const NewtonControl control{thresh, itermax, verbose, alpha, beta, backeps, grad_tol, step_tol, f_tol, stallmax};
  // An R objective returns its Hessian with every value. Keep the last evaluation, so
  // the engine's request for the Hessian at an accepted trial does not call R again.
  arma::vec last_x;
  NewtonValue last{};
  const List search = control.minimise(arma::vec(par.begin(), par.size(), false), [&](const arma::vec& x, bool) {
    if (last_x.n_elem == x.n_elem && arma::all(last_x == x)) return last;
    List result = fn(NumericVector(x.begin(), x.end()));
    NumericVector g = result["gradient"];
    NumericMatrix H = result["Hessian"];
    last_x = x;
    last = NewtonValue{as<double>(result["fn"]), arma::vec(g.begin(), g.size()), arma::mat(H.begin(), H.nrow(), H.ncol())};
    return last;
  });
  if (as<int>(search["convergence"]) == 4)
    stop("The damped Newton search failed (convergence code 4): %s", as<std::string>(search["message"]));
  return search;
}
