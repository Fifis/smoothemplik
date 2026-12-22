#include "smoothemplik.h"
#include <limits>
#include <algorithm>
#include <cmath>

using namespace Rcpp;
using namespace arma;

List NewtonControl::minimise(const arma::vec& start, const NewtonObjective& objective, const NewtonStop& stop) const {
  const double eps = std::numeric_limits<double>::epsilon();
  arma::vec x = start;
  NewtonValue current = objective(x, true);

  bool converged = false;
  bool separated = false;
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

    // Newton step (pseudo-inverse if singular); steepest descent if it is not a descent direction
    arma::vec step = svdlmSolve(current.hessian, -g, 1e-9, 1e-100);
    double gTp = arma::dot(g, step);
    const bool newton = step.is_finite() && std::isfinite(gTp) && gTp < 0.0;
    if (!newton) {
      step = -g;
      gTp = -arma::dot(g, g);
    }
    ndec = std::sqrt(std::max(0.0, -gTp));
    gradnorm = arma::norm(g, 2);

    // A decrease below the rounding error of the objective cannot be measured.
    const double value_noise = 8.0 * eps * std::max({1.0, std::abs(current.value), current.value_scale});
    double t = 1.0;
    bool moved = false;
    if (newton && -gTp <= value_noise) {
      // The predicted decrease, half the squared Newton decrement, is lost in rounding, so values
      // cannot be compared. So small a decrement lies deep in the region of quadratic convergence,
      // where the full step shrinks the gradient by orders of magnitude in exact arithmetic. If it
      // fails even to halve the gradient, the gradient is rounding noise and the point is final.
      NewtonValue trial = objective(x + step, true);
      if (std::isfinite(trial.value) && trial.gradient.is_finite() && trial.hessian.is_finite() &&
          trial.value <= current.value + value_noise && arma::norm(trial.gradient, 2) <= 0.5 * gradnorm) {
        x += step;
        current = std::move(trial);
        moved = true;
      } else if (verbose) {
        Rcout << "The gradient is at its rounding level: stopping.\n";
      }
    } else {
      // Backtracking with the Armijo condition. Only an accepted point needs the Hessian.
      for (int n_back = 0; n_back < max_backtracks && t >= t_min; ++n_back, t *= beta) {
        // The Armijo test needs only the value, but the full step is usually accepted, and in these
        // duals the transcendental terms dominate the cost of the value, gradient, and Hessian alike.
        // So the full step is evaluated once with its Hessian, and a shorter one only after acceptance.
        const arma::vec x_trial = x + t * step;
        NewtonValue trial = objective(x_trial, n_back == 0);
        if (!std::isfinite(trial.value) || trial.value > current.value + alpha * t * gTp + backeps) continue;
        if (n_back > 0) trial = objective(x_trial, true);
        if (!trial.gradient.is_finite() || !trial.hessian.is_finite()) continue;
        x = x_trial;
        current = std::move(trial);
        moved = true;
        break;
      }
      if (!moved && verbose) Rcout << "Line search found no measurable decrease: stopping.\n";
    }
    // Either the gradient is rounding noise, or no step length gives a measurable decrease along a
    // descent direction. No further step can improve the point, and the caller certifies it.
    if (!moved) {
      converged = true;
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
    const double gradient_noise = eps * current.gradient_scale;
    converged = (ndec * ndec <= thresh) || (gradnorm <= std::max(grad_tol, gradient_noise)) ||
      (rel_step <= step_tol) || (rel_f <= f_tol) || (stall >= stallmax);

    // A certified infeasibility ends the search: no further step can satisfy the constraints.
    if (!converged && stop && stop(x)) {
      separated = true;
      break;
    }
  }

  return List::create(
    _["par"]       = NumericVector(x.begin(), x.end()),
    _["value"]     = current.value, _["counts"]    = iter, _["convergence"] = separated ? 5 : (converged ? 0 : 1),
    _["ndec"]      = ndec, _["gradnorm"]  = gradnorm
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
  return control.minimise(arma::vec(par.begin(), par.size(), false), [&](const arma::vec& x, bool) {
    if (last_x.n_elem == x.n_elem && arma::all(last_x == x)) return last;
    List result = fn(NumericVector(x.begin(), x.end()));
    NumericVector g = result["gradient"];
    NumericMatrix H = result["Hessian"];
    last_x = x;
    last = NewtonValue{as<double>(result["fn"]), arma::vec(g.begin(), g.size()), arma::mat(H.begin(), H.nrow(), H.ncol())};
    return last;
  });
}
