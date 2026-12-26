#include "smoothemplik.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace moments {
using Rcpp::NumericMatrix;
using Rcpp::NumericVector;

namespace {

// The observations and the target are doubles that may have been rounded several times.
const double data_error = 8.0 * std::numeric_limits<double>::epsilon();

// TwoSum recovers the rounding error of a representable addition. Together with
// the fused product residual it lets us check signs on the original observations.
long double additionError(long double a, long double b, long double sum) {
  const long double tail = sum - a;
  return (a - (sum - tail)) + (b - tail);
}

bool separates(const NumericMatrix& z, const NumericVector& mu, const std::vector<long double>& normal, bool require_positive) {
  const int d = z.ncol();
  const long double eps = std::numeric_limits<long double>::epsilon();
  const long double safe_product = std::numeric_limits<long double>::min() / eps;
  bool positive = false, negative = false;
  // Limits of a distance from the plane that all observations could share
  long double at_least = 0.0L, at_most = std::numeric_limits<long double>::infinity();
  long double total = 0.0L;
  for (int i = 0; i < z.nrow(); ++i) {
    long double projection = 0.0L, error = 0.0L, magnitude = 0.0L;
    for (int j = 0; j < d; ++j) {
      if (normal[j] == 0.0L) continue;
      const long double x = z(i, j), target = mu[j], difference = x - target;
      if (difference == 0.0L) continue;
      const long double term = normal[j] * difference;
      if (!std::isfinite(term) || std::abs(term) < safe_product) return false;
      const long double next = projection + term;
      const long double centre_error = additionError(x, -target, difference);
      const long double centre_product = centre_error * normal[j];
      if (centre_error != 0.0L && std::abs(centre_product) < safe_product) return false;
      error += std::abs(centre_product) +
        std::abs(std::fma(normal[j], difference, -term)) + std::abs(additionError(projection, term, next));
      projection = next;
      magnitude += std::abs(normal[j]) * (std::abs(x) + std::abs(target));
    }
    // Round the accumulated error outwards. A computed zero only counts when
    // every term and addition in this projection was exact.
    error *= 1.0L + 8.0L * eps * (d + 1.0L);
    if (!std::isfinite(projection) || !std::isfinite(error)) return false;
    if (projection > error) positive = true;
    else if (projection < -error) negative = true;
    else if (!require_positive || projection != 0.0L || error != 0.0L) return false;
    if (positive && negative) return false;
    at_least = std::max(at_least, std::abs(projection) - data_error * magnitude);
    at_most = std::min(at_most, std::abs(projection) + data_error * magnitude);
    total += magnitude;
  }
  // With linearly dependent moments, all observations are equally far from the plane up to their own errors. If the
  // error of the target explains this distance, the plane is an affine restriction and leaves relative interiors
  // intact. The target can be a computed mean, whose error can reach eps times the sum of the magnitudes.
  return at_least > std::min(at_most, std::numeric_limits<double>::epsilon() * total);
}

} // namespace

// Each unit is the power of two in (q/2, q], where q is the 90% quantile of the non-zero magnitudes
// in its column, found by selection in linear time. Dividing by a power of two is exact. Unlike the
// maximum, the quantile ignores a few outlying rows, which would otherwise shrink the bulk of the
// column and inflate its multiplier. A column of zeros keeps the unit 1.
arma::vec columnUnits(const arma::mat& centred) {
  arma::vec units(centred.n_cols, arma::fill::ones);
  std::vector<double> magnitude;
  magnitude.reserve(centred.n_rows);
  for (arma::uword j = 0; j < centred.n_cols; ++j) {
    const double* column = centred.colptr(j);
    magnitude.clear();
    for (arma::uword i = 0; i < centred.n_rows; ++i) {
      if (column[i] != 0.0) magnitude.push_back(std::abs(column[i]));
    }
    if (magnitude.empty()) continue;
    const std::size_t rank = static_cast<std::size_t>(0.9 * (magnitude.size() - 1));
    std::nth_element(magnitude.begin(), magnitude.begin() + rank, magnitude.end());
    int exponent;
    std::frexp(magnitude[rank], &exponent);
    units[j] = std::ldexp(1.0, exponent - 1);
  }
  return units;
}

bool illConditioned(const arma::mat& Z) {
  return Z.n_cols > 1 && arma::rcond(Z.t() * Z) < std::sqrt(std::numeric_limits<double>::epsilon());
}

// Linearly dependent moments leave directions that hold only rounding errors, which no probabilities can
// balance. If each column is divided by its own rounding error, no error exceeds one, so by Weyl's
// inequality, they move each singular value by at most the square root of the number of entries. The
// decomposition of n rows adds an error of up to n eps times the largest singular value. The other
// directions span the plane of the observations. The target may miss it by an error of its own, which is
// common to all observations and can reach eps times the sum of the magnitudes if the target is a computed mean.
arma::uword removeRounding(arma::mat& Z, const NumericMatrix& z, const NumericVector& mu, const arma::vec& units) {
  if (!illConditioned(Z)) return Z.n_cols;
  const arma::mat data(z.begin(), Z.n_rows, Z.n_cols);
  const arma::mat magnitude = arma::abs(data).eval().each_row() + arma::abs(arma::rowvec(mu.begin(), Z.n_cols));
  arma::rowvec rounding = data_error * arma::max(magnitude, 0) / units.t();
  rounding.replace(0.0, 1.0);  // A column of zeros has no error
  const arma::mat measured = Z.each_row() / rounding;
  const arma::rowvec centre = arma::mean(measured, 0);
  arma::mat left, right;
  arma::vec singular;
  if (!arma::svd_econ(left, singular, right, measured.each_row() - centre, "right")) return Z.n_cols;
  const double eps = std::numeric_limits<double>::epsilon();
  const double noise = std::sqrt(static_cast<double>(Z.n_elem)) + Z.n_rows * eps * singular[0];
  arma::mat kept = right.head_cols(arma::accu(singular > noise));

  // A target beside the plane by more than rounding leaves a direction that shows the moments to be infeasible.
  const arma::rowvec beside = centre - (centre * kept) * kept.t();
  const double distance = arma::norm(beside, 2);
  const arma::rowvec target_error = eps * arma::sum(magnitude, 0) / units.t() / rounding;
  if (distance > std::sqrt(static_cast<double>(Z.n_cols)) + arma::norm(target_error, 2))
    kept.insert_cols(kept.n_cols, beside.t() / distance);

  if (kept.n_cols < singular.n_elem) {
    // Rebuild the moments from the other directions. In this order, each column keeps its relative precision.
    const arma::mat coordinates = measured * kept;
    Z = coordinates * kept.t();
    Z.each_row() %= rounding;
  }
  return kept.n_cols;
}

double massError(const arma::vec& p, Sign sign) {
  if (!p.is_finite() || (sign == Sign::positive && arma::any(p <= 0.0)))
    return std::numeric_limits<double>::infinity();

  // Keep the low-order part when signed weights of opposite signs cancel.
  if (sign == Sign::signed_weights) {
    long double mass = 0.0L, correction = 0.0L;
    for (long double value : p) {
      const long double next = mass + value;
      correction += additionError(mass, value, next);
      mass = next;
    }
    return std::abs((mass + correction) - 1.0L);
  }
  return std::abs(arma::accu(p) - 1.0);
}

// Screen the direction in the scaled coordinates, then verify its plane on the original data.
// The screen costs one product with Z and rejects any direction that splits the sample.
bool separatesDirection(const NumericMatrix& z, const NumericVector& mu, const arma::mat& Z,
                        const arma::vec& units, const arma::vec& direction, bool require_positive) {
  const arma::uword d = Z.n_cols;
  if (!direction.is_finite()) return false;
  const double scale = arma::norm(direction, "inf");
  if (!std::isfinite(scale) || scale == 0.0) return false;
  const arma::vec projection = Z * (direction / scale);
  // Scaled columns may exceed one in magnitude, and the rounding of a projection grows with them.
  const double rounding = 64.0 * std::numeric_limits<double>::epsilon() * d * std::max({1.0, Z.max(), -Z.min()});
  if (projection.min() < -rounding && projection.max() > rounding) return false;
  int exponent;
  std::frexp(scale, &exponent);
  std::vector<long double> normal(d);
  for (arma::uword j = 0; j < d; ++j) normal[j] = std::ldexp(static_cast<long double>(direction[j]), 1 - exponent) / units[j];
  return separates(z, mu, normal, require_positive);
}

bool hullInfeasible(const NumericMatrix& z, const NumericVector& mu, const arma::vec& units,
                    const arma::vec& hint, bool require_positive) {
  const arma::uword d = z.ncol();
  // Start from the data, because the solver may have removed a direction from its moments.
  arma::mat Z(z.begin(), z.nrow(), d);
  Z.each_row() -= arma::rowvec(mu.begin(), d);
  Z.each_row() /= units.t();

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
    const int first = angles[start].second, last = angles[(start + 1) % angles.size()].second;
    // Outside the hull, the gap is wider than pi. Bisecting the inward-facing normals of its
    // end rays in scaled coordinates leaves a margin to every observation.
    const long double a = (static_cast<long double>(z(first, 0)) - mu[0]) / units[0];
    const long double b = (static_cast<long double>(z(first, 1)) - mu[1]) / units[1];
    const long double c = (static_cast<long double>(z(last, 0)) - mu[0]) / units[0];
    const long double e = (static_cast<long double>(z(last, 1)) - mu[1]) / units[1];
    const long double first_length = std::hypot(a, b), last_length = std::hypot(c, e);
    if (first_length > 0.0L && last_length > 0.0L &&
        separates(z, mu, {(e / last_length - b / first_length) / units[0],
                          (a / first_length - c / last_length) / units[1]}, require_positive))
      return true;
    // On a face, the gap is exactly pi, and only the plane through an end ray separates. It touches
    // observations, which is verified only if their products are exact. This happens less often on
    // ARM Macs, where long double is a double, than on x86, where it has 64 significant bits.
    if (require_positive) {
      for (int i : {first, last}) {
        if (separates(z, mu, {static_cast<long double>(z(i, 1)) - mu[1], static_cast<long double>(mu[0]) - z(i, 0)}, true))
          return true;
      }
    }
  }

  // The mean and the fitted multiplier suggest normals. When neither suffices,
  // search independently for the closest point of the hull to the target by
  // moving mass between vertices. Only a verified plane can certify failure.
  const arma::vec mean = arma::mean(Z, 0).t();
  if (separatesDirection(z, mu, Z, units, mean, require_positive) ||
      separatesDirection(z, mu, Z, units, hint, require_positive)) return true;
  if (d <= 2) return false;

  // Observations in a plane that misses the target all have the same projection on its normal, which least
  // squares finds directly. The search below converges too slowly to a plane that is close to the target.
  arma::mat inverse;
  if (arma::pinv(inverse, Z) &&
      separatesDirection(z, mu, Z, units, arma::sum(inverse, 1), require_positive)) return true;

  // An approximate normal can miss an exact face. Use it to order candidate
  // vertices, then reconstruct the face normal in the power-of-two units, which
  // preserve exactly representable differences and normal components.
  auto facet = [&](const arma::vec& direction) {
    if (!direction.is_finite()) return false;
    const double scale = arma::norm(direction, "inf");
    if (!std::isfinite(scale) || scale == 0.0) return false;
    arma::vec projection = Z * (direction / scale);
    if (projection.max() < -projection.min()) projection = -projection;
    const arma::uvec nearest = arma::sort_index(projection);
    const arma::uword pivot = arma::index_max(arma::abs(direction / scale));
    const arma::uvec columns = arma::find(arma::regspace<arma::uvec>(0, d - 1) != pivot);
    arma::mat face(d - 1, d), basis(d - 1, d - 1);
    arma::uword used = 0;
    for (arma::uword i = 1; i < nearest.n_elem && used < d - 1; ++i) {
      arma::rowvec difference(d);
      for (arma::uword j = 0; j < d; ++j)
        difference[j] = (static_cast<long double>(z(nearest[i], j)) - z(nearest[0], j)) / units[j];
      arma::vec component = difference.elem(columns);
      if (used > 0) component -= basis.cols(0, used - 1) * (basis.cols(0, used - 1).t() * component);
      const double length = arma::norm(component, 2);
      if (length <= 64.0 * std::numeric_limits<double>::epsilon() * d * arma::norm(difference, 2)) continue;
      face.row(used) = difference;
      basis.col(used++) = component / length;
    }
    if (used != d - 1) return false;
    arma::vec components, normal(d);
    if (!arma::solve(components, face.cols(columns), -face.col(pivot), arma::solve_opts::fast + arma::solve_opts::no_approx))
      return false;
    normal.elem(columns) = components;
    normal[pivot] = 1.0;
    std::vector<long double> original(d);
    for (arma::uword j = 0; j < d; ++j) original[j] = static_cast<long double>(normal[j]) / units[j];
    return separates(z, mu, original, require_positive);
  };
  if (facet(hint) || facet(mean)) return true;

  arma::vec mass(Z.n_rows, arma::fill::zeros);
  const arma::vec norms = arma::sum(arma::square(Z), 1);
  mass[norms.index_min()] = 1.0;
  for (int i = 0; i < 96; ++i) {
    const arma::vec closest = Z.t() * mass;
    if (separatesDirection(z, mu, Z, units, closest, require_positive)) return true;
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

bool supportRankAmbiguous(const arma::mat& Z, const arma::vec& p, const arma::vec& units,
                          const arma::mat& X, const arma::rowvec& target, double tol) {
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

} // namespace moments
