// The logarithm, its derivatives, its Taylor polynomials, and the logarithm extended by them.
//
// With t = (x - a) / a, the Taylor polynomial of order k of log(x) about a is
//   T(x) = log(a) + sum_{j = 1}^{k} (-1)^(j + 1) t^j / j,
// and for m >= 1 its m-th derivative is
//   T^(m)(x) = a^(-m) sum_{j = m}^{k} (-1)^(j + 1) (j - 1)! / (j - m)! t^(j - m).
// The coefficients (j - 1)! / (j - m)! are integers, so Horner's rule evaluates them exactly from the
// highest power down. The plain derivatives are log(x) and (-1)^(m - 1) (m - 1)! / x^m.

#include "smoothemplik.h"
#include <cmath>

using namespace Rcpp;

namespace {

double logDerivative(double x, int der) {
  if (der == 0) return std::log(x);
  double factorial = 1.0, power = x;
  for (int j = 1; j < der; ++j) {
    factorial *= j;
    power *= x;
  }
  return (der % 2 == 1 ? factorial : -factorial) / power;
}

double taylorLogDerivative(double x, double a, int order, int der) {
  const double t = (x - a) / a;
  if (der == 0) {
    double sum = 0.0;
    for (int j = order; j >= 1; --j) sum = sum * t + (j % 2 == 1 ? 1.0 : -1.0) / j;
    return std::log(a) + t * sum;
  }
  const int top = order - der;  // The highest power of t that survives differentiation
  if (top < 0) return 0.0;
  // b = (m + der - 1)! / m! multiplies t^m. Start from m = top, where it is the product of
  // top + 1, ..., top + der - 1, and step down with b_(m - 1) = b_m m / (m + der - 1), an exact division.
  double b = 1.0;
  for (int j = top + 1; j <= top + der - 1; ++j) b *= j;
  double sum = 0.0;
  for (int m = top; m >= 0; --m) {
    sum = sum * t + ((m + der) % 2 == 1 ? b : -b);
    if (m > 0) b = b * m / (m + der - 1);
  }
  double power = a;
  for (int j = 1; j < der; ++j) power *= a;
  return sum / power;
}

}  // namespace

double logTaylorDerivative(double x, double lower, double upper, int der, int order) {
  if (order == NA_INTEGER || order < 0 || (x >= lower && x <= upper)) return logDerivative(x, der);
  return taylorLogDerivative(x, x < lower ? lower : upper, order, der);
}

// The d-th derivative of the Taylor polynomial of order k of log(x) about a.
// [[Rcpp::export]]
NumericVector tlogCPP(NumericVector x, NumericVector a = NumericVector::create(1.0), int k = 4, int d = 0) {
  const R_xlen_t n = x.size();
  if (a.size() != 1 && a.size() != n) stop("'a' must be either length 1 or the same length as 'x'.");
  if (k < 0 || d < 0) stop("The polynomial order 'k' and derivative order 'd' must be non-negative integer scalars.");
  NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) out[i] = taylorLogDerivative(x[i], a[a.size() == 1 ? 0 : i], k, d);
  return out;
}

// The logarithm extended by its Taylor polynomials outside [lower, upper], and its derivatives:
// a vector for one derivative order, otherwise a matrix with a column for each order.
// [[Rcpp::export]]
SEXP logTaylorCPP(const NumericVector& x, NumericVector lower, NumericVector upper,
                  IntegerVector der = IntegerVector::create(0), int order = 4) {
  const R_xlen_t n = x.size(), m = der.size();
  if (lower.size() == 1) lower = NumericVector(n, lower[0]);
  if (upper.size() == 1) upper = NumericVector(n, upper[0]);
  if (lower.size() != n || upper.size() != n) stop("`lower` and `upper` must have the same length: one or the length of `x`.");
  for (R_xlen_t i = 0; i < n; ++i) {
    if (lower[i] > upper[i]) stop("Thresholds not ordered: lower[i] must be <= upper[i].");
  }
  for (int d : der) {
    if (d < 0) stop("All derivative orders must be non-negative.");  // NA_INTEGER is negative too
  }
  NumericMatrix out(n, m);
  for (R_xlen_t j = 0; j < m; ++j) {
    for (R_xlen_t i = 0; i < n; ++i) out(i, j) = logTaylorDerivative(x[i], lower[i], upper[i], der[j], order);
  }
  if (m == 1) return NumericVector(out.begin(), out.end());
  return out;
}
