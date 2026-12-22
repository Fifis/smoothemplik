# d-th derivative of the k-th-order Taylor expansion of log(x)
dlog <- function(x, d = 0L) dlogCPP(x, d)

#' d-th derivative of the k-th-order Taylor expansion of log(x)
#'
#' @param x Numeric: a vector of points for which the logarithm is to be evaluated
#' @param a Scalar: the point at which the polynomial approximation is computed
#' @param k Non-negative integer: maximum polynomial order in the Taylor expansion
#'   of the original function. `k = 0` returns a constant.
#' @param d Non-negative integer: derivative order
#'
#' Note that this function returns the d-th derivative of the k-th-order Taylor expansion, not the
#' k-th-order approximation of the d-th derivative. Therefore, the degree of the resulting polynomial
#' is \eqn{d-k}{d-k}.
#'
#' @return The approximating Taylor polynomial around `a` of the order `d-k` evaluated at `x`.
#' @export
#'
#' @examples
#' cl <- rainbow(9, end = 0.8, v = 0.8, alpha = 0.8)
#' a <- 1.5
#' x <- seq(a*2, a/2, length.out = 101)
#' f <- function(x, d = 0)  if (d == 0) log(x) else ((d%%2 == 1)*2-1) * 1/x^d * gamma(d)
#' oldpar <- par(mfrow = c(2, 3), mar = c(2, 2, 2.5, 0.2))
#' for (d in 0:5) {
#' y <- f(x, d = d)
#' plot(x, y, type = "l", lwd = 7, bty = "n", ylim = range(0, y),
#'        main = paste0("d^", d, "/dx^", d, " Taylor(Log(x))"))
#'   for (k in 0:8) lines(x, tlog(x, a = a, k = k, d = d), col = cl[k+1], lwd = 1.5)
#'   points(a, f(a, d = d), pch = 16, cex = 1.5, col = "white")
#' }
#' legend("topright", as.character(0:8), title = "Order", col = cl, lwd = 1)
#' par(oldpar)
tlog <- function(x, a = as.numeric(c(1.0)), k = 4L, d = 0L) tlogCPP(x, a, k, d)


#' Least-squares regression via SVD
#'
#' @param x Model matrix.
#' @param y Response vector.
#' @param rel.tol Relative zero tolerance for generalised inverse via SVD.
#' @param abs.tol Absolute zero tolerance for generalised inverse via SVD.
#'
#' Newton steps for many empirical likelihoods are of least-squares type.
#' Denote \eqn{x^+} to be the generalised inverse of `x`.
#' If SVD algorithm failures are encountered, it sometimes helps to try
#' `svd(t(x))` and translate back. First check to ensure that
#' `x` does not contain `NaN`, or `Inf`, or `-Inf`.
#'
#' The tolerances are used to check the closeness of singular values to zero. The values of the
#' singular-value vector `d` that are less than
#' `max(rel.tol * max(d), abs.tol)` are set to zero.
#'
#' @return A vector of coefficients.
#' @export
#'
#' @examples
#' b.svd <- svdlm(x = cbind(1, as.matrix(mtcars[, -1])), y = mtcars[, 1])
#' b.lm  <- coef(lm(mpg ~ ., data = mtcars))
#' b.lm - b.svd  # Negligible differences
svdlm <- function(x, y, rel.tol = 1e-9, abs.tol = 1e-100) {
  if (is.null(dim(x))) x <- as.matrix(x)
  svdlmCPP(x = x, y = y, rel_tol = rel.tol, abs_tol = abs.tol)
}


#' Modified logarithm with derivatives
#'
#' @param x Numeric vector for which approximated logarithm is to be computed.
#' @param order Positive integer: Taylor approximation order. If `NA`, returns `log(x)` or its derivative.
#' @param lower Lower threshold below which approximation starts; can be a scalar of a vector of the same length as `x`.
#' @param upper Upper threshold above which approximation starts; can be a scalar of a vector of the same length as `x`.
#' @param der Non-negative integer: 0 yields the function, 1 and higher yields derivatives
#'
#' @details
#' Provides a family of alternatives to -log() and derivative thereof in order to attain self-concordance and
#' computes the modified negative logarithm and its first derivatives.
#' For lower <= x <= upper, returns just the logarithm. For x < lower and x > upper, returns the Taylor approximation of the given `order`.
#' 4th order is the lowest that gives self concordance.
#'
#' @return A numeric matrix with `(order+1)` columns containing the values of the modified log and its derivatives.
#' @export
#'
#' @examples
#' x <- seq(0.01^0.25, 2^0.25, length.out = 51)^4 - 0.11 # Denser where |f'| is higher
#' plot(x,  log(x)); abline(v = 0, lty = 2) # Observe the warning
#' lines(x, logTaylor(x, lower = 0.2), col = 2)
#' lines(x, logTaylor(x, lower = 0.5), col = 3)
#' lines(x, logTaylor(x, lower = 1, upper = 1.2, order = 6), col = 4)
#'
#' # Substitute log with its Taylor approx. around 1
#' x <- seq(0.1, 2, 0.05)
#' ae <- abs(sapply(2:6, function(o) log(x) - logTaylor(x, lower=1, upper=1, order=o)))
#' matplot(x[x!=1], ae[x!=1,], type = "l", log = "y", lwd = 2,
#'   main = "Abs. trunc. err. of Taylor expansion at 1", ylab = "")
#'
#' # Vanilla logarithm
#' identical(logTaylor(2, order = NA), log(2))
logTaylor <- function(x, lower = NULL, upper = NULL, der = 0, order = 4) {
  n <- length(x)
  if (is.null(order) || !is.finite(order) || identical(order, 0) || identical(order, 0L)) {
    dlog(x, d = der)
  } else {
    if (is.null(lower)) lower <- rep(1/n, n)
    if (is.null(upper)) upper <- rep(Inf, n)
    logTaylorCPP(x, lower, upper, der, order)
  }
}


# Solve for coefficients a, b, c of the parabola y = a*x^2 + b*x + c
# using the three points (x0, y0), (x1, y1), (x2, y2) using Cramer's rule
# smoothemplik:::getParabola3(c(-1, 0, 1), c(2, 0, 2))
# x0 <- c(-1, 0, 2); y0 <- c(0, 1, 1)
# abc <- smoothemplik:::getParabola3(x0, y0)
# f <- function(x) abc[1]*x^2 + abc[2]*x + abc[3]
# curve(f, -1.5, 2.5); points(x0, y0)
getParabola3 <- function(x, y) {
  if (length(x) != 3 || length(y) != 3)
    stop("getParabola3: Input vectors x and y must each be of length 3.", call. = FALSE)
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (!all(is.finite(c(x, y)))) return(rep(NA_real_, 3))
  if (x[1] == x[2] || x[1] == x[3] || x[2] == x[3])
    stop("getParabola3: Input x values must be distinct.", call. = FALSE)

  # Subtracting consecutive equations eliminates c and leaves a 2x2 system in (a, b)
  A1 <- x[1]*x[1] - x[2]*x[2]
  B1 <- x[1] - x[2]
  C1 <- y[1] - y[2]
  A2 <- x[2]*x[2] - x[3]*x[3]
  B2 <- x[2] - x[3]
  C2 <- y[2] - y[3]
  det <- A1*B2 - A2*B1
  if (abs(det) < .Machine$double.eps)
    warning("getParabola3: Poor quality of fitted parabola (the determinant in the denominator is less than the machine epsilon).", call. = FALSE)

  a <- (C1*B2 - C2*B1) / det
  b <- (A1*C2 - A2*C1) / det
  c(a, b, y[1] - a*x[1]*x[1] - b*x[1])
}


# Get the coefficients of a parabola with f(x), f'(x), f''
# f(x) = 2x^2 + 3x - 5
# f' = 4x + 3
# f'' = 4
# If x = -1, (f, f', f'') = (-6, -1, 4)
# smoothemplik:::getParabola(-1, -6, -1, 4)
getParabola <- function(x, f, fp, fpp) {
  if (length(x) != 1 || length(f) != 1 || length(fp) != 1 || length(fpp) != 1)
    stop("getParabola: Inputs x, f, fp, fpp must be scalars.", call. = FALSE)
  if (!all(is.finite(c(x, f, fp, fpp)))) return(rep(NA_real_, 3))
  # a = f''/2, b = f' - f''*x, c = f - f'*x + f''*x^2/2
  c(0.5*fpp, fp - fpp*x, f - fp*x + 0.5*fpp*x*x)
}


#' Damped Newton optimiser
#'
#' @param fn A function that returns a list: f, f', f''.
#' If the function takes vector arguments, the dimensions of the list components must
#' be 1, `dim X`, `(dim X) x (dim X)`. The function must be (must be twice continuously
#' differentiable at x)
#' @param par Numeric vector: starting point.
#' @param thresh A small scalar: stop when Newton decrement squared falls belowe `thresh`.
#' @param itermax Maximum iterations. Consider optimisation failed if the maximum is reached.
#' @param alpha Back-tracking parameter strictly between 0 and 0.5: acceptance of a decrease in function value by alpha*f of the prediction.
#' @param beta Back-tracking parameter strictly between 0 and 1: reduction of the step size until
#'   the stopping criterion is met. 0.1 corresponds to a very crude search, 0.8 corresponds
#'   to a less crude search.
#' @param backeps Back-tracking threshold: the search can miss by this much. Consider setting it to 1e-10
#'   if backtracking seems to be failing due to round-off.
#' @param verbose Logical: if true, prints the tracing infornation (iteration log).
#'
#' This is a translation of Algorithm 9.5 from \insertCite{boyd2004convex}{smoothemplik} into C++.
#'
#' @references
#' \insertAllCited{}
#'
#' @return A list:
#' @export
#'
#' @examples
#' f1 <- function(x)
#'   list(fn = x - log(x), gradient = 1 - 1/x, Hessian = matrix(1/x^2, 1, 1))
#' optim(2, function(x) f1(x)[["fn"]], gr = function(x) f1(x)[["gradient"]], method = "BFGS")
#' dampedNewton(f1, 2, verbose = TRUE)
#'
#' # The minimum of f3 should be roughly at -0.57
#' f3 <- function(x)
#'   list(fn = sum(exp(x) + 0.5 * x^2), gradient = exp(x) + x, Hessian =  diag(exp(x) + 1))
#' dampedNewton(f3, seq(0.1, 5, length.out = 11), verbose = TRUE)
dampedNewton <- function(fn, par, thresh  = 1e-30, itermax = 100,
                         verbose = FALSE, alpha = 0.3, beta = 0.8, backeps = 0.0) {
  dampedNewtonCPP(fn = fn, par = par, thresh = thresh, itermax = itermax, verbose = verbose,
                  alpha = alpha, beta = beta, backeps = backeps)
}


#' Weighted trimmed mean
#'
#' Compute a weighted trimmed mean, i.e. a mean that assigns non-negative weights
#' to the observations and (2)  discards an equal share of total weight from
#' each tail of the distribution before averaging.
#'
#' For example, `trim = 0.10` removes 10% of the weight from the left tail and 10%
#' from the right (20% in total), then takes the weighted mean of what is left.
#' Setting `trim = 0.5` returns the weighted median.
#'
#' @param x Numeric vector of data values.
#' @param trim Single number in \eqn{[0,\,0.5]}. Fraction of the total weight to cut
#'   from each tail.
#' @param w Numeric vector of non-negative weights of the same length as `x`.
#'   If `NULL` (default), equal weights are used.
#' @param na.rm Logical: should `NA` values in `x` or `w` be removed?
#' @param ... Further arguments passed to [`weighted.mean()`][stats::weighted.mean()] (for compatibility).
#'
#' @details
#' The algorithm follows these steps:
#'
#' 1. Sort the data by `x` and accumulate the corresponding weights.
#' 2. Identify the lower and upper cut-points that mark the central
#'    share of the total weight.
#' 3. Drop observations whose cumulative weight lies entirely
#'    outside the cut-points and proportionally down-weight the two (at most)
#'    remaining outermost observations.
#' 4. Return the weighted mean of the retained mass.  If `trim == 0.5`,
#'    only the 50% quantile remains, so the function returns the weighted median.
#'
#' @return A single numeric value: the trimmed weighted mean of `x`. Returns `NA_real_`
#' if no non-`NA` observations remain after optional `na.rm` handling.
#' @export
#'
#' @seealso
#' [`mean()`][base::mean()] for the unweighted trimmed mean, [`weighted.mean()`][stats::weighted.mean()] for the untrimmed weighted mean.
#'
#' @examples
#' set.seed(1)
#' z <- rt(100, df = 3)
#' w <- pmin(1, 1 / abs(z)^2)  # Far-away observations tails get lower weight
#'
#' mean(z, trim = 0.20)  # Ordinary trimmed mean
#' trimmed.weighted.mean(z, trim = 0.20)  # Same
#'
#' weighted.mean(z, w)   # Ordinary weighted mean (no trimming)
#' trimmed.weighted.mean(z, w = w)  # Same
#'
#' trimmed.weighted.mean(z, trim = 0.20, w = w)  # Weighted trimmed mean
#' trimmed.weighted.mean(z, trim = 0.5,  w = w)  # Weighted median
trimmed.weighted.mean <- function(x, trim = 0, w = NULL, na.rm = FALSE, ...) {
  if (trim == 0)  return(stats::weighted.mean(x, w, na.rm = na.rm, ...))
  if (is.null(w)) return(mean(x, trim = trim, na.rm = na.rm, ...))
  if (length(w) != length(x)) stop("'w' must have the same length as 'x'")
  if (any(w < 0, na.rm = TRUE)) stop("'w' must contain non-negative numbers only")
  if (trim < 0) stop("'trim' must be in [0, .5]")
  if (trim > 0.5) trim <- 0.5

  if (na.rm) {
    ok <- !(is.na(x) | is.na(w))
    x  <- x[ok]
    w <- w[ok]
  }
  if (length(x) < 1) return(NA_real_)

  # Sort all observations by value
  ord <- order(x)
  x   <- x[ord]
  w   <- w[ord]

  totw <- sum(w)
  cumwfrac <- cumsum(w) / totw  # Cumulative weight share
  prevfrac <- c(0, utils::head(cumwfrac, -1))  # Share up to before obs
  # Lower and upper cut points (fractions of weight)
  L <- trim
  U <- 1 - trim

  # Initialise kept weights after trimming
  keepw <- w
  keepw[cumwfrac <= L | prevfrac >= U] <- 0  # Fully trimmed observations
  ## Partially trimmed observations (one on each side at most)
  idxL <- prevfrac < L & cumwfrac > L
  if (any(idxL)) keepw[idxL] <- w[idxL] * (cumwfrac[idxL] - L) / (w[idxL]/totw)
  idxU <- prevfrac < U & cumwfrac > U
  if (any(idxU)) keepw[idxU] <- w[idxU] * (U - prevfrac[idxU]) / (w[idxU]/totw)

  stats::weighted.mean(x, keepw, na.rm = na.rm, ...)
}


#' Process input weights for all EL-like functions
#'
#' @param ct Numeric vector of weights. If `NULL`, equal weights are used.
#' @param n The number of observations. Must be equal to the length of `ct`.
#' @param verbose Logical: show warnings about small weights?
#' @param renormalise Logical: divide the weights by their total so that they
#'   become valid probabilities?
#' @param allow.negative Logical: skip non-negativity check for weights?
#' @param tolerance Weight tolerance for counts to improve numerical stability
#'   (defaults to `sqrt(.Machine$double.eps)` times the maximum weight).
#' @param truncate.to Counts under `tolerance` will be set to this value.
#'   In most cases, setting this to `0` (default) or `tolerance`
#'   is a viable solution for the near-zero-denominator problem. Important:
#'   zero weights are not re-truncated to a non-zero floor!
#'
#' @details
#' If `renormalise` is `FALSE`, then use the total sum of counts as the number of observations,
#'   like in vanilla empirical likelihood with observation multiplicity,
#'   due to formula (2.9) in \insertCite{owen2001empirical}{smoothemplik},
#'   otherwise re-normalises the counts to add up to 1 according to
#'   \insertCite{cosma2019inference}{smoothemplik}
#'   (p. 170, the topmost formula)
#'
#' @return A list with two elements: `ct` contains the processed weights, and `nonz`
#' the indices of non-zero weights.
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' set.seed(1)
#' wghts <- processWeights(c(0, 1:4), 5, renormalise = TRUE)
#' wghts
#' wghts2 <- processWeights(c(1e-8, 1e-2, 1e2), 3)
#' wghts2  # The first weight is zeroed out
#'
#' @export
processWeights <- function(ct, n, verbose = FALSE, renormalise = FALSE,
                           allow.negative = FALSE, tolerance = NULL, truncate.to = 0) {
  if (is.null(ct)) ct <- rep(1, n)
  if (length(ct) != n) stop("The length of ct must equal the number of rows in z")
  if (any(!is.finite(ct))) stop("Non-finite weights (NA, NaN, Inf) are not welcome.")
  if (any(ct < 0)) {
    if (!allow.negative) stop("Negative weights are not allowed.")
    if (verbose) warning("Negative weights are present.")
  }

  ctsum <- sum(ct)
  if (!is.finite(ctsum) || ctsum <= 0)
    stop("The total sum of observation weights must be finite and positive.")

  # If originally the weights were too small, too many points would be truncated
  # Warn if any non-zero weights are smaller than weight.tolerance
  if (is.null(tolerance)) tolerance <- max(ct, 1) * sqrt(.Machine$double.eps)
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0)
    stop("Weight tolerance must be a non-negative scalar.")

  if (length(truncate.to) != 1L || !is.finite(truncate.to) || truncate.to < 0)
    stop("The truncation floor must be a non-negative scalar.")

  # Do not issue a warning if zero weights undergo idempotent truncation
  closeto0 <- (ct > 0 & ct < tolerance)
  if (any(closeto0)) {
    if (verbose) warning("Positive counts closer to 0 than ", sprintf("%1.2e", tolerance),
                         " have been replaced with ", if (truncate.to == 0) "0." else truncate.to)
    ct[closeto0] <- truncate.to
  }

  # Check the total weight after truncation
  ctsum <- sum(ct)
  if (!is.finite(ctsum) || ctsum <= 0)
    stop("The total sum of observation weights after truncation must be finite and positive.")
  if (renormalise) ct <- ct / ctsum

  # Re-normalising (optionally) only after weight truncation
  nonz <- which(ct != 0)  # These have not been truncated
  if (length(nonz) == 0) stop("No valid observations remain in the sample.")

  return(list(ct = ct, nonz = nonz))
}

# GEL dispatches with counts already prepared. Direct solver calls validate and process
# their own counts. This private token keeps the public weight controls unchanged.
gelPreparedCounts <- new.env(parent = emptyenv())

gelSolverWeights <- function(ct, n, verbose, control) {
  if (identical(control, gelPreparedCounts)) return(list(ct = ct, nonz = which(ct != 0)))
  do.call(processWeights, c(list(ct = ct, n = n, verbose = verbose), control))
}

# Compare exact coordinate bounds on the retained support. Equality in a constant
# column is an affine restriction. Equality in a varying one forces zero masses.
momentBoxStatus <- function(z, mu, ct) {
  if (!nrow(z) || !all(is.finite(z)) || !all(is.finite(mu)) || any(ct <= 0)) return("undetermined")
  bounds <- vapply(seq_along(mu), function(j) range(z[, j]), numeric(2L))
  lower <- bounds[1L, ]
  upper <- bounds[2L, ]
  if (any(mu < lower | mu > upper)) return("exterior")
  if (any(lower < upper & (mu == lower | mu == upper))) return("face")
  "undetermined"
}

outsideMomentBox <- function(z, mu, ct) momentBoxStatus(z, mu, ct) == "exterior"

# Report proven infeasibility in the same list shape as the native EL and ET solvers.
momentBoxFailure <- function(n, d, row.names, return.weights, deriv, verbose, face = FALSE) {
  if (verbose) {
    message <- if (face) "The target is on a boundary of the positive-weight support." else
      "The target is strictly outside the coordinate bounds of the positive-weight support."
    warning(message, call. = FALSE)
  }
  wts <- if (return.weights) stats::setNames(numeric(n), row.names) else NULL
  list(logelr = -Inf, lam = rep(NA_real_, d), wts = wts, deriv = if (deriv) rep(NA_real_, 2L) else NULL,
       exitcode = 5L, iter = 0L, ndec = NA_real_, gradnorm = NA_real_)
}



