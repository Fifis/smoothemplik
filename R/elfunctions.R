#' Uni-variate empirical likelihood via direct lambda search
#'
#' Empirical likelihood with counts to solve one-dimensional problems efficiently with Brent's root search algorithm.
#' Conducts an empirical likelihood ratio test of the hypothesis that the mean of `z` is `mu`.
#' The names of the elements in the returned list are consistent with the original R code
#' in \insertCite{owen2017weighted}{smoothemplik}.
#'
#' @param z A numeric vector containing the observations.
#' @param mu Hypothesised mean of `z` in the moment condition.
#' @param ct Numeric count variable with non-negative values that indicates the multiplicity of observations.
#'   Can be fractional. See [processWeights()] for weight truncation and normalisation.
#' @param shift The value to add in the denominator (useful in case there are extra Lagrange multipliers):
#'   \eqn{1 + \lambda'Z + shift}{1 + lambda'Z + shift.}.
#' @param return.weights Logical: if `TRUE`, returns the empirical probabilities.
#'   Default is memory-saving (`FALSE`).
#' @param boundary.tolerance Relative tolerance for determining when lambda is not an interior
#'   solution because it is too close to the boundary. Unit: fraction of the feasible bracket length.
#' @param deriv Logical: if `TRUE`, computes and returns the first two derivatives of log-ELR w.r.t. `mu`.
#' @param weight.control Named list of arguments passed to [processWeights()],
#'   including `renormalise`, `tolerance`, and `truncate.to`.
#' @param log.control List of arguments passed to [logTaylor()].
#' @param verbose Logical: if `TRUE`, prints warnings.
#' @inheritParams EL1
#' @param newton.control Newton settings described in [EL1()]. Without effective ratio bounds,
#'   the unrestricted fit accepts only `verbose`. An explicit `verbose` entry takes precedence in either fit.
#' @param lambda.init Starting moment multiplier for the bounded fit, which uses
#'   the damped Newton method. Without ratio bounds, Brent's method needs only
#'   the bracket derived below, so `lambda.init` is ignored with a warning.
#'
#' @details
#' This function provides the core functionality for univariate empirical likelihood.
#' With ratio bounds, the shared dual solver estimates both the scalar moment
#' multiplier and the normalisation multiplier. Directional derivatives still
#' refer to the scalar target `mu`. The Brent bracket and its estimated
#' precision pertain to the unbounded fit. Code 6 denotes certified
#' infeasibility for the bounded fit.
#' The technical details is given in \insertCite{cosma2019inference}{smoothemplik},
#' although the algorithm used in that paper is slower than the one provided by this function.
#'
#' If `weight.control$renormalise` is `FALSE`, then use the total sum of counts as the number
#' of observations, like in vanilla empirical likelihood, due to formula (2.9) in
#' \insertCite{owen2001empirical}{smoothemplik}; otherwise re-normalise the counts to 1
#' according to \insertCite{cosma2019inference}{smoothemplik} (see p. 170, the topmost formula).
#'
#' Since we know that the EL probabilities belong to (0, 1), the interval (bracket) for \eqn{\lambda}{l} search
#' can be determined in the spirit of formula (2.9) from \insertCite{owen2001empirical}{smoothemplik}. Let
#' \eqn{z^*_i := z_i - \mu}{Z[i] := z[i] - mu} be the recentred observations.
#' \deqn{p_i = c_i/N \cdot (1 + \lambda z^*_i + s)^{-1}}{p[i] = c[i]/N * 1/(1 + l*Z[i] + s)}
#' The probabilities are bounded from above: \eqn{p_i<1}{p[i] < 1} for all *i*, therefore,
#' \deqn{c_i/N \cdot (1 + \lambda z^*_i + s)^{-1} < 1}{c[i]/N * 1/(1 + l*Z[i] + s) < 1}
#' \deqn{c_i/N - 1 - s < \lambda z^*_i}{c[i]/N - 1 - s < l*Z[i]}
#' Two cases: either \eqn{z^*_i<0}{Z[i] < 0}, or \eqn{z^*_i>0}{Z[i] > 0}
#' (cases with \eqn{z^*_i=0}{Z[i] = 0} are trivially excluded because they do not affect the EL). Then,
#' \deqn{(c_i/N - 1 - s)/z^*_i > \lambda,\ \forall i: z^*_i<0}{(c[i]/N - 1 - s)/Z[i] > l,  such i that Z[i]<0}
#' \deqn{(c_i/N - 1 - s)/z^*_i < \lambda,\ \forall i: z^*_i>0}{(c[i]/N - 1 - s)/Z[i] < l,  such i that Z[i]>0}
#' which defines the search bracket:
#' \deqn{\lambda_{\min} := \max_{i: z^*_i>0} (c_i/N - 1 - s)/z^*_i}{l > max_{i: Z[i]>0} (c_i/N - 1 - s)/Z[i]}
#' \deqn{\lambda_{\max} := \min_{i: z^*_i<0} (c_i/N - 1 - s)/z^*_i}{l < min_{i: Z[i]<0} (c_i/N - 1 - s)/Z[i]}
#' \deqn{\lambda_{\min} < \lambda < \lambda_{\max}}
#'
#' (This derivation contains *s*, which is the extra shift that extends the
#' function to allow mixed conditional and unconditional estimation;
#' Owen's textbook formula corresponds to \eqn{s = 0}{s = 0}.)
#'
#' The actual tolerance of the lambda search in `brentZero` is
#' \eqn{2 |\lambda_{\max}| \epsilon_m + \mathrm{tol}/2}{2 * MachEps * l_max + tol/2},
#' where `tol` is `.Machine$double.eps` and
#' \eqn{\epsilon_m}{MachEps} is `.Machine$double.eps`.
#'
#' The sum of log-weights is maximised without Taylor expansion, forcing `mu` to be inside
#' the convex hull of `z`; otherwise, `logelr` is `-Inf`. If a violation is happening, consider
#' extending the logarithm above a finite limit, as in `log.control = list(order = 4, upper = length(z))`,
#' or switching to Euclidean likelihood via [EuL()]. With the default `log.control$upper = Inf`, the
#' logarithm is extended only below `log.control$lower`, and `logelr` remains `-Inf`, because all arguments
#' of the logarithm can grow together outside the hull. A finite limit also changes `logelr` inside the
#' hull if the probability of an observation is less than its share of the counts divided by the limit.
#'
#' @return A list with the following elements:
#'
#' - `logelr` Logarithm of the empirical likelihood ratio.
#' - `lam` The Lagrange multiplier.
#' - `wts` Observation weights/probabilities (of the same length as `z`).
#' - `iter` The number of iterations used (from `brentZero`).
#' - `bracket` The admissible interval for lambda (that is, yielding weights between 0 and 1).
#' - `estim.prec` The approximate estimated precision of lambda (from `brentZero`).
#' - `f.root` The value of the derivative of the objective function w.r.t. lambda at the root (from `brentZero`). Values `> sqrt(.Machine$double.eps)` indicate convergence problems.
#' - `deriv` If requested, the first two derivatives of log-ELR w.r.t. `mu`
#' - `exitcode` An integer indicating the reason of termination.
#' - `message` Character string describing the optimisation termination status.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [EL1()] for multi-variate EL based on minimisation w.r.t. lambda.
#'
#' @examples
#' # Figure 2.4 from Owen (2001) -- with a slightly different data point
#' earth <- c(
#'   5.5, 5.61, 4.88, 5.07, 5.26, 5.55, 5.36, 5.29, 5.58, 5.65, 5.57, 5.53, 5.62, 5.29,
#'   5.44, 5.34, 5.79, 5.1, 5.27, 5.39, 5.42, 5.47, 5.63, 5.34, 5.46, 5.3, 5.75, 5.68, 5.85
#' )
#' # Root searching (EL0) is faster than minimisation w.r.t. lambda (EL1)
#' set.seed(1)
#' system.time(r0 <- replicate(40, EL0(sample(earth, replace = TRUE), mu = 5.517)))
#' set.seed(1)
#' system.time(r1 <- replicate(40, EL1(sample(earth, replace = TRUE), mu = 5.517)))
#' plot(apply(r0, 2, "[[", "logelr"), apply(r1, 2, "[[", "logelr") - apply(r0, 2, "[[", "logelr"),
#'      bty = "n", xlab = "log(ELR) computed via dampened Newton method",
#'      main = "Discrepancy between EL1 and EL0", ylab = "")
#' abline(h = 0, lty = 2)
#'
#' # Handling the convex hull violation differently
#' EL0(1:9)  # logelr = -Inf
#' EL0(1:9, log.control = list(order = 4))  # Still -Inf: the logarithm is extended only below
#' EL0(1:9, log.control = list(order = 2, upper = 9))  # Finite
#' EL0(1:9, log.control = list(order = 4, upper = 9))  # Finite
#'
#' # Warning: depending on the compiler, the discrepancy between EL and EL0
#' # can be one million (1) times larger than the machine epsilon despite both of them
#' # being written in pure R
#' # The results from Apple clang-1400.0.29.202 and Fortran GCC 12.2.0 are different from
#' # those obtained under Ubuntu 22.04.4 + GCC 11.4.0-1ubuntu1~22.04,
#' # Arch Linux 6.6.21 + GCC 14.1.1, and Windows Server 2022 + GCC 13.2.0
#' out0 <- EL0(earth, mu = 5.517, return.weights = TRUE)[1:4]
#' out1 <- EL1(earth, mu = 5.517, return.weights = TRUE)[1:4]
#' print(c(out0$lam, out1$lam), 16)
#'
#' # Value of lambda                                EL0                 EL1
#' # aarch64-apple-darwin20          -1.5631313957?????  -1.5631313955?????
#' # Windows, Ubuntu, Arch           -1.563131395492627  -1.563131395492627
#' @export
EL0 <- function(z, mu = NULL, ct = NULL, shift = NULL, return.weights = FALSE,
                boundary.tolerance = 1e-9, deriv = FALSE, verbose = FALSE,
                weight.control = list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0),
                log.control = list(order = NULL, lower = NULL, upper = NULL),
                lower = NULL, upper = NULL, newton.control = list(), lambda.init = NULL
) {
  if (NCOL(z) > 1) stop("Only one-dimensional vectors or matrices are supported.")
  if (is.data.frame(z)) z <- as.matrix(z)
  if (any(!is.finite(z))) stop("Non-finite observations (NA, NaN, Inf) are not welcome.")
  crFit(z, mu, ct, -1, lambda.init, return.weights, deriv, weight.control, newton.control, lower, upper, shift = shift,
        log.control = log.control, scalar = TRUE, boundary.tolerance = boundary.tolerance, verbose = verbose)
}


#' Self-concordant multi-variate empirical likelihood with counts
#'
#' Implements the empirical-likelihood-ratio test for the mean of the coordinates of `z`
#' (with the hypothesised value `mu`). The counts need not be integer;
#' in the context of local likelihoods, they can be kernel observation weights.
#'
#' @param z A numeric vector or a matrix with one data vector per column.
#' @param mu Hypothesised mean, default `(0 ... 0)` in \eqn{R^{\mathrm{ncol}(z)}}{R^ncol(z)}.
#' @param ct Numeric count variable with non-negative values that indicates the multiplicity of observations.
#' @param shift The value to add in the denominator (useful in case there are extra
#'   Lagrange multipliers): \eqn{1 + \lambda'Z + shift}{1 + lambda'Z + shift}.
#' @param lambda.init Starting lambda, default `(0 ... 0)`. Improves speed and accuracy
#'   in sequential problems if supplied from the previous iteration.
#' @param return.weights Logical: if `TRUE`, returns the empirical probabilities.
#'   Default is memory-saving (`FALSE`).
#' @param lower,upper Multiplicative bounds on each implied probability divided
#'   by its normalised processed count. Supply scalars or vectors in the original
#'   row order. `NULL` means zero for `lower` and infinity for `upper`.
#'   In a bounded fit, rows with zero processed counts have zero implied
#'   probability. Vacuous bounds select the ordinary fit.
#' @param weight.control List of arguments passed to [processWeights()].
#' @param log.control A named list containing the order of Taylor expansion of the logarithm
#' (positive even integer such that the Taylor approximation of this order to
#'   \eqn{\log x}{log(x)} is self-concordant; usually 4 or 2) and the
#'   lower (default `1/NROW(z)`) and upper (default `Inf`) bounds beyond which it should occur
#'   (all three are passed to [logTaylor()]). The default uses the ordinary logarithm.
#' @param deriv Logical: if `TRUE`, computes and returns the first two directional derivatives
#'   of log-ELR w.r.t. `mu` in the direction of the hypothesised value.
#' @param newton.control Named list of optional damped Newton settings.
#'   - `thresh` is the tolerance on the squared Newton decrement (default `1e-30`).
#'   - `itermax` is the iteration limit (default `100L`).
#'   - `verbose` enables iteration tracing and fit diagnostics (default `FALSE`).
#'   - `alpha` is the Armijo sufficient-decrease factor (default `0.3`).
#'   - `beta` is the backtracking step multiplier (default `0.8`).
#'   - `backeps` is the slack in the Armijo condition (default `0`).
#'   - `gradtol` is the gradient-norm tolerance (default `0`). The solvers apply it after dividing each centred
#'     column by the power of two in \eqn{(q/2, q]}, where \eqn{q} is the 90th percentile of its non-zero absolute values.
#'   - `steptol` is the relative step tolerance (default `0`).
#'   - `ftol` is the relative objective-change tolerance (default `0`).
#'   - `stallmax` is the number of consecutive iterations below both relative tolerances (default `5L`).
#'
#'   With the zero defaults, the search runs until rounding error stops it. It ends once the
#'   gradient is no larger than machine epsilon times the size of the terms summed into it.
#'   Near the minimum, rounding blurs the differences of the objective, so a full Newton step is accepted
#'   there if it halves the gradient. The search also ends when neither this rule nor a measurable decrease
#'   of the objective admits another step.
#'   Positive tolerances end the search earlier.
#'
#'
#' @details
#' Negative weights are not allowed. They could be useful in some applications, but they can destroy
#' convexity or even boundedness. They also make the Newton step fail to be of least squares type.
#'
#' The multipliers are found by damped Newton iteration. For unshifted ordinary EL, a
#' successful fit has positive probabilities at every observation with positive
#' processed counts, total mass one, and zero centred moments within numerical
#' tolerance. The mass and the moment residuals (scaled by their column magnitudes)
#' must be within the square root of machine precision. A verified separating
#' plane rules out a full-support fit on a proper hull face or in the exterior.
#' Ratio bounds use the ordinary, unshifted EL logarithm. The solver fits a
#' separate normalisation multiplier and verifies the bounds and the calibration
#' equations. A second derivative can be unavailable where a bound starts or
#' ceases to bind.
#'
#' Implementation note: the EL solver also guarantees a descent direction; if the Newton step is non-descent or non-finite,
#' it falls back to steepest descent (negative gradient), which keeps the line search well-behaved.
#'
#' Tweak `alpha` and `beta` with extreme caution. See \insertCite{boyd2004convex}{smoothemplik},
#' pp. 464--466 for details. It is necessary that `0 < alpha < 1/2` and `0 < beta < 1`.
#' `alpha = 0.3` seems better than 0.01 on some 2-dimensional test data (sometimes fewer iterations).
#'
#' The argument names, except for `lambda.init`, are matching the original names in Art B. Owen's implementation.
#' The highly optimised one-dimensional counterpart, [EL0()], is designed to return a faster
#' and a more accurate solution in the one-dimensional case.
#'
#' @source This original code was written for \insertCite{owen2013self}{smoothemplik}
#' and [published online](https://artowen.su.domains/empirical/) by Art B. Owen
#' (March 2015, February 2017). The present version was rewritten in `Rcpp` and
#' slightly reworked to contain fewer inner functions and loops.
#'
#' @return A list with the following values:
#'
#' - `logelr` Log of empirical likelihood ratio (equal to 0 if the hypothesised mean is equal to the sample mean)
#' - `lam` Vector of Lagrange multipliers
#' - `wts` Observation weights or probabilities (vector of length n). On numerical
#'   failure the last trial weights may be returned for diagnosis.
#' - `deriv` Length-2 vector: directional first and second derivatives along the ray toward mu (if `deriv = TRUE`).
#'   They assume the optimal multipliers, so they are `NA` if `exitcode` is not zero.
#' - `exitcode` Integer termination code. Zero indicates success, 1 indicates an
#'   exhausted iteration budget, 2 a stalled shifted or Taylor-log search, and 3 an unverified numerical solution.
#'   Code 5 indicates a certified separating plane, so no strictly positive weights exist. A shifted
#'   or Taylor-extended logarithm with the default `upper = Inf` then has a dual unbounded below,
#'   and `logelr` is `-Inf`.
#'   Code 6 indicates that the target has no finite EL fit under the ratio bounds.
#'   A failed matrix operation is an error with code 4. Use [GEL()] with `force = TRUE` to obtain
#'   the last iterate despite codes 1 to 4.
#' - `iter` Number of iterations taken.
#' - `ndec` Newton decrement (see Boyd & Vandenberghe).
#' - `gradnorm` Norm of the gradient of log empirical likelihood.
#' - `message` Character string that explains `exitcode`.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [logTaylor()], [EL0()]
#'
#' @examples
#' earth <- c(
#'   5.5, 5.61, 4.88, 5.07, 5.26, 5.55, 5.36, 5.29, 5.58, 5.65, 5.57, 5.53, 5.62, 5.29,
#'   5.44, 5.34, 5.79, 5.1, 5.27, 5.39, 5.42, 5.47, 5.63, 5.34, 5.46, 5.3, 5.75, 5.68, 5.85
#' )
#' EL1(earth, mu = 5.517, newton.control = list(verbose = TRUE)) # 5.517 is the modern accepted value
#'
#' # Linear regression through empirical likelihood
#' coef.lm <- coef(lm(mpg ~ hp + am, data = mtcars))
#' xmat <- cbind(1, as.matrix(mtcars[, c("hp", "am")]))
#' yvec <- mtcars$mpg
#' foc.lm <- function(par, x, y) {  # The sample average of this
#'   resid <- y - drop(x %*% par)   # must be 0
#'   resid * x
#' }
#' minusEL <- function(par) -EL1(foc.lm(par, xmat, yvec), newton.control = list(itermax = 10L))$logelr
#' coef.el <- optim(c(26, -0.06, 5.3), minusEL, control = list(maxit = 100))$par
#' abs(coef.el - coef.lm) / coef.lm  # Relative difference
#'
#' # Likelihood ratio testing without any variance estimation
#' # Define the profile empirical likelihood for the coefficient on am
#' minusPEL <- function(par.free, par.am)
#'   -EL1(foc.lm(c(par.free, par.am), xmat, yvec), newton.control = list(itermax = 20L))$logelr
#' # Constrained maximisation assuming that the coef on par.am is 3.14
#' coef.el.constr <- optim(coef.el[1:2], minusPEL, par.am = 3.14)$par
#' print(-2 * EL1(foc.lm(c(coef.el.constr, 3.14), xmat, yvec))$logelr)
#' # Exceeds the critical value qchisq(0.95, df = 1)
#' @export
EL1 <- function(z, mu = NULL, ct = NULL, shift = NULL, lambda.init = NULL,
                return.weights = FALSE,  deriv = FALSE,
                weight.control = list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0),
                log.control = list(order = NULL, lower = NULL, upper = NULL),
                newton.control = list(), lower = NULL, upper = NULL) {
  crFit(z, mu, ct, -1, lambda.init, return.weights, deriv, weight.control, newton.control, lower, upper,
        shift = shift, log.control = log.control)
}

# Prepare the native view of the retained observations once for every member of
# the Cressie--Read family. Explicitly vacuous limits must preserve Brent's scalar
# fit and the signed Euclidean and quartic fits.
gelNativeFit <- function(z, mu, counts, nonz, lower, upper, lambda.init, return.weights, deriv, newton,
                         gamma = -1, quartic = FALSE, vt = NULL, scalar = FALSE, shift = 0, order = NA_integer_,
                         log.lower = NULL, log.upper = NULL, boundary.tolerance = 1e-9, verbose = FALSE, force = FALSE) {
  n <- nrow(z)
  euclidean <- !is.null(vt)
  total <- if (euclidean) sum(counts) else NA_real_
  bounded <- !is.null(lower) || !is.null(upper)
  if (bounded) {
    # Bounds are specified on the original rows. A zero Euclidean count can
    # carry signed mass in an unrestricted fit, but its bounded mass is zero.
    keep <- if (euclidean) which(counts != 0) else seq_along(nonz)
    rows <- nonz[keep]
    align <- function(bound) {
      if (is.null(bound)) return(NULL)
      if (!is.numeric(bound) || is.complex(bound) || !length(bound) %in% c(1L, n))
        stop("The ratio bounds lower and upper must be numeric, with length one or the number of observations.")
      if (length(bound) == 1L) bound else bound[rows]
    }
    lower <- align(lower)
    upper <- align(upper)
    bounded <- !(isTRUE(all(lower == 0)) && isTRUE(all(upper == Inf)))
    if (!bounded) {
      lower <- upper <- NULL
    } else if (euclidean) {
      counts <- counts[keep]
      vt <- vt[keep]
      nonz <- rows
    }
  }
  # Only the retained rows can impose a ratio bound. Choose which controls apply
  # after that support is known, including for EuL with separate variance weights.
  newton <- newtonControls(newton, verbose, uses.newton = bounded || !(scalar || euclidean))
  # Brent's method brackets the multiplier and needs no starting value.
  brent <- scalar && !bounded
  if (brent && !is.null(lambda.init))
    warning("lambda.init is ignored: without ratio bounds, EL0 finds lambda by Brent's method within a bracket.", call. = FALSE)
  if (is.null(lambda.init) || brent) lambda.init <- numeric(ncol(z))
  # The native fits check the coordinate box of the retained support, the ratio bounds, and the shape of the logarithm.
  ret <- CRCPP(z = z[nonz, , drop = FALSE], mu = mu, ct = counts, lambda_init = lambda.init,
               return_weights = return.weights, newton_control = newton, gamma = gamma, deriv = deriv,
               quartic = quartic, scalar = scalar, vt = vt, ratio_lower = lower, ratio_upper = upper, shift = shift,
               order = order, log_lower = log.lower, log_upper = log.upper, total_count = total,
               boundary_tolerance = boundary.tolerance)
  if (return.weights && !is.null(ret$wts)) {
    wts <- numeric(n)
    names(wts) <- rownames(z)
    wts[nonz] <- ret$wts
    ret$wts <- wts
  }
  if (euclidean) attr(ret, "total.count") <- total
  # The scalar and Euclidean interfaces present a root residual.
  if (bounded && (scalar || euclidean)) {
    ret$bracket <- c(-Inf, Inf)
    ret[c("gradnorm", "ndec")] <- NULL
    if (scalar) ret$estim.prec <- NA_real_ else ret$deriv <- NULL
  }

  # With codes 1 to 4, the native fits return their last iterate. By default, a failed operation (code 4) is an
  # error, and the other codes leave the criterion without a finite value. If forced, the iterate stays, and the
  # mark tells the caller to warn about it. Brent's method has its own codes and always returns its result.
  if (!brent && ret$exitcode > 0L && ret$exitcode < 5L) {
    if (force) {
      if (ret$exitcode == 4L || is.finite(ret$logelr)) attr(ret, "failed") <- TRUE
    } else if (ret$exitcode == 4L) {
      stop(gelFailure(ret$message))
    } else {
      ret$logelr <- -Inf
      if (bounded) ret$lam[] <- NA_real_
      if (bounded && quartic) ret$eta <- NA_real_
    }
  }
  if (isTRUE(as.logical(newton$verbose)) && ret$exitcode != 0L && !isTRUE(attr(ret, "failed")))
    warning("Exit code ", ret$exitcode, ": ", ret$message, call. = FALSE)
  ret
}

# A failed fit states its exit code and the reason in the same words, whether it stops or, if forced, only warns.
# The class separates such failures, which valid data can cause, from invalid input, which is always an error.
gelFailure <- function(explanation, exitcode = 4L) {
  structure(class = c("gelFailure", "error", "condition"),
            list(message = paste0("GEL failed (exit code ", exitcode, "): ", explanation), call = NULL,
                 exitcode = exitcode, explanation = explanation))
}

#' Compute empirical likelihood on a trajectory
#'
#' @param z Passed to [EL1()].
#' @param ct Passed to [EL1()].
#' @param mu0 Starting point of trajectory
#' @param mu1 End point of trajectory
#' @param N Number of segments into which the path is split (i. e. `N+1` steps are used).
#' @param verbose Logical: report iteration progress?
#' @param newton.control Newton settings passed to [EL1()] at each point.
#' @param ... Passed to [EL1()].
#'
#' This function does not accept the starting lambda because it is much faster (3--5 times)
#' to reuse the lambda from the previous iteration.
#'
#' It is advised to avoid passing `log.control = list(order = NA)`
#' (no extrapolation) to `ctracelr` because the lambda search may fail with the unmodified logarithm.
#'
#' @return A matrix with one row at each mean from mu0 to mu1 and a column for each EL return value (except EL weights).
#' @export
#'
#' @examples
#' # Plot 2.5 from Owen (2001)
#' earth <- c(
#'   5.5, 5.61, 4.88, 5.07, 5.26, 5.55, 5.36, 5.29, 5.58, 5.65, 5.57, 5.53, 5.62, 5.29,
#'   5.44, 5.34, 5.79, 5.1, 5.27, 5.39, 5.42, 5.47, 5.63, 5.34, 5.46, 5.3, 5.75, 5.68, 5.85
#' )
#' EL1(earth, mu = 5.1, newton.control = list(verbose = TRUE))
#' logELR <- ctracelr(earth, mu0 = 5.1, mu1 = 5.65, N = 55, verbose = TRUE)
#' hist(earth, breaks = seq(4.75, 6, 1/8))
#' plot(logELR[, 1], exp(logELR[, 2]), bty = "n", type = "l",
#'      xlab = "Earth density", ylab = "ELR")
#'
#' # Two-dimensional trajectory
#' set.seed(1)
#' xy <- matrix(rexp(200), ncol = 2)
#' logELR2 <- ctracelr(xy, mu0 = c(0.5, 0.5), mu1 = c(1.5, 1.5), N = 100)
ctracelr <- function(z, ct = NULL, mu0, mu1, N = 5, verbose = FALSE, ..., newton.control = list()) {
  if (is.vector(z)) z <- matrix(z, ncol = 1)
  d <- ncol(z)

  lam0 <- NULL
  elr <- ec <- it <- nd <- gn <- numeric(N+1)
  m <- l <- matrix(NA, N+1, ncol = d)
  for (i in 0:N) {
    mui <- (i*mu1 + (N-i)*mu0) / N
    if (i > 0) lam0 <- if (all(is.finite(x$lam))) drop(x$lam) else NULL
    x <- EL1(z = z, ct = ct, mu = mui, lambda.init = lam0, newton.control = newton.control, ...)
    m[i+1, ] <- mui
    l[i+1, ] <- x$lam
    elr[i+1] <- x$logelr
    ec[i+1] <- x$exitcode
    it[i+1] <- x$iter
    nd[i+1] <- x$ndec
    gn[i+1] <- x$gradnorm
    if (verbose) cat("Point ", i, "/", N, ", ", if (x$exitcode != 0) "NOT " else "", "converged",
                     ", log(ELR) = ", x$logelr, "\n", sep = "")
  }
  ans <- data.frame(mu = m, logelr = elr, lambda = l, exitcode = ec, iter = it, ndec = nd, gradnorm = gn)
  return(ans)
}


#' Multi-variate Euclidean likelihood with analytical solution
#'
#' @param z Numeric vector or matrix with one data vector per column.
#' @param vt Numeric vector: non-negative variance weights for estimating the conditional
#'   variance of `z`. Probabilities are returned only for the observations where `vt > 0`.
#' @inheritParams EL0
#'
#' @details
#' The arguments `ct` and `vt` are responsible for smoothing of the moment function
#' and conditional variance, respectively. The objective function is
#' \deqn{\min_{p_{ij}} \frac1n \sum_{i=1}^n \sum_{j=1}^n \mathbb{I}_{ij} \frac{(p_{ij} -
#'   c_{ij})^2}{2v_{ij}}}{min_(p_ij) 1/n * sum_i sum_j I_ij (p_ij - c_ij)^2 / (2v_{ij})},
#' where \eqn{\mathbb{I}_{ij}}{I_ij} is 1 if \eqn{v_{ij} \ne 0}{v_ij != 0}.
#'
#' This estimator is numerically equivalent to the Sieve Minimum Distance estimator
#' of \insertCite{ai2003efficient}{smoothemplik} with kernel sieves, but this interface
#' provides more flexibility through the two sets of weights. If `ct` and
#' `vt` are not provided, their default value is set to 1, and the resulting
#' estimator is the CUE-GMM estimator: a quadratic form in which the unconditional
#' mean vector is weighted by the inverse of the unconditional variance.
#'
#' @details
#' Unlike empirical likelihood and exponential tilting, Euclidean likelihood
#' permits negative implied weights. Consequently, the hypothesised mean need
#' not belong to the convex hull of the observations.
#' With non-vacuous ratio bounds, the fit constrains the probabilities to be
#' non-negative and requires non-negative counts. The quadratic discrepancy
#' retains the supplied variance weights `vt`. Code 6 denotes certified
#' infeasibility for the bounded fit.
#'
#' If the moments are linearly dependent, the variance-weighted covariance matrix is singular. Every
#' generalised inverse of it yields the same criterion \insertCite{newey2004higher}{smoothemplik} and
#' probabilities, although the multipliers are not unique. Thus, a redundant moment does not affect the fit
#' if `mu` satisfies the same dependence up to rounding errors. Otherwise, no weights attain `mu`, and
#' `logelr` is `-Inf`. Observations with zero count weights but positive variance weights may receive
#' non-zero implied weights.
#'
#' The returned log-ELR is the negative weighted Euclidean discrepancy. With
#' \eqn{N := \sum_i c_i}{N := sum(c[i])}, the count-weighted mean \eqn{\bar z_c}{zc},
#' and the variance-weighted covariance matrix \eqn{\hat\Omega}{Omega} (with the variance weights
#' normalised to sum to one), it equals
#' \deqn{\log ELR = -\frac{N}{2} (\bar z_c - \mu)' \hat\Omega^{-1} (\bar z_c - \mu),}{log ELR = -N/2 * (zc - mu)' Omega^(-1) (zc - mu),}
#' so that \eqn{-2\log ELR}{-2 log ELR} is the Hotelling-type statistic of
#' \insertCite{owen2001empirical}{smoothemplik} (Section 3.15), asymptotically \eqn{\chi^2_d}{chi^2_d}
#' with the default unit counts, and on the same scale as [EL1()].
#' If `weight.control$renormalise` is `TRUE`, the counts are normalised to sum to one,
#' which divides `logelr` by \eqn{N}{N} and does not affect `lam` or the probabilities.
#'
#' @return A list with the elements `logelr`, `lam`, `wts`, `iter`, `exitcode`, and `message`, as in [EL1()],
#'   together with `f.root`, the largest absolute moment residual, and `bracket`, which is always infinite. The
#'   `"total.count"` attribute gives the processed count on the variance support.
#'   Exit codes 1 and 2 indicate that no weights attain `mu`: at most `ncol(z)` observations have positive
#'   variance weights (code 1), or the moments are constant or linearly dependent, and `mu` does not satisfy
#'   the same restriction (code 2). Code 3 indicates that the fitted signed weights failed the normalisation
#'   or scaled moment check, or that the score was non-finite.
#' @seealso [EL1()]
#' @export
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' set.seed(1)
#' z <- cbind(rnorm(10), runif(10))
#' colMeans(z)
#' a <- EuL(z, return.weights = TRUE)
#' a$wts
#' sum(a$wts)  # Unity
#' colSums(a$wts * z)  # Zero
EuL <- function(z, mu = NULL, ct = NULL, vt = NULL, shift = NULL,
                return.weights = FALSE, verbose = FALSE,
                weight.control = list(allow.negative = TRUE, renormalise = FALSE, tolerance = NULL, truncate.to = 0),
                lower = NULL, upper = NULL, newton.control = list()
) {
  # An explicit newton.control$verbose takes precedence over verbose, as in every estimator.
  if (is.list(newton.control) && "verbose" %in% names(newton.control)) verbose <- newton.control$verbose
  data <- euclideanData(z, mu, ct, vt, shift, verbose, weight.control)
  fitEuclidean(data$z, data$mu, data$ct, data$vt, data$nonz, return.weights, verbose, lower, upper, newton.control)
}


euclideanData <- function(z, mu = NULL, ct = NULL, vt = NULL, shift = NULL, verbose = FALSE, weight.control = list(), checked.data = FALSE) {
  if (!checked.data) {
    if (is.null(dim(z)) || is.data.frame(z)) z <- as.matrix(z, rownames.force = TRUE)
    if (!is.matrix(z) || !is.numeric(z)) stop("z must be a numeric vector or matrix.")
    if (any(!is.finite(z))) stop("Non-finite observations (NA, NaN, Inf) are not welcome.")
    k <- ncol(z)
    if (nrow(z) == 0L || k == 0L) stop("z must not be empty.")
    if (length(mu) == 0L) mu <- rep(0, k)
    if (length(mu) == 1L) mu <- rep(mu, k)
    if (length(mu) != k) stop("The length of mu must be the same as the dimension of z.")
    if (any(!is.finite(mu))) stop("Non-finite values of mu are not allowed.")
  }
  n <- nrow(z)

  if (!is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
    stop("Non-zero shift is not implemented for EuL.")

  if (!is.null(ct) && length(ct) != n)
    stop("The length of ct must equal the number of rows in z.")
  if (!is.null(ct) && any(!is.finite(ct)))
    stop("Non-finite weights (NA, NaN, Inf) are not welcome.")

  weight.control0 <- list(allow.negative = TRUE, renormalise = FALSE,
                          tolerance = NULL, truncate.to = 0)
  weight.control <- utils::modifyList(weight.control0, weight.control, keep.null = TRUE)

  # Variance weights must be non-negative; only their relative sizes matter
  vc <- weight.control
  vc$allow.negative <- FALSE
  vc$renormalise <- TRUE

  vwghts <- do.call(processWeights, c(list(ct = vt, n = n, verbose = verbose), vc))
  nonz <- vwghts$nonz
  vt <- vwghts$ct[nonz]

  # Count weights may be signed; normalise on the retained support
  cwghts <- do.call(processWeights, c(list(ct = ct[nonz], n = length(nonz), verbose = verbose), weight.control))
  list(z = z, mu = mu, ct = cwghts$ct, vt = vt, nonz = nonz)
}


fitEuclidean <- function(z, mu, ct, vt, nonz, return.weights, verbose, lower = NULL, upper = NULL, newton.control = list(),
                         force = FALSE) {
  gelNativeFit(z, mu, ct, nonz, lower, upper, numeric(ncol(z)), return.weights, FALSE, newton.control,
               gamma = 1, vt = vt, verbose = verbose, force = force)
}


#' Multi-variate exponential tilting with counts
#'
#' Implements the exponential-tilting-ratio criterion for the mean of the
#' coordinates of `z` (with the hypothesised value `mu`).
#' Counts may be fractional and may represent kernel observation weights
#' in local likelihood problems.
#'
#' @inheritParams EL1
#' @param deriv Logical: if `TRUE`, computes and returns the first two
#'   directional derivatives of log-ETR w.r.t. `mu` along the ray from
#'   the count-weighted sample mean towards the hypothesised value.
#'
#' @details
#' Exponential tilting (ET) is a member of the generalised empirical
#' likelihood family described in
#' \insertCite{newey2004higher}{smoothemplik} and
#' \insertCite{schennach2007point}{smoothemplik}.
#'
#' Negative weights are not allowed. Observations with zero counts
#' do not contribute to the objective function.
#'
#' Let \eqn{z_i^* := z_i - \mu}{Z[i] := z[i] - mu} be the recentred
#' observations, let \eqn{N := \sum_i c_i}{N := sum(c[i])} be the total
#' sum of the processed counts, and let
#' \eqn{w_i := c_i/N}{w[i] := c[i]/N} be the normalised counts.
#'
#' The implied probabilities minimise the Kullback--Leibler discrepancy
#' from the distribution defined by the normalised counts:
#' \deqn{\min_p \sum_i p_i \log(p_i/w_i)}{min_p sum_i p[i] * log(p[i]/w[i])}
#' subject to
#' \deqn{\sum_i p_i = 1,\qquad \sum_i p_i z_i^* = 0.}
#'
#' The resulting implied probabilities are
#' \deqn{p_i(\lambda) =
#'   \frac{w_i \exp(\lambda' z_i^*)}
#'        {\sum_j w_j \exp(\lambda' z_j^*)}.}
#'
#' The search for the lambda multipliers is carried out via a damped
#' Newton method applied to the convex log-partition function:
#' \deqn{\Phi(\lambda) =
#'   \log\left(\sum_i w_i \exp(\lambda' z_i^*)\right).}
#'
#' Its gradient and Hessian are the mean and covariance matrix,
#' respectively, of the recentred observations under the implied
#' probabilities.
#'
#' The log-partition function is evaluated using the log-sum-exp
#' identity to avoid numerical overflow. Near zero, an alternative
#' expression based on `expm1()` and `log1p()` is used to
#' avoid loss of numerical precision.
#'
#' If `weight.control$renormalise` is `FALSE`, the total sum
#' of the processed counts is used to scale the objective function.
#' Otherwise, the counts are normalised to sum to one.
#' The returned log-ETR is
#' \deqn{\log ETR = N\Phi(\hat\lambda)
#'   = -N\sum_i \hat p_i \log(\hat p_i/w_i).}
#' Re-normalisation of the counts does not affect the theoretical
#' values of the lambda multipliers or implied probabilities.
#'
#' Unlike empirical likelihood, exponential tilting does not require
#' Taylor approximation of the logarithm during optimisation.
#' The reason it does not need Taylor approximation is, its objective function is defined and smooth for every finite multiplier.
#' However, a finite solution for lambda exists only if `mu`
#' belongs to the relative interior of the convex hull of the
#' observations with strictly positive processed counts.
#' A bounded fit clips the exponential factors in the dual and estimates the
#' normalisation multiplier jointly. It returns code 6 for certified
#' infeasibility.
#'
#' @return A list with the following values:
#'
#' - `logelr` Logarithm of the exponential tilting ratio,
#'   equal to zero if the hypothesised mean is equal to the
#'   weighted sample mean.
#' - `lam` Vector of Lagrange multipliers.
#' - `wts` Observation probabilities, with one element per
#'   original observation. Returned if `return.weights = TRUE`;
#'   otherwise `NULL`.
#' - `deriv` Length-2 vector containing the first and second
#'   directional derivatives along the ray towards `mu`
#'   (if `deriv = TRUE`).
#' - `exitcode` Integer termination code: 0 indicates success,
#'   1 indicates that the maximum number of iterations has been reached,
#'   3 indicates an inaccurate or non-finite numerical solution, and
#'   5 indicates a separating plane that rules out a finite full-support tilt.
#' - `iter` Number of iterations taken.
#' - `ndec` Newton decrement.
#' - `gradnorm` Euclidean norm of the probability-weighted
#'   moment vector at the returned lambda.
#' - `message` Character string that explains `exitcode`.
#'
#' In case of unsuccessful optimisation, `logelr` is set to
#' `-Inf`. If requested, the probabilities at the last valid
#' iterate may still be returned, but they need not satisfy the
#' moment restrictions.
#'
#' If the direction of the ray is zero, both directional derivatives
#' are set to zero by convention. The second directional derivative
#' may be `NA` if the tilted covariance matrix is singular.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [EL1()], [EL0()], [EuL()], [processWeights()]
#'
#' @examples
#' # Uni-variate exponential tilting
#' a <- ET(-4:5, mu = 0, return.weights = TRUE)
#' sum(a$wts)  # Unity
#' sum(a$wts * (-4:5))  # Zero
#'
#' # Multi-variate exponential tilting with counts
#' z <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
#' ct <- c(6, 2, 3, 1)
#' a <- ET(z, ct = ct, return.weights = TRUE, deriv = TRUE)
#' a$lam
#' sum(a$wts)  # Unity
#' colSums(a$wts * z)  # Zero
#'
#' # Direct evaluation of the Kullback--Leibler discrepancy
#' w <- ct / sum(ct)
#' -sum(ct) * sum(a$wts * log(a$wts / w))
#' a$logelr
#'
#' # Re-normalisation does not affect lambda or implied probabilities
#' b <- ET(z, ct = ct, return.weights = TRUE, weight.control = list(renormalise = TRUE))
#' all.equal(a$lam, b$lam)
#' all.equal(a$wts, b$wts)
#' all.equal(a$logelr / sum(ct), b$logelr)
#' @export
ET <- function(z, mu = NULL, ct = NULL, lambda.init = NULL,
               return.weights = FALSE, deriv = FALSE,
               weight.control = list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0),
               newton.control = list(), lower = NULL, upper = NULL) {
  crFit(z, mu, ct, 0, lambda.init, return.weights, deriv, weight.control, newton.control, lower, upper)
}


#' Multivariate Hellinger distance with counts
#'
#' Fits implied probabilities with hypothesised mean `mu` by minimising
#' the Cressie--Read discrepancy with power \eqn{\gamma = -1/2}. Counts may be
#' fractional and can represent kernel observation weights, as in the weighted
#' EL implementation (see [EL1()]).
#'
#' @inheritParams EL1
#' @param z Numeric vector or matrix with observations in rows and
#'   coordinates in columns.
#' @param deriv Logical. Return the first two directional derivatives of
#'   `logelr` with respect to `mu` along the ray from the
#'   count-weighted sample mean towards `mu`. When the target coincides with
#'   the weighted mean to numerical precision, both derivatives are zero by convention.
#'
#' @details
#' Let \eqn{g_i=z_i-\mu}, \eqn{N} be the sum of the processed counts, and
#' \eqn{w_i=c_i/N}. The fitted probabilities minimise
#' \eqn{2\sum_i(\sqrt{p_i}-\sqrt{w_i})^2} subject to
#' \eqn{\sum_i p_i=1} and \eqn{\sum_i p_i g_i=0} \insertCite{kitamura2013robustness}{smoothemplik}.
#' The returned score
#' `logelr` is minus \eqn{N} times this discrepancy. With
#' `weight.control$renormalise = TRUE`, \eqn{N=1}.
#'
#' The damped Newton solver minimises
#' \eqn{\sum_i w_i\lambda^\top g_i/(1-\lambda^\top g_i/2)}
#' over positive denominators. The fitted probabilities are proportional
#' to \eqn{w_i/(1-\widehat\lambda^\top g_i/2)^2}. This uses the
#' \insertCite{newey2004higher}{smoothemplik} multiplier convention.
#' The tolerance `newton.control$gradtol` applies to the moment residual
#' in the solver's column units described in [EL1()].
#'
#' The fit requires non-negative counts. Zero counts are excluded from the
#' optimisation and receive zero probability. A finite multiplier fit
#' requires `mu` in the relative interior of the convex hull of the
#' observations with strictly positive processed counts.
#' With ratio bounds, the optimiser jointly fits the normalisation and moment
#' multipliers. The reported `lam` is the moment multiplier of that joint
#' problem. Code 6 denotes certified infeasibility for the bounded fit.
#'
#' @return A list with `logelr`, the fitted score, `lam`, the
#' multiplier, and `wts`, the implied probabilities in the original row
#' order if requested, or `NULL`. It also includes `exitcode`, `message` (its explanation),
#' `iter`, `ndec` (Newton decrement), and `gradnorm` (norm of
#' the fitted moment residual in the original units). Exit code 0 indicates
#' success, 1 indicates that the iteration limit was reached, 3 indicates an inaccurate or
#' non-finite result, and 5 indicates a separating plane that rules out a
#' finite full-support tilt.
#' A failed fit has `logelr = -Inf` and may return probabilities from
#' the last valid iterate. If requested, `deriv` gives both directional
#' derivatives. They are zero when the ray has zero length. The second may be
#' `NA` when the Hessian is singular on a non-zero ray.
#'
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [EL1()], [ET()], [processWeights()]
#' @examples
#' z <- c(-2, -1, 1, 3)
#' counts <- c(1, 2, 3, 4)
#' fit <- HD(z, ct = counts, return.weights = TRUE)
#' sum(fit$wts * z)
#' -2 * sum(counts) * sum((sqrt(fit$wts) - sqrt(counts / sum(counts)))^2)
#' fit$logelr
#' @export
HD <- function(z, mu = NULL, ct = NULL, lambda.init = NULL,
               return.weights = FALSE, deriv = FALSE,
               weight.control = list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0),
               newton.control = list(), lower = NULL, upper = NULL) {
  crFit(z, mu, ct, -0.5, lambda.init, return.weights, deriv, weight.control, newton.control, lower, upper)
}


#' Multi-variate quartic empirical likelihood (QEL) with counts
#'
#' Implements the quartic-empirical-likelihood-ratio test for the mean of the coordinates of `z`
#' (with the hypothesised value `mu`). The counts need not be integer;
#' in the context of local likelihoods, they can be kernel observation weights.
#'
#' @inheritParams EL1
#' @param shift Not implemented; must be `NULL` or zero. (The additional multiplier
#'   `eta` returned by this function plays the role of the shift.)
#' @param deriv Logical: if `TRUE`, computes and returns the first two directional derivatives
#'   of log-QELR w.r.t. `mu` along the ray from the count-weighted sample mean towards
#'   the hypothesised value.
#'
#' @details
#' Quartic EL \insertCite{corcoran1998bartlett}{smoothemplik} replaces \eqn{-\log x}{-log(x)}
#' in the primal EL problem by its fourth-order Taylor polynomial about 1,
#' \deqn{\varphi(x) = -\left(y - \frac{y^2}{2} + \frac{y^3}{3} - \frac{y^4}{4}\right), \quad y = x - 1,}{phi(x) = -(y - y^2/2 + y^3/3 - y^4/4), y = x - 1,}
#' which is strictly convex on the whole real line. Let \eqn{z^*_i := z_i - \mu}{Z[i] := z[i] - mu}
#' be the re-centred observations and \eqn{N := \sum_i c_i}{N := sum(c[i])}. The implied probabilities solve
#' \deqn{\min_p \sum_i c_i \varphi(N p_i / c_i)}{min_p sum_i c[i] * phi(N p[i] / c[i])}
#' subject to
#' \deqn{\sum_i p_i = 1,\qquad \sum_i p_i z_i^* = 0.}
#' Since \eqn{\varphi}{phi} is finite everywhere, the problem is feasible and has a unique
#' solution whenever `mu` lies in the affine hull of the observations with positive counts,
#' in particular outside their convex hull \insertCite{owen2013self}{smoothemplik}.
#' The implied probabilities may then be negative.
#' With non-vacuous ratio bounds, the probabilities are constrained to be
#' non-negative. The bounded fit reports `eta` for the centred observations
#' and uses exit code 6 for certified infeasibility.
#'
#' With \eqn{u_i := 1 + \eta + \lambda' z^*_i}{u[i] := 1 + eta + lambda'Z[i]}, the implied probabilities are
#' \eqn{p_i = (c_i/N) x_i}{p[i] = c[i]/N * x[i]}, where \eqn{\varphi'(x_i) = -u_i}{phi'(x[i]) = -u[i]}
#' (a cubic equation with a unique real root). For EL, \eqn{\varphi'(x) = -1/x}{phi'(x) = -1/x}
#' gives \eqn{x_i = 1/u_i}{x[i] = 1/u[i]} and \eqn{\eta = 0}{eta = 0} at the optimum;
#' for the quartic, the multiplier \eqn{\eta}{eta} cannot be eliminated
#' \insertCite{owen2013self}{smoothemplik}, and it plays the role of `shift` in [EL1()].
#' The multipliers minimise the convex dual
#' \deqn{F(\eta, \lambda) = N(1 + \eta) + \sum_i c_i \varphi^* (-u_i)}{F(eta, lambda) = N(1 + eta) + sum_i c[i] phi*(-u[i])}
#' by the damped Newton method [dampedNewton()], and `logelr` is its minimum, which is non-positive
#' and equal to zero if `mu` is the count-weighted sample mean, as in [EL1()].
#' Internally, the observations are centred at the count-weighted sample mean and scaled column-wise,
#' which keeps the Hessian well conditioned for distant `mu`.
#'
#' Quartic EL agrees with EL only to second order near the sample mean; it does not reproduce
#' the EL statistic exactly anywhere else, inside or outside the convex hull.
#'
#' If `weight.control$renormalise` is `FALSE`, the total sum of the processed counts
#' is used as the number of observations; otherwise, the counts are normalised to sum to one,
#' which divides `logelr` by \eqn{N}{N} and does not affect `lam` or the probabilities.
#'
#' @return A list with the following values:
#'
#' - `logelr` Log of the quartic empirical likelihood ratio (equal to 0 if the hypothesised
#'   mean is equal to the count-weighted sample mean).
#' - `lam` Vector of Lagrange multipliers.
#' - `eta` Lagrange multiplier of the normalisation constraint (zero at the sample mean).
#' - `wts` Observation probabilities, possibly negative (vector of length n), if
#'   `return.weights = TRUE`; otherwise `NULL`.
#' - `deriv` Length-2 vector: directional first and second derivatives along the ray
#'   towards `mu` (if `deriv = TRUE`).
#' - `exitcode` Integer termination code: 0 indicates success,
#'   1 indicates that the maximum number of iterations has been reached,
#'   and 3 indicates an inaccurate or non-finite numerical solution.
#' - `iter` Number of iterations taken.
#' - `ndec` Newton decrement.
#' - `gradnorm` Euclidean norm of the constraint residuals at the returned multipliers.
#' - `message` Character string that explains `exitcode`.
#'
#' In case of unsuccessful optimisation, `logelr` is set to `-Inf`.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [EL1()], [ET()], [EuL()], [processWeights()]
#'
#' @examples
#' earth <- c(
#'   5.5, 5.61, 4.88, 5.07, 5.26, 5.55, 5.36, 5.29, 5.58, 5.65, 5.57, 5.53, 5.62, 5.29,
#'   5.44, 5.34, 5.79, 5.1, 5.27, 5.39, 5.42, 5.47, 5.63, 5.34, 5.46, 5.3, 5.75, 5.68, 5.85
#' )
#' QEL(earth, mu = 5.517)$logelr  # Close to EL1(earth, mu = 5.517)$logelr
#' QEL(earth, mu = 4.5)$logelr    # Finite outside the convex hull, unlike EL
#'
#' # Multi-variate quartic EL with counts
#' z <- as.matrix(expand.grid(x = c(-1, 1), y = c(-1, 1)))
#' ct <- c(6, 2, 3, 1)
#' a <- QEL(z, mu = c(1.5, 0), ct = ct, return.weights = TRUE, deriv = TRUE)
#' sum(a$wts)  # Unity
#' colSums(a$wts * z)  # mu
#' a$wts  # Some are negative
#' @export
QEL <- function(z, mu = NULL, ct = NULL, shift = NULL, lambda.init = NULL,
                return.weights = FALSE, deriv = FALSE,
                weight.control = list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0),
                newton.control = list(), lower = NULL, upper = NULL) {
  crFit(z, mu, ct, -1, lambda.init, return.weights, deriv, weight.control, newton.control, lower, upper,
        shift = shift, quartic = TRUE)
}


#' Extended empirical likelihood (EEL) for a mean
#'
#' Evaluate the empirical likelihood at the inverse image of a hypothesised
#' mean under a similarity mapping centred at the sample mean. Use [GEL()]
#' with `chull.fail = "extended"` to map the selected GEL criterion.
#'
#' @inheritParams EL
#' @inheritParams EL1
#' @param newton.control Newton settings passed to [EL1()]. [EL0()] accepts
#'   only `verbose` in this list.
#' @param order `1L` for first-order EEL or `2L` for Bartlett-based EEL.
#' @param expansion Positive multiplier of the count total in the denominator
#'   of the composite expansion factor. The default is `2`. Figure 1 of
#'   \insertCite{tsao2013empirical;textual}{smoothemplik} also uses `3` and `1`.
#' @param bartlett Positive Bartlett correction constant for `order = 2L`.
#'   By default, it is estimated with [bartlettFactor()]. The estimate uses
#'   bias adjustment when the total processed count exceeds four. Fractional
#'   frequency counts contribute their full value to this total.
#' @param fixed.factor Optional constant expansion factor, at least one, for
#'   the bounded-domain extension of \insertCite{tsao2013extending;textual}{smoothemplik}.
#'   It replaces the composite mapping.
#' @param deriv Logical. Return the first two derivatives of the extended log ratio.
#'   With [EL0()] these are with respect to the scalar target. With
#'   [EL1()] they are along the outward unit ray. At the multivariate
#'   centre, only the first derivative is reported.
#'
#' @details
#' Write \eqn{m} for the count-weighted centre and \eqn{N=\sum_i ct_i}. The
#' original deviance is \eqn{\ell(u)=-2\log R(u)}. The composite mapping sends
#' \eqn{u} to \eqn{m+\gamma\{\ell(u)\}(u-m)}. For `order = 1L`, the
#' factor is \eqn{\gamma(\ell)=1+\ell/(kN)}, where \eqn{k} is `expansion`.
#' For `order = 2L`, it is \eqn{1+b\ell^{N^{-1/2}}/(kN)}. The
#' Bartlett-calibrated choice is \eqn{k=2}. With `fixed.factor`, the
#' factor is constant and the image of the original domain is bounded.
#'
#' For the composite mapping, the inverse image has the form
#' \eqn{u=m+t(\mu-m)}, where \eqn{t\gamma\{\ell(u)\}=1} and \eqn{0<t\le1}.
#' The positive-count observations must affinely span the moment space.
#' This interface covers mean restrictions \eqn{z_i-\mu}. For general
#' estimating equations, \insertCite{tsao2014extended;textual}{smoothemplik} map
#' the parameter space around the maximum empirical likelihood estimate.
#' Non-integer counts use the same weighted criterion and expansion. The
#' papers' coverage results concern ordinary empirical likelihood.
#'
#' When [GEL()] or [SGEL()] uses `chull.fail = "extended"`, the deviance is
#' minus twice the log ratio returned by the selected estimator. The default
#' composite map can cover the whole affine moment space when this deviance
#' diverges at the hull. This holds for EL and for Cressie--Read powers below
#' `-1`. The finite boundary deviances of ET, HD, and the remaining
#' probability-based CR powers give a bounded image. Euclidean and quartic
#' empirical likelihood already have a criterion on the full affine moment
#' space, so the extension is unavailable for either. The Bartlett calibration
#' applies to EL. The mapping uses the unshifted criterion and, for EL, the
#' ordinary logarithm.
#'
#' The inverse search checks the mass and moment constraints of the fitted
#' probabilities. In finite precision, an extreme target can have an inverse
#' image indistinguishable from the hull boundary. If the forward mapping
#' cannot be verified numerically, the fit has exit code `4L`.
#'
#' @return A fit list with `logelr` on the package's log-ratio scale,
#'   the original EL multiplier `lam` and optional probabilities
#'   `wts` at `preimage`, the applied `expansion` factor, and
#'   solver diagnostics. The probabilities sum to one and their weighted
#'   mean of `z` is the inverse image.
#' @references
#' \insertAllCited{}
#' @seealso [EL()], [GEL()], [bartlettFactor()]
#' @export
#' @examples
#' # Eleven observations read from Figure 1 of Tsao and Wu (2013).
#' z <- cbind(c(1, 3, 3, 4, 4, 6, 6, 6, 7, 8, 10),
#'            c(3, 3, 7, 1, 5, 4, 6, 9, 3, 6, 7))
#' centre <- colMeans(z)
#' target <- c(2, 8)
#' diff(target) > max(z[, 2L] - z[, 1L]) # The target is outside the convex hull.
#' EEL(z, mu = target, return.weights = TRUE)
#'
#' # Reproduce the four panels' 95% contours on a common plot.
#' level <- qchisq(0.95, df = 2)
#' angle <- seq(0, 2 * pi, length.out = 41L)
#' contour <- t(vapply(angle, function(a) {
#'   direction <- c(cos(a), sin(a))
#'   objective <- function(r) {
#'     value <- -2 * EL1(z, mu = centre + r * direction)$logelr
#'     if (is.finite(value)) value - level else level
#'   }
#'   radius <- brentZero(objective, c(0, 10), f_lower = -level)$root
#'   radius * direction
#' }, numeric(2L)))
#' plot(z, xlim = c(0, 11), ylim = c(0, 11), asp = 1, xlab = "Mean 1", ylab = "Mean 2")
#' points(rbind(centre), pch = 8)
#' factors <- c(1, 1 + level / (c(3, 2, 1) * nrow(z)))
#' for (i in seq_along(factors)) lines(sweep(factors[i] * contour, 2L, centre, "+"), col = i)
#' legend("topleft", c("EL", "3N", "2N", "N"), col = seq_along(factors), lty = 1, bty = "n")
EEL <- function(z, mu = NULL, ct = NULL, return.weights = FALSE, deriv = FALSE,
                type = c("EL", "EL1", "EL0"), order = 1L, expansion = 2, bartlett = NULL, fixed.factor = NULL,
                verbose = FALSE, weight.control = list(), newton.control = list()) {
  # An explicit newton.control$verbose takes precedence over verbose, as in every estimator.
  if (is.list(newton.control) && "verbose" %in% names(newton.control)) verbose <- newton.control$verbose
  data <- gelData(z, mu)
  type <- elDimension(match.arg(type), ncol(data$z))
  control <- eelControls(list(order = order, expansion = expansion, bartlett = bartlett, fixed.factor = fixed.factor))
  weights <- do.call(processWeights, c(list(ct = ct, n = nrow(data$z), verbose = verbose), weight.control))
  scalar <- type == "EL0"
  evaluate <- function(z, mu, ct, deriv) {
    crFit(z, mu, ct, return.weights = TRUE, deriv = deriv, newton = newton.control, scalar = scalar, prepared = TRUE, verbose = verbose)
  }
  fit <- eelFit(data$z, data$mu, weights$ct, evaluate, control, return.weights, deriv, verbose,
                positive.weights = TRUE, scalar.deriv = scalar, strict = TRUE)
  attr(fit, "method") <- "EEL"
  attr(fit, "total.count") <- sum(weights$ct)
  fit
}


eelControls <- function(control) {
  defaults <- list(order = 1L, expansion = 2, bartlett = NULL, fixed.factor = NULL)
  keys <- names(control)
  if (!is.list(control) || (length(control) && (is.null(keys) || anyNA(keys) || any(keys == "") || anyDuplicated(keys))))
    stop("eel.control must be a named list with unique names.", call. = FALSE)
  unknown <- setdiff(keys, names(defaults))
  if (length(unknown)) stop("Unknown eel.control entries: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  defaults[keys] <- control
  order <- defaults$order
  expansion <- defaults$expansion
  bartlett <- defaults$bartlett
  fixed.factor <- defaults$fixed.factor
  if (!is.numeric(order) || is.complex(order) || length(order) != 1L || !order %in% c(1L, 2L))
    stop("order must be 1 or 2.", call. = FALSE)
  if (!is.numeric(expansion) || is.complex(expansion) || length(expansion) != 1L || !is.finite(expansion) || expansion <= 0)
    stop("expansion must be a positive finite number.", call. = FALSE)
  if (!is.null(bartlett)) {
    if (order != 2L) stop("bartlett requires order = 2.", call. = FALSE)
    if (!is.numeric(bartlett) || is.complex(bartlett) || length(bartlett) != 1L || !is.finite(bartlett) || bartlett <= 0)
      stop("Second-order EEL requires a positive finite Bartlett correction constant.", call. = FALSE)
  }
  if (!is.null(fixed.factor) && (order != 1L || !is.numeric(fixed.factor) || is.complex(fixed.factor) ||
                                 length(fixed.factor) != 1L || !is.finite(fixed.factor) || fixed.factor < 1))
    stop("fixed.factor must be a finite number at least one, used with order = 1.", call. = FALSE)
  defaults
}


eelFit <- function(z, mu, ct, evaluate, control, return.weights, deriv, verbose, positive.weights, scalar.deriv, strict = FALSE) {
  # Use the same positive-count support for the mapping and the fit.
  if (any(ct < 0)) stop("The similarity mapping requires non-negative counts.", call. = FALSE)
  active <- which(ct > 0)
  counts <- ct[active]
  observations <- z[active, , drop = FALSE]
  if (any(!is.finite(observations))) stop("The similarity mapping requires finite observations on the positive-count support.", call. = FALSE)

  failed <- function(message) {
    wts <- if (return.weights) stats::setNames(numeric(nrow(z)), rownames(z))
    if (verbose) warning(message, call. = FALSE)
    list(logelr = -Inf, lam = rep(NA_real_, ncol(z)), wts = wts, deriv = if (deriv) rep(NA_real_, 2L), exitcode = 4L,
         iter = 0L, ndec = NA_real_, gradnorm = NA_real_, message = message, preimage = rep(NA_real_, ncol(z)),
         expansion = NA_real_)
  }
  total <- sum(counts)
  centre <- drop(crossprod(counts / total, observations))
  centred <- sweep(observations, 2L, centre, "-")
  ray <- mu - centre
  if (any(!is.finite(centred)) || any(!is.finite(ray))) stop("The centred observations and target must be finite.", call. = FALSE)
  magnitude <- apply(abs(centred), 2L, max)
  if (nrow(observations) <= ncol(observations) || any(magnitude == 0) ||
      qr(sweep(centred, 2L, magnitude, "/"), tol = 1e-12)$rank < ncol(observations)) {
    message <- "The positive-count observations must affinely span the moment space."
    if (strict) stop(message, call. = FALSE)
    return(failed(message))
  }
  at.centre <- all(abs(ray) <= 8 * .Machine$double.eps * magnitude)
  if (at.centre) ray[] <- 0

  # Cache the sample-dependent terms in the expansion factor.
  power <- 1
  bartlett <- control$bartlett
  if (control$order == 2L) {
    if (is.null(bartlett)) {
      bartlett <- tryCatch(bartlettFactor(centred, weights = counts, centre = FALSE, bias.adj = total > 4),
                           error = function(e) NA_real_)
      if (!is.finite(bartlett) || bartlett <= 0) {
        message <- "Second-order EEL requires a positive finite Bartlett correction constant."
        if (strict) stop(message, call. = FALSE)
        return(failed(message))
      }
    }
    power <- total^(-0.5)
  }
  increment <- if (control$order == 1L) {
    function(score) (max(0, -score) / total) * (2 / control$expansion)
  } else {
    function(score) ((bartlett / control$expansion) / total) * (2 * max(0, -score))^power
  }
  growth <- function(score) 1 + increment(score)

  # Centre once, then evaluate the selected criterion along the ray.
  profile <- function(t, final = FALSE) {
    target <- t * ray
    fit <- evaluate(centred, target, counts, final && deriv)
    # A small dual gradient alone can occur outside the hull when the
    # unnormalised probabilities all tend to zero.
    if (is.finite(fit$logelr)) {
      probabilities <- fit$wts
      valid <- length(probabilities) == nrow(centred) && all(is.finite(probabilities)) &&
        all(if (positive.weights) probabilities > 0 else probabilities >= 0) &&
        abs(sum(probabilities) - 1) <= 1e-7 &&
        isTRUE(all(abs(drop(crossprod(probabilities, centred)) - target) / magnitude <= 1e-7))
      if (!valid) {
        fit$logelr <- -Inf
        fit$exitcode <- 4L
        fit$message <- "The fitted weights did not satisfy the mass and moment constraints."
        if (final) {
          fit$lam <- rep(NA_real_, ncol(centred))
          if (deriv) fit$deriv <- rep(NA_real_, 2L)
          if (verbose) warning(fit$message, call. = FALSE)
        }
      }
    }
    fit
  }
  fixed.factor <- control$fixed.factor
  if (!is.null(fixed.factor)) {
    fraction <- 1 / fixed.factor
  } else if (at.centre) {
    fraction <- 1
  } else {
    # Put infeasible trials on the upper side of the bracket. For a finite
    # boundary deviance this can create a jump, so verify the forward map below.
    objective <- function(t) {
      score <- profile(t)$logelr
      if (is.finite(score)) t - 1 / growth(score) else t
    }
    root <- brentZero(objective, c(0, 1), f_lower = -1, extendInt = "no",
                      tol = 8 * .Machine$double.eps, maxiter = 100L, trace = 2L * verbose)
    if (root$exitcode != 0L) return(failed("The inverse likelihood root search did not converge."))
    fraction <- root$root
  }

  fit <- profile(fraction, final = TRUE)
  factor <- if (is.null(fixed.factor)) growth(fit$logelr) else fixed.factor
  # Verify the forward map at the returned fit. An inner solver failure can
  # resemble a hull boundary to the inverse search.
  if (is.null(fixed.factor) && (!is.finite(fit$logelr) || !is.finite(factor) || abs(fraction * factor - 1) > 1e-7)) {
    return(failed("Could not verify the inverse likelihood mapping."))
  }
  fit$preimage <- centre + fraction * ray
  fit$expansion <- factor
  if (return.weights && !is.null(fit$wts)) {
    probabilities <- stats::setNames(numeric(nrow(z)), rownames(z))
    if (is.finite(fit$logelr)) probabilities[active] <- fit$wts
    fit["wts"] <- list(probabilities)
  } else {
    fit["wts"] <- list(NULL)
  }

  # Differentiate the inverse map in the original coordinates of the ray.
  if (deriv && is.finite(fit$logelr)) {
    deviance <- max(0, -2 * fit$logelr)
    if (at.centre) {
      curvature <- if (ncol(centred) == 1L) -total / sum((counts / total) * centred[, 1L]^2) else NA_real_
      fit$deriv <- c(0, curvature / factor^2)
    } else if (!is.null(fixed.factor)) {
      fit$deriv <- fit$deriv / factor^c(1L, 2L)
    } else if (deviance > 0 && length(fit$deriv) == 2L && is.finite(fit$deriv[1L])) {
      radius <- norm(as.matrix(fraction * ray), "F")
      direction <- if (scalar.deriv) sign(ray[1L]) else 1
      slope <- direction * fit$deriv[1L]
      curvature <- fit$deriv[2L]
      factor.slope <- -2 * power * (increment(fit$logelr) / deviance) * slope
      factor.curvature <- -2 * power * (increment(fit$logelr) / deviance) *
        (curvature - 2 * (power - 1) * (slope / deviance) * slope)
      map.slope <- factor + radius * factor.slope
      map.curvature <- 2 * factor.slope + radius * factor.curvature
      fit$deriv <- c(direction * slope / map.slope, (curvature - slope / map.slope * map.curvature) / map.slope^2)
    }
  }
  fit
}



#' Weighted empirical Cressie--Read likelihood
#'
#' Fits implied probabilities with hypothesised mean `mu` using the
#' Cressie--Read discrepancy with power `gamma`. Empirical likelihood and its
#' quartic variant, the Hellinger distance, exponential tilting, and Euclidean
#' likelihood are particular cases.
#'
#' @inheritParams HD
#' @inheritParams EL1
#' @param gamma Finite numeric power. The particular cases are empirical
#'   likelihood at `-1` (see [EL()], [EL1()], and [QEL()]), the Hellinger
#'   distance at `-0.5` ([HD()]), exponential tilting at `0` ([ET()]), and
#'   Euclidean likelihood at `1` ([EuL()]).
#' @param weight.control List of arguments passed to [processWeights()].
#'   Omitted entries take their default values there, except that Euclidean
#'   likelihood (`gamma = 1`) allows signed counts by default.
#' @param quartic Logical: if `TRUE`, replace the logarithm of empirical
#'   likelihood by its quartic Taylor polynomial, as in [QEL()]. Requires `gamma = -1`.
#' @param verbose Logical: report the weight processing and fit diagnostics.
#'   An explicit `newton.control$verbose` takes precedence over `verbose`.
#' @param ... Further arguments of the particular cases. With `gamma = -1`,
#'   `type` and `boundary.tolerance` are passed to [EL()];
#'   for example, `type = "EL1"` selects the multivariate solver for a scalar
#'   moment. With `gamma = 1`, `vt` sets the variance weights of [EuL()].
#'   Other powers accept no further arguments.
#'
#' @details
#' For a general power the fitted probabilities minimise
#' \eqn{\sum_i w_i h_\gamma(p_i/w_i)} subject to
#' \eqn{\sum_i p_i=1}, \eqn{\sum_i p_i(z_i-\mu)=0}, and \eqn{p_i\geq0}.
#' Here \eqn{w_i} are the normalised processed counts, and
#' \eqn{h_\gamma(r)=[r^{\gamma+1}-1-(\gamma+1)(r-1)]/[\gamma(\gamma+1)]}
#' \insertCite{newey2004higher,schennach2007point}{smoothemplik}.
#' The score is minus the exact fitted discrepancy times the total processed
#' count. Non-negative implied probabilities can be zero when `gamma > 0`.
#' Large absolute powers or highly uneven counts can make the tilt near a
#' cutoff difficult to resolve numerically; the solver checks the fitted moments.
#'
#' The particular cases use dedicated forms of the dual problem, and each
#' returns the result of its own function. At `gamma = -1`, empirical
#' likelihood minimises the logarithmic dual, and `shift` adds a constant to
#' the argument of its logarithm. Beyond its limits, `log.control` can continue
#' the logarithm by a Taylor polynomial; the quartic continuation is self-concordant
#' \insertCite{owen2013self}{smoothemplik}. Outside the convex hull, the fit is finite
#' only if the upper limit, which is infinite by default, is finite.
#' For a scalar moment, the default `type` uses the one-dimensional solver
#' [EL0()]; without ratio bounds, it brackets the multiplier for Brent's method
#' and ignores `lambda.init` with a warning. With `quartic = TRUE`, the quartic polynomial replaces the logarithm,
#' and the normalisation multiplier is fitted jointly with `lam`. At `gamma = 0`,
#' exponential tilting minimises the logarithm of the tilted mass.
#' At `gamma = 1`, the implied probabilities are linear in the multipliers, so
#' the signed Euclidean fit has a closed form. Its variance weights default to
#' `vt = ct`, so both sets of weights agree for the one-weight Cressie--Read
#' problem. An explicit `vt`, including `NULL`, replaces them. The Euclidean fit
#' does not use `lambda.init` or `deriv`, and unless bounded, it accepts only
#' `verbose` in `newton.control`. Only empirical likelihood with the logarithm
#' accepts `log.control` or a non-zero `shift`.
#'
#' A bounded fit reports the moment multiplier of the joint normalisation and
#' calibration problem, and uses exit code 6 for certified infeasibility.
#'
#' @return A list in the format of the selected solver. General powers use
#'   the fields documented in [HD()], with `lam` in the Newey--Smith
#'   convention. For positive powers using non-negative weights, code 5
#'   requires strict separation from the hull. A proper hull face can have a
#'   valid fit supported by its on-face observations.
#'   Directional derivatives are unavailable along rays that
#'   cross a hull face. If requested, the second directional derivative can be
#'   `NA` at a clipping threshold or with a singular Hessian. Derivatives
#'   can be unavailable when the fitted probabilities require a rounding
#'   correction near a power cutoff. Empirical likelihood reports its solver
#'   in the `"method"` attribute, as [EL()] does.
#' @references
#' \insertAllCited{}
#' @seealso [EL()], [EL1()], [QEL()], [ET()], [HD()], [EuL()], [GEL()], [SGEL()]
#' @examples
#' z <- cbind(c(-2, -1, 0.5, 2, 4), c(1, 3, 2, 0, 1))
#' mu <- c(0.5, 1.2)
#' vapply(c(-2, -1, -0.5, 0, 0.6, 1), function(g) CR(z, mu, gamma = g)$logelr, numeric(1))
#'
#' # Particular cases of empirical likelihood with all the arguments of EL1(), finite outside the hull
#' CR(z, mu = c(5, 1), gamma = -1, log.control = list(order = 4, upper = 5))$logelr
#' CR(z, mu = c(5, 1), gamma = -1, quartic = TRUE)$logelr
#' @export
CR <- function(z, mu = NULL, ct = NULL, gamma = -1, return.weights = FALSE, newton.control = list(), ...,
               verbose = FALSE, shift = NULL, lambda.init = NULL, deriv = FALSE, weight.control = list(), log.control = list(),
               lower = NULL, upper = NULL, quartic = FALSE) {
  options <- gelEstimator("CR", gamma, quartic)
  args <- gelArguments(list(...))
  if (options$solver == "EL") {
    return(EL(z, ct, mu, shift, return.weights = return.weights, verbose = verbose, ...,
              newton.control = newton.control, lower = lower, upper = upper, lambda.init = lambda.init, deriv = deriv,
              weight.control = weight.control, log.control = log.control))
  }

  # Euclidean likelihood has a closed form, so it needs no Newton settings unless bounded.
  if (options$solver == "EuL") {
    unknown <- names(args)[names(args) != "vt"]
    if (length(unknown)) stop("Unused CR arguments: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    if (!is.null(lambda.init) || !isFALSE(deriv) || length(log.control))
      stop("Euclidean likelihood (gamma = 1) does not use lambda.init, deriv, or log.control.", call. = FALSE)
    vt <- if ("vt" %in% names(args)) args[["vt"]] else ct
    return(EuL(z, mu = mu, ct = ct, vt = vt, shift = shift, return.weights = return.weights, verbose = verbose,
               weight.control = weight.control, lower = lower, upper = upper, newton.control = newton.control))
  }

  # Quartic EL, ET, HD, and the other powers share one Newton-based fit.
  if (length(args)) stop("Unused CR arguments: ", paste(names(args), collapse = ", "), ".", call. = FALSE)
  if (!quartic && !is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
    stop("Non-zero shift requires gamma = -1.", call. = FALSE)
  crFit(z, mu, ct, gamma, lambda.init, return.weights, deriv, weight.control, newton.control,
        lower, upper, shift = if (quartic) shift, log.control = log.control, quartic = quartic, verbose = verbose)
}

# Prepare and fit the members of the Cressie--Read family that use the damped
# Newton solver: EL1 and QEL at gamma = -1, ET at 0, HD at -0.5, and the other
# powers. All share one preparation; only ordinary EL takes a shift and log.control.
# Preserve the active rows and count scale throughout.
crFit <- function(z, mu = NULL, ct = NULL, gamma = -1, lambda.init = NULL, return.weights = FALSE, deriv = FALSE,
                  weight.control = list(), newton = list(), lower = NULL, upper = NULL,
                  shift = NULL, log.control = NULL, quartic = FALSE, scalar = FALSE, boundary.tolerance = NULL,
                  prepared = FALSE, verbose = FALSE, force = FALSE) {
  # GEL and its continuations prepare a numeric matrix, a valid target, and processed counts themselves.
  if (!prepared) {
    # Coercible matrices include logical indicator moments.
    if (is.null(dim(z)) || is.data.frame(z)) z <- as.matrix(z)
    if (!is.numeric(z) && !is.logical(z)) stop("z must be a numeric vector or matrix.")
    if (nrow(z) == 0L || ncol(z) == 0L) stop("z must not be empty.")
    if (length(mu) == 0) mu <- rep(0, ncol(z))
    if (length(mu) != ncol(z)) stop("The length of mu must be the same as the dimension of z.")
    if (any(!is.finite(mu))) stop("Non-finite values of mu are not allowed.")
    if (is.list(newton) && "verbose" %in% names(newton)) verbose <- newton$verbose
    ct <- do.call(processWeights, c(list(ct = ct, n = nrow(z), verbose = verbose), weight.control))$ct
  }
  n <- nrow(z)
  d <- ncol(z)
  nonz <- which(ct != 0)
  if (length(nonz) == 0) stop("Processed weights ct must have at least one weight.")
  if (scalar && d != 1L) stop("Only one-dimensional vectors or matrices are supported.")
  if (length(lambda.init) == 0) lambda.init <- NULL
  if (!is.null(lambda.init) && length(lambda.init) != d)
    stop("The length of lambda.init must be the same as the dimension of z.")
  if (any(!is.finite(lambda.init))) stop("Non-finite starting lambdas are not allowed.")
  if (!is.null(boundary.tolerance) && !scalar)
    stop("boundary.tolerance applies only to the scalar EL0 solver.", call. = FALSE)

  # Only ordinary EL has a shift and an extended logarithm: per observation in EL0, a scalar in EL1.
  el <- gamma == -1 && !quartic
  if (is.null(shift)) shift <- 0
  if (!el) {
    # The quartic fit estimates the normalisation multiplier, which plays the role of the shift.
    if (any(!is.finite(shift)) || any(shift != 0)) stop("Non-zero shift is implemented only for ordinary EL.")
    if (length(log.control)) stop("log.control requires gamma = -1 and quartic = FALSE.", call. = FALSE)
  } else if (scalar) {
    if (!length(shift) %in% c(1L, n)) stop("The length of shift must equal the number of observations.")
  } else if (length(shift) != 1L || !is.finite(shift)) {
    stop("shift must be a finite numeric scalar.")
  }
  order <- NA_integer_
  log.lower <- log.upper <- NULL
  if (el) {
    order <- log.control$order
    if (is.null(order) || !is.finite(order) || order == 0) order <- NA_integer_
    if (scalar && !is.na(order) && order %% 2 != 0)
      stop("EL0: the extrapolation order must be a positive even number, typically 2 or 4.")
    # The lower cutoff defaults to the median retained count share in EL0 and to 1/n in EL1.
    log.lower <- log.control$lower
    if (is.null(log.lower) && !is.na(order)) log.lower <- if (scalar) stats::median(ct[nonz]) / sum(ct[nonz]) else 1 / n
    log.upper <- log.control$upper
    if (is.null(log.upper) && !is.na(order)) log.upper <- Inf
    if (!is.null(log.lower) && !length(log.lower) %in% c(1L, n)) stop("The length of lower must be either 1 or n.")
    if (!is.null(log.upper) && !length(log.upper) %in% c(1L, n)) stop("The length of upper must be either 1 or n.")
    if (length(log.lower) > 1L) log.lower <- log.lower[nonz]
    if (length(log.upper) > 1L) log.upper <- log.upper[nonz]
  }
  gelNativeFit(z, mu, ct[nonz], nonz, lower, upper, lambda.init, return.weights, deriv, newton, gamma = gamma,
               quartic = quartic, scalar = scalar, shift = if (length(shift) > 1L) shift[nonz] else shift, order = order,
               log.lower = log.lower, log.upper = log.upper,
               boundary.tolerance = if (is.null(boundary.tolerance)) 1e-9 else boundary.tolerance, verbose = verbose,
               force = force)
}


newtonControls <- function(control, verbose = FALSE, uses.newton = TRUE) {
  # Wrapper verbosity supplies the default for the solver's diagnostics and trace.
  defaults <- list(thresh = 1e-30, itermax = 100L, verbose = verbose, alpha = 0.3, beta = 0.8, backeps = 0,
                   gradtol = 0, steptol = 0, ftol = 0, stallmax = 5L)
  keys <- names(control)
  if (!is.list(control) || (length(control) && (is.null(keys) || anyNA(keys) || any(keys == "") || anyDuplicated(keys))))
    stop("newton.control must be a named list with unique names.", call. = FALSE)
  # The scalar Brent solver and the Euclidean closed form read only the diagnostics switch.
  if (!uses.newton && any(keys != "verbose"))
    stop("The selected solver accepts only verbose in newton.control.", call. = FALSE)
  # The names are unique, so this equals setdiff() at a fraction of its cost in every fit.
  unknown <- keys[!keys %in% names(defaults)]
  if (length(unknown)) stop("Unknown newton.control entries: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  defaults[keys] <- control

  # Translate the R control names at the existing C++ boundary.
  names(defaults)[match(c("gradtol", "steptol", "ftol"), names(defaults))] <- c("grad_tol", "step_tol", "f_tol")
  defaults
}


#' Empirical likelihood with automatic dimension selection
#'
#' Calls [EL0()] for a scalar moment and [EL1()] for vector moments.
#' Use [GEL()] to select other estimators or augment the sample.
#'
#' @inheritParams EL1
#' @param type Solver selection. The default `"EL"` uses the number of
#'   columns of `z`. Supply `"EL1"` to use the multivariate solver
#'   for a scalar moment.
#' @param verbose Logical: print fit diagnostics. An explicit
#'   `newton.control$verbose` takes precedence over `verbose`.
#' @param newton.control Newton settings passed to [EL1()] or to the bounded
#'   solver. The unbounded [EL0()] fit accepts only `verbose` in this list.
#' @param ... Additional arguments passed to the selected solver. Without ratio
#'   bounds, [EL0()] ignores `lambda.init` with a warning.
#' @return A list with the elements described in [EL0()] or [EL1()], depending on the solver, whose name is
#'   in the `"method"` attribute.
#' @seealso [GEL()], [EL0()], [EL1()]
#' @examples
#' EL(-4:5, mu = 0)
#' EL(-4:5, mu = 0, type = "EL1")
#' @export
EL <- function(z, ct = NULL, mu = NULL, shift = NULL,
               type = c("EL", "EL1", "EL0"), return.weights = FALSE, verbose = FALSE, ..., newton.control = list(),
               lower = NULL, upper = NULL) {
  type <- match.arg(type)
  type <- elDimension(type, NCOL(z))
  if (is.list(newton.control) && !"verbose" %in% names(newton.control)) newton.control["verbose"] <- list(verbose)
  res <- if (type == "EL0") {
    EL0(z, mu, ct, shift, return.weights, newton.control = newton.control, lower = lower, upper = upper, ...)
  } else {
    EL1(z, mu, ct, shift, return.weights = return.weights, newton.control = newton.control, lower = lower,
        upper = upper, ...)
  }
  attr(res, "method") <- type
  res
}


#' Generalised empirical likelihood
#'
#' Selects a mean estimator from the GEL family and can extend the domain,
#' extrapolate the score, or augment the sample to address a convex-hull failure.
#'
#' @inheritParams EL1
#' @param type Estimator. The default `"EL"` chooses [EL0()] for a scalar moment
#'   and [EL1()] for vector moments. The other choices are `"EL0"`, `"EL1"`,
#'   `"EuL"`, `"ET"`, `"HD"`, `"CR"`, and `"QEL"`.
#' @param chull.fail Convex-hull treatment. `"none"` uses the original
#'   score. `"taylor"` and `"wald"` continue it with
#'   [ExGEL1()] and [ExGEL2()], respectively. `"extended"` maps the target
#'   towards the weighted mean and fits the selected estimator at the inverse
#'   image, using the similarity mapping of [EEL()].
#'   `"adjusted"` adds one point following
#'   \insertCite{chen2008adjusted}{smoothemplik}. `"adjusted2"` adds one
#'   point for a scalar moment or two for vector moments following
#'   \insertCite{liu2010adjusted}{smoothemplik}. `"balanced"` follows
#'   \insertCite{emerson2009calibration}{smoothemplik} and adds two points when
#'   the target differs from the weighted sample mean.
#' @param exgel.control Splice controls passed to [ExGEL1()]
#'   or [ExGEL2()] when extrapolation is selected.
#' @param eel.control Named controls for `chull.fail = "extended"`.
#'   See `order`, `expansion`, `bartlett`, and `fixed.factor` in [EEL()].
#' @param verbose Logical: report weight processing and fit diagnostics.
#'   An explicit `newton.control$verbose` takes precedence over `verbose`.
#' @param newton.control Newton settings described in [EL1()].
#'   The unbounded Brent and Euclidean solvers accept only `verbose` in this list.
#' @param scale Logical. For the similarity mapping and the Taylor or Wald extrapolation of a scalar
#'   moment, which work in scaled coordinates, divide each centred moment by the power of two in
#'   \eqn{(q/2, q]}, where \eqn{q} is the 90th percentile of its non-zero absolute values among the
#'   retained original observations, or by one for an identically zero column. The solvers always scale
#'   their working columns by the same rule, and the extrapolation whitens vector moments, so the
#'   setting does not affect the other modes. Use `FALSE` to bypass the scaling of the continuations.
#' @param force Logical. Even valid data can defeat a fit, for example, if the Hessian overflows or if
#'   collinear moments rule out the treatment selected in `chull.fail`. By default, this is an error that
#'   states the exit code and its meaning. If `TRUE`, the error becomes a warning with the same text, and
#'   the function returns the last iterate of the search. It then also returns, with a warning, the
#'   unfinished and unverified fits whose criterion is otherwise replaced by `-Inf` (exit codes 1 to 3).
#'   However, `force` changes nothing if a fit fails without an error and leaves no finite criterion to
#'   return. For example, [EuL()] without ratio bounds solves a linear system directly, so it has no iterate
#'   if no weights attain `mu`: `logelr` is `-Inf` (its exit codes 1 and 2), and there is no warning.
#'   Invalid input remains an error.
#' @param ... Named arguments passed to the selected estimator.
#'   For `type = "CR"`, supply the power as `gamma`. With extrapolation or
#'   similarity mapping, `gamma` also accepts `"EL"`, `"ET"`, and `"HD"` as aliases for their usual powers.
#' @details
#' All estimators accept ratio bounds with `chull.fail = "none"`. A bounded
#' fit preserves the chosen discrepancy and calibrates the bounded probabilities
#' to the requested target. Code 6 denotes certified infeasibility. For EL,
#' ratio bounds require the ordinary unshifted logarithm.
#'
#' Euclidean likelihood, including `type = "CR", gamma = 1`, does
#' not accept convex-hull adjustments or extrapolation because they are unnecessary.
#'
#' The Bartlett calibration in `"adjusted2"` is derived for ordinary
#' empirical likelihood. For other estimators the pseudo-points provide a
#' convex-hull adjustment. The balanced adjustment uses \eqn{s=1.6}. For
#' integer frequency counts, each pseudo-point has count one.
#'
#' A redundant moment, such as an intercept or a sum of other moments, does not affect the fit if its
#' target is the same constant or sum. The target may differ from it by the rounding error of a computed
#' mean of `n` observations, which is at most `n * .Machine$double.eps` in relative terms. Only the
#' treatments `"adjusted2"`, `"balanced"`, and `"extended"` require linearly independent moments.
#'
#' Moment scaling uses unweighted quantiles on the retained observations. Pseudo-points are
#' constructed in the original coordinates and use the same scales as the data.
#' Columns use a divisor of one if scaling would overflow or round non-zero
#' retained values to zero.
#' Multipliers, derivatives, diagnostics, and splice limits use the original
#' units at the interface. Optimiser tolerances apply in the solver's coordinates.
#'
#' If `force = TRUE`, an unfinished fit need not satisfy the first-order conditions. Its `logelr` is
#' the dual objective at the last iterate, which is an upper bound of the criterion at the optimum,
#' and its `wts` need not sum to one or have the mean `mu`. If the treatment selected in `chull.fail`
#' fails, the result is the fit at `mu` without it, with the exit code and the explanation of the failure.
#' @return A list with the following elements:
#'
#' - `logelr` The criterion at `mu`: the logarithm of the empirical likelihood ratio or its analogue
#'   for the selected estimator. It is zero if `mu` is the weighted mean of `z`, and `-Inf` if there is
#'   no fit or the search has failed.
#' - `lam` Vector of Lagrange multipliers of the moment conditions, usable only if `logelr` is finite.
#' - `wts` Implied probabilities in the original order of the observations, followed by those of
#'   the pseudo-observations. `NULL` unless `return.weights = TRUE`.
#' - `deriv` First and second derivatives of `logelr` along the ray from the weighted mean to `mu`,
#'   or with respect to `mu` for [EL0()]. They hold any pseudo-observations fixed. They also assume the
#'   optimal multipliers, so they are `NA` after an unfinished search. `NULL` unless `deriv = TRUE`, and
#'   absent for [EuL()].
#' - `exitcode` Integer reason for the termination, 0 for success (see *Exit codes* below).
#' - `message` Character string that explains `exitcode`.
#' - `iter` Number of iterations.
#' - `ndec`, `gradnorm` Newton decrement and norm of the gradient at `lam` in the original units, for the
#'   estimators that use Newton's method: [EL1()], [ET()], [HD()], [CR()], and [QEL()].
#' - `f.root`, `bracket` Moment residual at `lam` and the search interval for `lam`, for [EL0()] and
#'   [EuL()]. [EL0()] adds `estim.prec`, the estimated precision of `lam`.
#' - `eta` Multiplier of the normalisation constraint, for [QEL()].
#' - `preimage`, `expansion` Inverse image of `mu`, to which `lam` and `wts` correspond, and the
#'   applied expansion factor, for `chull.fail = "extended"`.
#'
#' The attribute `"method"` is the name of the estimator, and `"total.count"` is the total processed
#' count, which scales `logelr`. The attributes `"point1"` and `"point2"` are the pseudo-observations,
#' if any. With Taylor or Wald extrapolation, `logelr` is the continued criterion, which has no
#' probabilities, multipliers, derivatives, or optimiser diagnostics.
#' @section Exit codes:
#' The estimators that use Newton's method and all the fits under ratio bounds share these codes:
#'
#' - 0: success;
#' - 1: the iteration limit was reached;
#' - 2: the line search stalled, which only a shifted or Taylor-extended logarithm can report;
#' - 3: the probabilities or the moment conditions could not be verified;
#' - 4: an operation failed during the search or during the treatment selected in `chull.fail`;
#' - 5: `mu` is outside the convex hull of the observations with positive processed counts or, if the fit
#'   requires strictly positive probabilities, on its boundary;
#' - 6: no finite fit exists under the ratio bounds.
#'
#' With codes 1 to 3, `logelr = -Inf` only marks a failed search, and `force = TRUE` returns the last
#' iterate instead if its criterion is finite. Code 4 is an error unless `force = TRUE`, but a failed
#' similarity mapping also returns `-Inf`. Without ratio bounds, [EL0()] and [EuL()] have their own codes,
#' which `message` explains. Extrapolation returns `NA`.
#'
#' With code 6, and with code 5 outside the hull, `-Inf` is the value of the criterion. On the boundary of
#' the hull, some probabilities must be zero, which gives `-Inf` for `gamma <= -1`, including ordinary
#' empirical likelihood, but a finite value for `gamma > -1`. Nevertheless, without ratio bounds, [ET()],
#' [HD()], and [CR()] with `-1 < gamma <= 0` admit only strictly positive probabilities, so they return
#' code 5 and `-Inf` there. Ratio bounds, such as a finite `upper`, admit zeros, and a bounded fit can
#' return the finite value. [CR()] with `gamma > 0` admits zeros in either case.
#' @references
#' \insertAllCited{}
#' @seealso [EL()], [CR()], [EEL()], [ExGEL1()], [ExGEL2()]
#' @examples
#' GEL(1:9, mu = 12, chull.fail = "extended")
#' GEL(1:9, mu = 12, chull.fail = "adjusted")
#' GEL(1:9, mu = 12, type = "HD", chull.fail = "balanced")
#' GEL(1:9, mu = 4, type = "CR", gamma = 0.5)
#' GEL(1:9, mu = 12, type = "CR", gamma = 0.5, chull.fail = "taylor",
#'     exgel.control = list(xlim = c(2, 8)))
#' @export
GEL <- function(z, ct = NULL, mu = NULL, shift = NULL, type = c("EL", "EL1", "EL0", "EuL", "ET", "HD", "CR", "QEL"),
                chull.fail = c("none", "taylor", "wald", "adjusted", "adjusted2", "balanced", "extended"),
                return.weights = FALSE, verbose = FALSE, ..., weight.control = list(), exgel.control = list(), scale = TRUE,
                newton.control = list(), eel.control = list(), lower = NULL, upper = NULL, force = FALSE) {
  type <- match.arg(type)
  chull.fail <- match.arg(chull.fail)
  args <- gelArguments(list(...))
  if (!is.null(lower) || !is.null(upper)) {
    if (chull.fail != "none")
      stop("Ratio bounds in GEL require chull.fail = 'none'.", call. = FALSE)
    args$lower <- lower
    args$upper <- upper
  }
  gamma <- if ("gamma" %in% names(args)) args[["gamma"]] else -1
  if (type == "CR") {
    quartic <- if ("quartic" %in% names(args)) args[["quartic"]] else FALSE
    args[c("gamma", "quartic")] <- NULL
  } else quartic <- FALSE
  options <- gelOptions(type, chull.fail, scale, gamma, eel.control, quartic, force)
  options$solver <- elDimension(options$solver, NCOL(z))
  fitter <- if (force) gelFitForced else gelFit
  fit <- fitter(z, ct, mu, options, args, shift, return.weights, verbose, weight.control, exgel.control, newton.control = newton.control)
  if (isTRUE(attr(fit, "failed"))) {
    warning(conditionMessage(gelFailure(fit$message, fit$exitcode)), call. = FALSE)
    attr(fit, "failed") <- NULL
  }
  fit
}


# GEL() and SGEL() call this function instead of gelFit() if the result is forced. A failed treatment of the convex
# hull then gives way to the untreated fit at mu, which carries the exit code of the failure and its explanation.
gelFitForced <- function(z, ct, mu, options, args = list(), ...) {
  fit <- tryCatch(gelFit(z, ct, mu, options, args, ...), gelFailure = identity)
  if (inherits(fit, "gelFailure")) {
    failure <- fit[c("exitcode", "explanation")]
  } else if (options$chull.fail == "extended" && fit$exitcode %in% 1:4 && fit$logelr == -Inf) {
    failure <- fit[c("exitcode", "message")]  # The extended map returns its failures
  } else {
    return(fit)
  }

  transform <- args$.score.transform  # SGEL's change of criterion, which otherwise precedes a continuation
  args$.score.transform <- NULL
  options[c("chull.fail", "extrapolate")] <- list("none", FALSE)
  options["eel.control"] <- list(NULL)
  fit <- gelFit(z, ct, mu, options, args, ...)
  if (!is.null(transform)) fit <- transform(fit, attr(fit, "total.count"))
  fit[c("exitcode", "message")] <- failure
  attr(fit, "failed") <- TRUE
  fit
}


gelFit <- function(z, ct, mu, options, args = list(), shift = NULL, return.weights = FALSE, verbose = FALSE,
                   weight.control = list(), exgel.control = list(), checked.data = FALSE, newton.control = list()) {
  # An explicit newton.control$verbose takes precedence over verbose, as in every estimator.
  if (is.list(newton.control) && "verbose" %in% names(newton.control)) verbose <- newton.control$verbose
  solver <- options$solver
  type <- if (options$type == "EL") solver else options$type
  chull.fail <- options$chull.fail
  gamma <- options$gamma
  euclidean <- solver == "EuL"
  extrapolate <- options$extrapolate
  extended <- !is.null(options$eel.control)
  # The solvers scale their working columns themselves. Only the similarity mapping and the continuation of a scalar
  # moment work in the coordinates scaled here. The continuation of vector moments whitens them itself, and needs their
  # original values to know the rounding errors. Euclidean likelihood, which admits neither, is never scaled here.
  scale <- options$scale && (extended || (extrapolate && NCOL(z) == 1L))

  # EuL prepares the data, count weights, and variance weights together so
  # the counts are processed on the variance support.
  points <- NULL
  total <- NULL
  if (!euclidean) {
    if (!checked.data) {
      data <- gelData(z, mu)
      z <- data$z
      mu <- data$mu
    }
    n <- nrow(z)

    renormalise <- weight.control$renormalise
    prepare <- weight.control
    prepare$renormalise <- FALSE
    if (chull.fail != "none") prepare$allow.negative <- FALSE
    weights <- do.call(processWeights, c(list(ct = ct, n = n, verbose = verbose), prepare))
    ct <- weights$ct
    observed <- z[weights$nonz, , drop = FALSE]
    if (!checked.data && any(!is.finite(observed))) stop("Non-finite observations (NA, NaN, Inf) are not welcome.")
    # The treatments work with the differences from the target, where the rounding error in the target of a constant
    # moment would pass for data. Without a treatment, the native fits align the target themselves.
    if (chull.fail != "none") mu <- alignTargetCPP(observed, mu)
    if (scale) centred <- sweep(observed, 2L, mu, "-")

    if (chull.fail %in% c("adjusted", "adjusted2", "balanced")) {
      if (!is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
        stop("Non-zero shift is not implemented for adjusted GEL.")
      shift <- NULL

      # Construct pseudo-observations in centred coordinates, then translate
      # back to the data scale. Use unnormalised counts for their placement.
      cpos <- ct[weights$nonz]
      g <- if (scale) centred else sweep(observed, 2, mu, "-")
      N <- sum(cpos)
      m <- drop(crossprod(g, cpos)) / N
      new.weight <- if (max(cpos) < 1) mean(cpos) else 1

      # Valid data, such as collinear moments, can leave no place for the pseudo-observations.
      tryCatch({
        if (any(!is.finite(m))) stop("the weighted mean of the moments is not finite.")
        if (chull.fail == "adjusted") {
          points <- rbind(mu - max(1, log(N) / 2) * m)
        } else if (chull.fail == "adjusted2") {
          b <- bartlettFactor(g, weights = cpos, bias.adj = FALSE)
          if (ncol(z) == 1L) {
            points <- rbind(mu - b * m / 2)
          } else {
            components <- attr(b, "components")
            points <- rbind(mu - components[1L] * m / 2, mu + components[2L] * m / 2)
          }
        } else if (any(m != 0)) {
          denom <- if (max(cpos) < 1) N else N - 1
          V <- crossprod(sqrt(cpos) * sweep(g, 2, m)) / denom
          distance <- sqrt(drop(crossprod(m, solve(V, m))))
          offset <- 1.6 * m / distance
          points <- rbind(mu - offset, mu + 2 * m + offset)
          # One copy of each artificial point reproduces integer replication.
          if (any(cpos != floor(cpos))) new.weight <- mean(cpos)
        }
        if (any(!is.finite(points))) stop("their coordinates are not finite.")
      }, error = function(e) stop(gelFailure(paste("Could not construct the pseudo-observations:", conditionMessage(e)))))

      if (!is.null(points)) {
        if (scale) centred <- rbind(centred, sweep(unname(points), 2L, mu, "-"))
        z <- rbind(z, unname(points))
        ct <- c(ct, rep(new.weight, nrow(points)))
      }
    }

    # Apply count scaling after augmentation; the fits below use these prepared counts as given.
    total <- sum(ct)
    if (!is.finite(total) || total <= 0) stop("The total processed weight must be finite and positive.")
    if (!is.null(renormalise) && renormalise) {
      ct <- ct / total
      total <- sum(ct)
    }
  }

  # The map is anchored at the minimum of the unshifted criterion.
  if (extended && !is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
    stop("Non-zero shift is unavailable with the similarity mapping.", call. = FALSE)
  # A zero shift is equivalent to leaving it out for the solvers without a shift.
  if (!is.null(shift)) {
    has.shift <- solver %in% c("EL0", "EL1", "EuL", "QEL")
    if (has.shift) {
      args$shift <- shift
    } else if (any(!is.finite(shift)) || any(shift != 0)) {
      stop("The selected GEL estimator does not support a non-zero shift.", call. = FALSE)
    }
  }
  if (euclidean) {
    # EuL can use observations with zero counts. Prepare its variance support
    # before choosing the scales, including the CR convention for default vt.
    if (type == "CR" && !"vt" %in% names(args)) args$vt <- ct
    eul.lower <- args[["lower"]]
    eul.upper <- args[["upper"]]
    args[c("lower", "upper")] <- NULL
    eul <- do.call(euclideanData, c(list(z = z, mu = mu, ct = ct, verbose = verbose, weight.control = weight.control,
                                        checked.data = checked.data), args))
    z <- eul$z
    n <- nrow(z)
    mu <- eul$mu
  }
  if (scale) {
    # Choose the scales from the original observations and apply them to all
    # retained moments. Rebase numeric univariate limits at the scaled target.
    active <- which(ct != 0)
    if (nrow(centred) != length(active)) {
      # Count normalisation can round the smallest retained counts to zero.
      previously.active <- c(weights$nonz, n + seq_len(nrow(z) - n))
      centred <- centred[match(active, previously.active), , drop = FALSE]
    }
    original <- active <= n
    # The rule of the native solvers: the power of two in (q/2, q], where q is the 90% quantile of the
    # non-zero magnitudes, so that division is exact.
    scales <- vapply(seq_len(ncol(centred)), function(j) {
      magnitude <- abs(centred[, j])
      if (any(!is.finite(magnitude))) stop("Non-finite centred observations (NA, NaN, Inf) are not welcome.")
      positive <- magnitude[original & magnitude > 0]
      if (!length(positive)) return(1)
      position <- floor(0.9 * (length(positive) - 1)) + 1
      q90 <- sort(positive, partial = position)[position]
      divisor <- 2^floor(log2(q90))
      if (divisor > q90) divisor <- divisor / 2  # log2 may round up just below a power of two
      # Preserve the retained support when a divisor is outside the safe range.
      if (!is.finite(max(magnitude) / divisor) || min(magnitude[magnitude > 0]) / divisor == 0) return(1)
      divisor
    }, numeric(1L))
    initial <- args[["lambda.init"]]
    if (length(initial) == length(scales) && is.numeric(initial)) {
      if (all(is.finite(initial))) scales[!is.finite(initial * scales)] <- 1
      args$lambda.init <- initial * scales
    }
    if (extrapolate && is.list(exgel.control) && is.numeric(exgel.control$xlim))
      exgel.control$xlim <- (exgel.control$xlim - mu) / scales
    if (extended) original.mu <- mu
    z[active, ] <- sweep(centred, 2L, scales, "/")
    mu <- numeric(ncol(z))
  }
  if (extrapolate) {
    # Use the same prepared count scale for the exact score, splice, and Wald tail.
    backend <- if (chull.fail == "taylor") exgelTaylor else exgelWald
    inner <- c(list(ct = ct, verbose = verbose, newton.control = newton.control), args)
    score <- backend(z, mu, gamma, solver, exgel.control, inner, prepared = TRUE)
    # A continuation is a value of the criterion, with no associated fitted probabilities.
    res <- list(logelr = as.numeric(score), wts = NULL, lam = rep(NA_real_, ncol(z)),
                gradnorm = NA_real_, exitcode = NA_integer_,
                message = "The continued criterion has no fitted probabilities, multipliers, or optimiser diagnostics.")
  } else {
    # Only the similarity mapping reaches here in scaled coordinates. A multivariate norm requires
    # the individual residuals, so temporary fitted weights recover them.
    restore.units <- scale && any(scales != 1)
    need.weights <- restore.units && length(scales) > 1L
    fit.weights <- if (need.weights) TRUE else return.weights
    if (euclidean) {
      res <- fitEuclidean(z, mu, eul$ct, eul$vt, eul$nonz, fit.weights, verbose, eul.lower, eul.upper, newton.control, options$force)
    } else {
      # Unbounded scalar EL is Brent's method, which reads only verbose.
      scalar <- solver == "EL0"
      fixed <- list(gamma = gamma, quartic = solver == "QEL", scalar = scalar, newton = newton.control,
                    verbose = verbose, prepared = TRUE)
      if (extended) {
        # The map reuses the ordinary backend at each candidate inverse image.
        el <- solver %in% c("EL0", "EL1")
        log.order <- if (el) args$log.control$order
        if (isTRUE(is.finite(log.order)) && log.order != 0)
          stop("The similarity mapping requires the ordinary EL logarithm.", call. = FALSE)
        deriv <- isTRUE(args$deriv)
        args$deriv <- NULL
        # The map refits EL0 repeatedly; warn once that Brent's method ignores a start.
        if (scalar && !is.null(args$lambda.init)) {
          warning("lambda.init is ignored: without ratio bounds, EL0 finds lambda by Brent's method within a bracket.", call. = FALSE)
          args$lambda.init <- NULL
        }
        evaluate <- function(z, mu, ct, deriv) {
          do.call(crFit, c(list(z = z, mu = mu, ct = ct, return.weights = TRUE, deriv = deriv), fixed, args))
        }
        positive.weights <- gamma < 0
        res <- eelFit(z, mu, ct, evaluate, options$eel.control, fit.weights, deriv, verbose, positive.weights, scalar)
      } else {
        res <- do.call(crFit, c(list(z = z, mu = mu, ct = ct, return.weights = fit.weights, force = options$force), fixed, args))
      }
    }
    if (restore.units) {
      # Restore the multiplier and the scalar solver diagnostics to data units.
      counts <- ct[active]
      el.gradient <- solver == "EL1"
      res$lam <- res$lam / scales
      scalar <- length(scales) == 1L
      if (scalar) {
        for (field in c("bracket", "estim.prec")) {
          if (!is.null(res[[field]])) res[[field]] <- res[[field]] / scales
        }
        if (!is.null(res$f.root)) res$f.root <- res$f.root * scales
        if (!is.null(res$gradnorm)) res$gradnorm <- res$gradnorm * scales
      }

      # Convert the gradient or moment residual before taking its norm.
      diagnostic <- if (is.null(res$gradnorm)) res$f.root else res$gradnorm
      if (!scalar && !is.null(diagnostic) && is.finite(diagnostic)) {
        probabilities <- res$wts[active]
        fitted.moments <- sweep(z[active, , drop = FALSE], 2L, res$preimage, "-")
        residual <- crossprod(fitted.moments, probabilities) * scales
        if (is.null(res$gradnorm)) {
          res$f.root <- max(abs(residual))
        } else {
          if (el.gradient) residual <- sum(counts) * residual
          res$gradnorm <- norm(residual, "F")
        }
      }

      # A unit ray in the scaled coordinates covers this much original distance.
      if (!is.null(res$deriv)) {
        distance <- scales[1L]
        if (!scalar) {
          ray <- crossprod(z[active, , drop = FALSE], counts / sum(counts))
          ray.length <- norm(ray, "F")
          distance <- if (ray.length == 0) 1 else norm((ray / ray.length) * scales, "F")
        }
        res$deriv <- res$deriv / distance
        res$deriv[2L] <- res$deriv[2L] / distance
      }
      if (need.weights && !return.weights) res["wts"] <- list(NULL)
    }
  }
  if (scale && extended) res$preimage <- original.mu + scales * res$preimage
  if (!is.null(points)) {
    attr(res, "point1") <- drop(points[1L, ])
    if (nrow(points) == 2L) attr(res, "point2") <- drop(points[2L, ])
  }
  attr(res, "method") <- type
  if (!is.null(total)) attr(res, "total.count") <- total
  res
}


gelData <- function(z, mu) {
  if (is.null(dim(z)) || is.data.frame(z)) z <- as.matrix(z)
  if (!is.matrix(z) || !is.numeric(z) || is.complex(z)) stop("z must be a numeric vector or matrix.")
  if (nrow(z) == 0L || ncol(z) == 0L) stop("z must not be empty.")
  d <- ncol(z)
  if (length(mu) == 0L) mu <- rep(0, d)
  if (length(mu) != d) stop("The length of mu must be the same as the dimension of z.")
  if (!is.numeric(mu) || is.complex(mu) || any(!is.finite(mu))) stop("mu must be finite and numeric.")
  list(z = z, mu = mu)
}

gelArguments <- function(args) {
  if (length(args) && (is.null(names(args)) || anyNA(names(args)) || any(names(args) == "")))
    stop("All extra arguments must be named.")
  if (anyDuplicated(names(args))) stop("Duplicated extra arguments.")
  args
}

validateCRGamma <- function(gamma, extrapolate = FALSE) {
  if (extrapolate && is.character(gamma) && length(gamma) == 1L && !is.na(gamma))
    gamma <- unname(c(el = -1, et = 0, hd = -0.5, eul = 1)[tolower(gamma)])
  if (!is.numeric(gamma) || is.complex(gamma) || length(gamma) != 1L || !is.finite(gamma)) {
    if (extrapolate) stop("gamma must be a finite numeric power or one of 'EL', 'ET', 'HD', or 'EuL'.")
    stop("gamma must be a finite numeric scalar.")
  }
  gamma
}

# Resolve a named estimator or a CR power once. Keep the public method label
# separately: CR with gamma = 1, for instance, supplies counts as the default vt.
gelEstimator <- function(type, gamma, quartic = FALSE, aliases = FALSE) {
  solver <- type
  if (type == "CR") {
    gamma <- validateCRGamma(gamma, aliases)
    if (!is.logical(quartic) || length(quartic) != 1L || is.na(quartic)) stop("quartic must be TRUE or FALSE.")
    if (quartic && gamma != -1) stop("The quartic logarithm requires gamma = -1.")
    if (quartic) type <- solver <- "QEL"
    else if (gamma == -1) solver <- "EL"
    else if (gamma == 1) solver <- "EuL"
    else if (gamma == 0) solver <- "ET"
    else if (gamma == -0.5) solver <- "HD"
  } else gamma <- switch(type, EuL = 1, ET = 0, HD = -0.5, -1)
  list(type = type, solver = solver, gamma = gamma)
}

elDimension <- function(solver, d) {
  if (solver == "EL") return(if (d == 1L) "EL0" else "EL1")
  if (solver == "EL0" && d > 1L) stop("Only one-dimensional vectors or matrices are supported.")
  solver
}

gelOptions <- function(type, chull.fail, scale, gamma, eel.control = list(), quartic = FALSE, force = FALSE) {
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be TRUE or FALSE.")
  if (!is.logical(force) || length(force) != 1L || is.na(force)) stop("force must be TRUE or FALSE.")
  extrapolate <- chull.fail %in% c("taylor", "wald")
  extended <- chull.fail == "extended"
  estimator <- gelEstimator(type, gamma, quartic, aliases = extrapolate || extended || isTRUE(quartic))
  if (estimator$solver == "EuL" && chull.fail != "none")
    stop("Convex-hull adjustments are unavailable for Euclidean likelihood.", call. = FALSE)
  if (extended && estimator$solver == "QEL")
    stop("Similarity mapping is unavailable for quartic empirical likelihood (QEL).", call. = FALSE)
  c(estimator, list(chull.fail = chull.fail, scale = scale, extrapolate = extrapolate,
                    eel.control = if (extended) eelControls(eel.control), force = force))
}
