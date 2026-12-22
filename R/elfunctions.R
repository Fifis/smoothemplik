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
#' @param newton.control Newton settings described in [EL1()]. These are used
#'   for the bounded fit, except that an explicit `verbose` entry takes
#'   precedence over `verbose` in either fit.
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
#' the convex hull of `z`. If a violation is happening, consider using
#' `log.control = list(order = 4)` or switching to Euclidean likelihood via [EuL()].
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
#' EL0(1:9)
#' EL0(1:9, log.control = list(order = 2))  # Warning + huge lambda
#' EL0(1:9, log.control = list(order = 4))  # Warning + huge lambda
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
  if (!is.null(dim(z))) z <- drop(z)
  # GEL has already checked the retained rows and supplied the scalar target.
  if (!identical(weight.control, gelPreparedCounts)) {
    if (any(!is.finite(z))) stop("Non-finite observations (NA, NaN, Inf) are not welcome.")
    if (is.null(mu)) mu <- 0
  }
  n <- length(z)

  if (is.null(shift)) shift <- rep(0, n)
  if (length(shift) == 1L) shift <- rep(shift, n)
  if (length(shift) != n) stop("The length of shift must equal the number of observations.")

  # An explicit newton.control$verbose takes precedence over verbose, as in every estimator.
  if (is.list(newton.control) && "verbose" %in% names(newton.control)) verbose <- newton.control$verbose
  wghts <- gelSolverWeights(ct, n, verbose, weight.control)
  ct <- wghts$ct
  nonz <- wghts$nonz

  if (!is.null(lower) || !is.null(upper)) {
    # Bounded EL needs both the scalar moment multiplier and an intercept.
    # Retain EL0's target-coordinate derivatives and original vector names.
    ordinary <- all(is.finite(shift[nonz]) & shift[nonz] == 0) &&
      (is.null(log.control$order) || !is.finite(log.control$order) || log.control$order == 0)
    start <- if (is.null(lambda.init)) 0 else lambda.init
    if (length(start) != 1L) stop("The length of lambda.init must be the same as the dimension of z.")
    if (!is.finite(start)) stop("Non-finite starting lambdas are not allowed.")
    control <- newtonControls(newtonFitArguments(newton.control, verbose)$newton.control)
    fit <- gelNativeFit(as.matrix(z), mu, ct[nonz], nonz, lower, upper, start, return.weights, deriv, control,
                         scalar = TRUE, ordinary = ordinary)
    if (!is.null(fit)) return(fit)
  }
  # Brent's method brackets the multiplier and needs no starting value.
  if (!is.null(lambda.init))
    warning("lambda.init is ignored: without ratio bounds, EL0 finds lambda by Brent's method within a bracket.", call. = FALSE)

  if (return.weights) {
    wts <- numeric(n)
    names(wts) <- names(z)
  } else {
    wts <- NULL
  }

  # Not all observations contribute meaningfully to the likelihood; tiny weights push lambda to the boundary
  n.final <- length(nonz)
  if (n.final < n) {
    z <- z[nonz]
    ct <- ct[nonz]
    shift <- shift[nonz]
  }

  # The denominator for EL with counts is the sum of total counts, and with re-normalisation, it is the number of observations
  n.denom <- sum(ct)

  # Enforcing the moment condition
  z <- z - mu

  z1 <- min(z)
  zn <- max(z)

  # The default output is for the worst case when the spanning condition is not met
  # It is overwritten if optimisation succeeds
  lam <- Inf
  logelr <- -Inf
  iter <- NA
  int <- c(-Inf, Inf)
  estim.prec <- NA
  f.root <- NA
  exitcode <- 5L

  spanning <- z1 <= 0 && zn >= 0

  # If logarithm Taylor expansion is requested, prepare good defaults
  log.control0 <- list(order = NULL, lower = NULL, upper = NULL)
  log.control <- utils::modifyList(log.control0, log.control, keep.null = TRUE)

  if (is.null(log.control$order) || !is.finite(log.control$order) || log.control$order == 0) log.control$order <- NA
  if (is.finite(log.control$order)) {
    if (floor(log.control$order/2) != log.control$order/2) stop("EL0: the extrapolation order must be an positive even number, typically 2 or 4.")
    if (is.null(log.control$lower)) log.control$lower <- stats::median(ct) / n.denom
    if (is.null(log.control$upper)) log.control$upper <- Inf
  }

  if (n.final < 2) { # Codes > 5
    exitcode <- 6L
  } else if (z1 == 0 && zn == 0) { # All observations equal mu: the sample is degenerate (code 8)
    exitcode <- 8L
  } else if ((z1 == 0 || zn == 0) && !(is.finite(log.control$order) && isTRUE(is.finite(log.control$upper)))) {
    # A finite value on the boundary needs a two-sided expansion; log(1 + lambda*z) diverges otherwise
    # mu is on the boundary -- special case (still in the book)
    logelr <- -Inf
    lam <- iter <- estim.prec <- f.root <- 0
    int <- c(0, 0)
    exitcode <- 7L
  } else if ((!spanning) && is.na(log.control$order)) {
    # No Taylor extrapolation, no feasible solution
    # Do nothing, this is the default case
  } else {  # The main 'good' loop: EL may proceed because the spanning condition holds
    # Search bracket for lambda
    posz <- z > 0
    negz <- z < 0
    min.lam <- if (any(posz)) max((ct[posz] / n.denom - 1 - shift[posz]) / z[posz]) else -Inf
    max.lam <- if (any(negz)) min((ct[negz] / n.denom - 1 - shift[negz]) / z[negz]) else Inf
    if (!is.finite(min.lam)) min.lam <- -max.lam
    if (!is.finite(max.lam)) max.lam <- -min.lam
    int <- c(min.lam, max.lam)
    int <- int + abs(int) * c(2, -2) * .Machine$double.eps # To avoid bad rounding
    ur.ctrl <- list(tol = 1e-16, maxiter = 100, trace = 0)

    # Empirical log-likelihood and its analytical derivative
    llik  <- function(lambda) -sum(ct *     logTaylor(1 + z*lambda + shift, der = 0, order = log.control$order, lower = log.control$lower, upper = log.control$upper))
    dllik <- function(lambda)  sum(ct * z * logTaylor(1 + z*lambda + shift, der = 1, order = log.control$order, lower = log.control$lower, upper = log.control$upper))
    # Simpler: # dllik <- function(lambda) sum(ct * z * dlog(1 + z * lambda + shift, d = 1))

    # xseq <- seq(-0.1, 1, length.out = 301)
    # plot(xseq, logTaylor(xseq, order = 6, lower = 0.2)); abline(v = 0, lty = 3)

    # xs <- seq(int[1], int[2], length.out = 51)
    # ys <- sapply(xs,  llik)
    # dys <- sapply(xs, dllik)
    # plot(xs, ys)
    # plot(xs, dys)

    # Wishing the strictest convergence in the uniroot-like control
    if (z1 < 0 && zn > 0) {
      # Search with strict boundaries
      lam.list <- tryCatch(brentZero(dllik, interval = int, tol = .Machine$double.eps, extendInt = "no", maxiter = 100, trace = verbose*2),
                           error = function(e) return(NULL))
    } else {
      # Search with flexible boundaries
      lam.list <- tryCatch(brentZero(dllik, interval = int, tol = .Machine$double.eps, extendInt = "yes", maxiter = 100, trace = verbose*2),
                           error = function(e) return(NULL))
      # If a lambda was not found in enough iterations, keep the wrong solution; the error code should be informative
    }

    # There can be only one kind of warning: maximum iterations reached
    if (!is.null(lam.list)) { # Some result with or without a warning as the second element of the list
      # Preparation for Owen's Taylor strategy
      lam <- lam.list$root
      # Normalise implied weights unconditionally
      wvec <- ct / n.denom * logTaylor(1 + z*lam + shift, der = 1, order = log.control$order, lower = log.control$lower, upper = log.control$upper)
      if (return.weights) wts[nonz] <- wvec
      # Near the weighted mean the score is of order N s^2, while rounding 1 + s costs eps in every
      # term. On the exact branch of the logarithm, log1p of the deviation keeps the relative error near eps.
      deviation <- z*lam + shift
      terms <- logTaylor(1 + deviation, der = 0, order = log.control$order, lower = log.control$lower, upper = log.control$upper)
      exact <- if (is.na(log.control$order)) TRUE else
        1 + deviation >= rep_len(log.control$lower, length(deviation)) & 1 + deviation <= rep_len(log.control$upper, length(deviation))
      terms[exact] <- log1p(deviation[exact])
      logelr <- -sum(ct * terms)
      # Empirical fix for nonsensical probabilities
      # This should not happen unless the spanning condition fails and the Taylor expansion is very inaccurate
      if (any(wvec < 0) && logelr > 0) logelr <- -logelr

      # brentZero returns the number of iterations times -1 in case it exceeds the maximum number allowed
      estim.prec <- lam.list$estim.prec
      f.root <- lam.list$f.root
      iter <- lam.list$iter
      exitcode <- 0L

      if (abs(f.root) > sqrt(.Machine$double.eps)) exitcode <- 1L
      # Relative tolerance check for boundary closeness
      int.len <- max.lam - min.lam
      if (min(abs(lam - max.lam), abs(lam - min.lam)) < boundary.tolerance * int.len)
        exitcode <- exitcode + 2L
      # A converged solution reports where mu lies and whether the approximation was needed.
      # The FOC implies sum(wvec * (1 + shift)) = 1 wherever the exact logarithm is used.
      if (exitcode == 0L) {
        if (!spanning) {
          exitcode <- 10L
        } else if (z1 == 0 || zn == 0) {
          exitcode <- 9L
        } else if (abs(sum(wvec * (1 + shift)) - 1) > 1e-6 || any(wvec < 0)) {
          exitcode <- 11L
        }
      }
      if (any(!is.finite(wvec))) exitcode <- 12L
    } else { # The original bad output stays intact, only the exit code updates
      exitcode <- 4L
    }
  }


  msg <- c("FOC not met: |d/dlambda(EL)| > sqrt(Mach.eps)!", # 1
           "Lambda is very close to the boundary! (May happen with extremely small weights.)", # 2
           "Lambda is very close to the boundary and FOC not met: |d/dlambda(EL)| > sqrt(Mach.eps)!", # 3
           "Root finder returned an error!", # 4
           "mu is not strictly in the convex hull of z, and no Taylor expansion is used.", # 5
           "At least two points are needed for meaningful EL computations.", # 6
           "mu lies exactly on the boundary of the convex hull, log ELR(mu) := -Inf.", # 7
           "Observations with substantial counts are identical and equal to mu (degenerate sample).", # 8
           "mu lies exactly on the convex hull boundary, approximation used to obtain ELR(mu) > 0.", # 9
           "mu lies outside the convex hull, approximation used to obtain ELR(mu) > 0.", # 10
           "mu is strictly in the convex hull of z, sum(weights) != 1 and/or weights < 0.",  # 11
           "Lambda search succeeded but some probabilities are not finite (division by zero?)") # 12
  msg <- if (exitcode > 0L) msg[exitcode] else "successful convergence within the first-order-condition tolerance"
  if (verbose && exitcode > 0L) warning(msg)

  # Computing analytical derivatives
  if (deriv) {
    deriv <- c(NA_real_, NA_real_)

    if (is.finite(lam) && is.finite(logelr)) {
      u <- 1 + z*lam + shift
      dl1 <- logTaylor(u, der = 1, order = log.control$order, lower = log.control$lower, upper = log.control$upper)
      dl2 <- logTaylor(u, der = 2, order = log.control$order, lower = log.control$lower, upper = log.control$upper)
      wd2 <- -ct * dl2

      S0 <- sum(ct * dl1)
      S1 <- sum(wd2)
      T1 <- sum(z * wd2)
      T2 <- sum(z^2 * wd2)

      if (is.finite(T2) && T2 > 0) {
        fp <- S0 * lam
        fpp <- lam^2*S1 - (S0 - lam*T1)^2/T2
        deriv <- c(fp, fpp)
      }
    }
  } else {
    deriv <- NULL
  }

  return(list(logelr = logelr, lam = lam, wts = wts, iter = iter,
              bracket = int, estim.prec = estim.prec, f.root = f.root, deriv = deriv,
              exitcode = exitcode, message = msg))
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
#'   - `gradtol` is the gradient-norm tolerance (default `0`).
#'   - `steptol` is the relative step tolerance (default `0`).
#'   - `ftol` is the relative objective-change tolerance (default `0`).
#'   - `stallmax` is the number of consecutive iterations below both relative tolerances (default `5L`).
#'
#'   With the zero defaults, the search runs until rounding error stops it. It ends once the
#'   gradient is no larger than machine epsilon times the size of the terms summed into it.
#'   It also ends when the predicted decrease falls below the rounding error of the objective and a
#'   full Newton step fails to halve the gradient, or when no step length gives a measurable decrease.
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
#' - `deriv` Length-2 vector: directional first and second derivatives along the ray toward mu (if `deriv = TRUE`)
#' - `exitcode` Integer termination code. Zero indicates success, 1 indicates an
#'   exhausted iteration budget, and 3 indicates an unverified numerical solution.
#'   Code 5 indicates a certified separating plane, so no strictly positive weights exist. A shifted
#'   or Taylor-extended logarithm with the default `upper = Inf` then has a dual unbounded below,
#'   and `logelr` is `-Inf`.
#'   Code 6 indicates that the target has no finite EL fit under the ratio bounds.
#' - `iter` Number of iterations taken.
#' - `ndec` Newton decrement (see Boyd & Vandenberghe).
#' - `gradnorm` Norm of the gradient of log empirical likelihood.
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
  crFit(z, mu, ct, -1, lambda.init, return.weights, deriv, weight.control, newtonControls(newton.control), lower, upper,
        shift = shift, log.control = log.control)
}

# Prepare the native view of the retained observations once for every member of
# the Cressie--Read family. Explicitly vacuous limits must preserve Brent's scalar
# fit and the signed Euclidean and quartic fits.
gelNativeFit <- function(z, mu, counts, nonz, lower, upper, lambda.init, return.weights, deriv, newton,
                         gamma = -1, quartic = FALSE, vt = NULL, scalar = FALSE, ordinary = TRUE,
                         shift = 0, log.control = NULL) {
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
    if (bounded) {
      if (!ordinary) stop("Ratio bounds require the ordinary, unshifted EL logarithm.")
      if (euclidean) {
        counts <- counts[keep]
        vt <- vt[keep]
        nonz <- rows
      }
    } else {
      lower <- upper <- NULL
    }
  }
  if (scalar && !bounded) return(NULL)
  active <- z[nonz, , drop = FALSE]
  order <- log.control$order
  if (is.null(order)) order <- NA_integer_

  # Coordinate checks can settle a reduced-dual fit before Newton. The joint
  # solver has its own feasibility test, which also accounts for the bounds.
  if (!bounded && !quartic && !euclidean && is.na(order) && shift == 0 && all(is.finite(lambda.init))) {
    box <- momentBoxStatus(active, mu, counts)
    if (box == "exterior" || (box == "face" && gamma < 0 && gamma != -1))
      return(momentBoxFailure(n, ncol(z), rownames(z), return.weights, deriv, newton$verbose, face = box == "face"))
  }
  ret <- CRCPP(z = active, mu = mu, ct = counts, lambda_init = lambda.init, return_weights = return.weights, newton_control = newton,
               gamma = gamma, deriv = deriv, quartic = quartic, scalar = scalar, vt = vt, ratio_lower = lower, ratio_upper = upper,
               shift = shift, order = order, log_lower = log.control$lower[nonz], log_upper = log.control$upper[nonz], total_count = total)
  if (return.weights && !is.null(ret$wts)) {
    wts <- numeric(n)
    names(wts) <- rownames(z)
    wts[nonz] <- ret$wts
    ret$wts <- wts
  }
  if (euclidean) attr(ret, "total.count") <- total
  # The scalar and Euclidean interfaces present a root residual and a message.
  if (bounded && (scalar || euclidean)) {
    ret$bracket <- c(-Inf, Inf)
    ret$message <- switch(as.character(ret$exitcode), "0" = "Successful bounded GEL fit.",
                          "1" = "Bounded GEL exhausted the iteration budget.",
                          "6" = "The target has no finite fit under the ratio bounds.",
                          "Could not verify the mass, moments, and ratio bounds.")
    ret[c("gradnorm", "ndec")] <- NULL
    if (scalar) ret$estim.prec <- NA_real_ else ret$deriv <- NULL
  }
  ret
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
#' The analytical solution requires the variance-weighted covariance matrix
#' to be non-singular. Observations with zero count weights but positive
#' variance weights may receive non-zero implied weights.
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
#' @return A list with the same structure as that in [EL1()]. The
#'   `"total.count"` attribute gives the processed count on the variance support.
#'   Exit code 3 indicates that the fitted signed weights failed the
#'   normalisation or scaled moment check, or that the score was non-finite.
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


fitEuclidean <- function(z, mu, ct, vt, nonz, return.weights, verbose, lower = NULL, upper = NULL, newton.control = list()) {
  control <- if (is.null(lower) && is.null(upper)) list(verbose = verbose) else
    newtonControls(newtonFitArguments(newton.control, verbose)$newton.control)
  gelNativeFit(z, mu, ct, nonz, lower, upper, numeric(ncol(z)), return.weights, FALSE, control, gamma = 1, vt = vt)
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
  crFit(z, mu, ct, 0, lambda.init, return.weights, deriv, weight.control, newtonControls(newton.control), lower, upper)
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
#' after each non-zero centred column has been divided by its largest absolute value.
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
#' order if requested, or `NULL`. It also includes `exitcode`,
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
  crFit(z, mu, ct, -0.5, lambda.init, return.weights, deriv, weight.control, newtonControls(newton.control), lower, upper)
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
  crFit(z, mu, ct, -1, lambda.init, return.weights, deriv, weight.control, newtonControls(newton.control), lower, upper,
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
  data <- gelData(z, mu, match.arg(type))
  control <- eelControls(list(order = order, expansion = expansion, bartlett = bartlett, fixed.factor = fixed.factor))
  weights <- gelSolverWeights(ct, nrow(data$z), verbose, weight.control)
  backend <- if (data$type == "EL0") EL0 else EL1
  settings <- newtonFitArguments(newton.control, verbose, uses.newton = data$type == "EL1")
  evaluate <- function(z, mu, ct, deriv) {
    do.call(backend, c(list(z = z, mu = mu, ct = ct, weight.control = gelPreparedCounts,
                           return.weights = TRUE, deriv = deriv), settings))
  }
  fit <- eelFit(data$z, data$mu, weights$ct, evaluate, control, return.weights, deriv, verbose,
                positive.weights = TRUE, scalar.deriv = data$type == "EL0", strict = TRUE)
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
    fit <- momentBoxFailure(nrow(z), ncol(z), rownames(z), return.weights, deriv, FALSE)
    fit$exitcode <- 4L
    fit$message <- message
    fit$preimage <- rep(NA_real_, ncol(z))
    fit$expansion <- NA_real_
    if (verbose) warning(message, call. = FALSE)
    fit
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
      bartlett <- bartlettFactor(centred, weights = counts, centre = FALSE, bias.adj = total > 4)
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
#' the argument of its logarithm. Below a cutoff, `log.control` can continue
#' the logarithm by a Taylor polynomial, which keeps the dual finite outside the
#' convex hull; the quartic continuation is also self-concordant
#' \insertCite{owen2013self}{smoothemplik}.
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
#' # Particular cases of empirical likelihood with all the arguments of EL1()
#' CR(z, mu = c(5, 1), gamma = -1, log.control = list(order = 4))$logelr
#' CR(z, mu = c(5, 1), gamma = -1, quartic = TRUE)$logelr  # Finite outside the hull
#' @export
CR <- function(z, mu = NULL, ct = NULL, gamma = -1, return.weights = FALSE, newton.control = list(), ...,
               verbose = FALSE, shift = NULL, lambda.init = NULL, deriv = FALSE, weight.control = list(), log.control = list(),
               lower = NULL, upper = NULL, quartic = FALSE) {
  gamma <- validateCRGamma(gamma)
  args <- gelArguments(list(...))
  if (!is.logical(quartic) || length(quartic) != 1L || is.na(quartic)) stop("quartic must be TRUE or FALSE.")
  if (quartic && gamma != -1) stop("The quartic logarithm requires gamma = -1.")
  bounded <- !is.null(lower) || !is.null(upper)

  # Empirical likelihood chooses Brent's scalar solver or EL1, as EL() does.
  if (gamma == -1 && !quartic) {
    fit.args <- list(z = z, mu = mu, ct = ct, shift = shift, return.weights = return.weights, deriv = deriv,
                     verbose = verbose, weight.control = weight.control, log.control = log.control,
                     newton.control = newton.control)
    if (bounded) fit.args <- c(fit.args, list(lower = lower, upper = upper))
    # Brent's scalar solver warns that it ignores a starting multiplier.
    if (!is.null(lambda.init)) fit.args$lambda.init <- lambda.init
    return(do.call(EL, c(fit.args, args)))
  }

  # Euclidean likelihood has a closed form, so it needs no Newton settings unless bounded.
  if (gamma == 1) {
    unknown <- names(args)[names(args) != "vt"]
    if (length(unknown)) stop("Unused CR arguments: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    if (!is.null(lambda.init) || !isFALSE(deriv) || length(log.control))
      stop("Euclidean likelihood (gamma = 1) does not use lambda.init, deriv, or log.control.", call. = FALSE)
    vt <- if ("vt" %in% names(args)) args[["vt"]] else ct
    # Unless bounded, the closed form rejects Newton settings other than verbose.
    if (!bounded) newtonFitArguments(newton.control, verbose, uses.newton = FALSE)
    return(EuL(z, mu = mu, ct = ct, vt = vt, shift = shift, return.weights = return.weights, verbose = verbose,
               weight.control = weight.control, lower = lower, upper = upper, newton.control = newton.control))
  }

  # Quartic EL, ET, HD, and the other powers share one Newton-based fit.
  if (length(args)) stop("Unused CR arguments: ", paste(names(args), collapse = ", "), ".", call. = FALSE)
  if (length(log.control)) stop("log.control requires gamma = -1 and quartic = FALSE.", call. = FALSE)
  if (!quartic && !is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
    stop("Non-zero shift requires gamma = -1.", call. = FALSE)
  newton <- newtonFitArguments(newton.control, verbose)$newton.control
  crFit(z, mu, ct, gamma, lambda.init, return.weights, deriv, weight.control, newtonControls(newton), lower, upper,
        shift = if (quartic) shift, quartic = quartic)
}

# Prepare and fit the members of the Cressie--Read family that use the damped
# Newton solver: EL1 and QEL at gamma = -1, ET at 0, HD at -0.5, and the other
# powers. All share one preparation; only ordinary EL takes a shift and log.control.
# Preserve the active rows and count scale throughout.
crFit <- function(z, mu, ct, gamma, lambda.init, return.weights, deriv, weight.control, newton, lower, upper,
                  shift = NULL, log.control = NULL, quartic = FALSE) {
  # Coercible matrices include logical indicator moments.
  if (is.null(dim(z)) || is.data.frame(z)) z <- as.matrix(z)
  if (!is.numeric(z) && !is.logical(z)) stop("z must be a numeric vector or matrix.")
  n <- nrow(z)
  d <- ncol(z)
  if (n == 0L || d == 0L) stop("z must not be empty.")
  # GEL has already checked the retained rows and supplied the target.
  if (!identical(weight.control, gelPreparedCounts)) {
    if (length(mu) == 0) mu <- rep(0, d)
    if (length(mu) != d) stop("The length of mu must be the same as the dimension of z.")
    if (any(!is.finite(mu))) stop("Non-finite values of mu are not allowed.")
  }
  if (length(lambda.init) == 0) lambda.init <- rep(0, d)
  if (length(lambda.init) != d) stop("The length of lambda.init must be the same as the dimension of z.")
  if (any(!is.finite(lambda.init))) stop("Non-finite starting lambdas are not allowed.")

  if (gamma == -1 && !quartic) {
    if (is.null(shift)) shift <- 0
    if (length(shift) != 1L || !is.finite(shift)) stop("shift must be a finite numeric scalar.")
    log.control0 <- list(order = NULL, lower = NULL, upper = NULL)
    log.control <- utils::modifyList(log.control0, log.control, keep.null = TRUE)
    if (is.null(log.control$order) || is.na(log.control$order) || log.control$order == 0) log.control$order <- NA_integer_
    if (is.null(log.control$lower)) log.control$lower <- rep(1/n, n)
    if (is.null(log.control$upper)) log.control$upper <- rep(Inf, n)
    if (length(log.control$lower) == 1L) log.control$lower <- rep(log.control$lower, n)
    if (length(log.control$upper) == 1L) log.control$upper <- rep(log.control$upper, n)
    if (length(log.control$lower) != n) stop("The length of lower must be either 1 or n.")
    if (length(log.control$upper) != n) stop("The length of upper must be either 1 or n.")
  } else {
    # The quartic fit estimates the normalisation multiplier, which plays the role of the shift.
    if (!is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
      stop("Non-zero shift is implemented only for ordinary EL.")
    shift <- 0
  }
  weights <- gelSolverWeights(ct, n, newton$verbose, weight.control)
  nonz <- weights$nonz
  if (length(nonz) == 0) stop("Processed weights ct must have at least one weight.")
  gelNativeFit(z, mu, weights$ct[nonz], nonz, lower, upper, lambda.init, return.weights, deriv, newton,
               gamma = gamma, quartic = quartic, shift = shift, log.control = log.control)
}


newtonControls <- function(control) {
  defaults <- list(thresh = 1e-30, itermax = 100L, verbose = FALSE, alpha = 0.3, beta = 0.8, backeps = 0,
                   gradtol = 0, steptol = 0, ftol = 0, stallmax = 5L)
  keys <- names(control)
  if (!is.list(control) || (length(control) && (is.null(keys) || anyNA(keys) || any(keys == "") || anyDuplicated(keys))))
    stop("newton.control must be a named list with unique names.", call. = FALSE)
  # The names are unique, so this equals setdiff() at a fraction of its cost in every fit.
  unknown <- keys[!keys %in% names(defaults)]
  if (length(unknown)) stop("Unknown newton.control entries: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  defaults[keys] <- control

  # Translate the R control names at the existing C++ boundary.
  names(defaults)[match(c("gradtol", "steptol", "ftol"), names(defaults))] <- c("grad_tol", "step_tol", "f_tol")
  defaults
}


newtonFitArguments <- function(control, verbose = FALSE, uses.newton = TRUE) {
  if (uses.newton) {
    # Wrapper verbosity supplies a default for the solver's diagnostics and trace.
    if (is.list(control) && !"verbose" %in% names(control)) control["verbose"] <- list(verbose)
    return(list(newton.control = control))
  }
  if (is.list(control) && !length(control)) return(list(verbose = verbose))
  if (is.list(control) && identical(names(control), "verbose")) return(control)
  stop("The selected solver accepts only verbose in newton.control.", call. = FALSE)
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
#' @return The selected solver's result, with its name in the `"method"` attribute.
#' @seealso [GEL()], [EL0()], [EL1()]
#' @examples
#' EL(-4:5, mu = 0)
#' EL(-4:5, mu = 0, type = "EL1")
#' @export
EL <- function(z, ct = NULL, mu = NULL, shift = NULL,
               type = c("EL", "EL1", "EL0"), return.weights = FALSE, verbose = FALSE, ..., newton.control = list(),
               lower = NULL, upper = NULL) {
  type <- match.arg(type)
  bounded <- !is.null(lower) || !is.null(upper)
  if (type == "EL") type <- if (NCOL(z) == 1L) "EL0" else "EL1"
  backend <- if (type == "EL0") EL0 else EL1
  settings <- newtonFitArguments(newton.control, verbose, uses.newton = type == "EL1" || bounded)
  if (bounded) settings <- c(settings, list(lower = lower, upper = upper))
  res <- do.call(backend, c(list(z = z, ct = ct, mu = mu, shift = shift, return.weights = return.weights), settings, list(...)))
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
#' @param scale Logical. Improve numerical stability and Hessian condition number by
#'   dividing each centred moment by the 95th percentile of
#'   its absolute values among the retained original observations. If that
#'   percentile is zero, use the smallest non-zero absolute value, or one for
#'   an identically zero column. Use `FALSE` to bypass this scaling.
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
#' Moment scaling uses unweighted quantiles on the retained observations.
#' Euclidean likelihood uses the variance-weight support. Pseudo-points are
#' constructed in the original coordinates and use the same scales as the data.
#' Columns use a divisor of one if scaling would overflow or round non-zero
#' retained values to zero.
#' Multipliers, derivatives, diagnostics, and splice limits use the original
#' units at the interface. Optimiser tolerances apply in the solver's coordinates.
#' @return The selected estimator's result, with its name in the `"method"`
#'   attribute and any pseudo-observations in the `"point1"` and
#'   `"point2"` attributes. Returned probabilities include the added rows.
#'   The `"total.count"` attribute records the processed count used to
#'   scale the score. With Taylor or Wald extrapolation, the result gives
#'   the continued score in `logelr`; fitted probabilities, multipliers,
#'   and optimiser diagnostics are unavailable for this mode.
#'   With `"extended"`, `preimage` gives the fitted mean in the original
#'   coordinates and `expansion` gives the applied factor. Returned weights
#'   and multipliers correspond to the inverse image. A failed composite
#'   inversion returns `logelr = -Inf` and `exitcode = 4L`.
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
                newton.control = list(), eel.control = list(), lower = NULL, upper = NULL) {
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
  # The quartic power case is QEL, whose own paths handle the convex-hull options.
  if (type == "CR" && isTRUE(args$quartic)) {
    if (validateCRGamma(gamma, TRUE) != -1) stop("The quartic logarithm requires gamma = -1.", call. = FALSE)
    type <- "QEL"
    args[c("gamma", "quartic")] <- NULL
  }
  options <- gelOptions(type, chull.fail, scale, gamma, eel.control)
  if (type == "CR") args$gamma <- NULL
  gelFit(z, ct, mu, options, args, shift, return.weights, verbose, weight.control, exgel.control, newton.control = newton.control)
}


gelFit <- function(z, ct, mu, options, args = list(), shift = NULL, return.weights = FALSE, verbose = FALSE,
                   weight.control = list(), exgel.control = list(), checked.data = FALSE, newton.control = list()) {
  # An explicit newton.control$verbose takes precedence over verbose, as in every estimator.
  if (is.list(newton.control) && "verbose" %in% names(newton.control)) verbose <- newton.control$verbose
  type <- options$type
  chull.fail <- options$chull.fail
  scale <- options$scale
  gamma <- options$gamma
  euclidean <- options$euclidean
  extrapolate <- options$extrapolate
  extended <- !is.null(options$eel.control)
  bounded <- !is.null(args[["lower"]]) || !is.null(args[["upper"]])

  # EuL prepares the data, count weights, and variance weights together so
  # the counts are processed on the variance support.
  points <- NULL
  total <- NULL
  if (!euclidean) {
    if (!checked.data) {
      data <- gelData(z, mu, type)
      z <- data$z
      mu <- data$mu
      type <- data$type
    }
    n <- nrow(z)

    renormalise <- weight.control$renormalise
    prepare <- weight.control
    prepare$renormalise <- FALSE
    if (chull.fail != "none") prepare$allow.negative <- FALSE
    weights <- gelSolverWeights(ct, n, verbose, prepare)
    ct <- weights$ct
    observed <- z[weights$nonz, , drop = FALSE]
    if (!checked.data && any(!is.finite(observed))) stop("Non-finite observations (NA, NaN, Inf) are not welcome.")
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

      if (!is.null(points)) {
        if (any(!is.finite(points))) stop("Non-finite pseudo-observations (NA, NaN, Inf) are not welcome.")
        if (scale) centred <- rbind(centred, sweep(unname(points), 2L, mu, "-"))
        z <- rbind(z, unname(points))
        ct <- c(ct, rep(new.weight, nrow(points)))
      }
    }

    # Apply count scaling after augmentation and pass the prepared counts on.
    total <- sum(ct)
    if (!is.finite(total) || total <= 0) stop("The total processed weight must be finite and positive.")
    if (!is.null(renormalise) && renormalise) {
      ct <- ct / total
      total <- sum(ct)
    }
    weight.control <- gelPreparedCounts
  }

  # The map is anchored at the minimum of the unshifted criterion.
  if (extended && !is.null(shift) && (any(!is.finite(shift)) || any(shift != 0)))
    stop("Non-zero shift is unavailable with the similarity mapping.", call. = FALSE)
  # A zero shift is equivalent to leaving it out for the solvers without a shift.
  if (!is.null(shift)) {
    has.shift <- type %in% c("EL0", "EL1", "EuL", "QEL") || (type == "CR" && gamma %in% c(-1, 1))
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
    if (!bounded) verbose <- newtonFitArguments(newton.control, verbose, uses.newton = FALSE)$verbose
    eul <- do.call(euclideanData, c(list(z = z, mu = mu, ct = ct, verbose = verbose, weight.control = weight.control,
                                        checked.data = checked.data), args))
    z <- eul$z
    n <- nrow(z)
    mu <- eul$mu
    if (scale) centred <- sweep(z[eul$nonz, , drop = FALSE], 2L, mu, "-")
  }
  if (scale) {
    # Choose the scales from the original observations and apply them to all
    # retained moments. Rebase numeric univariate limits at the scaled target.
    active <- if (euclidean) eul$nonz else which(ct != 0)
    if (nrow(centred) != length(active)) {
      # Count normalisation can round the smallest retained counts to zero.
      previously.active <- c(weights$nonz, n + seq_len(nrow(z) - n))
      centred <- centred[match(active, previously.active), , drop = FALSE]
    }
    original <- active <= n
    scales <- vapply(seq_len(ncol(centred)), function(j) {
      magnitude <- abs(centred[, j])
      if (any(!is.finite(magnitude))) stop("Non-finite centred observations (NA, NaN, Inf) are not welcome.")
      original.magnitude <- magnitude[original]
      divisor <- stats::quantile(original.magnitude, probs = 0.95, names = FALSE)
      if (divisor == 0) {
        positive <- original.magnitude[original.magnitude > 0]
        if (!length(positive)) return(1)
        divisor <- min(positive)
      }
      # Preserve the retained support when a divisor is outside the safe range.
      if (!is.finite(max(magnitude) / divisor) || min(magnitude[magnitude > 0]) / divisor == 0) return(1)
      divisor
    }, numeric(1L))
    initial <- args[["lambda.init"]]
    if (length(initial) == length(scales) && is.numeric(initial)) {
      if (all(is.finite(initial))) scales[!is.finite(initial * scales)] <- 1
      args$lambda.init <- initial * scales
    }
    if (extrapolate && length(scales) == 1L && is.list(exgel.control) && is.numeric(exgel.control$xlim))
      exgel.control$xlim <- (exgel.control$xlim - mu) / scales
    if (extended) original.mu <- mu
    z[active, ] <- sweep(centred, 2L, scales, "/")
    mu <- numeric(ncol(z))
  }
  if (extrapolate) {
    # Use the same prepared count scale for the exact score, splice, and Wald tail.
    backend <- if (chull.fail == "taylor") exgelTaylor else exgelWald
    el.type <- if (type %in% c("EL0", "EL1")) type else "EL"
    power <- switch(type, CR = gamma, ET = 0, HD = -0.5, -1)
    args$gamma <- NULL
    inner <- c(list(ct = ct, verbose = verbose, weight.control = weight.control, newton.control = newton.control,
                    .quartic = type == "QEL"), args)
    score <- backend(z, mu, power, el.type, exgel.control, inner, prepared = TRUE)
    # A continuation is a value of the criterion, with no associated fitted probabilities.
    res <- list(logelr = as.numeric(score), wts = NULL, lam = rep(NA_real_, ncol(z)),
                gradnorm = NA_real_, exitcode = NA_integer_)
  } else {
    restore.units <- scale && any(scales != 1)
    # A multivariate norm requires the individual residuals. Use temporary
    # fitted weights to recover them, including the mass residual in QEL.
    need.weights <- restore.units && (length(scales) > 1L || type == "QEL")
    fit.weights <- if (need.weights) TRUE else return.weights
    if (euclidean) {
      res <- fitEuclidean(z, mu, eul$ct, eul$vt, eul$nonz, fit.weights, verbose, eul.lower, eul.upper, newton.control)
    } else {
      backend <- switch(type, EL0 = EL0, EL1 = EL1, ET = ET, HD = HD, CR = CR, QEL = QEL)
      if (type == "CR") args$gamma <- gamma
      settings <- newtonFitArguments(newton.control, verbose, uses.newton = type != "EL0" || bounded)
      if (extended) {
        # The map reuses the ordinary backend at each candidate inverse image.
        el <- type %in% c("EL0", "EL1") || (type == "CR" && gamma == -1)
        log.order <- if (el) args$log.control$order
        if (isTRUE(is.finite(log.order)) && log.order != 0)
          stop("The similarity mapping requires the ordinary EL logarithm.", call. = FALSE)
        deriv <- isTRUE(args$deriv)
        args$deriv <- NULL
        scalar.deriv <- type == "EL0" || (type == "CR" && gamma == -1 && ncol(z) == 1L)
        # The map refits EL0 repeatedly; warn once that Brent's method ignores a start.
        if (scalar.deriv && !is.null(args$lambda.init)) {
          warning("lambda.init is ignored: without ratio bounds, EL0 finds lambda by Brent's method within a bracket.", call. = FALSE)
          args$lambda.init <- NULL
        }
        evaluate <- function(z, mu, ct, deriv) {
          do.call(backend, c(list(z = z, ct = ct, mu = mu, return.weights = TRUE,
                                 weight.control = weight.control, deriv = deriv), settings, args))
        }
        positive.weights <- el || type == "HD" || (type == "CR" && gamma < 0)
        res <- eelFit(z, mu, ct, evaluate, options$eel.control, fit.weights, deriv, verbose, positive.weights, scalar.deriv)
      } else {
        res <- do.call(backend, c(list(z = z, ct = ct, mu = mu, return.weights = fit.weights,
                                     weight.control = weight.control), settings, args))
      }
    }
    if (restore.units) {
      # Restore the multiplier and the scalar solver diagnostics to data units.
      counts <- if (euclidean) eul$ct else ct[active]
      el.gradient <- type == "EL1" || (type == "CR" && gamma == -1)
      quartic <- type == "QEL"
      res$lam <- res$lam / scales
      scalar <- length(scales) == 1L
      if (scalar) {
        for (field in c("bracket", "estim.prec")) {
          if (!is.null(res[[field]])) res[[field]] <- res[[field]] / scales
        }
        if (!is.null(res$f.root)) res$f.root <- res$f.root * scales
        if (!quartic && !is.null(res$gradnorm)) res$gradnorm <- res$gradnorm * scales
      }

      # Convert the gradient or moment residual before taking its norm. QEL's
      # normalisation constraint is dimensionless and uses the original mass error.
      diagnostic <- if (is.null(res$gradnorm)) res$f.root else res$gradnorm
      if ((!scalar || quartic) && !is.null(diagnostic) && is.finite(diagnostic)) {
        probabilities <- res$wts[active]
        fitted.moments <- z[active, , drop = FALSE]
        if (extended) fitted.moments <- sweep(fitted.moments, 2L, res$preimage, "-")
        residual <- crossprod(fitted.moments, probabilities) * scales
        if (is.null(res$gradnorm)) {
          res$f.root <- max(abs(residual))
        } else {
          if (el.gradient) residual <- sum(counts) * residual
          if (quartic) residual <- rbind(sum(probabilities) - 1, residual)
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


gelData <- function(z, mu, type = NULL) {
  if (is.null(dim(z)) || is.data.frame(z)) z <- as.matrix(z)
  if (!is.matrix(z) || !is.numeric(z) || is.complex(z)) stop("z must be a numeric vector or matrix.")
  if (nrow(z) == 0L || ncol(z) == 0L) stop("z must not be empty.")
  d <- ncol(z)
  if (length(mu) == 0L) mu <- rep(0, d)
  if (length(mu) != d) stop("The length of mu must be the same as the dimension of z.")
  if (!is.numeric(mu) || is.complex(mu) || any(!is.finite(mu))) stop("mu must be finite and numeric.")
  if (identical(type, "EL")) type <- if (d == 1L) "EL0" else "EL1"
  if (identical(type, "EL0") && d > 1L) stop("Only one-dimensional vectors or matrices are supported.")
  list(z = z, mu = mu, type = type)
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

gelOptions <- function(type, chull.fail, scale, gamma, eel.control = list()) {
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be TRUE or FALSE.")
  extrapolate <- chull.fail %in% c("taylor", "wald")
  extended <- chull.fail == "extended"
  gamma <- if (type == "CR") validateCRGamma(gamma, extrapolate || extended) else NULL
  euclidean <- type == "EuL" || (type == "CR" && gamma == 1)
  if (euclidean && chull.fail != "none")
    stop("Convex-hull adjustments are unavailable for Euclidean likelihood.", call. = FALSE)
  if (extended && type == "QEL")
    stop("Similarity mapping is unavailable for quartic empirical likelihood (QEL).", call. = FALSE)
  list(type = type, chull.fail = chull.fail, scale = scale, gamma = gamma, euclidean = euclidean, extrapolate = extrapolate,
       eel.control = if (extended) eelControls(eel.control))
}
