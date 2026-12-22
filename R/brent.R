#' Brent's local minimisation
#'
#' @param f A function to be minimised on an interval.
#' @param interval A length-2 vector containing the end-points of the search interval.
#' @param lower Scalar: the lower end point of the search interval. Not necessary if `interval` is provided.
#' @param upper Scalar: the upper end point of the search interval. Not necessary if `interval` is provided.
#' @param tol Small positive scalar: stopping criterion. The search stops when the
#'   distance between the current candidate and the midpoint of the bracket is smaller than
#'   the dynamic threshold `2 * (sqrt(DBL_EPSILON) * abs(x) + tol)`
#' @param maxiter Positive integer: the maximum number of iterations.
#' @param trace Integer: 0, 1, or 2. Amount of tracing information on the optimisation progress
#'   printed. `trace = 0` produces no output, `trace = 1` reports the starting
#'   and final results, and `trace = 2` provides detailed iteration-level output.
#'
#' @details
#' This is an adaptation of the implementation by John Burkardt (currently available at
#' [https://people.math.sc.edu/Burkardt/m_src/brent/brent.html](https://people.math.sc.edu/Burkardt/m_src/brent/brent.html)).
#'
#' This function is similar to `local_min` or `R_zeroin2`-style logic, but with the
#' following additions: the number of iterations is tracked, and the algorithm stops when the
#' standard Brent criterion is met or if the maximum iteration count is reached.
#' The code stores the approximate final bracket width in `estim.prec`, like in [`uniroot()`][stats::uniroot()].
#' If the minimiser is pinned to an end point, `estim.prec = NA`.
#'
#' There are no preliminary iterations, unlike [brentZero()].
#'
#' TODO: add preliminary iterations.
#'
#' @returns A list with the following elements:
#'
#' - `root` Location of the minimum.
#' - `f.root` Function value at the minimuim location.
#' - `iter` Total iteration count used.
#' - `estim.prec` Estimate of the final bracket size.
#'
#' @export
#'
#' @examples
#' f <- function (x) (x - 1/3)^2
#' brentMin(f, c(0, 1), tol = 0.0001)
#' brentMin(function(x) x^2*(x-1), lower = 0, upper = 10, trace = 1)
brentMin <- function(f, interval, lower = NA_real_, upper = NA_real_, tol = 1e-8,
                     maxiter = 200L, trace = 0L) {
  if (missing(interval)) interval <- c(lower, upper)
  brentMinCPP(f = f, interval = interval, lower = lower, upper = upper,
              tol = tol, maxiter = maxiter, trace = trace)
}

#' Brent's local root search with extended capabilities
#'
#' @param f The function for which the root is sought.
#' @param interval A length-2 vector containing the end-points of the search interval
#' @param lower Scalar: the lower end point of the search interval. Not necessary if `interval` is provided.
#' @param upper Scalar: the upper end point of the search interval. Not necessary if `interval` is provided.
#' @param f_lower Scalar. The value of `f(lower)`, if already known.
#' @param f_upper Scalar. The value of `f(upper)`, if already known.
#' @param extendInt Character. Controls interval extension. The first four modes are those of
#'   [`uniroot()`][stats::uniroot()]; `"right"` and `"left"` are additions that extend one end only.
#'
#' - `"no"` Do not extend the interval (default).
#' - `"yes"` Extend both ends until a sign change is found.
#' - `"upX"` Assume that `f` is increasing: move the lower end down while `f(lower) > 0` and the upper end up
#'   while `f(upper) < 0`.
#' - `"downX"` Assume that `f` is decreasing: move the lower end down while `f(lower) < 0` and the upper end up
#'   while `f(upper) > 0`.
#' - `"right"` (alias `"upper"`) Extend the upper (right) end only, until a sign change is found.
#' - `"left"` (alias `"lower"`) Extend the lower (left) end only, until a sign change is found.
#'
#' Extension steps start at `0.01 * max(1e-4, abs(x))` and double, as in `uniroot()`. Non-finite values of
#' `f`, at a pole or beyond the edge of its domain, are a barrier rather than an error (only `NA` or `NaN` at
#' a supplied end point is an error): an end point where `f` is not finite is moved halfway towards the other
#' end until `f` is finite, and the extension resumes if the signs still agree. `"right"` and `"left"` handle
#' the barrier within the extension itself: they bisect back to the last finite point and approach the
#' barrier with halving steps, so they find a sign change lying just inside it.
#' @param tol Small positive scalar: convergence tolerance. The search stops when the bracket size is smaller than
#'   `2 * .Machine$double.eps * abs(x) + tol`, or if the function evaluates to zero at the candidate root.
#' @param maxiter Positive integer: the maximum number of iterations before stopping.
#' @param trace Integer: 0, 1, or 2. Controls the verbosity of the output.
#'   `trace = 0` produces no output, `trace = 1` reports the starting and final results,
#'   and `trace = 2` provides detailed iteration-level output.
#'
#'
#' @returns A list with the following elements:
#'
#' - `root` Location of the root.
#' - `f.root` Function value at the root.
#' - `iter` Total iteration count used.
#' - `init.it` Number of initial `extendInt` iterations if there were any; NA otherwise.
#' - `estim.prec` Estimate of the final bracket size.
#' - `exitcode` 0 for success, 1 for maximum initial iteration limit, 2 for maximum main iteration limit.
#'
#' @export
#'
#' @examples
#' f <- function (x, a) x - a
#' str(uniroot(f, c(0, 1), tol = 0.0001, a = 1/3))
#' uniroot(function(x) cos(x) - x, lower = -pi, upper = pi, tol = 1e-9)$root
#'
#' # New capabilities: extending only one end of the interval
#' f <- function(x) x^2 - 1  # The roots are -1 and 1
#' brentZero(f, c(2, 3), extendInt = "left")
#' brentZero(f, c(2, 3), extendInt = "yes")
#' brentZero(f, c(2, 3), extendInt = "upX")
#' brentZero(f, c(0, 0.5), extendInt = "downX")  # This one finds the left crossing
#'
#' # A root just inside a pole: the right end backs off the undefined values beyond x = 1
#' f <- function(x) ifelse(x < 1, 1/(1 - x) - 1e4, NaN)
#' brentZero(f, c(0, 0.5), extendInt = "right")$root  # 0.9999
#'
#' # This function is faster than the base R uniroot, and this is the primary
#' # reason why it was written in C++
#' system.time(replicate(1000, { shift <- runif(1, 0, 2*pi)
#'   uniroot(function(x) cos(x+shift) - x, lower = -pi, upper = pi)
#' }))
#' system.time(replicate(1000, { shift <- runif(1, 0, 2*pi)
#'   brentZero(function(x) cos(x+shift) - x, lower = -pi, upper = pi)
#' }))
#' # Roughly twice as fast
brentZero <-  function(f, interval, lower = NA_real_, upper = NA_real_,
                       f_lower = NULL, f_upper = NULL, extendInt = "no",
                       tol = 1e-8, maxiter = 500L, trace = 0L) {
  if (missing(interval)) interval <- c(lower, upper)
  brentZeroCPP(f = f, interval = interval, lower = lower, upper = upper,
               f_lower = f_lower, f_upper = f_upper, extendInt = extendInt,
               tol = tol, maxiter = maxiter, trace = trace)
}


