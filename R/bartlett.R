#' Bartlett correction factor for empirical likelihood with estimating equations
#'
#' Compute the Bartlett correction factor \eqn{b} for empirical likelihood based on
#' the moment conditions \eqn{E\{g(X;\theta_0)\}=0}. The function implements the rotation
#' in \insertCite{liu2010adjusted}{smoothemplik} and evaluates \eqn{b} either from raw moments (unadjusted) or from
#' the bias-reduced moment estimators recommended in their paper.
#'
#' @param x Numeric vector or matrix of estimating functions. If a matrix,
#'   rows are observations and columns are the components of \eqn{g}.
#' @param weights Non-negative observation frequency counts. Very useful in the context
#'   of CPU-saving observation multiplicities. Integer counts
#'   are equivalent to replicating the corresponding observations before
#'   computing the Bartlett correction factor. The implied sample size is
#'   `sum(weights)`.
#' @param centre Logical. If `TRUE` (default), centre each column of `x` by its
#'   sample mean before computing the correction (this corresponds to plugging in
#'   a consistent \eqn{\hat\theta} so that
#'   \eqn{n^{-1}\sum g_i(\hat\theta)\approx 0}{1/n sum_i g_i(^theta) ~ 0}).
#' @param bias.adj Logical. If `TRUE` (default), use the bias-reduced
#'   moment estimators. When \eqn{n \le 4}, the adjustment is disabled automatically.
#'
#' @returns Numeric scalar: the estimated Bartlett correction factor \eqn{b}.
#'   For multivariate inputs, the value has an attribute `"components"` equal to
#'   `c(b1, b2)` where `b = b_1 - b_2`. If `bias.adj = TRUE`, attributes
#'   `"unadjusted"` and `"unadjusted.components"` store the corresponding
#'   unadjusted estimates.
#'
#' @details
#' Let \eqn{V(\theta) = \mathrm{Var}\{g(X, \theta)\}}{V(theta) = Var(g(X, theta))},
#' and let \eqn{P}{P} be the orthogonal matrix of eigenvectors of \eqn{V(\hat\theta)}{V(^theta)}.
#' Define the rotated variables \eqn{Y_i = g_i(\hat\theta) P} (observations in rows), and write
#' \eqn{\alpha^{rs\cdots t} = E(Y^r Y^s \cdots Y^t)}{ars..t = E(Y^r Y^s ... Y^t)} with
#' \eqn{\alpha^{rr}=E(Y_r^2)}{arr = E(Y[, r]^2)}.
#'
#' The Bartlett factor (Theorem 1 of \insertCite{liu2010adjusted}{smoothemplik}) can be written compactly as
#' \deqn{
#' b = \frac{1}{q}\Bigl\{
#'   \frac{1}{2} \sum_{r,s} \frac{\alpha^{rrss}}{\alpha^{rr} \alpha^{ss}}
#'   -
#'   \frac{1}{3} \sum_{r,s,t} \frac{(\alpha^{rst})^2}{\alpha^{rr} \alpha^{ss} \alpha^{tt}}
#' \Bigr\},
#' }
#' where \eqn{q} is the dimension of \eqn{g}. The first double sum is over all
#' pairs `(r, s)`, and the triple sum is over all triples `(r, s, t)`.
#'
#' For adjusted-EL applications, the implementation also uses the equivalent
#' decomposition `b = b_1 - b_2`.
#'
#' When `bias.adj = TRUE`, all moments are replaced by the
#' bias-reduced estimators given in Eq. (10) and the table beneath it in
#' \insertCite{liu2010adjusted}{smoothemplik}. A negative bias-adjusted `b_2` (in one
#' dimension, the term with the squared third moment), which estimates a non-negative quantity
#' equal to zero for symmetric distributions, is set to zero, and the attribute
#' `"b2.truncated"` is `TRUE`. If the bias-adjusted factor (one dimension) or
#' `b_1` (several dimensions) is below its minimum 1/2 or is not finite, the unadjusted
#' estimates are used instead.
#'
#' With `bias.adj = FALSE`, non-integer weights may also be used
#' to estimate the Bartlett moment functional of a weighted distribution.
#' In particular, normalised kernel weights may be used to estimate
#' its conditional counterpart. Such an estimate does not, in general,
#' constitute a valid Bartlett correction for a weighted empirical
#' likelihood ratio statistic.
#'
#' @references
#' \insertAllCited{}
#'
#' @export
#' @examples
#' set.seed(1)
#'
#' # One-dimensional: Bartlett factor for the mean
#' x <- rchisq(50, df = 4)
#' bartlettFactor(x)  # Bias-adjusted
#' bartlettFactor(x, bias.adj=FALSE)
#'
#' # Multi-variate g(X; theta): columns are components of g
#' n <- 100
#' g <- cbind(rchisq(n, 4)-4, rchisq(n, 3)-3, rchisq(n, 6)-6, rnorm(n))
#' bartlettFactor(g)  # Bias-adjusted, centred
#' bartlettFactor(g, centre = FALSE)  # The true average was used in g
#' bartlettFactor(g, weights = rep(1:10, 10))  # Observation weights / counts
bartlettFactor <- function(x, weights = NULL, centre = TRUE, bias.adj = TRUE) {
  if (is.null(dim(x))) x <- as.matrix(x)
  q <- NCOL(x)
  if (is.null(weights)) weights <- rep(1, NROW(x))
  if (length(weights) != NROW(x) || any(!is.finite(weights)) || any(weights < 0))
    stop("'weights' must be non-negative finite frequency counts, one per row of x.")
  keep <- weights > 0
  x <- x[keep, , drop = FALSE]
  w <- weights[keep] / sum(weights[keep])  # Probability weights for the moments
  n <- sum(weights[keep])                  # Sample size implied by the counts (used only in the bias corrections)
  wm <- function(v) sum(w * v)             # Weighted replacement for mean()

  if (centre) x <- sweep(x, 2, colSums(w * x), "-")

  if (bias.adj && n <= 4) {
    warning("Bias adjustment of the Bartlett correction requires n > 4. Switching to unadjusted.")
    bias.adj <- FALSE
  }

  v <- crossprod(x * sqrt(w))  # Weighted analogue of var(x) * (n-1)/n
  e <- eigen(v, symmetric = TRUE)
  P <- e$vectors
  # v - P %*% diag(e$values) %*% t(P)  # The decomposition is right
  # P %*% t(P)  # Also right
  Y <- x %*% P

  if (q == 1) {
    Y <- as.numeric(Y[, 1])
    a2 <- wm(Y^2); a3 <- wm(Y^3); a4 <- wm(Y^4)
    b0 <- a4 / a2^2 / 2 - a3^2 / a2^3 / 3
    if (bias.adj) {
      a6 <- wm(Y^6)
      a2t <- a2 * n / (n-1)
      a4t <- (n*a4 - 6*a2t^2) / (n-4)
      a2_2t <- a2t^2 - a4t/n
      a3t <- n*a3 / (n-3)
      a3_2t <- a3t^2 - (a6 - a3t^2)/n
      # a3_2t estimates the squared third moment, which is non-negative and zero for symmetric distributions;
      # truncate a negative estimate at zero, as for b2 in the multivariate case
      b2.trunc <- is.finite(a3_2t) && a3_2t < 0
      if (b2.trunc) a3_2t <- 0
      b1 <- a4t / a2_2t / 2 - a3_2t / a2t^3 / 3
      # Population b >= 1/2 + skewness^2/6 >= 1/2 (Pearson's inequality); smaller values are estimation artefacts
      if (!is.finite(b1) || a4t <= 0 || a2_2t <= 0 || b1 < 0.5) {
        warning("The bias-adjusted Bartlett factor is below its theoretical minimum 1/2; using the unadjusted estimate.")
        b1 <- b0
        b2.trunc <- FALSE
      }
      attr(b1, "b2.truncated") <- b2.trunc
      attr(b1, "unadjusted") <- b0
      b0 <- b1
    }
    return(b0)
  }

  a1 <- a2 <- a3 <- a4 <- a5 <- a6 <- 0
  a1t <- a2t <- a3t <- a4t <- a5t <- a6t <- 0
  arr.vec <- colSums(w * Y^2)
  if (bias.adj) arr.t.vec <- arr.vec * n / (n - 1)

  for (r in 1:q) {
    arr <- arr.vec[r]
    arrr <- wm(Y[, r]^3)
    arrrr <- wm(Y[, r]^4)
    a1 <- a1 + arrrr / arr^2
    a2 <- a2 + arrr^2 / arr^3
    if (bias.adj) {
      arr.t <- arr.t.vec[r]
      arrr.t <- arrr * n / (n-3)
      arrrr.t <- (n*arrrr - 6*arr.t^2) / (n-4)
      arr2.t  <- arr.t^2 - arrrr.t/n
      arrr2.t <- arrr.t^2 - (wm(Y[, r]^6) - arrr.t^2)/n
      a1t <- a1t + arrrr.t / arr2.t
      a2t <- a2t + arrr2.t / arr.t^3
    }
  }

  for (r in 1:q) {
    arr <- arr.vec[r]
    if (bias.adj) arr.t <- arr.t.vec[r]
    for (s in setdiff(1:q, r)) {
      ass <- arr.vec[s]
      arrss <- wm(Y[, r]^2 * Y[, s]^2)
      arss  <- wm(Y[, r] * Y[, s]^2)
      arrs  <- wm(Y[, r]^2 * Y[, s])
      a3 <- a3 + arrss / (arr*ass)
      a4 <- a4 + arss^2 / (arr * ass^2)
      a5 <- a5 + arrs^2 / (arr^2 * ass)
      if (bias.adj) {
        ass.t <- arr.t.vec[s]
        arrss.t <- (n*arrss - 2*arr.t*ass.t) / (n-4)
        arrass.t <- arr.t*ass.t - arrss.t/n
        arss.t <- arss * n / (n-3)
        arrs.t <- arrs * n / (n-3)
        arss_2.t <- arss.t^2 - (wm(Y[, r]^2 * Y[, s]^4) - arss.t^2)/n
        arrs_2.t <- arrs.t^2 - (wm(Y[, r]^4 * Y[, s]^2) - arrs.t^2)/n
        a3t <- a3t + arrss.t / arrass.t
        a4t <- a4t + arss_2.t / (arr.t * ass.t^2)
        a5t <- a5t + arrs_2.t / (arr.t^2 * ass.t)
      }
    }
  }

  if (q >= 3) {
    for (r in 1:(q-2)) for (s in (r+1):(q-1)) for (t in (s+1):q) {
      arst <- wm(Y[, r] * Y[, s] * Y[, t])
      a6 <- a6 + arst^2 / (arr.vec[r] * arr.vec[s] * arr.vec[t])
      if (bias.adj) {
        arst.t <- arst * n / (n-3)
        arst_2.t <- arst.t^2 - (wm(Y[, r]^2 * Y[, s]^2 * Y[, t]^2) - arst.t^2) / n
        a6t <- a6t + arst_2.t / (arr.t.vec[r] * arr.t.vec[s] * arr.t.vec[t])
      }
    }
  }

  b1 <- (a1/2 - a2/3 + a3/2 - a4/2) / q
  b2 <- (a5/2 + 2*a6) / q
  if (!is.finite(b1) || !is.finite(b2))
    stop("Bartlett factor cannot be computed for rank-deficient data sets with linearly dependent columns.")
  bd <- b1 - b2
  attr(bd, "components") <- c(b1, b2)
  if (bias.adj) {
    b1t <- (a1t/2 - a2t/3 + a3t/2 - a4t/2) / q
    b2t <- (a5t/2 + 2*a6t) / q
    # Population b1 >= 1/2 (Pearson and Cauchy--Schwarz) and b2 >= 0
    if (!is.finite(b1t) || !is.finite(b2t) || b1t < 0.5) {
      warning("The bias-adjusted Bartlett components are outside their admissible range; using the unadjusted estimates.")
      b1t <- b1
      b2t <- b2
    }
    # b2 is a sum of squared third moments, so b2 = 0 for every symmetric distribution, and its bias-adjusted
    # estimate is then negative in a large share of samples: truncate it at zero instead of discarding the
    # bias adjustment of b1 (no warning, as this is routine; the attribute records it)
    b2.trunc <- b2t < 0
    if (b2.trunc) b2t <- 0
    bdt <- b1t - b2t
    attr(bdt, "components") <- c(b1t, b2t)
    attr(bdt, "b2.truncated") <- b2.trunc
    attr(bdt, "unadjusted") <- as.numeric(bd)
    attr(bdt, "unadjusted.components") <- c(b1, b2)
    bd <- bdt
  }
  bd
}
