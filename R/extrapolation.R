#' Extrapolated EL of the first kind (Taylor expansion)
#'
#' @param z Passed to \code{EL0}/\code{EL1}.
#' @param mu Passed to \code{EL0}/\code{EL1}.
#' @param type If \code{"EL0"}, uses uni-variate [EL0()] for calculations; same for \code{"EL1"}.
#' @param exel.control A list with the following elements: \code{xlim} -- if \code{"auto"}, uses a quick boundary detection,
#'   otherwise should be a length-two numeric vector; \code{fmax} -- maximum allowed chi-squared statistic value for a thorough
#'   root search with probability \code{p} and degrees of freedom \code{df}.
#' @param ... Also passed to \code{EL0}/\code{EL1}.
#'
#' @returns A numeric vector of log-ELR statistics in target order.
#' @details ExEL2 uses the Mahalanobis ray radius \eqn{s} with Wald statistic \eqn{s^2}.
#' It keeps the original EL cut and joins the Wald tail by a tangent line or a convex exponential bridge.
#' If the numerical bridge cannot be verified it uses the Taylor branch of ExEL1 on that ray and issues a warning.
#' @export
#'
#' @examples
#' z <- c(1, 4, 5, 5, 6, 6)
#' ExEL1(z, 0.5, ct = 1:6)
#'
#' xseq <- seq(0, 7, 0.2)
#' plot(xseq, -2*ExEL1(z, mu = xseq, ct = 1:6))
#' abline(v = c(1.2, 5.8), h = qchisq(0.99, 1), lty = 3)
#'
#' # User-defined 'good' interval
#' ctrl0 <- list(xlim = c(1.5, 5.5)); ctrl1 <- list(xlim = c(2.5, 5.8))
#' plot(xseq, -2*ExEL1(z, xseq, ct = 1:6, exel.control = ctrl0), bty = "n")
#' lines(xseq, -2*ExEL1(z, xseq, ct = 1:6, exel.control = ctrl1), col = 3)
#' abline(v = ctrl1$xlim, lty = 3)
#'
#' # Root searching
#' ctrl2 <- list(fmax = qchisq(0.99, 1))
#' plot(xseq, -2*ExEL1(z, xseq, ct = 1:6, exel.control = ctrl0), bty = "n")
#' lines(xseq, -2*ExEL1(z, xseq, ct = 1:6, exel.control = ctrl2), col = 3)
#' abline(h = qchisq(0.99, 1), lty = 3)
#'
#' # With EL1 vs. EL0 -- very little discrepancy
#' xseq <- seq(0.8, 1.4, length.out = 101)
#' plot(xseq, -2*ExEL1(z, xseq, ct = 1:6, exel.control = ctrl0), bty = "n")
#' lines(xseq, -2*ExEL1(z, xseq, ct = 1:6, type = "EL0"), col = 3)
#' lines(xseq, -2*ExEL1(z, xseq, ct = 1:6, type = "EL1"), col = 2, lty = 2, lwd = 2)
#'
#' # Comparing ExEL2 vs ExEL1 with bridges containing exp(x)
#' z <- -4:4
#' ct <- 9:1
#' xseq <- seq(-7, 10.5, 0.1)
#' xl <- range(xseq)
#' a0 <- vapply(xseq, function(x) EL0(z, mu = x, ct = ct)$logelr, numeric(1L))
#' a1 <- ExEL1(z, mu = xseq, ct = ct)
#' a2 <- ExEL2(z, mu = xseq, ct = ct)
#' v1 <- attr(a1, "xlim")
#' v2 <- c(attr(a2, "bridge.left")[c("x1", "x2")], attr(a2, "bridge.right")[c("x1", "x2")])
#'
#' plot(xseq, a0, ylim = c(-300, 0), xlim = xl, main = "ExEL splices",
#'   bty = "n", xlab = "mu", ylab = "logELR(mu)")
#' lines(xseq, a1, col = 2, lwd = 2)
#' lines(xseq, a2, col = 4, lwd = 2)
#' abline(v = v2, lty = 3)
#' lines(xseq, attr(a2, "parabola.coef") * (xseq - attr(a2, "parabola.centre"))^2, lty = 2)
#' legend("topright", c("Taylor", "Wald", "ax^2"),
#'        col = c(2, 4, 1), lwd = c(2, 2, 1), lty = c(1, 1, 2))
#'
#' dx <- diff(xseq[1:2])
#' plot(xseq[-1], diff(a1)/dx, col = 2, type = "l", lwd = 2,
#'   main = "Derivatives of ExEL splice", bty = "n", ylim = c(-100, 100),
#'   xlab = "mu", ylab = "d/dmu logELR(mu)")
#' lines(xseq[-1], diff(a2)/dx, col = 4, lwd = 2)
#' abline(v = c(v1, v2), lty = 3, col = "#00000055")
#' legend("topright", c("Taylor", "Wald"), col = c(2, 4), lwd = 2)
#'
#' # Multivariate extension
#' set.seed(1)
#' X <- cbind(rchisq(30, 3), rchisq(30, 3))
#' ct <- runif(30)
#' -2*ExEL1(X, mu = c(-1, -1),  ct = ct)  # Outside the hull
#' -2*ExEL2(X, mu = c(-1, -1),  ct = ct)
ExEL1 <- function(z, mu, type = c("auto", "EL0", "EL1"),
                  exel.control = list(xlim = "auto", fmax = NA, p = 0.999, df = NA), ...) {
  type <- match.arg(type)
  if (type == "auto") type <- if (NCOL(z) > 1) "EL1" else "EL0"

  d <- NCOL(z)
  if (d > 1) type <- "EL1"  # Against hard-coding EL0

  ell <- list(z = z, ...)

  wc0 <- list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0)
  wc <- if (is.null(ell$weight.control)) wc0 else utils::modifyList(wc0, ell$weight.control, keep.null = TRUE)
  wc$renormalise <- FALSE
  wc$allow.negative <- FALSE
  wghts <- do.call(processWeights, c(list(ct = ell$ct, n = NROW(z)), wc))
  ell$ct <- wghts$ct
  nonz <- wghts$nonz
  # Retained sample for the extrapolation geometry
  z <- if (is.null(dim(z))) z[nonz] else z[nonz, , drop = FALSE]
  ct <- wghts$ct[nonz]
  # Prevent the backend from truncating the weights again
  wc$tolerance <- 0
  ell$weight.control <- wc

  # Cleaning the dots from undesirable user arguments
  ell$mu <- NULL
  ell$return.weights <- FALSE  # To save memory
  ell$weight.control$renormalise <- FALSE
  ell$deriv <- NULL

  def.ctl <- list(xlim = "auto", fmax = NA_real_, p = 0.999, df = NA_integer_)
  exel.control <- if (is.null(exel.control)) def.ctl else utils::modifyList(def.ctl, exel.control)
  fmax   <- exel.control$fmax
  p  <- if (is.na(exel.control$p))  0.999 else exel.control$p
  df <- if (is.na(exel.control$df)) d else exel.control$df
  if (!is.finite(fmax)) fmax <- stats::qchisq(p = p, df = df)  # exel.control may still hold the NA

  fl <- switch(type, # f value + derivatives in a list; ct is already inside ell
               EL0 = function(m) do.call(EL0, c(list(mu = m, deriv = TRUE), ell))[c("logelr", "deriv")],
               EL1 = function(m) do.call(EL1, c(list(mu = m, deriv = TRUE), ell))[c("logelr", "deriv")])
  f <- switch(type,
              EL0 = function(m) do.call(EL0, c(list(mu = m, deriv = FALSE), ell))$logelr,
              EL1 = function(m) do.call(EL1, c(list(mu = m, deriv = FALSE), ell))$logelr)

  wm <- if (d == 1) stats::weighted.mean(z, ct) else drop(crossprod(ct, z)) / sum(ct)

  if (d > 1) {
    if (!identical(exel.control$xlim, "auto")) stop("ExEL1 (multivariate): only xlim='auto' is supported.")
    # Allow mu as a vector (length d) or a matrix (rows = targets)
    mumat <- if (is.null(dim(mu))) matrix(mu, ncol = d) else {
      if (ncol(mu) != d) stop("mu must have d columns.")
      mu
    }

    # Scalar objective along a ray (for Brent): g(t) = -2 f_v(t) - fmax

    # Evaluate each target
    logelr <- apply(mumat, 1, function(murow) {
      vv <- murow - wm
      t <- sqrt(sum(vv^2))
      if (t == 0) return(f(murow))  # At centre: return true EL
      v <- vv / t  # Direction between wm and mu

      # Find tmax with Brent
      tzero <- function(t) -2*f(wm + t*v) - fmax
      tmax <- tryCatch(brentZero(tzero, c(0, max(t, 1e-6)), extendInt = "right", maxiter = 100)$root, error = function(e) NA_real_)
      # tseq <- seq(0, t, length.out = 51)
      # plot(tseq, sapply(tseq, tzero)); abline(h = 0, lty = 2)

      if (!is.finite(tmax)) {
        warning("ExEL1: could not find the desired cut-off point. Trying shrinkage to find at least a rough finite value.")
        tmax <- t
        for (i in 1:20) {
          tmax <- tmax * 0.5
          tzero.safe <- tryCatch(tzero(tmax), error = function(e) return(NA_real_))
          if (is.finite(tzero.safe)) {
            tmax <- tryCatch(brentZero(tzero, c(0, tmax), extendInt = "right", maxiter = 100)$root, error = function(e) NA_real_)
            if (is.finite(tmax)) break  # Else shrink again and retry
          }
        }
        if (i == 20) stop("ExEL1: could not find the desired cut-off point. Report this bug to GitHub.")
      }

      if (t <= tmax) return(f(murow))  # No extrapolation, true EL

      # Analytic directional derivatives
      mumax <- wm + tmax * v
      flmax  <- fl(mumax)

      # Taylor branch along the ray
      dt <- t - tmax
      return(flmax$logelr + dt * (flmax$deriv[1] + 0.5 * dt * flmax$deriv[2]))
    })

    return(as.numeric(logelr))
  } else {
    # Evaluation range to determine which mu are acceptable
    # A value must be computed for all cases
    zu <- sort(unique(z))
    nu <- length(zu)
    dzu <- diff(zu)
    if (nu >= 10) {
      rgap <- stats::median(dzu)
    } else if (nu >= 5) {
      rgap <- stats::median(dzu) * ((nu-4.5)/5)  # Starting at 0.1 median, ending at 0.9 median
    } else if (nu == 2) {
      rgap <- dzu*0.05  # Same as 0.05 median
    } else if (nu == 3) {
      rgap <- mean(dzu)*0.1  # Mean = median for 2 gaps
    } else if (nu == 4) {
      rgap <- mean(sort(dzu)[-1])*0.1  # Trimmed mean
    } else {
      stop("There must be at least two unique observations for extrapolation.")
    }
    xmax0 <- zu[length(zu)] - rgap
    xmin0 <- zu[1] + rgap
    if (xmin0 >= xmax0) stop("ExEL1: wrong limit order (left ", xmin0, ", right ", xmax0,
                             "). This should never be the case; please report this bug.")

    if (identical(exel.control$xlim, "auto") && is.na(exel.control$fmax)) {
      # No user xlim supplied, no user fmax supplied
      # On a strongly weighted sample the gap-based endpoints need not enclose the weighted mean.
      xmin <- if (xmin0 < wm) xmin0 else zu[1L] + (wm - zu[1L])/2
      xmax <- if (xmax0 > wm) xmax0 else wm + (zu[nu] - wm)/2
    } else if (is.numeric(exel.control$xlim)) {
      xmin <- min(exel.control$xlim)
      xmax <- max(exel.control$xlim)
    } else {  # xmax and xmin must be searched for
      # Fast and slightly inaccurate defaults for a quick search
      xmax <- if (any(mu >= wm)) brentZero(function(x) -2*f(x) - fmax, sort(c(wm, xmax0)),  extendInt = "upX", maxiter = 50)$root else Inf
      xmin <- if (any(mu <= wm)) brentZero(function(x) -2*f(x) - fmax, sort(c(xmin0, wm)), extendInt = "downX", maxiter = 50)$root else -Inf
    }

    i.left  <- mu < xmin
    i.right <- mu > xmax
    i.mid   <- !(i.left | i.right)

    # Analytical derivatives require lambda as well
    logelr <- numeric(length(mu))
    aleft <- aright <- NULL
    if (any(i.mid)) {
      logelr[i.mid] <- vapply(mu[i.mid], f, numeric(1L))
    }
    if (any(i.left)) {
      fminlist <- fl(xmin)
      fp  <- fminlist$deriv[1]
      fpp <- fminlist$deriv[2]
      if (type == "EL1") fp <- sign(xmin - wm) * fp  # Convert directional derivative (along ray) to d/dx if it came from EL1
      aleft <- getParabola(xmin, fminlist$logelr, fp, fpp)
      dx <- mu[i.left] - xmin
      logelr[i.left] <- fminlist$logelr + dx * (fp + 0.5 * fpp * dx)
    }
    if (any(i.right)) {
      fmaxlist <- fl(xmax)
      fp  <- fmaxlist$deriv[1]
      fpp <- fmaxlist$deriv[2]
      if (type == "EL1") fp <- sign(xmax - wm) * fp
      aright <- getParabola(xmax, fmaxlist$logelr, fp, fpp)
      dx <- mu[i.right] - xmax
      logelr[i.right] <- fmaxlist$logelr + dx * (fp + 0.5 * fpp * dx)
    }

    attr(logelr, "xlim") <- c(xmin, xmax)
    attr(logelr, "parabola.left") <- aleft
    attr(logelr, "parabola.right") <- aright
    return(logelr)
  }
}


#' @rdname ExEL1
#' @export
ExEL2 <- function(z, mu, type = c("auto", "EL0", "EL1"),
                  exel.control = list(xlim = "auto", fmax = NA, p = 0.999, df = NA), ...) {
  type <- match.arg(type)
  d <- NCOL(z)
  if (d > 1L) type <- "EL1"
  if (type == "auto") type <- "EL0"

  # Threshold weights once so that the EL evaluation and the Wald geometry use the same support.
  ell <- list(z = z, ...)
  wc0 <- list(allow.negative = FALSE, renormalise = FALSE, tolerance = NULL, truncate.to = 0)
  wc <- if (is.null(ell$weight.control)) wc0 else utils::modifyList(wc0, ell$weight.control, keep.null = TRUE)
  wc$renormalise <- FALSE
  wc$allow.negative <- FALSE
  weights <- do.call(processWeights, c(list(ct = ell$ct, n = NROW(z)), wc))
  z <- as.matrix(z)[weights$nonz, , drop = FALSE]
  ct <- weights$ct[weights$nonz]
  nc <- sum(ct)
  wm <- unname(colSums(z * (ct / nc)))
  zc <- sweep(z, 2L, wm, "-")
  sigma <- crossprod(zc * sqrt(ct / nc))
  chol.sigma <- tryCatch(chol(sigma), error = function(e) NULL)
  if (is.null(chol.sigma) || any(!is.finite(chol.sigma))) stop("ExEL2 requires positive-definite weighted covariance.")
  wc$tolerance <- 0
  ell$ct <- weights$ct
  ell$weight.control <- wc
  ell$mu <- NULL
  ell$return.weights <- FALSE
  ell$deriv <- NULL
  backend <- switch(type, EL0 = EL0, EL1 = EL1)
  evaluate <- function(m, deriv = FALSE) do.call(backend, c(list(mu = m, deriv = deriv), ell))

  # Keep the existing manual and gap-based options for one-dimensional inputs.
  defaults <- list(xlim = "auto", fmax = NA_real_, p = 0.999, df = NA_integer_)
  control <- if (is.null(exel.control)) defaults else utils::modifyList(defaults, exel.control)
  fixed.cut <- d > 1L || !is.na(control$fmax)
  fmax <- control$fmax
  if (fixed.cut && !is.finite(fmax)) {
    p <- if (is.na(control$p)) defaults$p else control$p
    df <- if (is.na(control$df)) d else control$df
    fmax <- stats::qchisq(p, df)
  }
  if (fixed.cut && (!is.finite(fmax) || fmax <= 0)) stop("ExEL2 requires a positive, finite EL cut-off.")
  if (d > 1L && !identical(control$xlim, "auto")) stop("ExEL2 (multivariate): only xlim='auto' is supported.")
  if (any(!is.finite(mu))) stop("ExEL2 requires finite targets.")

  lower <- unname(apply(z, 2L, min))
  upper <- unname(apply(z, 2L, max))
  if (d == 1L && !identical(control$xlim, "auto")) {
    if (!is.numeric(control$xlim) || length(control$xlim) != 2L || any(!is.finite(control$xlim)))
      stop("ExEL2 requires two finite numeric limits, or xlim='auto'.")
    limits <- sort(unname(control$xlim))
    if (!(lower < limits[1L] && limits[1L] < wm && wm < limits[2L] && limits[2L] < upper))
      stop("ExEL2 limits must be strictly inside the sample range and enclose its weighted mean.")
    fixed.cut <- FALSE
  } else if (d == 1L && !fixed.cut) {
    zu <- sort(unique(z[, 1L]))
    nu <- length(zu)
    gaps <- diff(zu)
    gap <- if (nu >= 10L) stats::median(gaps) else if (nu >= 5L) stats::median(gaps) * (nu-4.5)/5 else
      if (nu == 4L) mean(sort(gaps)[-1L])/10 else if (nu == 3L) mean(gaps)/10 else gaps[1L]/20
    limits <- c(if (lower + gap < wm) lower + gap else lower + (wm - lower)/2,
                if (upper - gap > wm) upper - gap else wm + (upper - wm)/2)
  }

  # Fit each ray in the dimensionless radius s. EL derivatives in the original coordinates are
  # rescaled to F(s) = -2 log ELR, so the exact Wald statistic on this ray is s^2.
  build <- function(v, cut = NULL, farthest = Inf) {
    scale <- sqrt(nc) * sqrt(sum(backsolve(chol.sigma, v, transpose = TRUE)^2))
    if (!is.finite(scale) || scale <= 0) stop("ExEL2 could not compute a finite Wald ray scale.")
    direction <- v / scale
    ray <- function(s, deriv = FALSE) evaluate(wm + s * direction, deriv)
    s1 <- cut * scale
    if (is.null(cut)) {
      active <- direction != 0
      box <- ifelse(direction[active] > 0, upper[active], lower[active])
      hi <- min((box - wm[active]) / direction[active])
      objective <- function(s) -2 * ray(s)$logelr - fmax
      # An exterior bracket remains valid even when the dual objective is infinite beyond the hull.
      s1 <- brentZero(objective, c(0, hi), f_lower = objective(0), f_upper = Inf,
                      tol = 1e-12 * min(1, hi), maxiter = 150L)$root
    }
    if (farthest * scale <= s1) return(list(s1 = s1, scale = scale))
    at <- ray(s1, TRUE)
    f1 <- -2 * at$logelr
    sign <- if (type == "EL0") v[1L] else 1
    p1 <- -2 * at$deriv[1L] * sign / scale
    curvature <- -2 * at$deriv[2L] / scale^2
    if (!all(is.finite(c(s1, f1, p1, curvature))) || s1 <= 0 || p1 <= 0 || curvature <= 0 ||
        (fixed.cut && abs(f1 - fmax) > 1e-7 * max(1, fmax)))
      stop("ExEL2 could not verify an interior EL splice at the requested cut-off.")
    splice <- list(s1 = s1, scale = scale, f1 = f1, p1 = p1, curvature = curvature)
    bridge <- exel2Bridge(s1, f1, p1)
    if (is.null(bridge)) {
      warning("ExEL2 could not verify the numerical bridge; using ExEL1 at the original cut-off.", call. = FALSE)
      bridge <- list(family = "taylor", tau = Inf)
    }
    c(splice, bridge)
  }

  # Use a centred value formula and use raw EL inside its splice, even if a bridge falls back.
  outer <- function(s, sp) {
    ds <- s - sp$s1
    if (sp$family == "taylor") return(-0.5 * (sp$f1 + ds * (sp$p1 + 0.5 * sp$curvature * ds)))
    if (ds >= sp$tau) return(-0.5 * s^2)
    -0.5 * sp$value(ds)
  }
  if (d > 1L) {
    if (is.null(dim(mu))) {
      if (length(mu) %% d) stop("ExEL2 target length must be a multiple of the sample dimension.")
      mu <- matrix(mu, ncol = d)
    }
    if (ncol(mu) != d) stop("mu must have d columns.")
    if (!nrow(mu)) return(numeric())
    fallback <- logical(nrow(mu))
    out <- vapply(seq_len(nrow(mu)), function(i) {
      target <- mu[i, ]
      delta <- target - wm
      t <- sqrt(sum(delta^2))
      if (t == 0) return(evaluate(target)$logelr)
      # An interior target at the chosen EL level needs no bridge calculation.
      ordinary <- evaluate(target)$logelr
      if (is.finite(ordinary) && -2 * ordinary <= fmax) return(ordinary)
      sp <- build(delta / t)
      s <- t * sp$scale
      if (s <= sp$s1) {
        if (!is.finite(ordinary)) stop("ExEL2 could not evaluate EL inside its splice.")
        return(ordinary)
      }
      fallback[i] <<- sp$family == "taylor"
      outer(s, sp)
    }, numeric(1L))
    if (any(fallback)) attr(out, "taylor.fallback") <- fallback
    return(out)
  }

  # Solve each relevant one-dimensional cut once, independent of the order or number of targets.
  # Retain the existing plotting metadata with an explicit rate for the standardised exponential.
  logelr <- numeric(length(mu))
  cuts <- if (fixed.cut) c(-Inf, Inf) else limits
  describe <- function(sp, v) {
    x1 <- wm + v * sp$s1/sp$scale
    x2 <- wm + v * (sp$s1 + sp$tau)/sp$scale
    a1 <- if (is.null(sp$linear)) NA_real_ else -0.5 * sp$linear * v * sp$scale
    a2 <- if (is.null(sp$coef)) NA_real_ else -0.5 * sp$coef
    rate <- switch(sp$family, growing = v * sp$scale, decaying = -v * sp$scale, 0)
    structure(c(a0 = -0.5 * sp$f1 - a1*x1 - a2, a1 = a1, a2 = a2, x1 = x1, x2 = x2, rate = rate), family = sp$family)
  }
  metadata <- vector("list", 2L)
  for (j in 1:2) {
    v <- 2*j - 3
    take <- which(if (j == 1L) mu <= wm else mu > wm)
    if (!length(take)) next
    radius <- abs(mu[take] - wm)
    sp <- build(v, if (fixed.cut) NULL else abs(limits[j] - wm), max(radius))
    cuts[j] <- wm + v * sp$s1/sp$scale
    if (!is.null(sp$family)) metadata[[j]] <- describe(sp, v)
    for (i in seq_along(take)) {
      s <- radius[i] * sp$scale
      logelr[take[i]] <- if (s <= sp$s1) evaluate(mu[take[i]])$logelr else outer(s, sp)
    }
  }
  attr(logelr, "xlim") <- cuts
  attr(logelr, "parabola.coef") <- -0.5 * nc / sigma[1L, 1L]
  attr(logelr, "parabola.centre") <- wm
  attr(logelr, "bridge.left") <- metadata[[1L]]
  attr(logelr, "bridge.right") <- metadata[[2L]]
  logelr
}


# Solve the value-and-slope matching equation on the admissible side of t0. The sign of the
# common residual at L chooses the growing or decaying family; either may be appropriate
# even when the sign of the EL–Wald value difference at the cut is known.
exel2Bridge <- function(s1, f1, p1) {
  t0 <- p1/2 - s1
  D <- f1 - s1^2
  L <- max(0, t0)
  boundary <- D + L^2
  if (!all(is.finite(c(t0, D, boundary)))) return(NULL)
  if (boundary == 0 && t0 >= 0) {
    family <- if (t0 > 0) "line" else "wald"
    return(list(family = family, tau = L, linear = p1, coef = 0, value = function(ds) f1 + p1*ds))
  }
  growing <- boundary > 0

  # Compute 1 - u/expm1(u) without cancellation near zero or overflow at large u.
  complement <- function(u) {
    if (u < 1e-3) return(u * (0.5 - u/12 + u^3/720))
    1 - u * exp(-u) / (-expm1(-u))
  }
  residual <- function(u) {
    c <- complement(u)
    if (growing) D + u*(2*t0 - u) + 2*(u - t0)*c else D + u^2 - 2*(u - t0)*c
  }
  start <- L
  if (boundary == 0) {
    # The zero at the cut is the trivial one. Start just after zero, on the side where G2 decreases.
    start <- min(-t0/4, sqrt(.Machine$double.eps))
    if (start <= 0 || residual(start) >= 0) return(NULL)
  }
  hi <- L + 1
  rhi <- residual(hi)
  for (i in seq_len(100L)) {
    if (!is.finite(rhi)) return(NULL)
    if (rhi == 0 || (rhi > 0) != growing) break
    hi <- L + 2*(hi - L)
    rhi <- residual(hi)
  }
  if (!is.finite(rhi) || (rhi != 0 && (rhi > 0) == growing)) return(NULL)
  tau <- tryCatch(stats::uniroot(residual, c(start, hi), tol = 1e-12, maxiter = 150L, check.conv = TRUE)$root,
                  error = function(e) NA_real_)
  if (!is.finite(tau) || tau <= L || s1 + tau <= s1) return(NULL)
  d <- -expm1(-tau)
  slope.gap <- 2*(tau - t0)
  if (growing) {
    coef <- slope.gap * exp(-tau)/d
    value <- function(ds) {
      # Scale the growing exponential by exp(-tau) before evaluation, including at the join.
      term <- if (ds < 1e-3) ds^2*(0.5 + ds*(1/6 + ds*(1/24 + ds/120)))*exp(-tau) else
        exp(ds - tau)*(-expm1(-ds)) - ds*exp(-tau)
      f1 + p1*ds + slope.gap*term/d
    }
    family <- "growing"
    linear <- p1 - coef
  } else {
    coef <- slope.gap/d
    value <- function(ds) {
      term <- if (ds < 1e-3) ds^2*(0.5 - ds*(1/6 - ds*(1/24 - ds/120))) else ds + expm1(-ds)
      f1 + p1*ds + coef*term
    }
    family <- "decaying"
    linear <- p1 + coef
  }
  w2 <- (s1 + tau)^2
  h2 <- value(tau)
  if (!all(is.finite(c(linear, coef, w2, h2))) || abs(h2 - w2) > 1e-9 * max(1, w2)) return(NULL)
  list(family = family, tau = tau, linear = linear, coef = coef, value = value)
}
