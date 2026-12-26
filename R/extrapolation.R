#' Extrapolated generalised empirical likelihood
#'
#' @param z Numeric observations, one observation per row for multivariate data.
#' @param mu Scalar targets for univariate data, or one row per target for multivariate data.
#' @param gamma Finite Cressie--Read power or one of `"EL"`, `"ET"`, and `"HD"`.
#'   Euclidean likelihood (`"EuL"` or `1`) requires no extrapolation.
#' @param type For empirical likelihood, the default `"EL"` selects [EL0()] for scalar moments
#'   and [EL1()] for vector moments. For scalar moments, `"EL0"` and `"EL1"` select the solver explicitly.
#' @param exgel.control A list controlling the splice. `xlim` is `"auto"` or a pair
#'   of univariate splice points. `fmax` is the target value of minus twice the
#'   log-ratio. For multivariate data it defaults to a chi-squared quantile with parameters
#'   `p` and `df`, which default to `0.999` and the effective moment dimension.
#' @param newton.control Newton settings described in [EL1()] and passed to the
#'   solver for the exact score. [EL0()] accepts only `verbose` in this list.
#'   An explicit `verbose` entry takes precedence over a `verbose` argument.
#' @param ... Additional arguments passed to the selected solver, including `ct` and
#'   `weight.control`.
#'
#' @returns A numeric vector of extrapolated log-ratios in target order.
#' @details [ExGEL1()] continues the exact log-ratio using a second-order Taylor expansion.
#' [ExGEL2()] uses the Mahalanobis ray radius \eqn{s}, with Wald statistic \eqn{s^2}, and
#' joins the exact log-ratio to the Wald tail by a tangent line or a convex exponential bridge.
#' If the bridge cannot be verified, it uses the Taylor continuation at the same splice.
#' At a fixed ordinary EL cut-off, both functions retain exact scores at or below
#' the specified level. A target that needs continuation raises an error if no
#' splice at that level can be verified numerically. An unverified univariate
#' limit is recorded as `NA` in the `xlim` attribute when all requested scores
#' on that side can be evaluated exactly.
#' For HD and ET, whose discrepancies can remain finite at the boundary, an
#' unreachable level can instead use an interior splice with finite derivatives.
#' Count weights are processed once. Setting `weight.control$renormalise = TRUE`
#' uses a unit total for both the exact score and its continuation.
#' @export
#'
#' @examples
#' z <- c(1, 4, 5, 5, 6, 6)
#' ExGEL1(z, 0.5, ct = 1:6)
#'
#' xseq <- seq(0, 7, 0.2)
#' plot(xseq, -2*ExGEL1(z, mu = xseq, ct = 1:6))
#' abline(v = c(1.2, 5.8), h = qchisq(0.99, 1), lty = 3)
#'
#' # User-defined 'good' interval
#' ctrl0 <- list(xlim = c(1.5, 5.5)); ctrl1 <- list(xlim = c(2.5, 5.8))
#' plot(xseq, -2*ExGEL1(z, xseq, ct = 1:6, exgel.control = ctrl0), bty = "n")
#' lines(xseq, -2*ExGEL1(z, xseq, ct = 1:6, exgel.control = ctrl1), col = 3)
#' abline(v = ctrl1$xlim, lty = 3)
#'
#' # Root searching
#' ctrl2 <- list(fmax = qchisq(0.99, 1))
#' plot(xseq, -2*ExGEL1(z, xseq, ct = 1:6, exgel.control = ctrl0), bty = "n")
#' lines(xseq, -2*ExGEL1(z, xseq, ct = 1:6, exgel.control = ctrl2), col = 3)
#' abline(h = qchisq(0.99, 1), lty = 3)
#'
#' # With EL1 vs. EL0 -- very little discrepancy
#' xseq <- seq(0.8, 1.4, length.out = 101)
#' plot(xseq, -2*ExGEL1(z, xseq, ct = 1:6, exgel.control = ctrl0), bty = "n")
#' lines(xseq, -2*ExGEL1(z, xseq, ct = 1:6, type = "EL0"), col = 3)
#' lines(xseq, -2*ExGEL1(z, xseq, ct = 1:6, type = "EL1"), col = 2, lty = 2, lwd = 2)
#'
#' # Comparing ExGEL2 vs ExGEL1 with bridges containing exp(x)
#' z <- -4:4
#' ct <- 9:1
#' xseq <- seq(-7, 10.5, 0.1)
#' xl <- range(xseq)
#' a0 <- vapply(xseq, function(x) EL0(z, mu = x, ct = ct)$logelr, numeric(1L))
#' a1 <- ExGEL1(z, mu = xseq, ct = ct)
#' a2 <- ExGEL2(z, mu = xseq, ct = ct)
#' v1 <- attr(a1, "xlim")
#' v2 <- c(attr(a2, "bridge.left")[c("x1", "x2")], attr(a2, "bridge.right")[c("x1", "x2")])
#'
#' plot(xseq, a0, ylim = c(-300, 0), xlim = xl, main = "ExGEL splices",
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
#'   main = "Derivatives of ExGEL splice", bty = "n", ylim = c(-100, 100),
#'   xlab = "mu", ylab = "d/dmu logELR(mu)")
#' lines(xseq[-1], diff(a2)/dx, col = 4, lwd = 2)
#' abline(v = c(v1, v2), lty = 3, col = "#00000055")
#' legend("topright", c("Taylor", "Wald"), col = c(2, 4), lwd = 2)
#'
#' # Multivariate extension
#' set.seed(1)
#' X <- cbind(rchisq(30, 3), rchisq(30, 3))
#' ct <- runif(30)
#' -2*ExGEL1(X, mu = c(-1, -1),  ct = ct)  # Outside the hull
#' -2*ExGEL2(X, mu = c(-1, -1),  ct = ct)
ExGEL1 <- function(z, mu, gamma = -1, type = c("EL", "EL0", "EL1"),
                   exgel.control = list(), ..., newton.control = list()) {
  exgelTaylor(z, mu, gamma, match.arg(type), exgel.control,
              c(list(newton.control = newton.control), list(...)))
}


exgelTaylor <- function(z, mu, gamma, type, exgel.control, args, prepared = FALSE, white = FALSE) {
  setup <- exgelSample(z, gamma, type, args, prepared)
  z <- setup$z
  d <- ncol(z)
  wm <- setup$centre

  def.ctl <- list(xlim = "auto", fmax = NA_real_, p = 0.999, df = NA_integer_)
  control <- if (is.null(exgel.control)) def.ctl else utils::modifyList(def.ctl, exgel.control)
  fmax <- exgelCutLevel(control, max(1L, setup$rank))
  strict.cut <- setup$ordinary.el && identical(control$xlim, "auto") && (d > 1L || !is.na(control$fmax))
  f <- function(m) setup$evaluate(m, verify = strict.cut)$logelr
  fl <- function(m) setup$evaluate(m, deriv = TRUE, verify = strict.cut)
  usable <- function(fit, direction = 1) exgelUsable(fit, setup$transformed, strict.cut, direction, setup$type)
  if (d > 1L && !identical(control$xlim, "auto")) stop("ExGEL1 (multivariate): only xlim='auto' is supported.")
  targets <- if (prepared) matrix(mu, ncol = d) else exgelTargets(mu, d)

  if (d > 1) {
    if (!white || setup$rank < d) return(as.numeric(exgelWhiten(exgelTaylor, setup, targets, control, fmax, strict.cut)))

    logelr <- apply(targets, 1, function(murow) {
      vv <- murow - wm
      t <- sqrt(sum(vv^2))
      if (t == 0) return(f(murow))
      v <- vv / t
      if (strict.cut) {
        exact <- f(murow)
        if (exgelBelowCut(exact, fmax)) return(exact)
      }
      ray <- function(radius, deriv = FALSE) setup$evaluate(wm + radius * v, deriv, verify = strict.cut)
      cut <- exgelRayCut(ray, exgelBoxRadius(z, wm, v), fmax, usable, extend = setup$quartic, strict = strict.cut)
      if (is.null(cut)) exgelUnverifiedCut(fmax)
      if (t <= cut$radius) return(if (strict.cut) exgelInsideScore(exact) else f(murow))
      dt <- t - cut$radius
      cut$fit$logelr + dt * (cut$fit$deriv[1L] + 0.5 * dt * cut$fit$deriv[2L])
    })

    return(as.numeric(logelr))
  } else {
    # Evaluation range to determine which mu are acceptable
    # A value must be computed for all cases
    mu <- drop(targets)
    zu <- sort(unique(z[, 1L]))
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
      stop(gelFailure("There must be at least two unique observations for extrapolation."))
    }
    xmax0 <- zu[length(zu)] - rgap
    xmin0 <- zu[1] + rgap
    if (xmin0 >= xmax0) stop(gelFailure(paste0("ExGEL1: wrong limit order (left ", xmin0, ", right ", xmax0,
                                               "). This should never be the case; please report this bug.")))

    if (identical(control$xlim, "auto") && is.na(control$fmax)) {
      # No user xlim supplied, no user fmax supplied
      # On a strongly weighted sample the gap-based endpoints need not enclose the weighted mean.
      xmin <- if (xmin0 < wm) xmin0 else zu[1L] + (wm - zu[1L])/2
      xmax <- if (xmax0 > wm) xmax0 else wm + (zu[nu] - wm)/2
    } else if (!identical(control$xlim, "auto")) {
      limits <- exgelLimits(control$xlim)
      xmin <- limits[1L]
      xmax <- limits[2L]
    } else {  # xmax and xmin must be searched for
      cut <- function(v, reach) {
        ray <- function(radius, deriv = FALSE) setup$evaluate(wm + v * radius, deriv, verify = strict.cut)
        splice <- exgelRayCut(ray, reach, fmax, function(fit) usable(fit, v), extend = setup$quartic, strict = strict.cut)
        if (is.null(splice)) NA_real_ else wm + v * splice$radius
      }
      xmax <- if (any(mu >= wm)) cut(1, max(z) - wm) else Inf
      xmin <- if (any(mu <= wm)) cut(-1, wm - min(z)) else -Inf
    }

    if (identical(control$xlim, "auto") && is.na(control$fmax)) {
      if (any(mu < xmin) && !usable(fl(xmin))) {
        ray <- function(radius, deriv = FALSE) setup$evaluate(wm - radius, deriv)
        xmin <- wm - exgelInteriorCut(ray, wm - xmin, usable)$radius
      }
      if (any(mu > xmax) && !usable(fl(xmax))) {
        ray <- function(radius, deriv = FALSE) setup$evaluate(wm + radius, deriv)
        xmax <- wm + exgelInteriorCut(ray, xmax - wm, usable)$radius
      }
    }

    agree <- rep(FALSE, length(mu))
    if (strict.cut) {
      exact <- vapply(mu, f, numeric(1L))
      agree <- exgelBelowCut(exact, fmax)
      missing.cut <- (is.na(xmin) & mu <= wm) | (is.na(xmax) & mu >= wm)
      if (any(missing.cut & !agree)) exgelUnverifiedCut(fmax)
    }
    i.left  <- !is.na(xmin) & mu < xmin & !agree
    i.right <- !is.na(xmax) & mu > xmax & !agree
    i.mid   <- !(i.left | i.right)

    # Analytical derivatives require lambda as well
    logelr <- numeric(length(mu))
    aleft <- aright <- NULL
    if (any(i.mid)) {
      logelr[i.mid] <- if (strict.cut) exgelInsideScore(exact[i.mid]) else vapply(mu[i.mid], f, numeric(1L))
    }
    if (any(i.left)) {
      fminlist <- fl(xmin)
      if (!usable(fminlist, -1)) stop(gelFailure("ExGEL1 could not verify the value and curvature of the left splice."))
      fp  <- fminlist$deriv[1]
      fpp <- fminlist$deriv[2]
      if (setup$type != "EL0") fp <- sign(xmin - wm) * fp
      aleft <- getParabola(xmin, fminlist$logelr, fp, fpp)
      dx <- mu[i.left] - xmin
      logelr[i.left] <- fminlist$logelr + dx * (fp + 0.5 * fpp * dx)
    }
    if (any(i.right)) {
      fmaxlist <- fl(xmax)
      if (!usable(fmaxlist)) stop(gelFailure("ExGEL1 could not verify the value and curvature of the right splice."))
      fp  <- fmaxlist$deriv[1]
      fpp <- fmaxlist$deriv[2]
      if (setup$type != "EL0") fp <- sign(xmax - wm) * fp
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


#' @rdname ExGEL1
#' @export
ExGEL2 <- function(z, mu, gamma = -1, type = c("EL", "EL0", "EL1"),
                   exgel.control = list(), ..., newton.control = list()) {
  exgelWald(z, mu, gamma, match.arg(type), exgel.control,
            c(list(newton.control = newton.control), list(...)))
}


exgelWald <- function(z, mu, gamma, type, exgel.control, args, prepared = FALSE, white = FALSE) {
  setup <- exgelSample(z, gamma, type, args, prepared)
  z <- setup$z
  d <- ncol(z)
  nc <- sum(setup$ct)
  wm <- setup$centre

  # Keep the existing manual and gap-based options for one-dimensional inputs.
  defaults <- list(xlim = "auto", fmax = NA_real_, p = 0.999, df = NA_integer_)
  control <- if (is.null(exgel.control)) defaults else utils::modifyList(defaults, exgel.control)
  fmax <- exgelCutLevel(control, max(1L, setup$rank))
  fixed.cut <- d > 1L || !is.na(control$fmax)
  strict.cut <- setup$ordinary.el && fixed.cut && identical(control$xlim, "auto")
  evaluate <- function(m, deriv = FALSE) setup$evaluate(m, deriv, verify = strict.cut)
  usable <- function(fit, direction = 1) exgelUsable(fit, setup$transformed, strict.cut, direction, setup$type)
  if (d > 1L && !identical(control$xlim, "auto")) stop("ExGEL2 (multivariate): only xlim='auto' is supported.")
  mu <- if (prepared) matrix(mu, ncol = d) else exgelTargets(mu, d)
  if (setup$rank < d || (d > 1L && !white)) return(exgelWhiten(exgelWald, setup, mu, control, fmax, strict.cut))
  if (d == 1L) mu <- drop(mu)
  if (!length(mu)) return(numeric())

  zc <- sweep(z, 2L, wm, "-")
  sigma <- crossprod(zc * sqrt(setup$ct / nc))
  chol.sigma <- tryCatch(chol(sigma), error = function(e) NULL)
  if (is.null(chol.sigma) || any(!is.finite(chol.sigma))) stop(gelFailure("ExGEL2 requires positive-definite weighted covariance."))

  lower <- unname(apply(z, 2L, min))
  upper <- unname(apply(z, 2L, max))
  if (d == 1L && !identical(control$xlim, "auto")) {
    limits <- exgelLimits(control$xlim)
    if (!(lower < limits[1L] && limits[1L] < wm && wm < limits[2L] && limits[2L] < upper))
      stop("ExGEL2 limits must be strictly inside the sample range and enclose its weighted mean.")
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

  # Fit each ray in the dimensionless radius s. Rescale the GEL derivatives to
  # F(s) = -2 log-ratio, so the exact Wald statistic on this ray is s^2.
  build <- function(v, cut = NULL, farthest = Inf) {
    scale <- sqrt(nc) * sqrt(sum(backsolve(chol.sigma, v, transpose = TRUE)^2))
    if (!is.finite(scale) || scale <= 0) stop(gelFailure("ExGEL2 could not compute a finite Wald ray scale."))
    direction <- v / scale
    ray <- function(s, deriv = FALSE) evaluate(wm + s * direction, deriv)
    usable.cut <- function(fit) usable(fit, v[1L])
    s1 <- cut * scale
    if (is.null(cut)) {
      splice <- exgelRayCut(ray, exgelBoxRadius(z, wm, direction), fmax, usable.cut, extend = setup$quartic, strict = strict.cut)
      if (is.null(splice)) return(NULL)
      s1 <- splice$radius
      at <- splice$fit
    }
    if (farthest * scale <= s1) return(list(s1 = s1, scale = scale))
    if (!is.null(cut)) {
      at <- ray(s1, TRUE)
      if (!usable(at) && identical(control$xlim, "auto")) {
        splice <- exgelInteriorCut(ray, s1, usable)
        s1 <- splice$radius
        at <- splice$fit
      }
    }
    if (!usable.cut(at)) stop(gelFailure("ExGEL2 could not verify the value and curvature of the splice."))
    f1 <- -2 * at$logelr
    sign <- if (setup$type == "EL0") v[1L] else 1
    p1 <- -2 * at$deriv[1L] * sign / scale
    curvature <- -2 * at$deriv[2L] / scale^2
    if (!all(is.finite(c(s1, f1, p1, curvature))) || s1 <= 0 || p1 <= 0 || curvature <= 0)
      stop(gelFailure("ExGEL2 could not verify a convex interior splice."))
    splice <- list(s1 = s1, scale = scale, f1 = f1, p1 = p1, curvature = curvature)
    # A verified splice permits a Taylor continuation if the exponential bridge fails.
    taylorFallback <- function() {
      warning("ExGEL2 could not verify the numerical bridge; using a Taylor continuation at the splice.", call. = FALSE)
      c(splice, list(family = "taylor", tau = Inf))
    }

    # Match the value and slope on the admissible side of t0. The sign of the
    # residual at L determines whether the exponential grows or decays. Either
    # can occur for a given sign of the GEL–Wald value difference at the cut.
    t0 <- p1/2 - s1
    D <- f1 - s1^2
    L <- max(0, t0)
    boundary <- D + L^2
    if (!all(is.finite(c(t0, D, boundary)))) return(taylorFallback())
    if (boundary == 0 && t0 >= 0) {
      family <- if (t0 > 0) "line" else "wald"
      return(c(splice, list(family = family, tau = L, linear = p1, coef = 0, value = function(ds) f1 + p1*ds)))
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
      if (start <= 0 || residual(start) >= 0) return(taylorFallback())
    }
    hi <- L + 1
    rhi <- residual(hi)
    for (i in seq_len(100L)) {
      if (!is.finite(rhi)) return(taylorFallback())
      if (rhi == 0 || (rhi > 0) != growing) break
      hi <- L + 2*(hi - L)
      rhi <- residual(hi)
    }
    if (!is.finite(rhi) || (rhi != 0 && (rhi > 0) == growing)) return(taylorFallback())
    tau <- tryCatch(stats::uniroot(residual, c(start, hi), tol = 1e-12, maxiter = 150L, check.conv = TRUE)$root,
                    error = function(e) NA_real_)
    if (!is.finite(tau) || tau <= L || s1 + tau <= s1) return(taylorFallback())
    denom <- -expm1(-tau)
    slope.gap <- 2*(tau - t0)
    if (growing) {
      coef <- slope.gap * exp(-tau)/denom
      value <- function(ds) {
        # Scale the growing exponential by exp(-tau) before evaluation, including at the join.
        term <- if (ds < 1e-3) ds^2*(0.5 + ds*(1/6 + ds*(1/24 + ds/120)))*exp(-tau) else
          exp(ds - tau)*(-expm1(-ds)) - ds*exp(-tau)
        f1 + p1*ds + slope.gap*term/denom
      }
      family <- "growing"
      linear <- p1 - coef
    } else {
      coef <- slope.gap/denom
      value <- function(ds) {
        term <- if (ds < 1e-3) ds^2*(0.5 - ds*(1/6 - ds*(1/24 - ds/120))) else ds + expm1(-ds)
        f1 + p1*ds + coef*term
      }
      family <- "decaying"
      linear <- p1 + coef
    }
    w2 <- (s1 + tau)^2
    h2 <- value(tau)
    if (!all(is.finite(c(linear, coef, w2, h2))) || abs(h2 - w2) > 1e-9 * max(1, w2)) return(taylorFallback())
    c(splice, list(family = family, tau = tau, linear = linear, coef = coef, value = value))
  }

  # Use a centred value formula and the exact score inside its splice, including after a bridge fallback.
  outer <- function(s, sp) {
    ds <- s - sp$s1
    if (sp$family == "taylor") return(-0.5 * (sp$f1 + ds * (sp$p1 + 0.5 * sp$curvature * ds)))
    if (ds >= sp$tau) return(-0.5 * s^2)
    -0.5 * sp$value(ds)
  }
  if (d > 1L) {
    fallback <- logical(nrow(mu))
    out <- vapply(seq_len(nrow(mu)), function(i) {
      target <- mu[i, ]
      delta <- target - wm
      t <- sqrt(sum(delta^2))
      if (t == 0) return(evaluate(target)$logelr)
      if (strict.cut) {
        exact <- evaluate(target)$logelr
        if (exgelBelowCut(exact, fmax)) return(exact)
      }
      # Use the same splice for all targets on this ray, including feasible
      # targets beyond an interior fallback for a bounded GEL criterion.
      sp <- build(delta / t, farthest = t)
      if (is.null(sp)) exgelUnverifiedCut(fmax)
      s <- t * sp$scale
      if (s <= sp$s1) return(exgelInsideScore(if (strict.cut) exact else evaluate(target)$logelr))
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
    farthest <- max(radius)
    if (strict.cut) {
      exact <- vapply(mu[take], function(m) evaluate(m)$logelr, numeric(1L))
      agree <- exgelBelowCut(exact, fmax)
      farthest <- max(c(0, radius[!agree]))
    }
    sp <- build(v, if (fixed.cut) NULL else abs(limits[j] - wm), farthest)
    if (is.null(sp)) {
      if (!all(agree)) exgelUnverifiedCut(fmax)
      cuts[j] <- NA_real_
      logelr[take] <- exact
      next
    }
    cuts[j] <- wm + v * sp$s1/sp$scale
    if (!is.null(sp$family)) metadata[[j]] <- describe(sp, v)
    for (i in seq_along(take)) {
      s <- radius[i] * sp$scale
      logelr[take[i]] <- if (strict.cut && (agree[i] || s <= sp$s1)) exgelInsideScore(exact[i]) else
        if (s <= sp$s1) evaluate(mu[take[i]])$logelr else outer(s, sp)
    }
  }
  attr(logelr, "xlim") <- cuts
  attr(logelr, "parabola.coef") <- -0.5 * nc / sigma[1L, 1L]
  attr(logelr, "parabola.centre") <- wm
  attr(logelr, "bridge.left") <- metadata[[1L]]
  attr(logelr, "bridge.right") <- metadata[[2L]]
  logelr
}


exgelSample <- function(z, gamma, type, args, prepared) {
  if (!prepared) {
    z <- as.matrix(z)
    if (!is.numeric(z) || is.complex(z) || !nrow(z) || !ncol(z))
      stop("z must be a non-empty numeric vector or matrix.")
  }

  # The dispatcher may supply a score-scale transformation or select the
  # quartic estimator. Neither option is forwarded to the underlying solver.
  private <- args[intersect(c(".score.transform", ".quartic"), names(args))]
  args[names(private)] <- NULL
  transform <- private$.score.transform
  if (!is.null(transform) && !is.function(transform)) stop(".score.transform must be a function.")
  if (!prepared) {
    options <- gelEstimator("CR", gamma, isTRUE(private$.quartic), aliases = TRUE)
    gamma <- options$gamma
    if (options$solver == "EuL") stop("Euclidean likelihood requires no extrapolation.")
    # ExGEL has historically promoted an explicit scalar EL request for vector moments.
    type <- if (options$solver == "EL") elDimension(if (ncol(z) > 1L) "EL1" else type, ncol(z)) else options$solver
  }
  quartic <- type == "QEL"
  scalar <- type == "EL0"

  # Use one set of processed counts for the geometry and all exact fits. GEL and the
  # reductions below pass prepared counts; extrapolation requires positive ones.
  n <- nrow(z)
  # An explicit newton.control$verbose takes precedence over verbose, as in every estimator.
  verbose <- if ("verbose" %in% names(args)) args[["verbose"]] else FALSE
  newton.control <- args[["newton.control"]]
  if (is.list(newton.control) && "verbose" %in% names(newton.control)) verbose <- newton.control$verbose
  ct <- args$ct
  if (!prepared) {
    control <- args$weight.control
    control$allow.negative <- FALSE
    ct <- do.call(processWeights, c(list(ct = ct, n = n, verbose = isTRUE(verbose)), control))$ct
  }
  active <- which(ct != 0)
  z <- z[active, , drop = FALSE]
  ct <- ct[active]
  if (!prepared && any(!is.finite(z))) stop("Extrapolation requires finite observations on the positive-weight support.")
  total <- sum(ct)
  # Subset observation-specific controls along with their observations.
  if (length(args$shift) == n && n > 1L) args$shift <- args$shift[active]
  for (field in c("lower", "upper")) {
    if (length(args$log.control[[field]]) == n && n > 1L)
      args$log.control[[field]] <- args$log.control[[field]][active]
  }
  args[c("ct", "mu", "z", "deriv", "return.weights")] <- NULL
  order <- args$log.control$order
  ordinary.el <- !quartic && gamma == -1 && is.null(transform) && all(args$shift == 0) &&
    (is.null(order) || is.na(order) || order == 0)
  fit.args <- args
  fit.args[c("verbose", "newton.control", "weight.control")] <- NULL
  # Brent's method ignores a starting multiplier; warn once, not at every evaluation.
  if (scalar && !is.null(fit.args$lambda.init)) {
    warning("lambda.init is ignored: without ratio bounds, EL0 finds lambda by Brent's method within a bracket.", call. = FALSE)
    fit.args$lambda.init <- NULL
  }
  fit.args <- c(list(gamma = gamma, quartic = quartic, scalar = scalar,
                     newton = newton.control, verbose = verbose, prepared = TRUE), fit.args)
  evaluate <- function(mu, deriv = FALSE, verify = FALSE) {
    check <- verify && scalar
    fit <- do.call(crFit, c(list(z = z, ct = ct, mu = mu, deriv = deriv, return.weights = check), fit.args))
    if (check && is.finite(fit$logelr)) {
      # EL0 can return a finite trial near the boundary with a non-zero exit
      # code. Check its actual probabilities before using it as a level witness.
      moment <- z[, 1L] - mu
      tolerance <- sqrt(.Machine$double.eps)
      if (any(!is.finite(fit$wts)) || any(fit$wts <= 0) || abs(sum(fit$wts) - 1) > tolerance ||
          abs(sum(fit$wts * (moment / max(abs(moment))))) > tolerance) fit$logelr <- -Inf
    }
    if (!is.null(transform)) {
      adjusted <- transform(fit, total)
      fit[c("logelr", "deriv")] <- adjusted[c("logelr", "deriv")]
    }
    fit
  }

  # The second pass removes the rounding errors of the first one, which grow with the sample.
  centre <- drop(crossprod(ct / total, z))
  centre <- centre + drop(crossprod(ct / total, sweep(z, 2L, centre, "-")))
  centered <- sweep(z, 2L, centre, "-")
  # Directions of linearly dependent moments contain only rounding errors, which are proportional to the size of the
  # original values. In these units, an error is at most 8 eps per entry, and the decomposition of n rows adds up to
  # n eps times the largest singular value, as in removeRounding() in momentChecks.cpp.
  scale <- apply(abs(z), 2L, max) + abs(centre)
  scale[scale == 0] <- 1
  scaled <- sweep(centered, 2L, scale, "/")
  decomposition <- svd(scaled, nu = 0L)
  noise <- .Machine$double.eps * (8 * sqrt(length(z)) + nrow(z) * decomposition$d[1L])
  rank <- max(any(centered != 0), sum(decomposition$d > noise))
  # A target may lie off the span of the data by sqrt(eps) relative to their spread, or by the rounding error of a
  # computed mean, which can reach n eps.
  spread <- apply(abs(centered), 2L, max)
  spread[spread == 0] <- 1
  tolerance <- pmax(sqrt(.Machine$double.eps) * spread / scale, n * .Machine$double.eps)

  list(z = z, ct = ct, centre = centre, evaluate = evaluate, type = type, gamma = gamma, rank = rank, scaled = scaled,
       scale = scale, tolerance = tolerance, basis = decomposition$v, singular = decomposition$d,
       args = c(list(ct = ct), args, private), quartic = quartic, transformed = !is.null(transform), ordinary.el = ordinary.el)
}

# Vector moments: ordinary EL needs no continuation up to the cut-off; beyond it, 'criterion' (exgelTaylor or exgelWald)
# is evaluated in whitened coordinates. The continuation along a ray is affine-invariant, but the numerical search for the
# splice is not: if the cloud of moments is thin compared with its distance from the target, the rounding errors in the
# original coordinates exceed the tolerance of the search.
exgelWhiten <- function(criterion, setup, targets, control, fmax, strict.cut) {
  logelr <- rep(NA_real_, nrow(targets))
  if (strict.cut && setup$rank == ncol(targets))
    logelr <- apply(targets, 1L, function(m) setup$evaluate(m, verify = TRUE)$logelr)
  beyond <- !exgelBelowCut(logelr, fmax)
  if (!any(beyond)) return(logelr)
  reduced <- exgelReduce(setup, targets[beyond, , drop = FALSE])
  control$fmax <- fmax
  continued <- criterion(reduced$z, reduced$mu, setup$gamma, setup$type, control, reduced$args, prepared = TRUE, white = TRUE)
  logelr[beyond] <- as.numeric(continued)
  fallback <- attr(continued, "taylor.fallback")
  if (!is.null(fallback)) attr(logelr, "taylor.fallback") <- replace(logical(nrow(targets)), beyond, fallback)
  logelr
}

exgelReduce <- function(setup, targets) {
  if (!setup$rank) stop(gelFailure("There must be at least two unique observations for extrapolation."))
  # Work in the effective affine span when moments are redundant. A ray leaving
  # that span starts outside the hull and has no interior splice. The coordinates of
  # the span are the principal ones, divided by their root mean squares.
  basis <- setup$basis[, seq_len(setup$rank), drop = FALSE]
  scaled <- sweep(sweep(targets, 2L, setup$centre, "-"), 2L, setup$scale, "/")
  reduced <- scaled %*% basis
  residual <- sweep(scaled - reduced %*% t(basis), 2L, setup$tolerance, "/")
  remoteness <- .Machine$double.eps * rowSums(sweep(scaled, 2L, setup$tolerance, "/")^2)
  if (any(rowSums(residual^2) > pmax(1, remoteness)))
    stop(gelFailure("Extrapolation targets must lie in the affine span of the positive-weight observations."))
  size <- setup$singular[seq_len(setup$rank)] / sqrt(nrow(setup$scaled))
  args <- setup$args
  if (length(args$lambda.init) == ncol(setup$z))
    args$lambda.init <- size * drop(crossprod(basis, setup$scale * args$lambda.init))
  list(z = sweep(setup$scaled %*% basis, 2L, size, "/"), mu = sweep(reduced, 2L, size, "/"), args = args)
}

exgelTargets <- function(mu, d) {
  if (!is.numeric(mu) || is.complex(mu) || any(!is.finite(mu)))
    stop("Extrapolation requires finite numeric targets.")
  if (is.null(dim(mu))) {
    if (length(mu) %% d) stop("Target length must be a multiple of the sample dimension.")
    mu <- matrix(mu, ncol = d)
  }
  if (!is.matrix(mu) || ncol(mu) != d) stop("mu must have d columns.")
  mu
}

exgelCutLevel <- function(control, d) {
  if (length(control$fmax) != 1L || !(is.numeric(control$fmax) || is.na(control$fmax)))
    stop("fmax must be one numeric value.")
  fmax <- control$fmax
  if (!is.finite(fmax)) {
    p <- if (is.na(control$p)) 0.999 else control$p
    df <- if (is.na(control$df)) d else control$df
    fmax <- stats::qchisq(p, df)
  }
  if (!is.finite(fmax) || fmax <= 0) stop("Extrapolation requires a positive, finite cut-off.")
  fmax
}

exgelLimits <- function(xlim) {
  if (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim)) || xlim[1L] == xlim[2L])
    stop("Supply two distinct finite numeric limits, or xlim='auto'.")
  sort(unname(xlim))
}

exgelBoxRadius <- function(z, centre, direction) {
  search <- which(direction != 0)
  min(vapply(search, function(j) {
    bound <- if (direction[j] > 0) max(z[, j]) else min(z[, j])
    (bound - centre[j]) / direction[j]
  }, numeric(1L)))
}

exgelUsable <- function(fit, transformed = FALSE, strict = FALSE, direction = 1, type = "EL") {
  sign <- if (type == "EL0") direction else 1
  is.finite(fit$logelr) && length(fit$deriv) == 2L && all(is.finite(fit$deriv)) &&
    (!(transformed || strict) || fit$deriv[2L] < 0) && (!strict || sign * fit$deriv[1L] < 0)
}

exgelBelowCut <- function(score, level) is.finite(score) & -2 * score <= level

exgelInsideScore <- function(score) {
  if (any(!is.finite(score))) stop(gelFailure("Could not verify the exact likelihood score inside the splice."))
  score
}

exgelUnverifiedCut <- function(level) {
  stop(gelFailure(paste0("Could not verify the requested EL cut-off (", format(level), ") on a ray that needs continuation.")))
}

exgelInteriorCut <- function(ray, radius, usable = exgelUsable) {
  for (i in seq_len(24L)) {
    fit <- ray(radius, deriv = TRUE)
    if (radius > 0 && usable(fit)) return(list(radius = radius, fit = fit))
    radius <- 0.75 * radius
  }
  stop(gelFailure("Could not verify an interior GEL splice with two finite derivatives."))
}

exgelRayCut <- function(ray, upper, level, usable = exgelUsable, extend = FALSE, strict = FALSE) {
  if (!is.finite(upper) || upper <= 0)
    stop(gelFailure("Could not find a positive, finite range for the extrapolation ray."))
  lower <- 0
  objective <- function(radius) -2 * ray(radius)$logelr - level
  f.lower <- objective(0)
  if (!is.finite(f.lower) || f.lower >= 0)
    stop(gelFailure("Could not evaluate the selected estimator at the weighted mean."))

  # Quartic EL is defined beyond the hull, so the data box need not bound a
  # level search. For probability-based GEL the same box is a geometric bound.
  if (extend) {
    for (i in seq_len(36L)) {
      value <- objective(upper)
      next.upper <- 2 * upper
      if (!is.finite(value) || value >= 0 || !is.finite(next.upper)) break
      upper <- next.upper
    }
  }

  # Find a finite bracket for the chosen level. For ordinary EL, keep a
  # verified endpoint on the high side so continuation cannot lower the barrier.
  tried.root <- FALSE
  level.tol <- if (strict) 1e-8 * max(1, level) else 1e-7 * max(1, level)
  guard <- if (strict) 32 * .Machine$double.eps * level else 0
  goal <- 4 * guard
  best <- NULL
  best.error <- level.tol
  for (i in seq_len(if (strict) 64L else 36L)) {
    middle <- lower + (upper - lower)/2
    if (middle == lower || middle == upper) break
    value <- objective(middle)
    if (!is.finite(value)) {
      upper <- middle
    } else if (value >= 0) {
      if ((!strict || !tried.root) && value >= guard) {
        tried.root <- TRUE
        tol <- max(.Machine$double.xmin, (if (strict) .Machine$double.eps else 1e-12) * min(1, middle))
        root <- tryCatch(brentZero(function(radius) objective(radius) - guard, c(lower, middle),
                                  f_lower = f.lower - guard, f_upper = value - guard,
                                  tol = tol, maxiter = 150L)$root, error = function(e) NA_real_)
        if (is.finite(root) && root > 0) {
          fit <- ray(root, deriv = TRUE)
          difference <- -2 * fit$logelr - level
          if (usable(fit) && abs(difference) <= level.tol && (!strict || difference >= 0)) {
            candidate <- list(radius = root, fit = fit)
            if (!strict || difference <= goal) return(candidate)
            if (difference < best.error) {
              best <- candidate
              best.error <- difference
            }
          }
          if (!strict) return(exgelInteriorCut(ray, 0.9 * root, usable))
          if (is.finite(difference) && difference < 0 && root > lower) {
            lower <- root
            f.lower <- difference
          } else if (root > lower) {
            upper <- root
            next
          }
        }
      }
      if (strict && value <= best.error) {
        fit <- ray(middle, deriv = TRUE)
        difference <- -2 * fit$logelr - level
        if (usable(fit) && difference >= 0 && difference <= best.error) {
          best <- list(radius = middle, fit = fit)
          best.error <- difference
          if (difference <= goal) return(best)
        }
      }
      upper <- middle
    } else {
      lower <- middle
      f.lower <- value
    }
  }
  if (strict) return(best)
  exgelInteriorCut(ray, 0.9 * lower, usable)
}
