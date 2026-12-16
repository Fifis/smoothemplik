#' Smoothed Empirical Likelihood function value
#'
#' Evaluates SEL function for a given moment function at a certain parameter value.
#'
#' @param rho The moment function depending on parameters and data (and potentially other parameters).
#'   Returns a numeric vector or a numeric matrix with one observation per row.
#' @param theta A parameter at which the moment function is evaluated.
#' @param data A data object on which the moment function is computed.
#' @param type The default `"EL"` selects `"EL0"` for scalar moments and `"EL1"`
#'   for vector moments. Use `"EuL"` for Euclidean likelihood. `"EL0"` is *strongly*
#'   recommended for 1-dimensional moment functions because it is faster and more robust:
#'   it searches for the Lagrange multiplier directly and has nice fail-safe options
#'   for convex hull failure. Use `"ET"`, `"HD"`, or `"CR"` for
#'   exponential tilting, Hellinger distance, or general Cressie--Read likelihood.
#' @param gamma Power passed to [CR()] when `type = "CR"`.
#'   With extrapolation, `"EL"`, `"ET"`, and `"HD"` also stand for
#'   their powers. For other types, an explicitly supplied `gamma` is passed to the moment function.
#' @param criterion Score to aggregate for `type = "CR"`. The default
#'   `"discrepancy"` uses the exact local Cressie--Read discrepancy.
#'   `"gel"` uses the centred local GEL criterion. For other types,
#'   an explicitly supplied `criterion` is passed to the moment function.
#' @param sel.weights Either a matrix with valid kernel smoothing weights with rows adding up to 1,
#'   or a function that computes the kernel weights based on the `data` argument passed to `...`.
#' @param weight.control Passed to [GEL()].
#' @param chull.fail Passed to [GEL()].
#' @param exgel.control Splice controls passed to [GEL()] for Taylor or Wald extrapolation.
#' @param scale Logical. Apply [GEL()]'s moment scaling separately to each local fit.
#'   If `rho` also takes an argument named `scale`, supply it through the moment function itself.
#' @param kernel.args A list of arguments passed to `kernelWeights()` if
#'   `sel.weights` is a function.
#' @param minus If TRUE, returns SEL times -1 (for optimisation via minimisation).
#' @param cores The number of cores used by `parallel::mclapply` to speed up the computation.
#' @param chunks The number of chunks into which the weight matrix is split for memory saving.
#' One chunk is good for sample sizes 2000 and below. If equal to the number of observations, then,
#' the smoothed likelihoods are computed in series, which saves memory but computes kernel weights at
#' every step of a loop, increasing CPU time.
#' If `cores` is greater than 1, parallelisation occurs within each chunk.
#' @param sparse Logical: convert the weight matrix to a sparse one?
#' @param verbose If `TRUE`, a progress bar is made to display the evaluation progress in case partial or full memory saving is in place.
#' @param bad.value Replace non-finite individual SEL values with this value.
#'   May be useful if the optimiser does not allow specific non-finite values (like L-BFGS-B).
#' @param attach.attributes If `"none"`, returns just the sum of expected likelihoods;
#' otherwise, attaches certain attributes for diagnostics:
#' `"ELRs"` for expected likelihoods,
#' `"residuals"` for the residuals (moment function values),
#' `"lam"` for the Lagrange multipliers lambda in the EL problems,
#' `"nabla"` for d/d(lambda)EL (should be close to zero because this must be true for any `theta`),
#' `"exitcode"` for the `EL` exit codes (0 for success),
#' `"probabilities"` for the matrix of weights (very large, not recommended for sample sizes larger than 2000).
#' @param ... Passed to `rho`.
#'
#' @details
#' Each kernel row defines an empirical reference distribution for a local
#' moment problem. Smith (2007a, Section 3.3) profiles the normalisation and
#' moment multipliers to obtain the exact local Cressie--Read discrepancy
#' \eqn{D_i}. Smith (2007b, Section 3) aggregates the local GEL score
#' \eqn{Q_i=\max_\lambda\sum_j w_{ij}\rho_\gamma(\lambda^\top g_j)}.
#' At a fixed parameter value the two profiles give the same fitted row
#' probabilities. Their nonlinear relation can change the outer estimate
#' when the scores are summed. The function returns \eqn{-\sum_i N_iD_i}
#' by default or \eqn{-\sum_i N_iQ_i} with `criterion = "gel"`, where
#' \eqn{N_i} is the total processed count for the row (one by default).
#' Taylor and Wald extrapolation continue the selected criterion before the
#' row scores are summed. In this mode, fitted probabilities and optimiser
#' diagnostics are unavailable. `SEL()` is an alias for `smoothEmplik()`.
#'
#' @references
#' Smith, R. J. (2007a). Efficient information theoretic inference for conditional
#' moment restrictions. *Journal of Econometrics*, 138(2), 430--460.
#' [doi:10.1016/j.jeconom.2006.05.004](https://doi.org/10.1016/j.jeconom.2006.05.004).
#'
#' Smith, R. J. (2007b). Local GEL methods for conditional moment restrictions.
#' In *The Refinement of Econometric Estimation and Test Procedures*, 100--122.
#' [doi:10.1017/CBO9780511493157.007](https://doi.org/10.1017/CBO9780511493157.007).
#'
#' @return A scalar with the SEL value and, if requested, attributes containing the diagnostic information attached to it.
#' @export
#'
#' @examples
#' set.seed(1)
#' x <- sort(rlnorm(50))
#' # Heteroskedastic DGP
#' y <- abs(1 + 1*x + rnorm(50) * (1 + x + sin(x)))
#' mod.OLS <- lm(y ~ x)
#' rho <- function(theta, ...) y - theta[1] - theta[2]*x  # Moment fn
#' w <- kernelWeights(x, PIT = TRUE, bw = 0.25, kernel = "epanechnikov")
#' w <- w / rowSums(w)
#' image(x, x, w, log = "xy")
#' theta.vals <- list(c(1, 1), coef(mod.OLS))
#' SEL <- function(b, ...) smoothEmplik(rho = rho, theta = b, sel.weights = w, ...)
#' sapply(theta.vals, SEL) # Smoothed empirical likelihood
#' # SEL maximisation
#' ctl <- list(fnscale = -1, reltol = 1e-6, ndeps = rep(1e-5, 2),
#'             trace = 1, REPORT = 5)
#' b.init <- coef(mod.OLS)
#' b.init <- c(1.790207, 1.007491)  # Only to speed up estimation
#' b.SEL <- optim(b.init, SEL, method = "BFGS", control = ctl)
#' print(b.SEL$par) # Closer to the true value (1, 1) than OLS
#' plot(x, y)
#' abline(1, 1, lty = 2)
#' abline(mod.OLS, col = 2)
#' abline(b.SEL$par, col = 4)
#'
#' # Euclidean likelihood
#' SEuL <- function(b, ...)  smoothEmplik(rho = rho, theta = b,
#'                                        type = "EuL", sel.weights = w, ...)
#' b.SEuL <- optim(coef(mod.OLS), SEuL, method = "BFGS", control = ctl)
#' abline(b.SEuL$par, col = 3)
#' cbind(SEL = b.SEL$par, SEuL = b.SEuL$par)
#'
#' # Now we start from (0, 0), for which an extension is necessary
#' # because all residuals at this starting value are positive and the
#' # unmodified EL ratio for the test of equality to 0 is -Inf
#' if (FALSE) {
#' SEL(c(0, 0))
#' SEL(c(0, 0), chull.fail = "adjusted")
#' SEL(c(0, 0), chull.fail = "adjusted2")
#' SEL(c(0, 0), chull.fail = "balanced")
#'
#' # The next example is very slow; approx. 1 minute
#' # Experiment: a small bandwidth so that the spanning condition should fail often
#' # It yields an appalling estimator
#' w <- kernelWeights(x, PIT = TRUE, bw = 0.15, kernel = "epanechnikov")
#' w <- w / rowSums(w)
#' b.SELa <- optim(c(0, 0), SEL, chull.fail = "adjusted",
#'                 method = "BFGS", control = ctl)
#' w <- kernelWeights(x, PIT = TRUE, bw = 0.15, kernel = "epanechnikov")
#' w <- w / rowSums(w)
#' # In this sense, Euclidean likelihood is robust to convex hull violations
#' b.SELu <- optim(c(0, 0), SEuL, method = "BFGS", control = ctl)
#' b0grid <- seq(-1.5, 7, length.out = 51)
#' b1grid <- seq(-1.5, 4.5, length.out = 51)
#' bgrid <- as.matrix(expand.grid(b0grid, b1grid))
#' fi <- function(i) smoothEmplik(rho, bgrid[i, ], sel.weights = w, type = "EL0",
#'                   chull.fail = "adjusted")
#' ncores <- max(floor(parallel::detectCores()/2 - 1), 1)
#' chk <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")  # Limit to 2 cores for CRAN checks
#' if (nzchar(chk) && chk == "TRUE") ncores <- min(ncores, 2L)
#' selgrid <- unlist(parallel::mclapply(1:nrow(bgrid), fi, mc.cores = ncores))
#' selgrid <- matrix(selgrid, nrow = length(b0grid))
#' probs <- c(0.25, 0.5, 0.75, 0.8, 0.9, 0.95, 0.99, 1-10^seq(-4, -16, -2))
#' levs <- qchisq(probs, df = 2)
#' # levs <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000)
#' labs <- round(levs, 1)
#' cols <- rainbow(length(levs), end = 0.7, v = 0.7)
#' oldpar <- par(mar = c(4, 4, 2, 0) + .1)
#' selgrid2 <- -2*(selgrid - max(selgrid, na.rm = TRUE))
#' contour(b0grid, b1grid, selgrid2, levels = levs,
#'         labels = labs, col = cols, lwd = 1.5, bty = "n",
#'         main = "'Safe' likelihood contours", asp = 1)
#' image(b0grid, b1grid, log1p(selgrid2))
#' # The narrow lines are caused by the fact that if two observations are close together
#' # at the edge, the curvature at that point is extreme
#'
#' # The same with Euclidean likelihood
#' seulgrid <- unlist(parallel::mclapply(1:nrow(bgrid), function(i)
#'   smoothEmplik(rho, bgrid[i, ], sel.weights = w, type = "EuL"),
#'     mc.cores = ncores))
#' seulgrid <- matrix(seulgrid, nrow = length(b0grid))
#' seulgrid2 <- -50*(seulgrid - max(seulgrid, na.rm = TRUE))
#' par(mar = c(4, 4, 2, 0) + .1)
#' contour(b0grid, b1grid, seulgrid2, levels = levs,
#'         labels = labs, col = cols, lwd = 1.5, bty = "n",
#'         main = "'Safe' likelihood contours", asp = 1)
#' image(b0grid, b1grid, log1p(seulgrid2))
#' par(oldpar)
#' }
smoothEmplik <- function(rho, theta, data, sel.weights = NULL,
                         type = c("EL", "EL0", "EL1", "EuL", "ET", "HD", "CR", "QEL"),
                         chull.fail = c("none", "taylor", "wald", "adjusted", "adjusted2", "balanced"),
                         kernel.args = list(bw = NULL, kernel = "epanechnikov", order = 2, PIT = TRUE, sparse = TRUE),
                         weight.control = list(renormalise = TRUE, tolerance = 0, truncate.to = 0),
                         minus = FALSE,
                         cores = 1, chunks = NULL, sparse = FALSE, verbose = FALSE,
                         bad.value = -Inf,
                         attach.attributes = c("none", "all", "ELRs", "residuals", "lam", "nabla", "exitcode", "probabilities"),
                         ..., gamma = -1, criterion = c("discrepancy", "gel"), exgel.control = list(), scale = TRUE
) {
  type       <- match.arg(type)
  chull.fail <- match.arg(chull.fail)
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be TRUE or FALSE.")
  extrapolate <- chull.fail %in% c("taylor", "wald")
  if (type == "CR") {
    if (extrapolate) gamma <- exgelGamma(gamma) else validateCRGamma(gamma)
  }
  checkGELAdjustment(chull.fail, type == "EuL" || (type == "CR" && gamma == 1))
  # Reserve the new controls for CR while preserving existing moment-function arguments.
  if (type == "CR") {
    criterion <- match.arg(criterion)
    rho.series <- rho(theta, data, ...)
  } else {
    rho.series <- if (missing(gamma) && missing(criterion)) {
      rho(theta, data, ...)
    } else if (missing(gamma)) {
      rho(theta, data, ..., criterion = criterion)
    } else if (missing(criterion)) {
      rho(theta, data, ..., gamma = gamma)
    } else {
      rho(theta, data, ..., gamma = gamma, criterion = criterion)
    }
    criterion <- "discrepancy"
  }

  # First-aid kit: abort if something is not finite
  if (any(!is.finite(rho.series))) {
    if (!minus) return(bad.value) else return(-bad.value)
  }

  if (type == "EL") type <- if (NCOL(rho.series) == 1) "EL0" else "EL1"
  n <- NROW(rho.series)  # length or nrow
  if (is.null(chunks)) chunks <- ceiling(n / 2000)
  if (any("none" %in% attach.attributes)) attach.attributes <- "none"
  if (isTRUE(attach.attributes)) attach.attributes <- "all"
  # Special treatment for attach.probs because this is passed to the weighted(EuL|EL0) call to same memory
  attach.probs <- ("probabilities" %in% attach.attributes) | isTRUE(attach.attributes == "all")

  # Since SEL is a non-parametric method and relies on smoothing with kernel weights,
  # using large matrices for large problems can be inefficient
  # Instead, we allow chunking and gradual weight matrix build-up
  if (chunks < 1 || chunks > n)
    stop("smoothEmplik: 'chunks' must be an integer between 1 and the sample size n.")
  if (!is.function(sel.weights) && chunks > 1) {
    stop("smoothEmplik: When chunks > 1, 'sel.weights' must be a function returning weights for given indices (to avoid storing all weights at once).")
  }
  # Accept function, list, matrix, or sparse Matrix
  if (!is.null(sel.weights) && !is.function(sel.weights) && !(is.list(sel.weights) || is.matrix(sel.weights) ||
        inherits(sel.weights, "dgCMatrix") || inherits(sel.weights, "dgeMatrix"))) {
    stop("smoothEmplik: 'sel.weights' must be a function, a list, or a matrix of weights.")
  }

  if (chunks == 1) {
    chunk.list <- list(1:n)
  } else if (chunks == n) {
    chunk.list <- as.list(1:n)
  } else {
    group <- cut(seq_len(n), breaks = chunks, labels = FALSE)
    chunk.list <- split(seq_len(n), group)
  }

  # Optionally sparsify an already-supplied dense matrix
  if ((is.matrix(sel.weights) || inherits(sel.weights, "dgeMatrix")) && isTRUE(sparse)) {
    sel.weights <- Matrix::Matrix(sel.weights, sparse = TRUE)
  }

  # Use the same inner arguments for dense and indexed weight rows.
  inner.args <- list(type = type, chull.fail = chull.fail, weight.control = weight.control, return.weights = attach.probs, scale = scale)
  if (type == "CR") inner.args$gamma <- gamma
  if (extrapolate) {
    inner.args$exgel.control <- exgel.control
    # Transform the exact profile before the splice is chosen. A continued
    # discrepancy can leave the domain of the local GEL transformation.
    if (criterion == "gel" && gamma != -1) {
      inner.args$.score.transform <- function(fit, total) crLocalGELFit(fit, gamma, total)
    }
  }

  eval_one <- function(wrow) {
    # Subset whole observations for compact rows, retaining all moment columns.
    if (is.list(wrow) && !is.null(wrow$idx) && !is.null(wrow$ct)) {
      zi <- if (is.null(dim(rho.series))) rho.series[wrow$idx] else rho.series[wrow$idx, , drop = FALSE]
      counts <- wrow$ct
    } else {
      zi <- rho.series
      counts <- as.numeric(wrow)
      if (length(counts) != n) stop("smoothEmplik: weight row has incompatible length (expected ", n, ").")
    }

    if (criterion == "gel" && any(counts < 0, na.rm = TRUE))
      stop("Local GEL requires non-negative reference weights.", call. = FALSE)
    res <- do.call(GEL, c(list(z = zi, ct = counts), inner.args))

    # Convert the fitted row before summing it. Smith's GEL score and the exact
    # discrepancy share a row optimiser, but their nonlinear transformation
    # does not commute with the outer sum.
    if (!extrapolate && criterion == "gel" && gamma != -1 && is.finite(res$logelr)) {
      total <- attr(res, "total.count", exact = TRUE)
      res$logelr <- crLocalGELScore(res$logelr, gamma, total)
    }
    res
  }

  # Storage for per-point EL evaluations
  empliklist <- vector("list", n)

  # Loop over chunks
  for (k in seq_along(chunk.list)) {
    inds <- chunk.list[[k]]
    # Build weights for this chunk
    wobj <- if (!is.function(sel.weights)) {
      sel.weights
    } else {
      # Expect: either a matrix (length(inds) x n) OR a list of length length(inds),
      # where each element has $idx, $ct (as produced by getSELWeights()/sparseVectorToList()).
      suppressWarnings(sel.weights(inds, data))
    }
    # Two supported shapes: matrix/sparseMatrix OR list
    if (is.matrix(wobj) || inherits(wobj, "dgCMatrix") || inherits(wobj, "dgeMatrix")) {
      if (nrow(wobj) != length(inds) || ncol(wobj) != n)
        stop("smoothEmplik: sel.weights returned a matrix with incompatible dimensions.")
      # Apply evaluator row-wise
      if (cores > 1) {
        empliklist[inds] <- parallel::mclapply(seq_len(nrow(wobj)), function(ii) eval_one(wobj[ii, ]), mc.cores = cores)
      } else {
        empliklist[inds] <- lapply(seq_len(nrow(wobj)), function(ii) eval_one(wobj[ii, ]))
      }
    } else if (is.list(wobj)) {
      # Either a single list (when length(inds) == 1) or a list per i in inds
      if (length(inds) == 1 && !is.null(wobj$idx) && !is.null(wobj$ct)) {
        empliklist[[inds]] <- eval_one(wobj)
      } else {
        if (length(wobj) != length(inds))
          stop("smoothEmplik: sel.weights returned a list of wrong length for this chunk.")
        if (cores > 1) {
          empliklist[inds] <- parallel::mclapply(wobj, eval_one, mc.cores = cores)
        } else {
          empliklist[inds] <- lapply(wobj, eval_one)
        }
      }
    } else {
      stop("smoothEmplik: sel.weights returned an unsupported type (must be function, list, or matrix).")
    }

    if (verbose) cat(sprintf("smoothEmplik: processed chunk %d/%d.\n", k, length(chunk.list)))
  }

  log.ELR.values <- unlist(lapply(empliklist, "[[", "logelr"))
  if (any(bad <- !is.finite(log.ELR.values))) log.ELR.values[bad] <- bad.value
  if (minus) log.ELR.values <- -log.ELR.values
  log.SELR <- sum(log.ELR.values)
  ret <- log.SELR
  if (isTRUE(attach.attributes == "none")) return(ret)
  aa <- isTRUE(attach.attributes == "all")

  if ("ELRs" %in% attach.attributes || aa) attr(ret, "ELRs") <- log.ELR.values
  if ("residuals" %in% attach.attributes || aa) attr(ret, "residuals") <- rho.series
  if ("lam" %in% attach.attributes || aa) attr(ret, "lam") <- unlist(lapply(empliklist, "[[", "lam"))
  if ("nabla" %in% attach.attributes || aa)
    attr(ret, "nabla") <- unlist(lapply(empliklist, function(fit) {
      if (is.null(fit$gradnorm)) fit$f.root else fit$gradnorm
    }))
  if ("exitcode" %in% attach.attributes || aa) attr(ret, "exitcode") <- unlist(lapply(empliklist, "[[", "exitcode"))
  if (attach.probs) attr(ret, "probabilities") <- lapply(empliklist, "[[", "wts")

  return(ret)
}



#' @rdname smoothEmplik
#' @export
SEL <- smoothEmplik


crLocalGELScore <- function(logelr, gamma, total) {
  discrepancy <- max(0, -logelr / total)
  if (discrepancy == 0) return(0)
  if (gamma == 0) return(total * expm1(-discrepancy))

  # Invert D = (S^(-gamma) - 1) / (gamma * (gamma + 1)) and recover
  # the negative centred GEL score (S - 1) / (gamma + 1).
  power <- gamma + 1
  delta <- (gamma * discrepancy) * power
  log.mass <- if (delta == 0) {
    -power * discrepancy
  } else if (is.infinite(delta) && delta > 0) {
    -(log(abs(gamma)) + log(abs(power)) + log(discrepancy)) / gamma
  } else {
    -log1p(max(-1, delta)) / gamma
  }
  total * (expm1(log.mass) / power)
}


crLocalGELFit <- function(fit, gamma, total) {
  score <- fit$logelr
  if (!is.finite(score)) return(fit)
  discrepancy <- max(0, -score / total)
  power <- gamma + 1
  delta <- (gamma * discrepancy) * power
  if (delta <= -1) {
    fit$logelr <- -Inf
    return(fit)
  }
  fit$logelr <- crLocalGELScore(score, gamma, total)

  # Differentiate the local criterion with respect to the exact log-ratio,
  # then apply the chain rule along the extrapolation ray.
  if (length(fit$deriv) == 2L) {
    log.base <- if (is.infinite(delta)) log(abs(gamma)) + log(abs(power)) + log(discrepancy) else log1p(delta)
    log.slope <- if (delta == 0) -power^2 * discrepancy else -(power / gamma) * log.base
    first <- exp(log.slope)
    second <- exp(log.slope - log.base) * power^2 / total
    fit$deriv <- c(first * fit$deriv[1L], first * fit$deriv[2L] + second * fit$deriv[1L]^2)
  }
  fit
}


#' Convert a weight vector to list
#'
#' This function saves memory (which is crucial in large samples) and allows one to speed up the code by minimising the number of
#' time-consuming subsetting operations and memory-consuming matrix multiplications. We do not want to rely on extra packages for
#' sparse matrix manipulation since the EL smoothing weights are usually fixed at the beginning, and need not be recomputed dynamically,
#' so we recommend applying this function to the rows of a matrix. In order to avoid numerical instability, the weights are trimmed
#' at `0.01 / length(x)`. Using too much trimming may cause the spanning condition to fail (the moment function values can have the same sign in some neighbourhoods).
#'
#' @param x A numeric vector or matrix (with many close-to-zero elements).
#' @param trim A trimming function that returns a threshold value below which the weights are ignored. In common applications, this function should tend to 0 as the length of `x` increases.
#' @param renormalise Logical: renormalise the sum of weights to one after trimming?
#'
#' @return A list with indices and values of non-zero elements.
#' @export
#'
#' @examples
#' set.seed(1)
#' m <- round(matrix(rnorm(100), 10, 10), 2)
#' m[as.logical(rbinom(100, 1, 0.7))] <- 0
#' sparseVectorToList(m[, 3])
#' sparseMatrixToList(m)
sparseVectorToList <- function(x, trim = NULL, renormalise = FALSE) {
  if (is.null(trim)) trim <- function(x) rep(2*.Machine$double.eps, length(x))
  idx <- which(x >= trim(x))
  x <- x[idx]
  if (renormalise) x <- x / sum(x)
  return(list(idx = idx, ct = x))
}

#' @rdname sparseVectorToList
#' @export
sparseMatrixToList <- function(x, trim = NULL, renormalise = FALSE)
  apply(x, 1, sparseVectorToList, trim = trim, renormalise = renormalise)

#' Construct memory-efficient weights for estimation
#'
#' This function constructs SEL weights with appropriate trimming for numerical stability and optional renormalisation so that the sum of the weights be unity
#'
#' @param x A numeric vector (with many close-to-zero elements).
#' @param bw A numeric scalar or a vector passed to `kernelWeights`.
#' @param trim A trimming function that returns a threshold value below which the weights are ignored. In common applications, this function should tend to 0 as the length of `x` increases.
#' @param renormalise Logical; passed to `sparseVectorToList`.
#' @param ... Other arguments pased to `kernelWeights`.
#'
#' @return A list with indices of large enough elements.
#' @export
#'
#' @examples
#' getSELWeights(1:5, bw = 2, kernel = "triangular")
getSELWeights <- function(x, bw = NULL, ..., trim = NULL, renormalise = TRUE) {
  sel.weights <- kernelWeights(x, bw = bw, ...)
  sel.weights <- sel.weights / rowSums(sel.weights)
  sel.weights <- apply(sel.weights, 1, sparseVectorToList, trim = trim, renormalise = renormalise)
  return(sel.weights)
}
