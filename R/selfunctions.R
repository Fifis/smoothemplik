#' Smoothed Generalised Empirical Likelihood
#'
#' Evaluates smoothed generalised empirical likelihood for a moment function at a given parameter value.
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
#'   With extrapolation or similarity mapping, `"EL"`, `"ET"`, and `"HD"` also stand for
#'   their powers. For other types, an explicitly supplied `gamma` is passed to the moment function.
#' @param criterion Score to aggregate for `type = "CR"`. The default
#'   `"discrepancy"` uses the exact local Cressie--Read discrepancy.
#'   `"gel"` uses the centred local GEL criterion. For other types,
#'   an explicitly supplied `criterion` is passed to the moment function.
#' @param sel.weights A matrix of kernel weights, a list of weight rows, or a function of the
#'   requested row indices and `data` returning either form. A compact row has observation
#'   subscripts `idx` and one count in `ct` per selected observation, in subscript order.
#' @param weight.control Count-processing settings passed to [GEL()]. By default, each row is normalised to sum to one,
#'   and weights below `sqrt(.Machine$double.eps)` times the largest weight in the row are set to zero, as in [processWeights()].
#'   Rounding errors at the edge of a kernel can leave weights of about `1e-16`, which would otherwise extend the local convex hull.
#'   To keep all positive weights, use `list(renormalise = TRUE, tolerance = 0)`.
#'   Both the batch and row-by-row evaluators accept logical flags or their numeric equivalents, e.g. `renormalise = 1`.
#' @param chull.fail Passed to [GEL()]. For `"extended"`, the similarity
#'   mapping acts on the local moment means for each kernel row.
#' @param exgel.control Splice controls passed to [GEL()] for Taylor or Wald extrapolation.
#' @param eel.control Similarity mapping controls passed to [GEL()] for `chull.fail = "extended"`.
#' @param newton.control Newton settings passed to [GEL()] for each local fit.
#' @param scale Logical. Apply [GEL()]'s moment scaling of the continuations separately to each local fit.
#'   If `rho` also takes an argument named `scale`, supply it through the moment function itself.
#' @param force Logical. By default, the local fits that [GEL()] cannot complete stop the evaluation with one error,
#'   which states their rows, exit codes, and explanations. If `TRUE`, the error becomes a warning with the same text,
#'   and the last iterates of those fits enter the sum. A warning then also covers the last iterates with exit codes 1 to 3,
#'   which otherwise count as `bad.value`. An unfinished fit overstates its local criterion. A fit that leaves no iterate,
#'   such as [EuL()] if no weights attain the target, counts as `bad.value` without a warning in either case.
#'   If `rho` also takes an argument named `force`, supply it through the moment function itself.
#' @param kernel.args A list of arguments passed to `kernelWeights()` if
#'   `sel.weights` is a function.
#' @param minus If `TRUE`, negates the criterion for minimisation.
#' @param cores The number of cores used by `parallel::mclapply` to speed up the computation.
#' @param chunks The number of chunks into which the weight matrix is split for memory saving.
#' One chunk is good for sample sizes 2000 and below. If equal to the number of observations, then,
#' the smoothed likelihoods are computed in series, which saves memory but computes kernel weights at
#' every step of a loop, increasing CPU time.
#' If `cores` is greater than 1, parallelisation occurs within each chunk.
#' @param sparse Logical: convert the weight matrix to a sparse one?
#' @param verbose If `TRUE`, a progress bar is made to display the evaluation progress in case partial or full memory saving is in place.
#' @param bad.value Replace non-finite local criterion values with this value.
#'   May be useful if the optimiser does not allow specific non-finite values (like L-BFGS-B).
#' @param attach.attributes If `"none"`, returns just the sum of expected likelihoods;
#' otherwise, attaches certain attributes for diagnostics:
#' `"ELRs"` for expected likelihoods,
#' `"residuals"` for the residuals (moment function values),
#' `"lam"` for the Lagrange multipliers lambda in the EL problems,
#' `"nabla"` for d/d(lambda)EL (should be close to zero because this must be true for any `theta`),
#' `"exitcode"` for the exit codes of the local fits (0 for success), explained in the attribute `"message"` if any is not zero,
#' `"probabilities"` for the matrix of weights (very large, not recommended for sample sizes larger than 2000).
#' @param ... Passed to `rho`.
#'
#' @details
#' Each kernel row defines an empirical reference distribution for a local
#' moment problem. \insertCite{smith2007efficient}{smoothemplik} (Section 3.3) profiles the normalisation and
#' moment multipliers to obtain the exact local Cressie--Read discrepancy
#' \eqn{D_i}. \insertCite{smith2007local}{smoothemplik} (Section 3) aggregates the local GEL score
#' \eqn{Q_i=\max_\lambda\sum_j w_{ij}\rho_\gamma(\lambda^\top g_j)}.
#' At a fixed parameter value the two profiles give the same fitted row
#' probabilities. Their nonlinear relation can change the outer estimate
#' when the scores are summed. With `type = "CR"`, the function returns \eqn{-\sum_i N_iD_i}
#' by default or \eqn{-\sum_i N_iQ_i} with `criterion = "gel"`, where
#' \eqn{N_i} is the total processed count for the row (one by default).
#' Taylor and Wald extrapolation continue the selected criterion before the
#' row scores are summed. In this mode, fitted probabilities and optimiser
#' diagnostics are unavailable.
#'
#' With `"extended"`, each row's exact discrepancy determines its own
#' inverse image. Fitted probabilities and multipliers correspond to that
#' inverse image. For `criterion = "gel"`, the fitted discrepancy is
#' converted to the local GEL score before summing the rows. If a local
#' inverse cannot be verified, its score is replaced with `bad.value`.
#'
#' With `chull.fail = "none"` and any type except `"EuL"`, one compiled call
#' fits all the rows of a chunk, processing each row's counts as [GEL()] does.
#' The other options, and a verbose `newton.control`, which reports every
#' fit, take the slower row-by-row route through [GEL()]. Both routes give the
#' same values.
#'
#' @return The sum of the local criterion values, with diagnostic attributes if requested.
#'
#' @references
#' \insertAllCited{}
#'
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 24L
#' x <- sort(rlnorm(n))
#' # The conditional mean is 1 + x, and the error variance grows with x.
#' y <- 1 + x + (1 + x) * runif(n, -0.5, 0.5)
#' rho <- function(theta, ...) y - theta[1L] - theta[2L] * x
#' w <- kernelWeights(x, PIT = TRUE, bw = 0.7, kernel = "epanechnikov", no.dedup = TRUE)
#' w <- w / rowSums(w)
#' image(x, x, w, log = "xy")
#'
#' # Estimate the intercept with the slope fixed at one.
#' objective <- function(a, ...) SGEL(rho, theta = c(a, 1), sel.weights = w, ...)
#' interval <- c(0.75, 1.25)
#' fit <- optimise(objective, interval, maximum = TRUE, tol = 0.005)
#' b.SEuL <- optimise(objective, interval, type = "EuL", maximum = TRUE, tol = 0.005)
#' b.OLS <- mean(y - x)
#' c(OLS = b.OLS, SGEL = fit$maximum, SEuL = b.SEuL$maximum)
#' plot(x, y)
#' abline(1, 1, lty = 2)
#' abline(b.OLS, 1, col = 2)
#' abline(b.SEuL$maximum, 1, col = 3)
#' abline(fit$maximum, 1, col = 4)
#'
#' # Now we start from (0, 0), for which an extension is necessary
#' # because all residuals at this starting value are positive and the
#' # unmodified EL ratio for the test of equality to 0 is -Inf
#' if (FALSE) {
#' joint.obj <- function(b, ...) SGEL(rho, theta = b, sel.weights = w, ...)
#' joint.obj(c(0, 0))
#' joint.obj(c(0, 0), chull.fail = "adjusted")
#' joint.obj(c(0, 0), chull.fail = "adjusted2")
#' joint.obj(c(0, 0), chull.fail = "balanced")
#'
#' # Use a narrower bandwidth to illustrate local convex-hull failures.
#' w <- kernelWeights(x, PIT = TRUE, bw = 0.15, kernel = "epanechnikov")
#' w <- w / rowSums(w)
#' ctl <- list(fnscale = -1, reltol = 1e-6, ndeps = rep(1e-5, 2))
#' fit.adjusted <- optim(c(0, 0), joint.obj,
#'                       chull.fail = "adjusted", method = "BFGS", control = ctl)
#' # In this sense, Euclidean likelihood is robust to convex hull violations
#' fit.euclidean <- optim(c(0, 0), joint.obj, type = "EuL", method = "BFGS", control = ctl)
#' b0grid <- seq(-1.5, 7, length.out = 25L)
#' b1grid <- seq(-1.5, 4.5, length.out = 25L)
#' bgrid <- as.matrix(expand.grid(b0grid, b1grid))
#' fi <- function(i) SGEL(rho, bgrid[i, ], sel.weights = w, type = "EL0",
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
#'   SGEL(rho, bgrid[i, ], sel.weights = w, type = "EuL"),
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
SGEL <- function(rho, theta, data, sel.weights = NULL,
                 type = c("EL", "EL0", "EL1", "EuL", "ET", "HD", "CR", "QEL"),
                 chull.fail = c("none", "taylor", "wald", "adjusted", "adjusted2", "balanced", "extended"),
                 kernel.args = list(bw = NULL, kernel = "epanechnikov", order = 2, PIT = TRUE, sparse = TRUE),
                 weight.control = list(renormalise = TRUE),
                 minus = FALSE,
                 cores = 1, chunks = NULL, sparse = FALSE, verbose = FALSE,
                 bad.value = -Inf,
                 attach.attributes = c("none", "all", "ELRs", "residuals", "lam", "nabla", "exitcode", "probabilities"),
                 ..., gamma = -1, criterion = c("discrepancy", "gel"), exgel.control = list(), scale = TRUE,
                 newton.control = list(), eel.control = list(), force = FALSE
) {
  type       <- match.arg(type)
  chull.fail <- match.arg(chull.fail)
  options <- gelOptions(type, chull.fail, scale, gamma, eel.control, force = force)
  extrapolate <- options$extrapolate
  # Reserve the new controls for CR while preserving existing moment-function arguments.
  if (type == "CR") {
    gamma <- options$gamma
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

  # Validate the moment series once, before taking local subsets.
  if (any(!is.finite(rho.series))) {
    if (!minus) return(bad.value) else return(-bad.value)
  }

  moments <- gelData(rho.series, NULL)
  options$solver <- elDimension(options$solver, ncol(moments$z))
  n <- nrow(moments$z)
  if (is.null(chunks)) chunks <- ceiling(n / 2000)
  if (any("none" %in% attach.attributes)) attach.attributes <- "none"
  if (isTRUE(attach.attributes)) attach.attributes <- "all"
  # Special treatment for attach.probs because this is passed to the weighted(EuL|EL0) call to same memory
  attach.probs <- ("probabilities" %in% attach.attributes) | isTRUE(attach.attributes == "all")

  # Since SEL is a non-parametric method and relies on smoothing with kernel weights,
  # using large matrices for large problems can be inefficient
  # Instead, we allow chunking and gradual weight matrix build-up
  if (chunks < 1 || chunks > n)
    stop("SGEL: 'chunks' must be an integer between 1 and the sample size n.")
  if (!is.function(sel.weights) && chunks > 1) {
    stop("SGEL: When chunks > 1, 'sel.weights' must be a function returning weights for given indices (to avoid storing all weights at once).")
  }
  # Accept function, list, matrix, or sparse Matrix
  if (!is.null(sel.weights) && !is.function(sel.weights) && !(is.list(sel.weights) || is.matrix(sel.weights) ||
        inherits(sel.weights, "dgCMatrix") || inherits(sel.weights, "dgeMatrix"))) {
    stop("SGEL: 'sel.weights' must be a function, a list, or a matrix of weights.")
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

  # Pass the reference-weight requirement to the routine that prepares each row.
  # Both evaluators receive identical scalar controls. Preserve R's interpretation
  # of numeric flags, including renormalise = 1, before passing them to C++.
  defaults <- list(allow.negative = options$solver == "EuL", renormalise = FALSE, tolerance = NULL, truncate.to = 0)
  if (is.null(weight.control)) weight.control <- list()
  keys <- names(gelArguments(weight.control))
  if (!is.list(weight.control) || any(!keys %in% names(defaults)))
    stop("weight.control accepts only allow.negative, renormalise, tolerance, and truncate.to.", call. = FALSE)
  weight.control <- utils::modifyList(defaults, weight.control, keep.null = TRUE)
  for (key in c("allow.negative", "renormalise")) {
    flag <- weight.control[[key]]
    if (!(is.logical(flag) || is.numeric(flag)) || length(flag) != 1L || is.na(flag))
      stop("weight.control$", key, " must be a scalar logical flag.")
    weight.control[[key]] <- as.logical(flag)
  }
  if (criterion == "gel") weight.control$allow.negative <- FALSE
  tolerance <- weight.control$tolerance
  if (!is.null(tolerance) && (length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0))
    stop("Weight tolerance must be a non-negative scalar.")
  floor <- weight.control$truncate.to
  if (length(floor) != 1L || !is.finite(floor) || floor < 0) stop("The truncation floor must be a non-negative scalar.")
  inner.args <- list()
  if (extrapolate && criterion == "gel" && gamma != -1) {
    # Transform the exact profile before the splice is chosen. A continued
    # discrepancy can leave the domain of the local GEL transformation.
    inner.args$.score.transform <- function(fit, total) {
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
  }

  fitter <- if (force) gelFitForced else gelFit
  eval_one <- function(wrow) {
    # Subset whole observations for compact rows, retaining all moment columns.
    if (is.list(wrow) && !is.null(wrow$idx) && !is.null(wrow$ct)) {
      zi <- moments$z[wrow$idx, , drop = FALSE]
      # Some R subscripts can introduce missing rows even in a finite sample.
      checked.data <- nrow(zi) > 0L && !anyNA(zi[, 1L])
      counts <- wrow$ct
    } else {
      zi <- moments$z
      checked.data <- TRUE
      counts <- as.numeric(wrow)
    }
    # One report below covers all the failed rows, so mark a failure here instead of stopping at the first one.
    tryCatch(fitter(zi, counts, moments$mu, options, inner.args, return.weights = attach.probs,
                    weight.control = weight.control, exgel.control = exgel.control, checked.data = checked.data,
                    newton.control = newton.control),
             gelFailure = function(failure) {
               structure(list(logelr = -Inf, lam = rep(NA_real_, d), gradnorm = NA_real_, exitcode = failure$exitcode,
                              message = failure$explanation), failed = TRUE)
             })
  }

  # Without a continuation, one native call fits the local GELs of a chunk, processing the counts as GEL does.
  # Euclidean likelihood also uses zero-count rows through its variance weights, and per-fit diagnostics are
  # reported row by row, so both keep the R path.
  d <- ncol(moments$z)
  native <- chull.fail == "none" && options$solver != "EuL"
  if (native) {
    scalar <- options$solver == "EL0"
    newton <- newtonControls(newton.control, FALSE, uses.newton = !scalar)
    native <- !isTRUE(newton$verbose)
  }
  if (native) {
    fitColumns <- function(columns, csc) {
      first <- columns[1L]
      last <- columns[length(columns)]
      entries <- seq.int(csc$p[first] + 1L, length.out = csc$p[last + 1L] - csc$p[first])
      localGELCPP(moments$z, moments$mu, csc$p[first:(last + 1L)] - csc$p[first], csc$i[entries], csc$x[entries],
                  options$gamma, options$solver == "QEL", scalar, newton, weight.control$allow.negative,
                  if (is.null(tolerance)) NA_real_ else tolerance, floor, weight.control$renormalise,
                  attach.probs)
    }
  }

  # Storage for the local fits
  logelr <- nabla <- total <- numeric(n)
  exitcode <- integer(n)
  explanation <- character(n)
  failed <- logical(n)
  lam <- matrix(NA_real_, d, n)
  probabilities <- vector("list", n)
  names.z <- rownames(moments$z)
  row.index <- seq_len(n)
  names(row.index) <- names.z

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
    # Two supported shapes: matrix/sparseMatrix OR list, with a single compact row allowed for one index
    if (is.matrix(wobj) || inherits(wobj, "dgCMatrix") || inherits(wobj, "dgeMatrix")) {
      if (nrow(wobj) != length(inds) || ncol(wobj) != n)
        stop("SGEL: sel.weights returned a matrix with incompatible dimensions.")
      rows <- NULL
    } else if (is.list(wobj)) {
      rows <- if (length(inds) == 1 && !is.null(wobj$idx) && !is.null(wobj$ct)) list(wobj) else wobj
      if (length(rows) != length(inds))
        stop("SGEL: sel.weights returned a list of wrong length for this chunk.")
    } else {
      stop("SGEL: sel.weights returned an unsupported type (must be function, list, or matrix).")
    }

    if (!is.null(rows)) {
      # Interpret compact subscripts once, using R indexing for names, logical masks,
      # exclusions, and repetitions. Both fit paths now see the same observation numbers.
      compact <- vapply(rows, function(row) is.list(row) && !is.null(row$idx) && !is.null(row$ct), logical(1))
      for (r in which(compact)) {
        idx <- unname(row.index[rows[[r]]$idx])
        if (!length(idx)) stop("z must not be empty.")
        if (length(idx) != length(rows[[r]]$ct)) stop("The length of ct must equal the number of rows in z")
        rows[[r]]$idx <- idx
      }
    }

    if (native) {
      # Column j of a compressed sparse column (CSC) matrix holds the observations and counts of the j-th local fit.
      if (is.null(rows)) {
        if (inherits(wobj, "dgCMatrix")) {
          transposed <- Matrix::t(wobj)
          csc <- list(p = transposed@p, i = transposed@i, x = transposed@x)
        } else {
          transposed <- t(as.matrix(wobj))
          stored <- which(transposed != 0 | is.na(transposed)) - 1L
          csc <- list(p = c(0L, cumsum(tabulate(stored %/% n + 1L, ncol(transposed)))), i = stored %% n,
                      x = transposed[stored + 1L])
        }
        compact <- logical(length(inds))
      } else {
        idx <- lapply(seq_along(rows), function(r) if (compact[r]) rows[[r]]$idx else seq_len(n))
        x <- lapply(seq_along(rows), function(r) if (compact[r]) rows[[r]]$ct else as.numeric(rows[[r]]))
        if (any(lengths(idx) != lengths(x))) stop("The length of ct must equal the number of rows in z")
        csc <- list(p = c(0L, cumsum(lengths(x))), i = as.integer(unlist(idx)) - 1L, x = as.numeric(unlist(x)))
      }
      m <- length(inds)
      groups <- list(seq_len(m))
      if (cores > 1 && m > 1) groups <- split(seq_len(m), cut(seq_len(m), min(cores, m), labels = FALSE))
      parts <- if (length(groups) > 1L) {
        parallel::mclapply(groups, fitColumns, csc = csc, mc.cores = cores)
      } else {
        lapply(groups, fitColumns, csc = csc)
      }
      # A forked worker returns its error as a value, so raise the first one here.
      broken <- which(vapply(parts, inherits, NA, "try-error"))
      if (length(broken)) stop(attr(parts[[broken[1L]]], "condition"))
      fits <- parts[[1L]]
      if (length(parts) > 1L) {
        for (field in c("logelr", "exitcode", "message", "nabla", "total", "wts")) {
          fits[[field]] <- do.call(c, lapply(parts, "[[", field))
        }
        fits$lam <- do.call(cbind, lapply(parts, "[[", "lam"))
      }
      # Treat the last iterates of unfinished fits (codes 1 to 4) as gelNativeFit() does. EL0 has its own codes.
      unfinished <- !scalar & fits$exitcode > 0L & fits$exitcode < 5L
      fits$failed <- unfinished & (fits$exitcode == 4L | (force & is.finite(fits$logelr)))
      if (!force) fits$logelr[unfinished] <- -Inf
      if (attach.probs) {
        # Align the weights with the original rows: every observation of a matrix row, the listed ones of a compact row.
        probabilities[inds] <- lapply(seq_len(m), function(r) {
          weights <- fits$wts[[r]]
          if (is.null(weights)) return(NULL)
          rows.z <- csc$i[seq.int(csc$p[r] + 1L, length.out = csc$p[r + 1L] - csc$p[r])] + 1L
          if (compact[r]) {
            names(weights) <- names.z[rows.z]
            return(weights)
          }
          full <- numeric(n)
          full[rows.z] <- weights
          names(full) <- names.z
          full
        })
      }
    } else {
      evaluateRow <- if (is.null(rows)) function(ii) eval_one(wobj[ii, ]) else function(ii) eval_one(rows[[ii]])
      fits <- if (cores > 1) {
        parallel::mclapply(seq_along(inds), evaluateRow, mc.cores = cores)
      } else {
        lapply(seq_along(inds), evaluateRow)
      }
      broken <- which(vapply(fits, inherits, NA, "try-error"))
      if (length(broken)) stop(attr(fits[[broken[1L]]], "condition"))
      fits <- list(logelr = vapply(fits, function(fit) as.numeric(fit$logelr), 0),
                   exitcode = unlist(lapply(fits, "[[", "exitcode")),
                   message = vapply(fits, function(fit) fit$message, ""),
                   failed = vapply(fits, function(fit) isTRUE(attr(fit, "failed")), NA),
                   lam = vapply(fits, function(fit) as.numeric(fit$lam), numeric(d)),
                   nabla = vapply(fits, function(fit) {
                     as.numeric(if (is.null(fit$gradnorm)) fit$f.root else fit$gradnorm)
                   }, 0),
                   total = vapply(fits, function(fit) {
                     count <- attr(fit, "total.count", exact = TRUE)
                     if (is.null(count)) NA_real_ else as.numeric(count)
                   }, 0),
                   wts = if (attach.probs) lapply(fits, "[[", "wts"))
      if (attach.probs) probabilities[inds] <- fits$wts
    }
    logelr[inds] <- fits$logelr
    exitcode[inds] <- fits$exitcode
    explanation[inds] <- fits$message
    failed[inds] <- fits$failed
    lam[, inds] <- fits$lam
    nabla[inds] <- fits$nabla
    total[inds] <- fits$total

    if (verbose) cat(sprintf("SGEL: processed chunk %d/%d.\n", k, length(chunk.list)))
  }

  # Group the failed rows by reason. The text is the same whether it stops the evaluation or, if forced, only warns.
  if (any(failed)) {
    reasons <- split(which(failed), paste0("exit code ", exitcode[failed], ": ", explanation[failed]))
    report <- paste0("SGEL failed in ", sum(failed), " of ", n, " local fits. ",
                     paste0("Rows [", vapply(reasons, toString, "", width = 60L), "], ", names(reasons), collapse = " "))
    if (!force) stop(report, call. = FALSE)
    warning(report, call. = FALSE)
  }

  # Convert each fitted row before summing. Smith's GEL score and the exact discrepancy share a row
  # optimiser, but their nonlinear transformation does not commute with the outer sum.
  if (!extrapolate && criterion == "gel" && gamma != -1) {
    for (j in which(is.finite(logelr))) logelr[j] <- crLocalGELScore(logelr[j], gamma, total[j])
  }
  if (any(bad <- !is.finite(logelr))) logelr[bad] <- bad.value
  if (minus) logelr <- -logelr
  ret <- sum(logelr)
  if (isTRUE(attach.attributes == "none")) return(ret)
  aa <- isTRUE(attach.attributes == "all")

  if ("ELRs" %in% attach.attributes || aa) attr(ret, "ELRs") <- logelr
  if ("residuals" %in% attach.attributes || aa) attr(ret, "residuals") <- rho.series
  if ("lam" %in% attach.attributes || aa) attr(ret, "lam") <- as.vector(lam)
  if ("nabla" %in% attach.attributes || aa) attr(ret, "nabla") <- nabla
  if ("exitcode" %in% attach.attributes || aa) {
    attr(ret, "exitcode") <- exitcode
    if (any(exitcode != 0L, na.rm = TRUE)) attr(ret, "message") <- explanation
  }
  if (attach.probs) attr(ret, "probabilities") <- probabilities

  return(ret)
}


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
#' Constructs smoothing weights for [SGEL()], with trimming for numerical stability and optional renormalisation to unit sum.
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
