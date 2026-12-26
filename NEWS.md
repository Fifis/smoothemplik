# smoothemplik 0.next (2027-XX-XX)

These bug fixes and features are scheduled for the upcoming releases.

- BUG: Fix the DCV code with convolutions (especially the quartic one)
- BUG: LOO estimation: instead of dropping unique (X, Y) observations, leave each conditioning points (only X)
- BUG: In `bw.CV()`, add `log()` for non-negativity and better scaling.
- BUG: `brent.cpp`, where `fsb = eval(fsb);` should become `fsb = eval(fsb);`? Check!
- THEORY: Investigate if the weights ct in EuL must be renormalised or not; what yields the correct curvature?
- FEATURE: de-duplicate weight validation; do it in R and pass clean non-zero weights to C++.
- FEATURE: pass parameters to the backtracking optimiser via lists, not all arguments.
- FEATURE: re-think the implementation of the `shift` argument
- SYNTAX: `kernelSmooth()`, being a local average, should have `na.rm` and check the inputs
- SYNTAX: In `kernelDiscreteDensitySmooth()`, remove the `table` attribute and change the test.
- SYNTAX: Create a summary class for `SGEL()`; print numerical gradients of lambdas; print the number of converged inner optimisation problems
- FEATURE: Speed up interpolation by memoising it
- FEATURE: Create a class for smoothing that would yield LOESS smoothing matrices, with ranks or distances
- FEATURE: For `sparseVectorToList()`, the default `trim(x)` should be such that the sum of sorted weights exceeds 0.99999999: `trim = \(w) min(which(cumsum(sort(w / sum(w), decreasing = TRUE)) > 1 - 1e-8))`
- FEATURE: Create convolution for kernel orders 4 and 6
- FEATURE: De-duplicate at kernel weights already (via `.prepareKernel()`), return the attribute
- FEATURE: For `.prepareKernel()` AND mixed kernel: check if the max. column-wise gap between observations is >= than the bandwidth, otherwise write an informative message
- FEATURE: Make DCV either sparse or memsave, not both; reflect the changes in `bw.CV()`
- FEATURE: Move the de-duplication of the xout grid inside `kernelSmooth`
- FEATURE: Create a default value for `memsave` and when to invoke it (based on `nx*ng`)
- FEATURE: Add weight support to `kernelDiscreteDensitySmooth()`
- FEATURE: Eliminate matrices in smoothing completely, try only parallel loops
- FEATURE: CV: implement leave-K-out CV for speed
- FEATURE: In `kernelMixedSmooth()`: if LOO, do not de-duplicate `xout`, copy it from `arg$x` (currently mitigated via `deduplicate.xout = FALSE`)
- FEATURE: All LOO to the C++ density function
- FEATURE: Add custom kernels to Silverman's rule of thumb (with roughness != 1)
- FEATURE: Check: if the kernel is finite-support and bandwidth is smaller than the largest gap between two observations, then, set the bandwidth in that dimension to 1.1 times that gap. `kernelSmooth()` and `kernelDensity()` should have an argument for increasing small bandwidths in case of zero weights to match the largest gap divided by 2 (times 1.1 to have at least some coverage)
- FEATURE: As in `SGEL()`: de-duplicate the input matrix, replace with weights; allow the user to disable it
- FEATURE: Merging cells: allow arbitrary variables (including continuous ones) for proximity.
- MISC: Add references to AEL and BAEL (Chen 2008, Emerson & Owen 2009, ... 2011)
- MISC: Check analytical expressions for all combinations of kernels, convolutions, and orders in Sage and Mathematica, publish the reproducing codes
- MISC: Reproduce the CKT (2019) results with the `shift` argument (i.e. test the shift)
- MISC: Add a vignette for non-parametric methods to GitHub, finish the mixed-smoothing part
- DEV: Check all instances of `kernelSmooth()`, `kernelDensity()`, `kernelWeights()`, and everything that used obsolete arguments in the examples
- DEV: Too much CPU time in the examples for `kernelDensity` and `kernelSmooth` (>5 s) (make dontrun?)
- DEV: Add `RcppParallel::setThreadOptions(numThreads = "auto")` as the 1st line of parallel-capable functions, use `setDTthreads` also (check how `data.table` does it)
- DEV: Check compatibility with R 3.0.0
- DEV: Always try to minimise the number of unit tests whilst maximising coverage; try varying combinations of arguments at once
- DEV: Check the release with `todor::todor_package()`, `lintr::lint_package()`, `R CMD check --as-cran`, and `goodpractice::gp()`

# smoothemplik 0.1.1 (2026-12-23)

- Breaking: `SGEL()` now sets negligible weights to zero by default, like `GEL()`; rounding errors of about 1e-16 at the edge of a kernel
  used to extend the local convex hull, which could give `-Inf` or distorted values.
  The default weight threshold is now relative to the largest weight even if all weights are below 1, as documented
- Added bounded estimation for all types supported by `GEL()`: useful for bounded calibration
- Added verification of EL probabilities before reporting success to handle convex-hull violations
- `EL0()` and `EL1()` now return `-Inf` if `mu` is outside the convex hull and `log.control` extends the logarithm only
  downwards: no finite optimum exists, and the former values were arbitrary
- Fixed `EL1()` for `mu` close to the boundary: (the search stopped early)
- Constant moments (e.g. intercept) no longer give `logelr = -Inf` if `mu` is a computed mean that differs from them only by rounding
- Fixed Taylor and Wald extrapolation with redundant moments that are large compared with their spread: `logelr` was wrong
- `EuL()` now ignores redundant moments, and nearly collinear ones no longer distort `logelr`
- Added `force = FALSE` to `GEL()` and `SGEL()`: if `TRUE`, a failed fit gives a warning and its last iterate instead of an error
- All estimators now explain their exit code in `message`, and errors during a fit state both the code and the explanation
- Fused all EL-like estimators into a single GEL C++ umbrella
- Added a shared separating-plane check for all estimators
- Added a compiled batch for `SGEL()` with `chull.fail = "none"`: one C++ call fits every local problem of a chunk
- Moved `EL0()` to C++: Brent's root search on the dual derivative is 1.6--2.7x faster than the R version and
  1.1--1.6x faster than Newton's method in `EL1()`
- Changed moment scaling: each column is divided by an exact power of two near the 90th percentile of its absolute values
- Sped up the Newton solvers with a Horner kernel for the extended logarithm and one function evaluation per accepted step;
  EL fits run about twice as fast, and HD, ET, and QEL fits up to 30% faster
- Fixed `kernelSmooth()` with `return.grid = TRUE`: the grid is returned as given
- Fixed a crash of `kernelMixedDensity()`, `kernelMixedSmooth()`, and `LSCV()` with `cores > 1` on Macs: forked processes
  now smooth serially (requires `RcppParallel` 6.1.0 or newer)
- Fixed the Nelder--Mead fallback of `bw.CV()`; if the density criterion has no minimum because many values are
  repeated, the starting bandwidth is still returned, and the warning states the reason
- `bw.CV()` now passes its `control` list on to `optim()` (it was previously ignored)
- Added `no.dedup` to `LSCV()`; `bw.CV()` now merges duplicates only once (6x faster with n=25, 3x faster with n=200)

# smoothemplik 0.1.0 (2026-12-20)

- Added the Exponential Tilting (ET) estimator
- Added the Hellinger Distance  (HD) estimator
- Added the Quartic Empirical Likelihood (QEL) estimator
- Added the Exponential Tilting (ET) estimator
- Added the Extented Empirical Likelihood (EEL) estimator
- Added the Generalised Empirical Likelihood (GEL) estimator for arbitrary powers in the Cressie--Read discrepancy
- Implemented the Smoothed Generalised Empirical Likelihood (SGEL) for all methods and their arguments; now the key function of the package is `SGEL()`
- Breaking change. Use `SGEL()` with the same arguments as the previous smoothed likelihood function. Empirical likelihood remains the default.
- Rewrote the exponential bridge implementation in the Wald extrapolator (`ExGEL2()`) for better numerical stability
- The columns of the centred moment functions are now re-scaled by the 0.95-quantile of their absolute value
  (or the next smallest non-zero absolute value) to improve the condition numbers and Hessians

# smoothemplik 0.0.18 (2026-09-20)

- Fixed a failing test by relaxing a tolerance

# smoothemplik 0.0.17 (2025-10-28)

- Fixed failing equality tests for Macs (due to inferior accuracy)

# smoothemplik 0.0.16 (2025-10-27)

- Defined `EL0()` as the univariate and `EL1()` as the multi-variate wrapper, subsumed by `EL()`
- Added Extrapolated EL for applications where the convex hull can be violated
- Re-implemented adjusted (2 variants) and balanced EL
- Added Bartlett factor computation
- Improved `brentZero()` root search, added two new extensions rules: `"left"` and `"right"`
- Improved the damped Newton search, added several stopping criteria to prevent stalling

# smoothemplik 0.0.15 (2025-08-05)

- Rewrote most of the internal functions in Rcpp for higher speed
- Moved `weightedEL` to `EL0` and `cemplik` -- now that it is in C++ -- to `EL`
- Added Euclidean likelihood, `EuL()`
- The smoothed empirical likelihood interface accepts `attach.attributes = TRUE` as a synonym for `"all"`
- Fixed 2 bugs in the Taylor expansion related to the spanning condition

# smoothemplik 0.0.14 (2025-04-30)

- Fixed a bug in the Taylor expansion for the case of convex hull condition failures
- Removed unfinished functions for optimisation and constrained optimisation
- Implemented adaptive bandwidths at each point of the evaluation grid for better smoothing
- Added a draft version of the vignette showcasing the use of adaptive kernels for smoothing
- Implemented a Wald-like Taylor expansion to allow mu to be outside the convex hull in `weightedEL()`
- Sped up the fourth-order triangular kernel

# smoothemplik 0.0.13 (2025-02-05)

- Implemented Taylor expansion to allow mu to be outside the convex hull in `weightedEL()`, as in Owen (2013)
- Replaced `uniroot()` with a C++ version of Brent's zero search for speed
- Improved handling of influential observations in LSCV

# smoothemplik 0.0.12 (2024-06-13)

- Fixed a bug in `prepareKernel()` where a valid `y` vector with attributes would not pass the check.
- Implemented a more accurate check for lambda being close to the boundary based on the relative search interval length in `weightedEL()`.
- `weightedEL()` preserves the names of the input vector in `wts`.
- Sped up `ctracelr()` by using the previous lambda value in the search (~4 times faster).
- The output of `mllog()` now has column names because it was confusing without them.
- The output of `svdlm()` is now a vector, not a 1-column matrix.
- Replaced certain instances of `sapply()` with `vapply()` in smoothing functions.
- Added unit tests for some functions.


# smoothemplik 0.0.11 (2024-01-13)

- Added EUPL licence.
- Initialised tests for unit testing.
- Fixed the bug in DCV when weights were not taken into account.
- Removed simulation functions for the paper (to be provided separately).
- Added examples for most functions.


# smoothemplik 0.0.10 (2023-12-05)

- Feature: support for weighted kernel density and regression observation.
- Feature: support for sparse weight matrices via `sparseKernelWeightsCPP()` to save memory.
- Feature: observation de-duplication to speed up the non-parametric functions.
- Feature: low-level C++ parallelisation and chunking to limit maximum RAM use (via `RcppParallel`).
- Feature: leave-one-out kernel smoothing support for custom output grids.
- Reworked mixed kernel density and regression workflow making use of the block data structure.
- Bug fix: now there are time savings in multi-core mixed estimation.
- Bug fix: in DCV, duplicated observations were not merged (now the LOO is the true LOO: duplicates of the same observation are also left out).
- Improved the initial value choice for cross-validation (using a log-scale grid around the rule-of-thumb value).
- Sped up C++ kernel functions with `RcppArmadillo` (20--50% speed gains through better iterations, code structure, and condition checks).


# smoothemplik 0.0.9 (2023-09-08)

- Added a vignette on non-parametric methods.
- Added 4th-order C++ versions of all kernels (for bias reduction) and their convolutions.
- Auto-detect cross-validation type (density or least-squares) based on the input.
- Changed the default behaviour of Silverman's rule of thumb: use a robust estimator of SD (IQR/1.34).
- Prepared a stub for discontinuous densities.
- Moving the gradient-related functions to a new package, `pnd`.


# smoothemplik 0.0.8 (2023-06-03)

- Rewrote the C++ smoothers using `RcppArmadillo` for speed-up, refactored the kernel-related code.
- Feature: Support for the 2nd-order uniform, triangular, Epanechnikov, and quartic kernel.


# smoothemplik 0.0.7 (2023-03-29)

- Feature: added functions for parallelised numerical differentiation.
- Rewrote multi-variate weighted empirical likelihood functions to allow for Taylor approximations of the empirical likelihood function of any order.


# smoothemplik 0.0.6

- Feature: getSELWeights now renormalises the weights to unity after trimming (by default, can be overridden via `renormalise = FALSE`).


# smoothemplik 0.0.5 (2021-10-12)

- Initial release.

