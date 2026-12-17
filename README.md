<!-- badges: start -->
[![Project Status: WIP – Initial development is in progress, but there has not yet been a stable, usable release suitable for the public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)
[![R-CMD-check](https://github.com/Fifis/smoothemplik/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Fifis/smoothemplik/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/gh/Fifis/smoothemplik/graph/badge.svg?token=LYXLUYWY5X)](https://app.codecov.io/gh/Fifis/smoothemplik)
<!-- badges: end -->

# smoothemplik

R package for estimation via Smoothed Generalised Empirical Likelihood (SGEL).

<img src="https://kostyrka.lu/user/pages/50.programming/10.smoothemplik-package/smoothed-empirical-likelihood-r-package.png" alt="smoothemplik package illustration" width="640"/>

Smoothed Generalised Empirical Likelihood (SGEL) (Smith 2007), also known as Conditional Generalised Empirical Likelihood (CGEL) or Local Generalised Empirical Likelihood (LGEL), is a powerful statistical method for estimation and hypothesis testing.
It shares the competitive advantages of Generalised Empirical Likelihood (GEL) (Newey & Smith, 2004) and can estimate models defined by conditional moment restrictions (CMR).
Its default criterion is smoothed empirical likelihood (SEL) (Tripathi & Kitamura, 2003), also known as conditional empirical likelihood (CEL) or local empirical likelihood (LEL).

For inference, the smoothed generalised empirical likelihood ratio (SGELR) statistic does not require any explicit variance estimation because the smoothed empirical likelihood ratio (SELR) statistic is internally studentised.
Consequently, SGEL-based confidence intervals and regions have accurate coverage probabilities.
To test a hypothesis, the user should compare the difference between the unrestricted and restricted fits with the critical values of the chi-squared distribution.
A particular case, the SELR test, was shown to achieve maximum average local power.

Some of the models that can be estimated via SGEL include:
- Linear models with exogenous and endogenous variables: *Y = α + X'β + Z'γ + U*, *E(U | X, W) = 0*;
- Non-linear models: *E(Y | X) = f(X, θ)*, where *f* is known;
- Semi-parametric models: *E(Y | X) = X'β + h(X, θ)*, where *h* is unknown;
- Quantile regression models: *E[I(Y - X'β) - τ | X] = 0*.

Additionally, for a broad class of models, smoothed generalised empirical likelihood can produce an estimator that is semi-parametrically efficient in the sense of [Chamberlain (1987)](https://doi.org/10.1016/0304-4076(87)90015-7).
Efficient estimation is the pipe dream of many empirical researchers because having an unbiased estimator with the smallest possible variance means *accuracy*.
This accuracy leads to four main benefits: (1) having point estimates closer to the true value, (2) having smaller variances and standard errors, (3) discovering more statistically significant effects when they exist, and (4) ensuring that a lack of significance is not due to the weaknesses of the employed estimation method.
For example, the popular ordinary-least-squares (OLS) estimator of a linear model is not efficient under heteroskedasticity – i.e. in virtually all real-world applications.
This occurs because ‘noisier’ observations have a larger contribution to the objective function – the sum of squared residuals.
By default, `SGEL()` sums the local log empirical likelihood ratios, so all observations contribute similarly to the objective regardless of the conditional variance.

We hope that this implementation of SGEL will make it more popular among researchers in various fields.

**This package is an evolving project. Comments and suggestions are welcome.**

## How it works

This package is similar to the popular [gmm](https://CRAN.R-project.org/package=gmm) and [momentfit](https://CRAN.R-project.org/package=momentfit) packages by Pierre Chaussé.
The main input to `SGEL()` is the function that computes the sample moment condition.
All that is needed is a formalised discrepancy between the model and the real observations.

For a linear model, the user can define the residuals like this:
```{r}
resFun <- function(theta, data) data$Y - data[, c("X1", "X2")] %*% theta
```
Then, `SGEL()` takes it as the input, and the optimiser will find the value of `theta` that yields the ‘best’ fit of the model to the data.
Here, ‘best’ means that these residuals are closest to zero as measured by the sum of local ELR statistics for each observation.

Unlike functions for unconditional-moment-restriction models that typically require input matrices obtained by taking products of GMM instruments with the residuals, the input to `SGEL()` is just a function that computes a vector of residuals (or their close analogues).

## Literature

This package provides direct functionality for the following articles:

* Cosma, A., Kostyrka, A. V., & Tripathi, G. (2019). Inference in conditional moment restriction models when there is selection due to stratification. In *The Econometrics of Complex Survey Data* (Vol. 39, pp. 137–171). Emerald Publishing Limited. [doi.org/10.1108/S0731-905320190000039010](https://doi.org/10.1108/S0731-905320190000039010).
* Cosma, A., Kostyrka, A. V., & Tripathi, G. (2026). Missing Endogenous Variables in Conditional Moment Restriction Models. *Journal of Business & Economic Statistics, 44(4)*, 1206--1218. [10.1080/07350015.2026.2619543](https://doi.org/10.1080/07350015.2026.2619543)

The theory behind the method is provided in the following sources:

* Tripathi, G., & Kitamura, Y. (2003). Testing conditional moment restrictions. *The Annals of Statistics, 31(6)*, 2059--2095.  [10.1214/aos/1074290337](https://doi.org/10.1214/aos/1074290337).
* Kitamura, Y., Tripathi, G., & Ahn, H. (2004). Empirical likelihood‐based inference in conditional moment restriction models. *Econometrica, 72(6)*, 1667--1714. [10.1111/j.1468-0262.2004.00550.x](https://doi.org/10.1111/j.1468-0262.2004.00550.x).
* Newey, W. K., & Smith, R. J. (2004). Higher-order properties of GMM and generalized empirical likelihood estimators. *Econometrica, 72(1)*, 219--255. [10.1111/j.1468-0262.2004.00482.x](https://doi.org/10.1111/j.1468-0262.2004.00482.x)
* Antoine, B., Bonnal, H., & Renault, E. (2007). On the efficient use of the informational content of estimating equations: Implied probabilities and Euclidean empirical likelihood. *Journal of Econometrics, 138(2)*, 461--487. [10.1016/j.jeconom.2006.05.005](https://doi.org/10.1016/j.jeconom.2006.05.005)
* Smith, R. J. (2007). Efficient information theoretic inference for conditional moment restrictions. *Journal of Econometrics, 138(2)*, 430--460. [10.1016/j.jeconom.2006.05.004](https://doi.org/10.1016/j.jeconom.2006.05.004)
* Owen, A. B. (2013). Self-concordance for empirical likelihood. *Canadian Journal of Statistics, 41*, 387–397. [10.1002/cjs.11183](https://doi.org/10.1002/cjs.11183).

## Installation

This package currently exists only on GitHub. To install it, first, obtain the compiler.
* [RTools installer for Windows](https://CRAN.R-project.org/bin/windows/Rtools/)
* [Compilers for Mac](https://mac.r-project.org/tools/)
* `sudo apt install r-base-dev` on Debian/Ubuntu/Mint or simply use the compiled version on Linux.

Run the following two commands to install the package:
```{r}
install.packages("devtools")
devtools::install_github("Fifis/smoothemplik", build_vignettes = TRUE)
```

To load this package, include this line in the code:
```{r}
library(smoothemplik)
```

If there are installation errors, they are likely due to the broken dependencies of `devtools`: `rlang`, `bslib`, `lifecycle` etc. or something else from the `tidyverse`.
In case `devtools` cannot be installed, try upgrading R to the next major version (e.g. 4.2.1 → 4.4.2 may help) or removing the problematic dependencies and their dependencies before retrying `install.packages("devtools")`.

## Licence

This software is released under the free/open-source [EUPL 1.2 licence](https://interoperable-europe.ec.europa.eu/collection/eupl/eupl-text-eupl-12).


## Remarks

- **The behaviour of R is hardware-dependent.** Different compilers on different
  architectures can produce R binaries that yield different outputs for the same R script.
  This variability particularly affects numerical searches for lambda in functions
  `EL0()` or `EL1()` for one-dimensional data. This is not a bug in
  `smoothemplik`, but a consequence of the differences in machine code. Testing showed that
  running these two functions for Figure 2.4 from Owen (2001) on R compiled for
  `aarch64-apple-darwin20` produced slightly different results compared to running the same
  code on `x86_64-pc-linux-gnu` and `x86_64-w64-mingw32` systems, where its output is identical.

