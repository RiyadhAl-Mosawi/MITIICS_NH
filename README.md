# NH.MITIICS

R package (C++ via Rcpp) for the paper

> R. Al-Mosawi and S. Dey. *Classical and Bayesian Inferences and Prediction of Nadarajah–Haghighi
> Distribution Based On Multiple Interval Type-II Censored Data.*

It provides, for the Nadarajah–Haghighi (NH) distribution under multiple interval type-II censoring (MIC-T2):

- distribution functions: `cdf_cpp`, `pdf_cpp`, `sur_cpp`, `qnt_cpp`, `NH_mean`, `NH_variance`
- MIC-T2 samples: `simulate_MITIICS_new_cpp` (simulation) and `generate_MITIICS_new_cpp` (from a real data set)
- maximum likelihood with asymptotic, log-scale and profile-likelihood (ULR) intervals: `Estim`
- maximum product of spacings: `Estim_MPS`
- parametric bootstrap intervals (percentile, bootstrap-t, log bootstrap-t, basic, BC, BCa): `Boot_CI`
- gamma prior elicitation: `HyperPara_MITIICS_cpp`
- MCMC with SEL and LINEX estimates and HPD intervals: `MH_sample` (Metropolis-within-Gibbs) and
  `MH_block` (adaptive joint random-walk proposal)

## Installation

A C++ compiler is needed (Rtools on Windows, Xcode command-line tools on macOS).

```r
install.packages(c("remotes", "Rcpp", "RcppArmadillo", "roptim", "RcppProgress"))
remotes::install_github("RiyadhAl-Mosawi/NH.MITIICS")
```

## Example

```r
library(NH.MITIICS)
set.seed(2021)
par <- c(0.5, 0.5); m <- 4
d <- qnt_cpp(0.95, par) / (3 * m - 1)          # non-monitoring length; monitoring length = 2d
dat <- simulate_MITIICS_new_cpp(100L, par, 80L, m, 2 * d, d)
fit <- Estim(par, c(0.1, 0.1), dat$X, dat$L, dat$R, "L-BFGS-B", c(0.01, 0.01), c(10, 10))
fit$estim; fit$ACI; fit$ULR_CI
```

## Simulation study

The script of the simulation study is installed with the package:

```r
Sys.setenv(INDEX_SET = 1)   # settings 1,...,12
source(system.file("scripts", "RcodeNH_MITIICS.R", package = "NH.MITIICS"))
```

## License

GPL (>= 3)
