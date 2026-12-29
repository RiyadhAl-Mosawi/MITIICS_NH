\name{NH_functions}
\alias{NH_functions}
\alias{cdf_cpp}
\alias{pdf_cpp}
\alias{sur_cpp}
\alias{qnt_cpp}
\alias{moment}
\alias{NH_mean}
\alias{NH_variance}
\alias{simulate_MITIICS_new_cpp}
\alias{generate_MITIICS_new_cpp}
\alias{loglik_cpp}
\alias{lik_cpp}
\alias{Estim}
\alias{Estim_MPS}
\alias{Boot_CI}
\alias{HyperPara_cpp}
\alias{HyperPara_MITIICS_cpp}
\alias{MH_sample}
\alias{MH_block}
\title{NH Distribution, MIC-T2 Samples, Estimation and MCMC}
\description{
Distribution functions of the NH distribution, generation of MIC-T2 samples, maximum likelihood and
maximum product of spacings estimation with interval estimates, parametric bootstrap intervals,
elicitation of gamma prior hyperparameters, and MCMC samplers for Bayesian estimation.
}
\usage{
cdf_cpp(x, par)
pdf_cpp(x, par)
sur_cpp(x, par)
qnt_cpp(x, par)
moment(alpha, k)
NH_mean(alpha, lambda)
NH_variance(alpha, lambda)
simulate_MITIICS_new_cpp(n, par, s, m, odd_length, even_length)
generate_MITIICS_new_cpp(Z, s, m, odd_length, even_length)
loglik_cpp(par, X, L, R)
lik_cpp(par, X, L, R)
Estim(par, init, X, L, R, method, lower, upper, level = 0.95)
Estim_MPS(par, init, X, L, R, t, tau, lower, upper, level = 0.95)
Boot_CI(par, mle, ese, X, L, R, n, s, m, odd_len, even_len, lower, upper, B = 1000L, level = 0.95)
HyperPara_cpp(para, Hyper_n = 100L, Hyper_It = 100L, method = "Nelder-Mead")
HyperPara_MITIICS_cpp(para, n, s, m, odd_len, even_len, lower, upper, Hyper_It = 1000L)
MH_sample(par, init, X, L, R, se, h, MC_size, MC_burn, q, lower, upper, level = 0.95,
          display_progress = FALSE)
MH_block(par, init, X, L, R, Sig, h, MC_size, MC_burn, q, lower, upper, level = 0.95,
         scale = 1.68, adapt_every = 500L)
}
\arguments{
\item{x}{a value (a probability for \code{qnt_cpp}).}
\item{par, para}{parameter vector \eqn{(\alpha,\gamma)}. In the estimation and MCMC functions,
\code{par} is the true value, used only to fill the coverage column of the intervals.}
\item{alpha, lambda, k}{shape, scale and order of the moment.}
\item{n}{sample size.}
\item{s}{stopping number \eqn{r} of the MIC-T2 scheme.}
\item{m}{number of monitoring periods.}
\item{odd_length, even_length, odd_len, even_len}{lengths of the monitoring and non-monitoring periods.}
\item{Z}{a complete data set from which a MIC-T2 sample is formed.}
\item{X}{exact failure times.}
\item{L, R}{left and right ends of the interval-censored observations; \code{R = Inf} for
right-censored units.}
\item{init}{starting values.}
\item{method}{optimization method of \code{roptim}, e.g. \code{"L-BFGS-B"}.}
\item{lower, upper}{bounds of the parameter region.}
\item{level}{confidence or credible level.}
\item{t, tau}{inspection times and termination time of the MIC-T2 sample.}
\item{mle, ese}{MLEs and their estimated standard errors.}
\item{B}{number of bootstrap samples.}
\item{Hyper_n, Hyper_It}{sample size and number of samples used to elicit the hyperparameters.}
\item{se}{proposal standard deviations on the log scale.}
\item{Sig}{initial proposal covariance matrix of \eqn{(\log\alpha,\log\gamma)}.}
\item{h}{gamma prior hyperparameters \eqn{(a_1,b_1,a_2,b_2)}; \code{c(0,0,0,0)} gives the
non-informative prior.}
\item{MC_size, MC_burn}{number of MCMC iterations and burn-in.}
\item{q}{LINEX loss parameters.}
\item{display_progress}{show a progress bar.}
\item{scale}{scale factor of the joint proposal.}
\item{adapt_every}{number of iterations between adaptations of the proposal during burn-in.}
}
\value{
\code{simulate_MITIICS_new_cpp} and \code{generate_MITIICS_new_cpp} return a list with the exact
failure times \code{X}, the interval ends \code{L} and \code{R}, the counts \code{ri} of the
non-monitoring periods, the inspection times, \code{tau}, \code{D}, \code{k} and \code{Ns}.
\code{Estim} returns the MLEs, their standard errors, the ACI, log-scale ACI and ULR intervals and the
Hessian; \code{Boot_CI} returns the bootstrap intervals; \code{MH_sample} and \code{MH_block} return the
SEL and LINEX estimates, the HPD intervals, the retained draws and the acceptance rates. Interval
matrices have rows \eqn{\alpha}, \eqn{\gamma} and columns lower limit, upper limit, length and coverage.
}
\examples{
set.seed(2021)
par <- c(0.5, 0.5)
d <- qnt_cpp(0.95, par) / 11  # m = 4: 4 monitoring periods of length 2d, 3 of length d
dat <- simulate_MITIICS_new_cpp(100L, par, 80L, 4L, 2 * d, d)
fit <- Estim(par, c(0.1, 0.1), dat$X, dat$L, dat$R, "L-BFGS-B", c(0.01, 0.01), c(10, 10))
fit$estim
}
\keyword{distribution}
