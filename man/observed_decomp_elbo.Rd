\name{observed_decomp_elbo}
\alias{observed_decomp_elbo}
\title{Observed-Data ELBO for Decomposition}
\usage{observed_decomp_elbo(Y, mask, fit)}
\arguments{
\item{Y}{Data tensor with sample mode first.}
\item{mask}{Logical observation mask, or \code{NULL} to use the non-missing entries.}
\item{fit}{An identity-design \code{evbtot_fit}.}
}
\value{The ELBO computed on the observed entries only.}
\description{Scores a factorization fit (identity design) on its observed entries, for comparing fits with missing data. For a fit with the masked updates (\code{evbtot(masked = TRUE)}) it uses the posterior variance of every entry and equals \code{fit$obs_elbo}.}
\examples{
set.seed(1)
truth <- simulate_cp_coefficient(30, c(6, 5), 2, component_strengths = c(2, 1))
Y <- array(as.vector(truth$B) + 0.05 * rnorm(900), dim = c(30, 6, 5))
mask <- make_observation_mask(Y, 0.2, seed = 2)
fit <- evbtot(identity_design(30), Y, 2, obs_mask = mask, eb_freeze = 5,
              max_iter = 1000, tol = 1e-6, engine = "auto", seed = 3)
observed_decomp_elbo(Y, mask, fit)
}
