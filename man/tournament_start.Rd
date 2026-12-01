\name{tournament_start}
\alias{tournament_start}
\title{Tournament Start for EVBTOT}
\usage{
tournament_start(X, Y, rank, obs_mask = NULL, init_candidates = 50L,
                 init_finalists = 5L, seed = NULL)
}
\arguments{
\item{X,Y,rank,obs_mask}{As in \code{evbtot()}.}
\item{init_candidates,init_finalists}{Tournament search sizes per component.}
\item{seed}{Optional seed.}
}
\value{
A complete warm state, a list with
\item{U_mu, V_mu}{Factor means, lists over modes of lists over components.}
\item{Sigma_u, tau_v}{Starting posterior covariances of the predictor factors and variances of the response factors.}
\item{c_u, c_v}{Starting prior scales.}
\item{sigma2}{Starting noise variance.}
With the same seed, \code{evbtot(init = tournament_start(...))} matches \code{evbtot(seed = ...)}. Factor matrices for shared comparison starts are \code{lapply(state$U_mu, function(z) do.call(cbind, z))} and the same for \code{V_mu}.
}
\description{Draws the tournament directions and the cold-start hyperparameters used by \code{evbtot()}.}
\examples{
d <- simulate_tot_data(60, 5, c(4, 3), rank = 2, snr = 2, seed = 1)
start <- tournament_start(d$X, d$Y, rank = 3, seed = 2)
fit_a <- evbtot(d$X, d$Y, 3, init = start, eb_freeze = 5, max_iter = 500, tol = 1e-6)
fit_b <- evbtot(d$X, d$Y, 3, eb_freeze = 5, max_iter = 500, tol = 1e-6, seed = 2)
all.equal(fit_a$B_hat, fit_b$B_hat)
}
