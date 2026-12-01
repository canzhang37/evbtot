\name{evbtot_auto}
\alias{evbtot_auto}
\alias{print.evbtot_auto}
\title{EVBTOT With Rank Reduction From a Generous Working Rank}
\usage{
evbtot_auto(X, Y, rank = 6L, obs_mask = NULL, init = "tournament",
            seed = NULL, verbose = FALSE, control = list(), ...)
}
\arguments{
\item{X,Y,obs_mask}{As in \code{evbtot()}. With \code{X = identity_design(N)} the fit is a factorization, or an imputation when \code{Y} has missing entries.}
\item{rank}{Working rank to start from. Choose it larger than the number of components you expect.}
\item{init}{\code{"tournament"}, \code{"random"}, or a start such as \code{tournament_start()} returns.}
\item{seed}{As in \code{evbtot()}.}
\item{verbose}{\code{TRUE} prints one line per step of the rank search (the first fit, revival, each screened or tried deletion) with the number of components, the ELBO, the iterations and the time so far; \code{2} also prints every iteration of every fit.}
\item{control}{Settings from \code{evbtot_control()}, including the switches of the rank search (\code{prune}, \code{delete}, \code{revive}, \code{screen}, \code{null_check}). Those left \code{NULL} take the defaults of \code{evbtot_auto()}, the settings of the paper: at most 5000 iterations per fit, \code{tol = 1e-6}, \code{eb_freeze = 5}, and the masked updates for imputation.}
\item{...}{Settings of \code{evbtot_control()} given by name, a shortcut for \code{control}.}
}
\value{
An object of class \code{c("evbtot_auto", "evbtot_fit")}: the final fit restricted to its live components, with the elements of \code{\link{evbtot}} (with the masked updates, also its masked elements) and
\item{selected_rank}{Number of components kept.}
\item{working_rank}{The working rank the search started from.}
\item{procedure}{\code{"factorization"}, \code{"imputation"}, or \code{"regression"}.}
\item{score_type}{\code{"observed"} when the ELBO is taken over the observed entries, otherwise \code{"complete"}.}
\item{steps}{Data frame of the accepted steps: \code{step}, the number of \code{live} components, and the \code{elbo}.}
\item{candidates}{Data frame with one row for every fit of the search, accepted or not: \code{step}, \code{live}, \code{elbo}, \code{iterations}, \code{converged}, \code{sec}, and \code{accepted}.}
\item{n_pruned}{Components removed by pruning during the fit (complete factorization).}
\item{n_deleted}{Components removed by the deletion search.}
\item{n_screened}{Of these, the ones removed by the gain screen.}
\item{n_revived}{Components restarted by revival (missing entries).}
\item{null_model}{\code{TRUE} when the fit ends with no components: the model without components has the larger ELBO, or no component is left.}
The ELBO is the observed-data ELBO when \code{Y} has missing entries. With the masked updates the fit keeps every component left by the deletion search.
}
\section{Warning}{When every component of the working rank is kept (\code{selected_rank == working_rank}), the function warns: the working rank was not large enough to show where the ELBO stops rising, so refit with a larger \code{rank}. It also warns when the final fit stopped at \code{max_iter}.}
\description{Fits EVBTOT at a working rank larger than needed and removes the components that lower the ELBO. Factorization: pruning during the fit, then the deletion search (the gain screen and try-every deletion). Imputation: a first stage that refills the missing entries, then masked updates on the observed entries for this fit and every later one, revival, and the deletion search, all scored by the observed-data ELBO. Regression: the fit, then the deletion search; with missing responses, the fits refill them and are scored by the observed-data ELBO. All three end with the comparison with the model without components.}
\seealso{\code{\link{evbtot_control}}, \code{\link{evbtot}}.}
\examples{
d <- simulate_tot_data(200, 10, c(8, 6), rank = 2, snr = 2, seed = 1)
fit <- evbtot_auto(d$X, d$Y, rank = 5, seed = 1)
fit
fit$steps

# the deletion search alone, without the gain screen
fit2 <- evbtot_auto(d$X, d$Y, rank = 5, seed = 1, control = evbtot_control(screen = FALSE))
fit2$selected_rank
}
