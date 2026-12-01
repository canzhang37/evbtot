\name{elbo_rank_path}
\alias{elbo_rank_path}
\title{ELBO Path Over Working Ranks}
\usage{
elbo_rank_path(X, Y, ranks = 1:6, n_starts = 3L, obs_mask = NULL,
               seed = 1L, keep = c("best", "all", "none"), ...)
}
\arguments{
\item{X,Y,obs_mask}{As in \code{evbtot()}.}
\item{ranks}{Working ranks to fit.}
\item{n_starts}{Independent tournament starts per rank.}
\item{seed}{Base seed. Start \code{s} at rank \code{r} uses \code{seed + 1000 r + s}.}
\item{keep}{Which fits to return.}
\item{...}{Passed to \code{evbtot()}, for example \code{max_iter}, \code{tol}, \code{eb_freeze}, \code{engine}.}
}
\value{
A list with
\item{path}{Data frame with one row per fit: \code{rank}, \code{start}, \code{seed}, \code{elbo} (the score), \code{score_type} (\code{"final"}, the last ELBO of a complete-data fit, or \code{"observed"}, the observed-data ELBO with missing entries), \code{elbo_trace_max} (the largest ELBO over the iterations), \code{iterations}, \code{converged}, \code{effective_rank} (components above 1\% of the largest amplitude), \code{elapsed_sec}, and \code{best_in_rank} (the start with the highest score at its rank).}
\item{fits}{The fits kept by \code{keep}: the best start of each rank (\code{"best"}), every fit (\code{"all"}), or none.}
With missing responses in regression, \code{elbo_trace_max} describes the completed-data iterations and is not the score used to compare fits.
}
\description{Fits every rank from several tournament starts and records the whole path. No rank selection rule is applied.}
\examples{
set.seed(1)
truth <- simulate_cp_coefficient(30, c(6, 5), 2, component_strengths = c(2, 1))
Y <- array(as.vector(truth$B) + 0.05 * rnorm(900), dim = c(30, 6, 5))
mask <- make_observation_mask(Y, 0.2, seed = 2)
res <- elbo_rank_path(identity_design(30), Y, ranks = 1:3, n_starts = 2, obs_mask = mask,
                      eb_freeze = 5, max_iter = 1000, tol = 1e-6, engine = "auto")
res$path[res$path$best_in_rank, c("rank", "elbo", "effective_rank")]
}
