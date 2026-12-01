\name{evbtot_control}
\alias{evbtot_control}
\title{Settings of the EVBTOT Algorithm}
\usage{
evbtot_control(max_iter = NULL, tol = NULL, search_tol = NULL, eb_freeze = NULL,
               init_candidates = 50L, init_finalists = 5L,
               first_stage = 200L, masked = NULL,
               engine = c("reference", "auto", "identity", "k1", "general"),
               track_elbo = FALSE,
               prune = NULL, delete = TRUE, revive = NULL,
               screen = TRUE, null_check = TRUE)
}
\arguments{
\item{max_iter}{Maximum number of coordinate-ascent iterations of a fit. \code{NULL}: 5000.}
\item{tol}{The fit stops when the relative change of the coefficient falls below \code{tol}. The change is tested from iteration \code{eb_freeze + 2}, the first that uses the updated scales and noise variance. \code{NULL}: \code{1e-6}.}
\item{search_tol}{\code{evbtot_auto()}: tolerance of the fits of the rank search (the first fit, revival and the refits of the deletion search); the selected model is then fitted once more to \code{tol}. \code{NULL} fits everything to \code{tol}, as in the paper. Spurious components at a generous working rank can keep the coefficient changing slowly for hundreds of iterations, and a looser value such as \code{3e-3} then shortens the search with imputation and regression; complete factorization prunes during the fit and gains little.}
\item{eb_freeze}{Number of initial iterations during which the empirical-Bayes scales and the noise variance are held fixed, so that a start is not shrunk before its factors have moved. \code{NULL}: 5.}
\item{init_candidates,init_finalists}{Sizes of the tournament start: random candidates per component, and how many of them are refined.}
\item{first_stage}{With the masked updates, the maximum number of iterations of the first stage, which refills the missing entries with the current fit and estimates the noise variance from all entries. \code{0} starts the masked updates from \code{init} itself, for example to continue a masked fit.}
\item{masked}{For factorization with missing entries (\code{X = identity_design(N)}): after the first stage, use the masked updates, in which every sum runs over the observed entries only. Each first-mode loading then has its own posterior variance per row and each response factor one per entry, and each update maximizes the observed-data ELBO. \code{NULL}: masked updates whenever the design is the identity and entries are missing. \code{FALSE} keeps refilling the missing entries with the current fit in \code{evbtot()}; in \code{evbtot_auto()} it keeps refilling the missing entries instead: a second stage with the noise variance from the observed entries and pruning, with fits scored by \code{observed_decomp_elbo()}.}
\item{engine}{Used by \code{evbtot()} only. \code{"reference"} runs the general engine. The other values run algebraically equivalent fast engines; \code{"auto"} picks the identity, K = 1, or general cached engine.}
\item{track_elbo}{Used by \code{evbtot()} only: record the ELBO after each iteration. With missing entries this is the ELBO of the completed array (see \code{observed_decomp_elbo()}), or the observed-data ELBO with the masked updates.}
\item{prune}{\code{evbtot_auto()}: remove, during the fit, every component whose strength on its residual is at most the threshold above which a rank-one component can raise the ELBO. \code{NULL} is \code{TRUE} for factorization of a complete array; not available for regression or with the masked updates.}
\item{delete}{\code{evbtot_auto()}: the deletion search after the fit. Try-every deletion removes each live component in turn, refits the others, and keeps the removal with the highest ELBO if the ELBO rises; repeated until no removal raises it. With the masked updates every component is a candidate, however small.}
\item{revive}{\code{evbtot_auto()}, imputation (the default there): up to two rounds in which components at or below 1\% of the largest amplitude restart from a tournament search on the residual of the observed entries and are kept if the observed-data ELBO rises.}
\item{screen}{\code{evbtot_auto()}: before each try-every round, compute the gain of every live component, the ELBO with all components minus the ELBO without it, everything else fixed. If a gain is negative, remove the component with the most negative gain and refit once, keeping the result if the ELBO rises; try every deletion only when no gain is negative. Dropping a component with a negative gain raises the ELBO before the refit, so the screen saves refits without changing what the search accepts.}
\item{null_check}{\code{evbtot_auto()}: compare the final fit with the model without components and return the latter if its ELBO is higher.}
}
\value{A list with one element per argument. \code{evbtot()} and \code{evbtot_auto()} fill the \code{NULL} elements with their own defaults and store the result as \code{control} in the fit.}
\description{Settings of the fitting algorithm for \code{evbtot()} and \code{evbtot_auto()}, in the way \code{glm.control()} is used with \code{glm()}. The same settings can be passed by name to either function; a misspelled name is an error.}
\examples{
d <- simulate_tot_data(60, c(4, 3), 5, rank = 2, snr = 2, seed = 1)
ctl <- evbtot_control(max_iter = 1000, tol = 1e-6, eb_freeze = 5)
fit <- evbtot(d$X, d$Y, rank = 3, seed = 2, control = ctl)
# the same fit, with the settings given by name
fit2 <- evbtot(d$X, d$Y, rank = 3, seed = 2, max_iter = 1000, tol = 1e-6, eb_freeze = 5)
all.equal(coef(fit), coef(fit2))
fit$control$max_iter
}
