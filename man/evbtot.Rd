\name{evbtot}
\alias{evbtot}
\title{Fit EVBTOT}
\usage{
evbtot(X, Y, rank, init = c("tournament", "random"), obs_mask = NULL,
       seed = NULL, verbose = FALSE, control = list(), ...)
}
\arguments{
\item{X}{Predictor array with sample dimension first, without missing entries (fill in missing predictors first, the fit then treats the filled-in values as known). Use \code{identity_design(n)} for factorization.}
\item{Y}{Response array with sample dimension first. \code{NA} entries are treated as missing. In regression they are refilled with the current fit before every iteration.}
\item{rank}{Working CP rank, a positive integer. It is an upper bound: components the data do not support shrink toward zero.}
\item{init}{\code{"tournament"} (default), \code{"random"}, or a list with factor matrices \code{U} and \code{V}, or a complete warm state such as the output of \code{tournament_start()}.}
\item{obs_mask}{Logical array with the same number of entries as \code{Y}, \code{TRUE} where \code{Y} is observed.}
\item{seed}{Optional seed set before the start is drawn.}
\item{verbose}{Print the noise variance and the relative change at every iteration.}
\item{control}{Settings of the algorithm, usually from \code{evbtot_control()}. Those left \code{NULL} take the settings of the paper, as in \code{evbtot_auto()}: at most 5000 iterations, \code{tol = 1e-6}, the empirical-Bayes scales held fixed for the first 5 iterations, and the masked updates for factorization with missing entries.}
\item{...}{Settings of \code{evbtot_control()} given by name, a shortcut for \code{control}, e.g. \code{max_iter = 500}.}
}
\value{
An object of class \code{evbtot_fit}, a list with
\item{B_hat}{The coefficient, a \eqn{P \times Q} matrix with \eqn{P = \prod_k P_k} and \eqn{Q = \prod_l Q_l}.}
\item{fitted.values}{Fitted responses, an array with the dimensions of \code{Y}.}
\item{Y_imputed}{With missing responses, \code{Y} with its missing entries filled in from the fit; otherwise \code{NULL}.}
\item{lambda_r}{Amplitude of each component, the product of the norms of its factor means. Components are in decreasing order of amplitude.}
\item{sigma2}{Noise variance.}
\item{U_mu, V_mu}{Factor means: a list over predictor (response) modes, each a list over components of mean vectors.}
\item{Sigma_u}{Posterior covariances of the predictor factors, a list over modes of lists of \eqn{P_k \times P_k} matrices.}
\item{tau_v}{Posterior variances of the response factors, an \eqn{L \times R} matrix.}
\item{c_u, c_v}{Prior scales, \eqn{K \times R} and \eqn{L \times R} matrices.}
\item{iterations}{Number of iterations.}
\item{converged}{\code{TRUE} when the relative change fell below \code{tol} before \code{max_iter}.}
\item{elbo_trace}{ELBO at each iteration with \code{track_elbo = TRUE}, otherwise \code{NULL}.}
\item{rank, P_dims, Q_dims}{Working rank and the dimensions of the predictor and response modes.}
\item{obs_mask}{With missing responses, the logical mask (\code{TRUE} where observed); otherwise \code{NULL}.}
\item{tolerance, max_iter, eb_freeze}{Settings used.}
\item{initialization}{\code{"tournament"}, \code{"random"}, or \code{"user"} (a warm start).}
\item{engine}{Engine used: \code{"reference"}, \code{"identity"}, \code{"k1"}, \code{"general"}, or \code{"masked"}.}
\item{control}{All settings, as returned by \code{\link{evbtot_control}}.}
\item{call}{The matched call.}
With \code{masked = TRUE} the fit also has \code{obs_elbo} (the observed-data ELBO, which \code{elbo_trace} then records over the masked stage), \code{var_v} (the posterior variances of the response-factor entries, one \eqn{Q_l \times R} matrix per mode, with their means in \code{tau_v}), and \code{first_stage_iterations}; \code{Sigma_u} then holds the per-row variances of the loadings on its diagonal.
}
\section{Warning}{When the fit stops at \code{max_iter} before the relative change falls below \code{tol}, \code{converged} is \code{FALSE} and the function warns.}
\description{Fits fixed-rank empirical variational Bayes tensor-on-tensor regression. The tournament start finds each component in turn by short power iterations from random candidates on the deflated response.}
\seealso{\code{\link{evbtot_control}} for the settings, \code{\link{evbtot_auto}} to choose the rank.}
\examples{
# factorization of a 30 x 6 x 5 array with 20\% of entries missing, at a generous rank
set.seed(1)
truth <- simulate_cp_coefficient(30, c(6, 5), 2, component_strengths = c(2, 1))
Y <- array(as.vector(truth$B) + 0.1 * rnorm(900), dim = c(30, 6, 5))
mask <- make_observation_mask(Y, 0.2, seed = 2)
# (masked updates after a short refilling stage, the default with missing entries)
fit <- evbtot(identity_design(30), Y, rank = 4, obs_mask = mask, seed = 3)
fit$lambda_r                      # extra components shrink toward zero
effective_component_count(fit)
fit$obs_elbo

# the same array, refilling the missing entries throughout;
# settings go by name or through control
fitr <- evbtot(identity_design(30), Y, rank = 4, obs_mask = mask, seed = 3,
               control = evbtot_control(masked = FALSE, engine = "auto"))

# regression with a 4 x 3 predictor and a 3 x 2 response
d <- simulate_tot_data(60, c(4, 3), c(3, 2), rank = 2, snr = 2, seed = 4)
fit2 <- evbtot(d$X, d$Y, rank = 3, seed = 5)
dim(coef(fit2))
}
