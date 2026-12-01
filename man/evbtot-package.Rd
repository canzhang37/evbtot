\name{evbtot-package}
\alias{evbtot-package}
\docType{package}
\title{Empirical Variational Bayes Tensor-on-Tensor Regression}
\description{
CP tensor-on-tensor regression, factorization, and imputation by empirical variational Bayes.
Each CP component has its own mode-specific Gaussian prior scales, estimated with the noise
variance, so components the data do not support shrink toward zero without a penalty to tune.
}
\details{
Start with \code{\link{evbtot_auto}}: it fits from a generous working rank and removes the
components that lower the ELBO. Factorization and imputation use the identity design,
\code{X = identity_design(n)}.

\tabular{ll}{
Main methods \tab \code{\link{evbtot_auto}}, \code{\link{evbtot}} (one fit at a fixed rank), \code{\link{evbtot_control}} (settings) \cr
Starts and paths \tab \code{\link{tournament_start}}, \code{\link{elbo_rank_path}}, \code{\link{observed_decomp_elbo}} \cr
Fitted objects \tab \code{\link[=predict.evbtot_fit]{predict}}, \code{coef}, \code{fitted}, \code{summary}, \code{print} \cr
Comparison methods \tab \code{\link{tot_ls}}, \code{\link{tot_ridge}}, \code{\link{cp_als}}, \code{\link{als_em}}, \code{\link{cp_als_em}} \cr
Simulation \tab \code{\link{simulate_tot_data}}, \code{\link{simulate_cp_coefficient}}, \code{\link{make_observation_mask}}, \code{\link{make_simulation_start}}, \code{\link{identity_design}} \cr
Metrics \tab \code{\link{relative_squared_error}}, \code{\link{clean_prediction_rse}}, \code{\link{component_strengths}}, \code{\link{effective_component_count}}
}

Data. Arrays have the sample dimension first. Missing responses are \code{NA} in \code{Y}, or
\code{FALSE} in \code{obs_mask}. The predictors \code{X} must have no missing entries: fill them
in first, and the fit then treats the filled-in values as known.

Warnings.
\itemize{
\item \dQuote{did not converge in max_iter iterations}: the fit stopped at \code{max_iter}.
Raise \code{max_iter} or \code{tol}. The warning has class \code{evbtot_not_converged}, so it
can be muffled on its own.
\item \dQuote{evbtot_auto kept all R components of the working rank}: every component survived,
so the working rank may be too small. Refit with a larger \code{rank}.
}

A regression from raw data to predictions on the original scale:
\code{demo("regression_workflow", package = "evbtot")}.
}
\references{
Zhang, C., and Lock, E. F. (2026). Empirical variational Bayes for tensor regression,
factorization, and imputation. Manuscript in preparation.
}
