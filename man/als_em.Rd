
\name{als_em}
\alias{als_em}
\title{ALS-EM for Missing Tensor Responses}
\usage{als_em(X, Y, rank, obs_mask = NULL, init = NULL, max_em = 20L,
       max_iter = 100L, tol = 1e-6, em_tol = 1e-4,
       seed = 1L, verbose = FALSE)}
\arguments{
\item{X,Y}{Tensor predictor and response arrays.}
\item{rank}{Working CP rank.}
\item{obs_mask}{Logical observation mask.}
\item{init}{Optional U/V factor start.}
\item{max_em}{Maximum EM cycles.}
\item{max_iter}{Maximum ALS iterations per cycle.}
\item{tol}{ALS tolerance.}
\item{em_tol}{Imputation tolerance.}
\item{seed}{Seed.}
\item{verbose}{Print diagnostics.}
}
\value{
An object of class \code{als_em_fit}, a list with
\item{B_hat}{The coefficient, a \eqn{P \times Q} matrix.}
\item{U, V}{Factor matrices, one per predictor (response) mode, with one column per component, in decreasing order of amplitude.}
\item{lambda_r}{Amplitude of each component.}
\item{Y_imputed}{\code{Y} with its missing entries filled in from the fit.}
\item{obs_mask}{The logical mask, \code{TRUE} where observed.}
\item{iterations, converged, loss}{ALS iterations of the last cycle, whether they converged, and the squared error on the filled-in array.}
\item{em_iterations, em_converged}{Number of EM cycles, and whether the change in the imputed entries fell below \code{em_tol}.}
\item{rank, P_dims, Q_dims}{Rank and the dimensions of the predictor and response modes.}
\item{call}{The matched call.}
}
\description{Fits a fixed-rank component-wise ALS model with deterministic response imputation.}
