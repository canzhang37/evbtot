
\name{tot_ridge}
\alias{tot_ridge}
\title{Reduced-CP-Rank Ridge Regression}
\usage{tot_ridge(X, Y, rank, lambda = NULL,
          lambda_grid = c(0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100),
          folds = 5L, init = NULL, max_iter = 200L, tol = 1e-5,
          seed = 1L, verbose = FALSE)}
\arguments{
\item{X,Y}{Tensor predictor and response arrays.}
\item{rank}{Working CP rank.}
\item{lambda}{Optional absolute ridge penalty.}
\item{lambda_grid}{Relative CV grid.}
\item{folds}{Number of CV folds.}
\item{init}{Optional U/V start.}
\item{max_iter}{Maximum number of iterations.}
\item{tol}{Objective tolerance.}
\item{seed}{Seed.}
\item{verbose}{Print diagnostics.}
}
\value{
An object of class \code{c("tot_ridge_fit", "tot_fit")} with the elements of \code{\link{tot_ls}} except \code{best_start} (\code{method} is \code{"TOT-Ridge"}, and \code{objective} adds the penalty \eqn{\lambda \|B\|_F^2}), and
\item{lambda, selected_lambda}{The penalty used.}
\item{selected_lambda_rel}{The chosen value of \code{lambda_grid}, relative to the mean column sum of squares of the predictors; \code{NA} when \code{lambda} is given.}
\item{cv}{When the penalty is chosen by cross-validation, a data frame with \code{lambda_rel}, \code{lambda}, and \code{mean_mse} (the mean held-out error over the folds); absent otherwise.}
}
\description{Fits the reduced-CP-rank tensor-on-tensor ridge objective.}
