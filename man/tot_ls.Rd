
\name{tot_ls}
\alias{tot_ls}
\title{Reduced-CP-Rank Least Squares}
\usage{tot_ls(X, Y, rank, init = NULL, n_starts = 1L,
       max_iter = 200L, tol = 1e-5, seed = 1L, verbose = FALSE)}
\arguments{
\item{X,Y}{Tensor predictor and response arrays.}
\item{rank}{Working CP rank.}
\item{init}{Optional U/V factor start.}
\item{n_starts}{Number of starts.}
\item{max_iter}{Maximum number of iterations.}
\item{tol}{Objective tolerance.}
\item{seed}{Seed.}
\item{verbose}{Print diagnostics.}
}
\value{
An object of class \code{c("tot_ls_fit", "tot_fit")}, a list with
\item{B_hat}{The coefficient, a \eqn{P \times Q} matrix.}
\item{U, V}{Factor matrices, one per predictor (response) mode, with one column per component, in decreasing order of amplitude.}
\item{lambda_r}{Amplitude of each component.}
\item{objective}{Final residual sum of squares.}
\item{objective_trace}{Objective at each iteration.}
\item{iterations, converged}{Number of iterations, and whether the relative change fell below \code{tol}.}
\item{lambda}{The ridge penalty, 0 here.}
\item{rank, P_dims, Q_dims}{Rank and the dimensions of the predictor and response modes.}
\item{method}{\code{"TOT-LS"}.}
\item{best_start}{The start with the smallest objective.}
\item{call}{The matched call.}
}
\description{Fits the unpenalized reduced-CP-rank tensor-on-tensor regression objective.}
