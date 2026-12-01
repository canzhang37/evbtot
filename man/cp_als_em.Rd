\name{cp_als_em}
\alias{cp_als_em}
\title{ALS-EM for CP Decomposition with Missing Entries}
\usage{
cp_als_em(Y, rank, obs_mask, init, inner_sweeps = 2L, max_em = 100L,
          em_tol = 1e-4, seed = 1L, verbose = FALSE)
}
\arguments{
\item{Y}{Array with the sample mode first.}
\item{rank}{CP rank.}
\item{obs_mask}{Logical mask, TRUE for observed entries.}
\item{init}{Start: list with factor matrices \code{U} (sample mode) and \code{V} (other modes).}
\item{inner_sweeps}{CP-ALS iterations per EM cycle.}
\item{max_em,em_tol}{Cap on EM cycles, and tolerance on the relative change in the imputed entries.}
\item{seed}{Seed.}
\item{verbose}{Print progress.}
}
\value{
An object of class \code{als_em_fit}, a list with
\item{U, V}{Factor matrices: \code{U} a list with the sample-mode matrix, \code{V} one matrix per other mode, with one column per component, in decreasing order of amplitude.}
\item{B_hat}{The fitted array as an \eqn{N \times Q} matrix.}
\item{lambda_r}{Amplitude of each component.}
\item{Y_imputed}{\code{Y} with its missing entries filled in from the fit.}
\item{obs_mask}{The logical mask, \code{TRUE} where observed.}
\item{rank, P_dims, Q_dims}{Rank, the number of samples, and the dimensions of the other modes.}
\item{em_iterations, em_converged, converged}{Number of EM cycles, and whether the change in the imputed entries fell below \code{em_tol} (\code{converged} is the same flag).}
\item{final_impute_change}{Relative change in the imputed entries in the last cycle.}
\item{iterations, inner_sweeps, total_inner_sweeps}{CP-ALS sweeps per cycle (both) and in total.}
\item{trace}{Data frame with one row per cycle: \code{em_cycle}, \code{impute_change}, \code{complete_loss}, and \code{observed_rse}.}
\item{max_em, em_tol}{Settings used.}
}
\description{Least squares on the observed entries: refill the missing entries from the current fit, then run a few CP-ALS iterations on the completed array.}
