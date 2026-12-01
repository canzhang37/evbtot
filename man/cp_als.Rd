\name{cp_als}
\alias{cp_als}
\title{CP Alternating Least Squares}
\usage{cp_als(Y, rank, init = NULL, n_starts = 1L, max_iter = 200L,
       tol = 1e-6, ridge = 1e-8, seed = 1L, cores = NULL,
       return_reconstruction = FALSE, verbose = FALSE)}
\arguments{
\item{Y}{Tensor to decompose.}
\item{rank}{CP rank.}
\item{init}{Optional factor start, a list with element \code{factors}.}
\item{n_starts}{Number of starts.}
\item{max_iter}{Maximum number of iterations.}
\item{tol}{Loss tolerance.}
\item{ridge}{Numerical ridge.}
\item{seed}{Seed.}
\item{cores}{Cores for parallel starts (not used on Windows). Defaults to \code{EVBTOT_CORES} or \code{SLURM_CPUS_PER_TASK}.}
\item{return_reconstruction}{Return the fitted tensor.}
\item{verbose}{Print diagnostics.}
}
\value{
An object of class \code{cp_als_fit}, a list with
\item{factors}{Factor matrices, one per mode, with one column per component, in decreasing order of amplitude.}
\item{lambda_r}{Amplitude of each component.}
\item{loss}{Squared error of the best start.}
\item{iterations, converged}{Iterations of the best start, and whether it converged.}
\item{rank}{The rank.}
\item{start, best_start}{The start with the smallest loss.}
\item{all_start_losses}{The loss of every start.}
\item{cores}{Number of cores used.}
\item{reconstruction}{The fitted array, with \code{return_reconstruction = TRUE} only.}
\item{call}{The matched call.}
}
\description{Computes a fixed-rank CP decomposition by alternating least squares with vectorized MTTKRP updates.}
