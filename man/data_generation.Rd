
\name{simulate_tot_data}
\alias{simulate_tot_data}
\alias{simulate_cp_coefficient}
\alias{make_observation_mask}
\alias{make_simulation_start}
\alias{identity_design}
\title{Simulation and Mask Generators}
\description{Generate CP coefficients, tensor-on-tensor data, observation masks, and controlled truth-near starts.}
\usage{
simulate_cp_coefficient(P_dims, Q_dims, rank, component_strengths = NULL,
                        decay = 0.8, seed = NULL)
simulate_tot_data(n, P_dims, Q_dims, rank, snr, decay = 0.8,
                  predictor = c("iid", "ar1"), rho_x = 0.5,
                  error = c("gaussian", "t", "response_ar1"),
                  error_df = 5, rho_y = 0.5, seed = NULL)
make_observation_mask(Y, missing_fraction, type = c("mcar", "fiber"),
                      fiber_mode = length(dim(Y)) - 1L, seed = NULL)
make_simulation_start(truth, fitted_rank, perturbation = 0.05,
                      extra_strength = 0.05, seed = NULL)
identity_design(n)
}
\arguments{
\item{P_dims,Q_dims}{Mode dimensions.}
\item{rank}{True CP rank.}
\item{component_strengths}{Optional component amplitudes.}
\item{decay}{Geometric amplitude decay.}
\item{seed}{Optional seed.}
\item{n}{Sample size.}
\item{snr}{Signal-to-noise ratio.}
\item{predictor,error}{Distribution choices.}
\item{rho_x,rho_y}{AR(1) correlations.}
\item{error_df}{t degrees of freedom.}
\item{Y}{Response array.}
\item{missing_fraction}{Target missing fraction.}
\item{type}{Mask type.}
\item{fiber_mode}{Response fiber mode.}
\item{truth}{Simulated truth object.}
\item{fitted_rank}{Working rank.}
\item{perturbation}{Factor perturbation.}
\item{extra_strength}{Nuisance component strength.}
}
\value{A simulation list, logical mask, factor start, or identity design.}
