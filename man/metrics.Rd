
\name{relative_squared_error}
\alias{relative_squared_error}
\alias{clean_prediction_rse}
\alias{component_strengths}
\alias{effective_component_count}
\title{EVBTOT Evaluation Metrics}
\usage{
relative_squared_error(truth, estimate, index = NULL)
clean_prediction_rse(B_true, B_est, X)
component_strengths(object)
effective_component_count(object, threshold = 0.01)
}
\arguments{
\item{truth,estimate}{Numeric objects.}
\item{index}{Optional subset.}
\item{B_true,B_est}{Coefficient matrices.}
\item{X}{Predictor array.}
\item{object}{Fit object or strength vector.}
\item{threshold}{Relative strength threshold.}
}
\value{A numeric metric or component count.}
\description{Metrics used in simulations and demonstrations.}
