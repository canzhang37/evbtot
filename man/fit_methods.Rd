
\name{fit-methods}
\alias{predict.evbtot_fit}
\alias{coef.evbtot_fit}
\alias{fitted.evbtot_fit}
\alias{print.evbtot_fit}
\alias{summary.evbtot_fit}
\alias{print.summary.evbtot_fit}
\alias{predict.tot_fit}
\alias{coef.tot_fit}
\alias{print.tot_fit}
\alias{summary.tot_fit}
\alias{print.summary.tot_fit}
\alias{print.cp_als_fit}
\alias{summary.cp_als_fit}
\alias{predict.als_em_fit}
\alias{coef.als_em_fit}
\alias{print.als_em_fit}
\alias{summary.als_em_fit}
\title{Methods for Fitted Objects}
\description{Prediction, coefficient extraction, printing, and summaries for fitted objects.}
\usage{
\method{predict}{evbtot_fit}(object, newdata = NULL, ...)
\method{coef}{evbtot_fit}(object, type = c("array", "matrix"), ...)
\method{fitted}{evbtot_fit}(object, ...)
\method{summary}{evbtot_fit}(object, ...)
\method{print}{evbtot_fit}(x, ...)
\method{print}{summary.evbtot_fit}(x, ...)
\method{predict}{tot_fit}(object, newdata, ...)
\method{coef}{tot_fit}(object, type = c("array", "matrix"), ...)
\method{summary}{tot_fit}(object, ...)
\method{print}{tot_fit}(x, ...)
\method{print}{summary.tot_fit}(x, ...)
\method{summary}{cp_als_fit}(object, ...)
\method{print}{cp_als_fit}(x, ...)
\method{predict}{als_em_fit}(object, newdata, ...)
\method{coef}{als_em_fit}(object, type = c("array", "matrix"), ...)
\method{summary}{als_em_fit}(object, ...)
\method{print}{als_em_fit}(x, ...)
}
\arguments{
\item{object}{A fitted object from \code{evbtot()}, \code{evbtot_auto()},
\code{tot_ls()}, \code{tot_ridge()}, \code{cp_als()}, or \code{als_em()}, as appropriate.}
\item{x}{A fitted object or its summary, as appropriate.}
\item{newdata}{Predictors with samples in the first dimension and the same predictor
dimensions as in the fit. The EVBTOT method also accepts a vector for one predictor
or a data frame for matrix predictors. If \code{NULL}, it returns the training fitted
values. The TOT and ALS-EM methods require \code{newdata}.}
\item{type}{Return the coefficient tensor (\code{"array"}) or its
\eqn{P \times Q} matrix unfolding (\code{"matrix"}), where \eqn{P} and \eqn{Q}
are the products of the predictor and response dimensions.}
\item{...}{Additional arguments; currently unused.}
}
\value{
\code{predict()} returns an array with the number of samples first, followed by the
response dimensions. \code{fitted()} returns the same array for the training data.
These are fitted means at every entry; \code{Y_imputed} instead preserves observed
responses and fills only the missing entries.

\code{coef()} returns either an array with the predictor dimensions followed by the
response dimensions, or the coefficient matrix. Unfolding uses R's column-major order.
\code{summary()} returns a list with the rank, component strengths, and available
convergence, noise, or objective information. \code{print()} returns its argument invisibly.
}
\details{
Fits from \code{evbtot_auto()} inherit the prediction, coefficient, fitted-value,
and summary methods of \code{evbtot_fit}; their rank is the selected rank.
Prediction applies the fitted linear coefficient without adding an intercept or
centering or scaling the data. Apply the training preprocessing to new predictors
and undo any response transformation when interpreting predictions.
}
\seealso{\code{\link{evbtot}}, \code{\link{evbtot_auto}}}
\examples{
d <- simulate_tot_data(40, 3, c(3, 2), rank = 1, snr = 3, seed = 1)
fit <- evbtot(d$X, d$Y, rank = 1, seed = 2, max_iter = 1000)
summary(fit)
dim(coef(fit))
dim(coef(fit, type = "matrix"))
dim(predict(fit, d$X[1:5, , drop = FALSE]))
all.equal(predict(fit), fitted(fit))
}
