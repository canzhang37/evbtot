# some tests stop fits early on purpose,
# so the convergence warning is expected
short <- function(expr)
  withCallingHandlers(expr, evbtot_not_converged = function(w) invokeRestart("muffleWarning"))
