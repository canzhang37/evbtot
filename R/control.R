# Algorithm settings, as glm.control() for glm().
# NULL means the default of the function that uses them.

evbtot_control <- function(max_iter = NULL, tol = NULL, search_tol = NULL, eb_freeze = NULL,
                           init_candidates = 50L, init_finalists = 5L,
                           first_stage = 200L, masked = NULL,
                           engine = c("reference", "auto", "identity", "k1", "general"),
                           track_elbo = FALSE,
                           prune = NULL, delete = TRUE, revive = NULL,
                           screen = TRUE, null_check = TRUE) {
  if (!is.null(max_iter) && (!is.numeric(max_iter) || max_iter < 1))
    stop("'max_iter' must be at least 1", call. = FALSE)
  if (!is.null(tol) && (!is.numeric(tol) || tol <= 0))
    stop("'tol' must be > 0", call. = FALSE)
  if (!is.null(search_tol) && (!is.numeric(search_tol) || search_tol <= 0))
    stop("'search_tol' must be > 0", call. = FALSE)
  if (!is.null(eb_freeze) && (!is.numeric(eb_freeze) || eb_freeze < 0))
    stop("'eb_freeze' must be >= 0", call. = FALSE)
  if (!is.numeric(init_candidates) || !is.numeric(init_finalists) || min(init_candidates, init_finalists) < 1)
    stop("'init_candidates' and 'init_finalists' must be at least 1", call. = FALSE)
  if (!is.numeric(first_stage) || first_stage < 0)
    stop("'first_stage' must be >= 0", call. = FALSE)
  list(max_iter = max_iter, tol = tol, search_tol = search_tol, eb_freeze = eb_freeze,
       init_candidates = init_candidates, init_finalists = init_finalists,
       first_stage = first_stage, masked = masked, engine = match.arg(engine),
       track_elbo = track_elbo, prune = prune, delete = delete, revive = revive,
       screen = screen, null_check = null_check)
}

# control, then names in ..., then defaults;
# a misspelled name is an error
.evb_control <- function(control, dots, defaults) {
  if (!is.list(control))
    stop("control must be a list, e.g. evbtot_control(max_iter = 500)", call. = FALSE)
  for (a in list(control, dots))
    if (length(a) && (is.null(names(a)) || any(names(a) == "")))
      stop("settings must be named, e.g. max_iter = 500", call. = FALSE)
  args <- utils::modifyList(as.list(control), dots)
  unknown <- setdiff(names(args), names(formals(evbtot_control)))
  if (length(unknown))
    stop("unknown setting: ", paste(unknown, collapse = ", "), " (see ?evbtot_control)", call. = FALSE)
  ctl <- do.call(evbtot_control, args)
  for (nm in names(defaults)) if (is.null(ctl[[nm]])) ctl[[nm]] <- defaults[[nm]]
  ctl
}

# own warning class, so callers can silence it
.evb_warn_not_converged <- function(fun, max_iter) {
  warning(warningCondition(
    paste0(fun, " did not converge in ", max_iter, " iterations; raise max_iter or tol"),
    class = "evbtot_not_converged"))
}
