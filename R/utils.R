
# Resample posterior draws with unequal importance weights
importance_sampling <- function(posterior) {
  
  log_w <- posterior$posterior$log_w
  posterior$posterior$log_w <- NULL
  
  if (all(log_w == -Inf)) {
    stop("No draw satisfies the identifying restrictions, try increasing max_tries.")
  }
  
  # only relative weights matter, rescale by the largest to avoid overflow
  w <- exp(log_w - max(log_w))
  posterior$posterior$ess <- sum(w)^2/sum(w^2)
  
  if (all(w == 1)) {
    return(posterior)
  }
  
  S <- length(w)
  indices <- sample(seq_len(S), S, replace = TRUE, prob = w)

  # resample every posterior object stored with draws along its last dimension
  # (hyper, A, B, Q, Sigma, Theta0, shocks, sigma, ...)
  for (name in setdiff(names(posterior$posterior), "ess")) {
    x <- posterior$posterior[[name]]
    d <- dim(x)
    if (is.null(d) || d[length(d)] != S) next
    index <- c(rep(list(TRUE), length(d) - 1), list(indices))
    posterior$posterior[[name]] <- do.call(`[`, c(list(x), index, drop = FALSE))
  }
  return(posterior)
}
