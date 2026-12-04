softplus <- function(x) {
  pmax(x, 0) + log1p(exp(-abs(x)))
}

g_logistic <- function(y) {
  stats::plogis(y)
}

.n_params <- function(J) {
  2L * J + 3L
}

.check_probability <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x <= 0 || x >= 1) {
    stop(name, " must be a finite number strictly between 0 and 1.")
  }
}

.check_count <- function(x, name, minimum = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < minimum || x != floor(x) || x > .Machine$integer.max) {
    stop(name, " must be an integer >= ", minimum, ".")
  }
}

.theta_default <- function(J) {
  P <- .n_params(J)
  theta <- numeric(P)
  theta[1L]            <- -1.5
  theta[2L:J]          <- -1.0
  theta[J + 1L]        <-  0
  theta[2L * J + 1L]   <- log(0.5)
  theta[2L * J + 2L]   <- log(0.5)
  theta[2L * J + 3L]   <-  0
  theta
}
