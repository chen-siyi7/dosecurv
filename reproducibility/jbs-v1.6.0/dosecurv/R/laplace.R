fit_laplace <- function(Y_T, Y_E, doses, J, theta_init = NULL, maxit = 200L) {
  P <- .n_params(J)
  if (is.null(theta_init)) {
    theta_init <- .theta_default(J)
  }
  stopifnot(length(theta_init) == P)

  fit <- try(
    stats::optim(
      par     = theta_init,
      fn      = neg_log_post,
      Y_T     = Y_T,
      Y_E     = Y_E,
      doses   = doses,
      J       = J,
      method  = "L-BFGS-B",
      control = list(maxit = maxit, factr = 1e9)
    ),
    silent = TRUE
  )

  if (inherits(fit, "try-error") || fit$convergence != 0L) {
    return(list(ok = FALSE, theta = theta_init, cov = diag(0.1, P)))
  }

  theta_hat <- fit$par
  H <- .numerical_hessian(
    neg_log_post, theta_hat,
    list(Y_T = Y_T, Y_E = Y_E, doses = doses, J = J)
  )
  H <- 0.5 * (H + t(H))

  cov_mat <- try(solve(H + diag(1e-5, P)), silent = TRUE)
  if (inherits(cov_mat, "try-error")) {
    cov_mat <- MASS::ginv(H + diag(1e-3, P))
  }
  cov_mat <- 0.5 * (cov_mat + t(cov_mat))
  ev <- eigen(cov_mat, symmetric = TRUE, only.values = TRUE)$values
  if (any(ev <= 0)) {
    cov_mat <- cov_mat + diag(1e-4 - min(ev), P)
  }

  list(ok = TRUE, theta = theta_hat, cov = cov_mat)
}

sample_posterior <- function(theta_hat, cov, S) {
  P <- length(theta_hat)
  L <- try(chol(cov), silent = TRUE)
  Z <- matrix(stats::rnorm(S * P), nrow = S)
  if (inherits(L, "try-error")) {
    e <- eigen(cov, symmetric = TRUE)
    Lfb <- e$vectors %*% diag(sqrt(pmax(e$values, 1e-8)))
    return(matrix(theta_hat, S, P, byrow = TRUE) + Z %*% t(Lfb))
  }
  matrix(theta_hat, S, P, byrow = TRUE) + Z %*% L
}
