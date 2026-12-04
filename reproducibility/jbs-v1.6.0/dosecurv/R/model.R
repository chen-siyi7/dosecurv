
unpack_theta <- function(theta, J) {
  stopifnot(length(theta) == 2L * J + 3L, J >= 3L)
  alpha_T   <- theta[1L]
  beta_T    <- theta[2L:J]
  alpha_E   <- theta[J + 1L]
  gamma_fr  <- theta[(J + 2L):(2L * J)]
  gamma     <- c(gamma_fr, -sum(gamma_fr))
  log_sT    <- theta[2L * J + 1L]
  log_sE    <- theta[2L * J + 2L]
  atanh_rho <- theta[2L * J + 3L]
  list(
    alpha_T   = alpha_T,
    beta_T    = beta_T,
    alpha_E   = alpha_E,
    gamma     = gamma,
    log_sT    = log_sT,
    log_sE    = log_sE,
    atanh_rho = atanh_rho,
    sT        = exp(log_sT),
    sE        = exp(log_sE),
    rho       = tanh(atanh_rho)
  )
}

.mu_T_vec <- function(alpha_T, beta_T) {
  alpha_T + c(0, cumsum(softplus(beta_T)))
}

neg_log_post <- function(theta, Y_T, Y_E, doses, J) {
  if (length(Y_T) != length(Y_E) || length(Y_T) != length(doses) ||
      any(!is.finite(Y_T)) || any(!is.na(Y_E) & !is.finite(Y_E)) ||
      anyNA(doses) || any(doses < 1L | doses > J | doses != floor(doses))) {
    stop("Invalid outcomes or dose indices; only pending Y_E may be NA.")
  }
  p <- unpack_theta(theta, J)
  mu_T <- .mu_T_vec(p$alpha_T, p$beta_T)
  mu_E <- p$alpha_E + p$gamma
  one_m <- 1 - p$rho^2
  if (one_m <= 1e-12) {
    return(1e20)
  }
  eT <- Y_T - mu_T[doses]
  observed <- !is.na(Y_E)
  eE <- Y_E[observed] - mu_E[doses[observed]]
  eT_observed <- eT[observed]
  n  <- sum(observed)
  log_det <- log(p$sT^2 * p$sE^2 * one_m)
  quad <- (eT_observed^2 / p$sT^2
           - 2 * p$rho * eT_observed * eE / (p$sT * p$sE)
           + eE^2 / p$sE^2) / one_m
  log_lik <- -0.5 * n * (2 * log(2 * pi) + log_det) - 0.5 * sum(quad)
  log_lik <- log_lik + sum(stats::dnorm(eT[!observed], sd = p$sT,
                                       log = TRUE))

  lp <- -0.5 * p$alpha_T^2 / 4
  lp <- lp - 0.5 * sum((p$beta_T - (-1))^2 / 2)
  lp <- lp - 0.5 * p$alpha_E^2 / 4
  if (J >= 3L) {
    d2 <- p$gamma[3L:J] - 2 * p$gamma[2L:(J - 1L)] + p$gamma[1L:(J - 2L)]
    lp <- lp - 0.5 * sum(d2^2)
  }
  lp <- lp - 0.5 * p$gamma[1L]^2 / 4 - 0.5 * p$gamma[2L]^2 / 4
  lp <- lp + p$log_sT - 0.5 * exp(2 * p$log_sT)
  lp <- lp + p$log_sE - 0.5 * exp(2 * p$log_sE)
  lp <- lp + log(one_m)

  -(log_lik + lp)
}

.numerical_hessian <- function(f, x, args, eps = 1e-4) {
  n <- length(x)
  f0 <- do.call(f, c(list(x), args))
  fp <- fm <- numeric(n)
  for (i in seq_len(n)) {
    xi <- x; xi[i] <- xi[i] + eps; fp[i] <- do.call(f, c(list(xi), args))
    xi <- x; xi[i] <- xi[i] - eps; fm[i] <- do.call(f, c(list(xi), args))
  }
  H <- matrix(0, n, n)
  for (i in seq_len(n)) H[i, i] <- (fp[i] - 2 * f0 + fm[i]) / eps^2
  if (n >= 2L) {
    for (i in seq_len(n - 1L)) {
      for (j in (i + 1L):n) {
        xij <- x; xij[i] <- xij[i] + eps; xij[j] <- xij[j] + eps
        fpp <- do.call(f, c(list(xij), args))
        H[i, j] <- (fpp - fp[i] - fp[j] + f0) / eps^2
        H[j, i] <- H[i, j]
      }
    }
  }
  H
}
