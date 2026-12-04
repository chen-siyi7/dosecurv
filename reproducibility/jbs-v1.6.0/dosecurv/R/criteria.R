unpack_samples <- function(samples, J) {
  S <- nrow(samples)
  aT     <- samples[, 1L]
  bT     <- samples[, 2L:J, drop = FALSE]
  aE     <- samples[, J + 1L]
  gf     <- samples[, (J + 2L):(2L * J), drop = FALSE]
  gamma  <- cbind(gf, -rowSums(gf))
  log_sT <- samples[, 2L * J + 1L]
  log_sE <- samples[, 2L * J + 2L]
  atRho  <- samples[, 2L * J + 3L]
  incs   <- softplus(bT)
  cum    <- t(apply(incs, 1L, cumsum))
  if (ncol(cum) == 1L) cum <- matrix(cum, S, 1L)
  mu_T   <- cbind(aT, aT + cum)
  mu_E   <- aE + gamma
  list(mu_T = mu_T, mu_E = mu_E,
       sT = exp(log_sT), sE = exp(log_sE), rho = tanh(atRho))
}

eu_joint <- function(samples, M, util, J) {
  up <- unpack_samples(samples, J)
  S <- nrow(samples)
  eu <- numeric(J)
  for (j in seq_len(J)) {
    z1 <- matrix(stats::rnorm(S * M), S, M)
    z2 <- matrix(stats::rnorm(S * M), S, M)
    s_omr <- sqrt(pmax(1 - up$rho^2, 0))
    yT <- up$mu_T[, j] + up$sT * z1
    yE <- up$mu_E[, j] + up$sE * (up$rho * z1 + s_omr * z2)
    xT <- stats::plogis(yT)
    xE <- stats::plogis(yE)
    eu[j] <- mean(util(xT, xE))
  }
  eu
}

eu_marginal <- function(samples, M, util, J) {
  up <- unpack_samples(samples, J)
  S <- nrow(samples)
  eu <- numeric(J)
  for (j in seq_len(J)) {
    z1 <- matrix(stats::rnorm(S * M), S, M)
    z2 <- matrix(stats::rnorm(S * M), S, M)
    yT <- up$mu_T[, j] + up$sT * z1
    yE <- up$mu_E[, j] + up$sE * z2
    xT <- stats::plogis(yT)
    xE <- stats::plogis(yE)
    eu[j] <- mean(util(xT, xE))
  }
  eu
}

eu_plugin <- function(theta_hat, util, J) {
  p <- unpack_theta(theta_hat, J)
  mu_T <- .mu_T_vec(p$alpha_T, p$beta_T)
  mu_E <- p$alpha_E + p$gamma
  xT <- stats::plogis(mu_T)
  xE <- stats::plogis(mu_E)
  util(xT, xE)
}

predict_outcomes <- function(samples, M, dose, J) {
  stopifnot(dose >= 1L, dose <= J)
  up <- unpack_samples(samples, J)
  S <- nrow(samples)
  z1 <- matrix(stats::rnorm(S * M), S, M)
  z2 <- matrix(stats::rnorm(S * M), S, M)
  s_omr <- sqrt(pmax(1 - up$rho^2, 0))
  yT <- up$mu_T[, dose] + up$sT * z1
  yE <- up$mu_E[, dose] + up$sE * (up$rho * z1 + s_omr * z2)
  list(
    Y_T = yT, Y_E = yE,
    x_T = stats::plogis(yT), x_E = stats::plogis(yE)
  )
}
