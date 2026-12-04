true_expected_utility <- function(scen, n_mc = 200000L,
                                    marginal = FALSE, seed = NULL) {
  J <- length(scen$mu_T)
  rho_vec <- if (length(scen$rho) == 1L) rep(scen$rho, J) else scen$rho
  if (marginal) rho_vec <- rep(0, J)
  if (is.null(seed)) {
    seed <- 99L + as.integer(sum(scen$mu_T * 1000))
  }
  set.seed(seed)
  eu <- numeric(J)
  for (j in seq_len(J)) {
    z1 <- stats::rnorm(n_mc)
    z2 <- stats::rnorm(n_mc)
    yT <- scen$mu_T[j] + scen$sigma_T * z1
    yE <- scen$mu_E[j] +
          scen$sigma_E * (rho_vec[j] * z1 +
                          sqrt(max(1 - rho_vec[j]^2, 0)) * z2)
    eu[j] <- mean(scen$util(stats::plogis(yT), stats::plogis(yE)))
  }
  eu
}
