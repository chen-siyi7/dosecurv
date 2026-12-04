make_scenario <- function(mu_T, mu_E, rho = 0,
                           sigma_T = 0.5, sigma_E = 0.5,
                           util = make_utility(1, 1, 2),
                           pi_T = 0.20, pi_E = 0.30,
                           true_OBD = NULL) {
  stopifnot(length(mu_T) == length(mu_E))
  stopifnot(length(rho) == 1L || length(rho) == length(mu_T))
  scen <- list(
    mu_T = mu_T, mu_E = mu_E,
    rho = rho, sigma_T = sigma_T, sigma_E = sigma_E,
    util = util, pi_T = pi_T, pi_E = pi_E
  )
  if (is.null(true_OBD)) {
    eu <- true_expected_utility(scen)
    scen$true_OBD <- as.integer(which.max(eu))
  } else {
    scen$true_OBD <- as.integer(true_OBD)
  }
  scen
}

NULL
