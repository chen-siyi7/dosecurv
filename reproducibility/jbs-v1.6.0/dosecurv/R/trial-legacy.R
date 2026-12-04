.simulate_trial_legacy <- function(scen, criterion = c("joint", "marginal", "plugin"),
                            N_trial = 54L, cohort = 3L, n_runin = 9L,
                            S_interim = 150L, M_interim = 40L,
                            S_final = 400L, M_final = 100L,
                            xT_max = 0.5, xE_min = stats::plogis(-1),
                            tau_T = 0, pi_T_stop = 0.85,
                            verbose = FALSE) {
  criterion <- match.arg(criterion)
  J <- length(scen$mu_T)
  rho_vec <- if (length(scen$rho) == 1L) rep(scen$rho, J) else scen$rho

  Y_T <- numeric(0)
  Y_E <- numeric(0)
  doses <- integer(0)
  dose_history <- integer(0)
  current <- 1L
  n_total <- 0L
  stopped_tox <- FALSE
  stopped_fut <- FALSE
  theta_hat <- NULL

  while (n_total < N_trial) {
    for (k in seq_len(cohort)) {
      if (n_total >= N_trial) break
      z1 <- stats::rnorm(1)
      z2 <- stats::rnorm(1)
      yT <- scen$mu_T[current] + scen$sigma_T * z1
      yE <- scen$mu_E[current] +
            scen$sigma_E * (rho_vec[current] * z1 +
                            sqrt(max(1 - rho_vec[current]^2, 0)) * z2)
      Y_T <- c(Y_T, yT)
      Y_E <- c(Y_E, yE)
      doses <- c(doses, current)
      dose_history <- c(dose_history, current)
      n_total <- n_total + 1L
    }

    fit <- fit_laplace(Y_T, Y_E, doses, J = J, theta_init = theta_hat)
    if (!fit$ok) next
    theta_hat <- fit$theta
    samples <- sample_posterior(theta_hat, fit$cov, S_interim)

    post_excess <- .posterior_mean_tox_exceed(samples, tau_T, J)
    if (post_excess[1L] > pi_T_stop) {
      stopped_tox <- TRUE
      break
    }

    if (n_total >= n_runin) {
      ad <- admissibility(samples, M_interim, xT_max, xE_min, J)
      n_per <- tabulate(doses, nbins = J)
      activity_ok <- (ad$p_under < scen$pi_E) | (n_per < 3L)
      admissible <- (ad$p_over < scen$pi_T) & activity_ok
      if (!any(admissible)) {
        stopped_fut <- TRUE
        break
      }
    } else {
      admissible <- rep(TRUE, J)
    }

    if (n_total >= N_trial) break

    if (n_total < n_runin) {
      pe <- post_excess[current]
      if (pe < 0.10 && current < J) {
        current <- current + 1L
      } else if (pe > 0.40 && current > 1L) {
        current <- current - 1L
      }
    } else {
      highest <- max(doses)
      allowed <- admissible & (seq_len(J) <= highest + 1L)
      if (!any(allowed)) {
        stopped_fut <- TRUE
        break
      }
      eu <- switch(criterion,
        joint    = eu_joint(samples, M_interim, scen$util, J),
        marginal = eu_marginal(samples, M_interim, scen$util, J),
        plugin   = eu_plugin(theta_hat, scen$util, J)
      )
      eu_allowed <- ifelse(allowed, eu, -Inf)
      current <- as.integer(which.max(eu_allowed))
    }
    if (verbose) message("n = ", n_total, ", next dose = ", current)
  }

  if (stopped_tox || stopped_fut) {
    return(list(
      selected = NA_integer_,
      dose_history = dose_history, Y_T = Y_T, Y_E = Y_E,
      stopped_tox = stopped_tox, stopped_fut = stopped_fut
    ))
  }

  fit <- fit_laplace(Y_T, Y_E, doses, J = J, theta_init = theta_hat)
  if (!fit$ok) {
    return(list(
      selected = NA_integer_,
      dose_history = dose_history, Y_T = Y_T, Y_E = Y_E,
      stopped_tox = FALSE, stopped_fut = TRUE
    ))
  }
  samples <- sample_posterior(fit$theta, fit$cov, S_final)
  ad <- admissibility(samples, M_final, xT_max, xE_min, J)
  n_per <- tabulate(doses, nbins = J)
  activity_ok <- (ad$p_under < scen$pi_E) | (n_per < 3L)
  admissible <- (ad$p_over < scen$pi_T) & activity_ok
  if (!any(admissible)) {
    return(list(
      selected = NA_integer_,
      dose_history = dose_history, Y_T = Y_T, Y_E = Y_E,
      stopped_tox = FALSE, stopped_fut = TRUE
    ))
  }
  eu <- switch(criterion,
    joint    = eu_joint(samples, M_final, scen$util, J),
    marginal = eu_marginal(samples, M_final, scen$util, J),
    plugin   = eu_plugin(fit$theta, scen$util, J)
  )
  eu_a <- ifelse(admissible, eu, -Inf)
  list(
    selected = as.integer(which.max(eu_a)),
    dose_history = dose_history, Y_T = Y_T, Y_E = Y_E,
    stopped_tox = FALSE, stopped_fut = FALSE
  )
}
