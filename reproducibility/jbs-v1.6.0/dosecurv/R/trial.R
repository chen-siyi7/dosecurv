simulate_trial <- function(scen, criterion = c("joint", "marginal", "plugin"),
                            N_trial = 54L, cohort = 3L, n_runin = 9L,
                            S_interim = 150L, M_interim = 40L,
                            S_final = 400L, M_final = 100L,
                            xT_max = 0.5, xE_min = stats::plogis(-1),
                            tau_T = NULL, pi_T_stop = 0.85,
                            verbose = FALSE,
                            algorithm = c("revised", "legacy"),
                            allocation = c("probability_best", "greedy"),
                            toxicity_rule = c("population_tail", "legacy_mean"),
                            min_final = cohort, xi = 0.45, xi_untried = 0.20,
                            activity_min = 3L, runin_escalate = 0.10,
                            runin_deescalate = 0.40, efficacy_lag = 0L,
                            untried_gate = c("strict", "frontier"),
                            probe_min = 6L, probe_anchor = 0.20,
                            probe_margin = 0.10, probe_gross = 0.50,
                            probe_hard = 0.80) {
  criterion <- match.arg(criterion)
  algorithm <- match.arg(algorithm)
  allocation <- match.arg(allocation)
  toxicity_rule <- match.arg(toxicity_rule)
  untried_gate <- match.arg(untried_gate)
  if (algorithm == "legacy") {
    if (efficacy_lag != 0L) stop("The legacy engine requires immediate efficacy.")
    return(.simulate_trial_legacy(
      scen, criterion, N_trial, cohort, n_runin, S_interim, M_interim,
      S_final, M_final, xT_max, xE_min,
      if (is.null(tau_T)) 0 else tau_T, pi_T_stop, verbose
    ))
  }

  counts <- list(N_trial = N_trial, cohort = cohort, n_runin = n_runin,
                 S_interim = S_interim, M_interim = M_interim,
                 S_final = S_final, M_final = M_final,
                 min_final = min_final, activity_min = activity_min,
                 efficacy_lag = efficacy_lag, probe_min = probe_min)
  for (name in names(counts)) {
    minimum <- if (name %in% c("n_runin", "min_final", "efficacy_lag")) 0L else 1L
    .check_count(counts[[name]], name, minimum)
  }
  if (S_interim < 2L || S_final < 2L) stop("At least two posterior draws are required.")
  if (n_runin > N_trial) stop("n_runin cannot exceed N_trial.")
  if (min_final > N_trial) stop("min_final cannot exceed N_trial.")
  if (probe_min < cohort) stop("probe_min must cover at least one cohort.")
  probs <- list(xT_max = xT_max, xE_min = xE_min, pi_T_stop = pi_T_stop,
                xi = xi, xi_untried = xi_untried,
                runin_escalate = runin_escalate,
                runin_deescalate = runin_deescalate,
                pi_T = scen$pi_T, pi_E = scen$pi_E,
                probe_anchor = probe_anchor, probe_margin = probe_margin,
                probe_gross = probe_gross, probe_hard = probe_hard)
  for (name in names(probs)) .check_probability(probs[[name]], name)
  if (xi_untried > xi) stop("xi_untried cannot exceed xi.")
  if (probe_anchor > xi) stop("probe_anchor cannot exceed xi.")
  if (probe_hard < xi_untried) stop("probe_hard cannot be smaller than xi_untried.")
  if (scen$pi_T + probe_margin >= 1) stop("pi_T + probe_margin must be below one.")
  if (runin_escalate >= runin_deescalate) {
    stop("runin_escalate must be smaller than runin_deescalate.")
  }
  cutoff <- stats::qlogis(xT_max)
  if (is.null(tau_T)) tau_T <- cutoff
  if (!is.numeric(tau_T) || length(tau_T) != 1L || !is.finite(tau_T)) {
    stop("tau_T must be a finite scalar.")
  }
  if (toxicity_rule == "population_tail" && abs(tau_T - cutoff) > 1e-10) {
    stop("tau_T must equal logit(xT_max) for the population-tail procedure.")
  }
  J <- length(scen$mu_T)
  if (J < 3L || length(scen$mu_E) != J ||
      any(!is.finite(c(scen$mu_T, scen$mu_E))) ||
      !is.function(scen$util) ||
      length(scen$sigma_T) != 1L || length(scen$sigma_E) != 1L ||
      any(!is.finite(c(scen$sigma_T, scen$sigma_E))) ||
      scen$sigma_T <= 0 || scen$sigma_E <= 0 ||
      !(length(scen$rho) %in% c(1L, J)) ||
      any(!is.finite(scen$rho)) || any(abs(scen$rho) > 1)) {
    stop("Invalid scenario means, residual scales, correlation or utility.")
  }
  rho_vec <- rep(scen$rho, length.out = J)
  settings <- c(list(algorithm = algorithm, criterion = criterion,
                     allocation = allocation, toxicity_rule = toxicity_rule,
                     tau_T = tau_T, untried_gate = untried_gate), counts, probs)

  z_T <- stats::rnorm(N_trial)
  z_E <- stats::rnorm(N_trial)
  Y_T <- Y_E <- numeric(0)
  doses <- observed_at <- integer(0)
  decisions <- list()
  current <- 1L
  n_total <- 0L
  cohort_index <- 0L
  theta_hat <- NULL
  n_efficacy <- integer(J)

  finish <- function(selected = NA_integer_, reason) {
    list(selected = selected, dose_history = doses, Y_T = Y_T, Y_E = Y_E,
         stopped_tox = reason == "toxicity", stopped_fut = reason == "futility",
         stopped_fit = reason == "fit_failure", stop_reason = reason,
         n_dose = tabulate(doses, nbins = J), n_efficacy = n_efficacy,
         decisions = decisions, settings = settings)
  }
  fit_posterior <- function(efficacy) {
    fit <- fit_laplace(Y_T, efficacy, doses, J, theta_init = theta_hat)
    if (!fit$ok) {
      fit <- fit_laplace(Y_T, efficacy, doses, J, maxit = 1000L)
    }
    fit
  }
  tox_evidence <- function(samples, risks) {
    if (toxicity_rule == "population_tail") risks$p_tox_excess else
      .posterior_mean_tox_exceed(samples, tau_T, J)
  }

  while (n_total < N_trial) {
    cohort_index <- cohort_index + 1L
    ids <- seq.int(n_total + 1L, min(n_total + cohort, N_trial))
    Y_T <- c(Y_T, scen$mu_T[current] + scen$sigma_T * z_T[ids])
    Y_E <- c(Y_E, scen$mu_E[current] + scen$sigma_E *
               (rho_vec[current] * z_T[ids] +
                  sqrt(1 - rho_vec[current]^2) * z_E[ids]))
    doses <- c(doses, rep.int(current, length(ids)))
    observed_at <- c(observed_at, rep(cohort_index + efficacy_lag, length(ids)))
    n_total <- length(doses)
    if (n_total >= N_trial) break

    observed <- observed_at <= cohort_index
    efficacy <- Y_E
    efficacy[!observed] <- NA_real_
    n_dose <- tabulate(doses, nbins = J)
    n_efficacy <- tabulate(doses[observed], nbins = J)
    stage <- if (n_total < n_runin) "runin" else "allocation"
    record <- list(n = n_total, stage = stage, current = current,
                   n_dose = n_dose, n_efficacy = n_efficacy)
    fit <- fit_posterior(efficacy)
    if (!fit$ok) {
      record$fit_ok <- FALSE
      decisions[[length(decisions) + 1L]] <- record
      return(finish(reason = "fit_failure"))
    }
    theta_hat <- fit$theta
    samples <- sample_posterior(theta_hat, fit$cov, S_interim)
    risks <- posterior_admissibility(samples, J, scen$pi_T, scen$pi_E,
                                     xT_max, xE_min)
    gate <- .posterior_gate(risks, n_dose, n_efficacy, xi, xi_untried, activity_min)
    evidence <- tox_evidence(samples, risks)
    if (stage == "runin") {
      gate$activity_applied[] <- FALSE
      gate$admissible <- risks$p_tox_excess < gate$safety_threshold
    }
    allocation_gate <- .frontier_allocation_gate(
      risks, gate, n_dose, scen$pi_T, untried_gate, probe_min,
      probe_anchor, probe_margin, probe_gross, probe_hard)
    allowed <- allocation_gate$admissible & seq_len(J) <= max(doses) + 1L
    record <- c(record, list(fit_ok = TRUE, risks = risks[c(
      "p_tox_excess", "p_inactive_excess", "p_over", "p_under")],
      tox_evidence = evidence, safety_threshold = gate$safety_threshold,
      activity_applied = gate$activity_applied,
      strict_admissible = gate$admissible,
      admissible = allocation_gate$admissible, allowed = allowed,
      probe_eligible = allocation_gate$probe_eligible,
      probe_candidate = allocation_gate$candidate,
      probe_anchor_dose = allocation_gate$anchor,
      probe_checks = allocation_gate$checks,
      p_gross_excess = allocation_gate$p_gross_excess))
    if (evidence[1L] > pi_T_stop) {
      decisions[[length(decisions) + 1L]] <- record
      return(finish(reason = "toxicity"))
    }
    if (!any(allowed)) {
      decisions[[length(decisions) + 1L]] <- record
      return(finish(reason = "futility"))
    }
    if (stage == "runin") {
      next_dose <- current
      if (evidence[current] < runin_escalate && current < J && allowed[current + 1L]) {
        next_dose <- current + 1L
      } else if (evidence[current] > runin_deescalate && current > 1L) {
        lower <- which(allowed & seq_len(J) < current)
        if (length(lower)) next_dose <- max(lower)
      }
      if (!allowed[next_dose]) {
        lower <- which(allowed & seq_len(J) <= current)
        if (!length(lower)) {
          decisions[[length(decisions) + 1L]] <- record
          return(finish(reason = "futility"))
        }
        next_dose <- max(lower)
      }
      probabilities <- as.numeric(seq_len(J) == next_dose)
    } else {
      values <- .conditional_utilities(samples, M_interim, scen$util, J, criterion)
      scores <- if (criterion == "plugin") eu_plugin(theta_hat, scen$util, J) else
        colMeans(values)
      probabilities <- .allocation_probabilities(values, allowed, allocation, scores)
      next_dose <- if (allocation == "greedy") which.max(probabilities) else
        sample.int(J, 1L, prob = probabilities)
    }
    record$allocation_probabilities <- probabilities
    record$next_dose <- as.integer(next_dose)
    record$probe_used <- allocation_gate$probe_eligible[next_dose] && !gate$admissible[next_dose]
    decisions[[length(decisions) + 1L]] <- record
    current <- as.integer(next_dose)
    if (verbose) message("n = ", n_total, ", next dose = ", current)
  }

  n_dose <- tabulate(doses, nbins = J)
  n_efficacy <- n_dose
  fit <- fit_posterior(Y_E)
  record <- list(n = n_total, stage = "final", n_dose = n_dose,
                 n_efficacy = n_efficacy, fit_ok = fit$ok)
  if (!fit$ok) {
    decisions[[length(decisions) + 1L]] <- record
    return(finish(reason = "fit_failure"))
  }
  samples <- sample_posterior(fit$theta, fit$cov, S_final)
  risks <- posterior_admissibility(samples, J, scen$pi_T, scen$pi_E, xT_max, xE_min)
  gate <- .posterior_gate(risks, n_dose, n_efficacy, xi, xi_untried, activity_min)
  evidence <- tox_evidence(samples, risks)
  eligible <- gate$admissible & n_efficacy >= min_final
  record <- c(record, list(risks = risks[c("p_tox_excess", "p_inactive_excess",
                                          "p_over", "p_under")],
                           tox_evidence = evidence,
                           safety_threshold = gate$safety_threshold,
                           activity_applied = gate$activity_applied,
                           admissible = gate$admissible, eligible = eligible))
  if (evidence[1L] > pi_T_stop) {
    decisions[[length(decisions) + 1L]] <- record
    return(finish(reason = "toxicity"))
  }
  if (!any(eligible)) {
    decisions[[length(decisions) + 1L]] <- record
    return(finish(reason = "no_eligible_final_dose"))
  }
  scores <- if (criterion == "plugin") eu_plugin(fit$theta, scen$util, J) else
    colMeans(.conditional_utilities(samples, M_final, scen$util, J, criterion))
  selected <- as.integer(which.max(ifelse(eligible, scores, -Inf)))
  record$utility <- scores
  record$selected <- selected
  decisions[[length(decisions) + 1L]] <- record
  finish(selected, "complete")
}

.conditional_utilities <- function(samples, M, util, J, criterion) {
  up <- unpack_samples(samples, J)
  S <- nrow(samples)
  if (criterion == "plugin") {
    values <- matrix(util(stats::plogis(up$mu_T), stats::plogis(up$mu_E)), S, J)
  } else {
    z1 <- matrix(stats::rnorm(S * M), S, M)
    z2 <- matrix(stats::rnorm(S * M), S, M)
    rho <- if (criterion == "joint") up$rho else rep(0, S)
    values <- vapply(seq_len(J), function(j) {
      yT <- up$mu_T[, j] + up$sT * z1
      yE <- up$mu_E[, j] + up$sE * (rho * z1 + sqrt(pmax(1 - rho^2, 0)) * z2)
      rowMeans(matrix(util(stats::plogis(yT), stats::plogis(yE)), S, M))
    }, numeric(S))
  }
  if (any(!is.finite(values))) stop("Non-finite conditional expected utilities.")
  values
}

.allocation_probabilities <- function(values, allowed, allocation, scores = colMeans(values)) {
  probabilities <- numeric(ncol(values))
  eligible <- which(allowed)
  if (!length(eligible)) stop("No eligible allocation dose.")
  if (allocation == "greedy") {
    probabilities[eligible[which.max(scores[eligible])]] <- 1
  } else {
    winners <- max.col(values[, eligible, drop = FALSE], ties.method = "first")
    probabilities[eligible] <- tabulate(winners, nbins = length(eligible)) / nrow(values)
  }
  probabilities
}
