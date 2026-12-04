args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2,
          length(args) == 1L || identical(args[[2L]], "--stan-check"))
output_directory <- args[[1L]]
dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)

doses <- c(7.5, 15, 30, 45)
log_dose <- log(doses) - mean(log(doses))
current_dose <- match(30, doses)
activity_limit <- 0.45
toxicity_limit <- 0.40
activity_evidence <- 0.03
toxicity_evidence <- 0.05
cohort_size <- 3L
calibrate <- function(ess) trialr::get_efftox_priors(
  doses = doses,
  pi_E = c(0.20, 0.30, 0.50, 0.60),
  pi_T = c(0.025, 0.05, 0.10, 0.25),
  ess_E = ess, ess_T = ess, num_samples = 20000, seed = 123
)
priors <- calibrate(1.3)
power <- uniroot(function(x) (0.5 / 0.6)^x + (0.4 / 0.7)^x - 1,
                 interval = c(1, 10), tol = 1e-12)$root

observed <- c(1L, 0L, 1L, 1L)
second_observed <- observed + c(2L, 1L, 0L, 0L)
stopifnot(sum(observed) == cohort_size, sum(second_observed) == 2L * cohort_size)
patterns <- expand.grid(
  neither = 0:cohort_size, activity = 0:cohort_size,
  toxicity = 0:cohort_size, both = 0:cohort_size
)
patterns <- as.matrix(patterns[rowSums(patterns) == cohort_size, ])
multiplicity <- gamma(cohort_size + 1) / apply(gamma(patterns + 1), 1L, prod)
stopifnot(nrow(patterns) == 20L, sum(multiplicity) == 4^cohort_size)

score <- function(activity, toxicity) {
  worst_distance <- ((1 / 0.6)^power + (1 / 0.7)^power)^(1 / power)
  distance <- (((1 - activity) / 0.6)^power +
                 (toxicity / 0.7)^power)^(1 / power)
  1 - distance / worst_distance
}
outside_options <- c(worst_profile = 0, neutral_contour = score(0.5, 0.4))

joint_cells <- function(activity, toxicity, association) {
  dependence <- activity * (1 - activity) * toxicity * (1 - toxicity) *
    tanh(association / 2)
  cbind(
    (1 - activity) * (1 - toxicity) + dependence,
    activity * (1 - toxicity) - dependence,
    (1 - activity) * toxicity - dependence,
    activity * toxicity + dependence
  )
}

one_bank <- function(seed, draws, counts = observed, prior = priors, targeted = FALSE) {
  set.seed(seed)
  draw <- function(term) {
    rnorm(draws, prior[[paste0(term, "_mean")]], prior[[paste0(term, "_sd")]])
  }
  alpha <- draw("alpha")
  beta <- draw("beta")
  gamma <- draw("gamma")
  zeta <- draw("zeta")
  eta <- draw("eta")
  psi <- draw("psi")
  correction <- rep(1, draws)
  if (targeted) {
    conditional <- function(coefficients, terms, x, successes) {
      mu <- vapply(paste0(terms, "_mean"), function(k) prior[[k]], numeric(1L))
      variance <- vapply(paste0(terms, "_sd"), function(k) prior[[k]]^2, numeric(1L))
      center <- sum(x * mu)
      spread <- sqrt(sum(x^2 * variance))
      old <- drop(coefficients %*% x)
      local <- runif(draws) < .8
      proposal_center <- qlogis((successes + .5) / (sum(counts) + 1))
      proposed <- ifelse(local, rnorm(draws, proposal_center, 1.8), old)
      log_prior <- dnorm(proposed, center, spread, log = TRUE)
      log_near <- dnorm(proposed, proposal_center, 1.8, log = TRUE)
      correction <- 1 / (.2 + .8 * exp(log_near - log_prior))
      coefficients <- coefficients + outer(proposed - old, variance * x / spread^2)
      stopifnot(max(abs(drop(coefficients %*% x) - proposed)) < 1e-9)
      list(coefficients = coefficients, correction = correction)
    }
    x <- log_dose[current_dose]
    T <- conditional(cbind(alpha, beta), c("alpha", "beta"), c(1, x), sum(counts[c(3, 4)]))
    E <- conditional(cbind(gamma, zeta, eta), c("gamma", "zeta", "eta"),
                     c(1, x, x^2), sum(counts[c(2, 4)]))
    alpha <- T$coefficients[, 1L]; beta <- T$coefficients[, 2L]
    gamma <- E$coefficients[, 1L]; zeta <- E$coefficients[, 2L]; eta <- E$coefficients[, 3L]
    correction <- T$correction * E$correction
  }
  efficacy <- plogis(outer(gamma, rep(1, length(doses))) +
                      outer(zeta, log_dose) + outer(eta, log_dose^2))
  toxicity <- plogis(outer(alpha, rep(1, length(doses))) + outer(beta, log_dose))
  probabilities <- lapply(seq_along(doses), function(j) {
    joint_cells(efficacy[, j], toxicity[, j], psi)
  })
  stopifnot(all(vapply(probabilities, function(p) {
    min(p) >= 0 && max(abs(rowSums(p) - 1)) < 1e-12
  }, logical(1))))

  likelihood <- function(p, counts) {
    p[, 1L]^counts[1L] * p[, 2L]^counts[2L] * p[, 3L]^counts[3L] * p[, 4L]^counts[4L]
  }
  weights <- correction * likelihood(probabilities[[current_dose]], counts)
  weights <- weights / sum(weights)
  utility <- score(efficacy, toxicity)
  eligible_activity <- efficacy > activity_limit
  eligible_toxicity <- toxicity < toxicity_limit
  current_activity <- drop(crossprod(weights, eligible_activity))
  current_toxicity <- drop(crossprod(weights, eligible_toxicity))
  current_score <- drop(crossprod(weights, utility))
  current_tox <- drop(crossprod(weights, toxicity))
  plausible <- abs(seq_along(doses) - current_dose) <= 1L
  actions <- which(plausible & current_activity > activity_evidence &
                     current_toxicity > toxicity_evidence)
  n <- replace(integer(length(doses)), current_dose, sum(counts))
  current_eligibility <- plausible & current_activity > activity_evidence &
    current_toxicity > toxicity_evidence
  current <- data.frame(
    dose = doses, observed = n, activity_check = current_activity,
    toxicity_check = current_toxicity, expected_toxicity = current_tox,
    score = current_score, allowed = seq_along(doses) %in% actions
  )
  stopifnot(length(actions) >= 2L, current_dose %in% actions)

  destination <- list()
  sensitivity <- list()
  both_limits <- eligible_activity & eligible_toxicity
  acceptable_utility <- utility * both_limits
  current_adjusted <- drop(crossprod(weights, acceptable_utility))
  current_feasible <- drop(crossprod(weights, both_limits))
  grid <- sort(unique(c(seq(0, .65, .005), unname(outside_options))))
  for (a in actions) {
    branches <- vapply(seq_len(nrow(patterns)), function(row) {
      weights * likelihood(probabilities[[a]], patterns[row, ]) * multiplicity[row]
    }, numeric(draws))
    mass <- colSums(branches)
    stopifnot(abs(sum(mass) - 1) < 1e-12, all(mass > 0))
    ess <- mass^2 / colSums(branches^2)
    score_after <- crossprod(branches, utility) / mass
    activity_after <- crossprod(branches, eligible_activity) / mass
    toxicity_after <- crossprod(branches, eligible_toxicity) / mass
    stopifnot(max(abs(drop(crossprod(mass, score_after)) - current_score)) < 1e-12)
    joint_score_after <- crossprod(branches, acceptable_utility) / mass
    feasibility_after <- crossprod(branches, both_limits) / mass
    stopifnot(max(abs(drop(crossprod(mass, joint_score_after)) - current_adjusted)) < 1e-12)
    eligible_after <- activity_after > activity_evidence &
      toxicity_after > toxicity_evidence
    after_n <- n
    after_n[a] <- after_n[a] + cohort_size

    for (minimum in c(0L, cohort_size)) {
      before <- current_eligibility & n >= minimum
      after <- sweep(eligible_after, 2L, plausible & after_n >= minimum, "&")
      for (adjusted in c(FALSE, TRUE)) {
        value <- vapply(grid, function(outside) {
          current <- if (adjusted) current_adjusted + outside * (1 - current_feasible) else current_score
          updated <- if (adjusted) joint_score_after + outside * (1 - feasibility_after) else score_after
          best <- apply(cbind(outside, replace(updated, !after, -Inf)), 1L, max)
          c(terminal = sum(mass * best), current = max(c(outside, current[before])))
        }, numeric(2L))
        sensitivity[[length(sensitivity) + 1L]] <- data.frame(
          dose = doses[a], minimum_observations = minimum, adjusted = adjusted,
          outside_score = grid, terminal_value = unname(value[1L, ]),
          current_value = unname(value[2L, ]), min_branch_ess = min(ess),
          starting_toxicity = current_tox[a]
        )
      }
    }

    for (minimum in c(0L, cohort_size)) for (option in names(outside_options)) {
      outside <- outside_options[[option]]
      before <- current_eligibility & n >= minimum
      next_set <- sweep(eligible_after, 2L, plausible & after_n >= minimum, "&")
      same_set <- sweep(next_set, 2L, before, "&")
      best_current <- max(c(outside, current_score[before]))
      leader <- if (best_current > outside) {
        which.max(replace(current_score, !before, -Inf))
      } else {
        NA_integer_
      }
      largest <- function(include) {
        apply(cbind(outside, replace(score_after, !include, -Inf)), 1L, max)
      }
      kept <- largest(same_set)
      original <- largest(matrix(rep(before, each = nrow(patterns)), nrow(patterns)))
      updated <- largest(next_set)
      anchor <- if (is.na(leader)) rep(outside, nrow(patterns)) else score_after[, leader]
      ranking <- sum(mass * (original - anchor))
      gained <- sum(mass * (updated - kept))
      lost <- sum(mass * (original - kept))
      terminal <- sum(mass * updated)
      stopifnot(abs(terminal - best_current - (ranking + gained - lost)) < 1e-12)
      destination[[length(destination) + 1L]] <- data.frame(
        dose = doses[a], minimum_observations = minimum,
        outside_option = option, outside_score = outside,
        current_value = best_current, reranking = ranking,
        gained_eligibility = gained, lost_eligibility = lost,
        additional_value = terminal - best_current, terminal_value = terminal,
        gain_probability = sum(mass[rowSums(sweep(next_set, 2L, !before, "&")) > 0L]),
        loss_probability = sum(mass[rowSums(sweep(!next_set, 2L, before, "&")) > 0L]),
        min_branch_ess = min(ess),
        closest_to_cutoff = min(abs(activity_after[, plausible] - activity_evidence),
                                abs(toxicity_after[, plausible] - toxicity_evidence))
      )
    }
  }
  list(current = current, lookahead = do.call(rbind, destination),
       sensitivity = do.call(rbind, sensitivity))
}

seeds <- c(611203L, 611217L, 611239L, 611243L)
draws <- 2^19
banks <- lapply(seeds, one_bank, draws = draws)
merge_banks <- function(name, keys) {
  stacked <- do.call(rbind, lapply(seq_along(banks), function(i) {
    cbind(bank = i, banks[[i]][[name]])
  }))
  values <- setdiff(names(stacked), c("bank", keys))
  estimated <- aggregate(stacked[, values, drop = FALSE], stacked[keys], mean)
  deviation <- aggregate(stacked[, values, drop = FALSE], stacked[keys], function(x) diff(range(x)))
  list(estimate = estimated, range = deviation, replicates = stacked)
}
posterior <- merge_banks("current", c("dose", "observed", "allowed"))
lookahead <- merge_banks("lookahead", c("dose", "minimum_observations", "outside_option"))
posterior$estimate <- posterior$estimate[order(posterior$estimate$dose), ]
stopifnot(nrow(posterior$estimate) == length(doses))
stopifnot(all(lookahead$replicates$min_branch_ess > 1000))
stopifnot(max(lookahead$range$additional_value) < 0.003)
primary <- subset(lookahead$replicates, outside_option == "worst_profile")
winning_doses <- lapply(split(primary, primary$minimum_observations),
                        function(rule) {
  vapply(split(rule, rule$bank), function(bank) {
    bank$dose[which.max(bank$terminal_value)]
  }, numeric(1))
})
stopifnot(all(vapply(winning_doses, function(x) length(unique(x)) == 1L, logical(1))))
write.csv(posterior$estimate, file.path(output_directory, "matchpoint_posterior.csv"), row.names = FALSE)
write.csv(lookahead$estimate, file.path(output_directory, "matchpoint_cohort_value.csv"), row.names = FALSE)
write.csv(lookahead$replicates, file.path(output_directory, "matchpoint_numerical_checks.csv"), row.names = FALSE)
write.csv(data.frame(parameter = names(priors), value = unlist(priors)),
          file.path(output_directory, "matchpoint_prior_parameters.csv"), row.names = FALSE)
write.csv(data.frame(dose_mg = doses[current_dose], neither = observed[1L],
                     activity_only = observed[2L], toxicity_only = observed[3L],
                     both = observed[4L]),
          file.path(output_directory, "matchpoint_observed_counts.csv"), row.names = FALSE)

ess_grid <- c(.5, 1.3, 1.5, 3, 5)
posterior_sensitivity <- lapply(ess_grid, function(ess) {
  p <- if (ess == 1.3) priors else calibrate(ess)
  do.call(rbind, lapply(1:2, function(history) {
    simulations <- if (ess == 1.3 && history == 1L) banks else {
      lapply(seeds, one_bank, draws = draws,
             counts = if (history == 1L) observed else second_observed, prior = p, targeted = ess == .5)
    }
    do.call(rbind, lapply(seq_along(simulations), function(i) {
      cbind(prior_ess = ess, observed_cohorts = history, bank = i,
            simulations[[i]]$sensitivity)
    }))
  }))
})
long <- do.call(rbind, posterior_sensitivity)
groups <- c("prior_ess", "observed_cohorts", "dose", "minimum_observations", "adjusted", "outside_score")
value <- setdiff(names(long), c(groups, "bank"))
sensitivity <- aggregate(long[, value], long[groups], mean)
variation <- aggregate(long[, c("terminal_value", "current_value")], long[groups],
                       function(x) diff(range(x)))
stopifnot(identical(sensitivity[groups], variation[groups]))
sensitivity$range_of_terminal_value <- variation$terminal_value
sensitivity$additional_value <- sensitivity$terminal_value - sensitivity$current_value
sensitivity <- sensitivity[do.call(order, sensitivity[groups]), ]
write.csv(sensitivity, file.path(output_directory, "matchpoint_sensitivity.csv"), row.names = FALSE)
write.csv(data.frame(observed_cohorts = 1:2, dose_mg = 30,
                     neither = c(observed[1L], second_observed[1L]),
                     activity_only = c(observed[2L], second_observed[2L]),
                     toxicity_only = c(observed[3L], second_observed[3L]),
                     both = c(observed[4L], second_observed[4L])),
          file.path(output_directory, "matchpoint_histories.csv"), row.names = FALSE)

if (length(args) == 2L) {
  fit <- trialr::stan_efftox(
    real_doses = doses, efficacy_hurdle = activity_limit, toxicity_hurdle = toxicity_limit,
    p_e = activity_evidence, p_t = toxicity_evidence, eff0 = .40, tox1 = .70,
    eff_star = .50, tox_star = .40, priors = priors,
    doses_given = rep(current_dose, cohort_size),
    eff = rep(c(0L, 1L, 0L, 1L), observed),
    tox = rep(c(0L, 0L, 1L, 1L), observed),
    chains = 4L, iter = 6000L, warmup = 1500L, seed = 318721L,
    cores = 4L, refresh = 0L
  )
  comparison <- data.frame(
    dose = doses,
    activity_check_difference = fit$prob_acc_eff - posterior$estimate$activity_check,
    toxicity_check_difference = fit$prob_acc_tox - posterior$estimate$toxicity_check,
    expected_toxicity_difference = fit$prob_tox - posterior$estimate$expected_toxicity
  )
  stopifnot(max(abs(as.matrix(comparison[, -1L]))) < .021)
  write.csv(comparison, file.path(output_directory, "matchpoint_stan_check.csv"),
            row.names = FALSE)
}
print(posterior$estimate)
print(lookahead$estimate)
cat("Maximum range across independent banks for additional value:",
    format(max(lookahead$range$additional_value), digits = 4), "\n")
