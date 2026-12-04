admissibility <- function(samples, M, xT_max, xE_min, J) {
  up <- unpack_samples(samples, J)
  S <- nrow(samples)
  p_over <- numeric(J)
  p_under <- numeric(J)
  for (j in seq_len(J)) {
    z1 <- matrix(stats::rnorm(S * M), S, M)
    z2 <- matrix(stats::rnorm(S * M), S, M)
    s_omr <- sqrt(pmax(1 - up$rho^2, 0))
    yT <- up$mu_T[, j] + up$sT * z1
    yE <- up$mu_E[, j] + up$sE * (up$rho * z1 + s_omr * z2)
    xT <- stats::plogis(yT)
    xE <- stats::plogis(yE)
    p_over[j]  <- mean(xT > xT_max)
    p_under[j] <- mean(xE < xE_min)
  }
  list(p_over = p_over, p_under = p_under)
}

.posterior_mean_tox_exceed <- function(samples, tau_T, J) {
  up <- unpack_samples(samples, J)
  colMeans(up$mu_T > tau_T)
}

posterior_admissibility <- function(samples, J, pi_T, pi_E,
                                    xT_max = 0.5,
                                    xE_min = stats::plogis(-1)) {
  .check_count(J, "J", 3L)
  .check_probability(pi_T, "pi_T")
  .check_probability(pi_E, "pi_E")
  .check_probability(xT_max, "xT_max")
  .check_probability(xE_min, "xE_min")
  if (!is.matrix(samples) || nrow(samples) < 2L ||
      ncol(samples) != 2L * J + 3L || any(!is.finite(samples))) {
    stop("samples must be a finite matrix with at least two posterior draws.")
  }
  up <- unpack_samples(samples, J)
  q_T <- stats::pnorm((stats::qlogis(xT_max) - up$mu_T) / up$sT,
                      lower.tail = FALSE)
  r_E <- stats::pnorm((stats::qlogis(xE_min) - up$mu_E) / up$sE)
  if (any(!is.finite(q_T)) || any(!is.finite(r_E))) {
    stop("Non-finite population risks in posterior samples.")
  }
  list(p_tox_excess = colMeans(q_T > pi_T),
       p_inactive_excess = colMeans(r_E > pi_E),
       p_over = colMeans(q_T), p_under = colMeans(r_E),
       q_T = q_T, r_E = r_E)
}

.posterior_gate <- function(risks, n_dose, n_efficacy, xi, xi_untried,
                            activity_min) {
  threshold <- ifelse(n_dose == 0L, xi_untried, xi)
  activity_applied <- n_efficacy >= activity_min
  safe <- risks$p_tox_excess < threshold
  active <- !activity_applied | risks$p_inactive_excess < xi
  list(admissible = safe & active, safety_threshold = threshold,
       activity_applied = activity_applied)
}

.frontier_allocation_gate <- function(risks, gate, n_dose, pi_T,
                                      mode = "strict", probe_min = 6L,
                                      probe_anchor = 0.20, probe_margin = 0.10,
                                      probe_gross = 0.50, probe_hard = 0.80) {
  J <- length(n_dose)
  out <- list(admissible = gate$admissible, probe_eligible = rep(FALSE, J),
              candidate = NA_integer_, anchor = NA_integer_, checks = NULL,
              p_gross_excess = NULL)
  if (mode == "strict" || !any(n_dose > 0L)) return(out)
  anchor <- max(which(n_dose > 0L))
  if (anchor >= J) return(out)
  candidate <- anchor + 1L
  gross <- colMeans(risks$q_T > pi_T + probe_margin)
  checks <- c(anchor_observed = n_dose[anchor] >= probe_min,
              anchor_admissible = unname(gate$admissible[anchor]),
              anchor_safe = unname(risks$p_tox_excess[anchor]) < probe_anchor,
              candidate_below_hard_limit = unname(risks$p_tox_excess[candidate]) < probe_hard,
              candidate_gross_risk_bounded = unname(gross[candidate]) < probe_gross)
  out$probe_eligible[candidate] <- all(checks)
  out$admissible <- gate$admissible | out$probe_eligible
  out$candidate <- candidate
  out$anchor <- anchor
  out$checks <- checks
  out$p_gross_excess <- gross
  out
}
