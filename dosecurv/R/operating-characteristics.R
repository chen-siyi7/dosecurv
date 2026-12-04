run_replicates <- function(scen, design, n_reps = 400L, seed_base = 0L,
                            parallel = FALSE, n_cores = 2L, ...) {
  design <- match.arg(design, c("joint", "marginal", "plugin", "boin12"))
  one <- function(i) {
    set.seed(seed_base + i)
    if (design == "boin12") {
      boin12_trial(scen, ...)
    } else {
      simulate_trial(scen, criterion = design, ...)
    }
  }
  if (parallel &&
      requireNamespace("parallel", quietly = TRUE) &&
      .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(n_reps), one, mc.cores = n_cores)
  } else {
    lapply(seq_len(n_reps), one)
  }
}

operating_characteristics <- function(cell, scen, eps = c(0.05, 0.10),
                                      xT_max = NULL, xE_min = NULL) {
  if (!length(cell)) stop("cell must contain at least one trial.")
  get_cutoff <- function(name, supplied, fallback) {
    values <- unique(vapply(cell, function(r) {
      if (is.null(r$settings[[name]])) fallback else r$settings[[name]]
    }, numeric(1)))
    if (length(values) != 1L) stop("Mixed ", name, " settings within cell.")
    value <- if (is.null(supplied)) values else supplied
    .check_probability(value, name)
    value
  }
  xT_max <- get_cutoff("xT_max", xT_max, 0.5)
  xE_min <- get_cutoff("xE_min", xE_min, stats::plogis(-1))
  J <- length(scen$mu_T)
  true_eu <- true_expected_utility(scen)
  q_T <- stats::pnorm(stats::qlogis(xT_max), scen$mu_T, scen$sigma_T,
                      lower.tail = FALSE)
  r_E <- stats::pnorm(stats::qlogis(xE_min), scen$mu_E, scen$sigma_E)
  population_admissible <- q_T < scen$pi_T & r_E < scen$pi_E
  true_obd <- NA_integer_
  if (any(population_admissible)) {
    true_obd <- as.integer(which.max(ifelse(population_admissible, true_eu, -Inf)))
    declared <- scen$true_OBD
    if (length(declared) == 1L && !is.na(declared) &&
        declared %in% which(population_admissible)) true_obd <- as.integer(declared)
  }
  best_u <- if (is.na(true_obd)) 0 else true_eu[true_obd]
  util_range <- max(true_eu) - min(true_eu)

  is_binary <- all(c("nT", "n_dose") %in% names(cell[[1L]]))

  sels <- vapply(cell, function(r) {
    if (is.null(r$selected) || is.na(r$selected)) NA_integer_ else r$selected
  }, integer(1))
  no_sel <- is.na(sels)
  selected_admissible <- selected_unsafe <- selected_inactive <- rep(FALSE, length(cell))
  selected_admissible[!no_sel] <- population_admissible[sels[!no_sel]]
  selected_unsafe[!no_sel] <- q_T[sels[!no_sel]] >= scen$pi_T
  selected_inactive[!no_sel] <- r_E[sels[!no_sel]] >= scen$pi_E

  losses <- numeric(length(cell))
  for (i in seq_along(cell)) {
    losses[i] <- if (!selected_admissible[i]) best_u else best_u - true_eu[sels[i]]
  }

  p_correct <- if (is.na(true_obd)) mean(no_sel) else mean(!no_sel & sels == true_obd)
  se_correct <- sqrt(p_correct * (1 - p_correct) / length(cell))

  p_near <- vapply(eps, function(e) {
    mean(selected_admissible & losses <= e * util_range)
  }, numeric(1))
  names(p_near) <- paste0("eps_", eps)

  sel_table <- tabulate(sels, nbins = J)
  sel_table <- c(sel_table, no_select = sum(no_sel))

  is_over <- q_T >= scen$pi_T
  alloc_over <- alloc_opt <- alloc_sub <- numeric(length(cell))
  tox_burden <- numeric(length(cell))
  for (i in seq_along(cell)) {
    r <- cell[[i]]
    if (is_binary) {
      n <- sum(r$n_dose)
      alloc_over[i] <- sum(r$n_dose[is_over]) / max(n, 1L)
      alloc_opt[i]  <- if (is.na(true_obd)) 0 else r$n_dose[true_obd] / max(n, 1L)
      alloc_sub[i]  <- 1 - alloc_over[i] - alloc_opt[i]
      tox_burden[i] <- sum(r$nT) / max(n, 1L)
    } else {
      hist <- r$dose_history
      n <- length(hist)
      alloc_over[i] <- sum(is_over[hist]) / max(n, 1L)
      alloc_opt[i]  <- if (is.na(true_obd)) 0 else sum(hist == true_obd) / max(n, 1L)
      alloc_sub[i]  <- 1 - alloc_over[i] - alloc_opt[i]
      tox_burden[i] <- if (length(r$Y_T)) mean(r$Y_T) else NA_real_
    }
  }

  list(
    p_correct        = p_correct,
    se_correct       = se_correct,
    p_near           = p_near,
    p_no_select      = mean(no_sel),
    mean_loss        = mean(losses),
    p_unsafe_select  = mean(selected_unsafe),
    p_inactive_select = mean(selected_inactive),
    p_inadmissible_select = mean(!no_sel & !selected_admissible),
    true_OBD         = true_obd,
    population_admissible = population_admissible,
    selection_table  = sel_table,
    alloc            = c(over = mean(alloc_over),
                         optimal = mean(alloc_opt),
                         suboptimal = mean(alloc_sub)),
    mean_tox_burden  = mean(tox_burden, na.rm = TRUE)
  )
}
