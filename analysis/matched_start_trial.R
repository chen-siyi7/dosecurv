sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:4, length(args) < 4L || args[4L] == "smoke")
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 8L
n <- if (length(args) == 4L) 2L else 120L
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (name in c("diagnostic_runtime", "diagnostic_references", "terminal_frontier", "terminal_robustness")) {
  source(file.path("inst/research", paste0(name, ".R")))
}
d6_prepare_runtime()
native <- a3_collapsed_native()
diagnostic <- d6_native()
numerics <- new.env(parent = globalenv())
jbs_source_cpp(file.path(analysis, "decision_numerics.cpp"), env = numerics,
                cacheDir = file.path(tempdir(), "matched-start-native"))
study <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
model <- readRDS("output_A1/diagnostic_revision/general_reference_model.rds")
probe <- list(J = 5L, doses = rep(3L, 3L), Y_T = c(-1.3, -1, -.8),
              Y_E = c(.1, .4, .2))
set.seed(354000001L)
reference_probe <- d6_general_reference_fallback(probe, a3_prior(5L, "shared_working"), native, model)
stopifnot(reference_probe$ok)
utility <- dosecurv::make_utility(1, 1, 2)
settings <- study$settings
settings$N_trial <- 30L
cutoffs <- c(toxicity = .05, inactivity = .10)
starts <- c(1L, 3L)
minimums <- c(0L, 3L)
margin <- .001
future_count <- 64L
bank_sizes <- c(4096L, 8192L)
seeds <- c(outcomes = 354100000L, decisions = 354200000L)

dgp <- function(toxicity, inactivity) t7_dgp(toxicity, inactivity, "gaussian", utility)
cases <- list(
  lower_optimum = dgp(c(.04, .07, .13, .24, .39), c(.06, .08, .10, .14, .18)),
  upper_optimum = dgp(study$truth$Z09_broad$tox, study$truth$Z09_broad$inactivity),
  boundary_active = dgp(c(.04, .09, .15, .198, .34), c(.50, .38, .29, .11, .08)),
  toxicity_null = dgp(c(.202, .24, .31, .44, .55), c(.12, .09, .07, .05, .03)),
  inactivity_null = dgp(c(.04, .08, .14, .22, .36), c(.39, .35, .32, .305, .301))
)
truth <- lapply(cases, t7_dgp_truth)
stopifnot(identical(unname(vapply(truth, function(x) x$obd, integer(1))), c(1L, 4L, 4L, NA_integer_, NA_integer_)))
plan <- list(replicates = n, settings = settings, starts = starts, minimum = minimums,
             cutoffs = cutoffs, margin = margin, bank = bank_sizes, futures = future_count,
             seeds = seeds, profiles = lapply(cases, function(x) x[names(x) != "scen"]))
manifest <- file.path(out, "matched_start_definition.rds")
if (file.exists(manifest)) stopifnot(identical(readRDS(manifest), plan)) else saveRDS(plan, manifest)

write.csv(do.call(rbind, lapply(names(cases), function(case) {
  d <- cases[[case]]
  t <- truth[[case]]
  data.frame(case = case, dose = seq_along(d$q), toxicity = d$q, inactivity = d$r,
             toxicity_scale = d$st, efficacy_scale = d$se, correlation = d$rho,
             utility = t$utility, acceptable = t$admissible, optimum = t$obd)
})), file.path(out, "matched_start_population.csv"), row.names = FALSE)

set_start <- function(engine, start) {
  sim <- engine$simulate_trial
  steps <- as.list(body(sim))
  i <- which(vapply(steps, identical, logical(1), quote(current <- 1L)))
  stopifnot(length(i) == 1L)
  steps[[i]] <- substitute(current <- INITIAL, list(INITIAL = start))
  body(sim) <- as.call(steps)
  environment(sim) <- engine
  engine$simulate_trial <- sim
  engine
}

forecast <- function(state, allowed, baseline, util) {
  data <- state$last$data
  J <- data$J
  count <- tabulate(data$doses, nbins = J)
  ids <- which(allowed)
  half <- future_count / 2L
  innovations <- d6_local_rng(d6_seed(data, "matched_starts_forecast"), {
    zt <- matrix(rnorm(half * 3L), half)
    ze <- matrix(rnorm(half * 3L), half)
    list(q = rep(runif(half), 2L), zt = rbind(zt, -zt), ze = rbind(ze, -ze))
  })
  zeros <- matrix(0, future_count, 3L)
  for (size in bank_sizes) {
    samples <- d6_posterior_bank(state, native, size, "matched_starts")
    draw <- unpack_samples(samples, J)
    pt <- pnorm(draw$mu_T / draw$sT)
    pe <- pnorm((-1 - draw$mu_E) / draw$sE)
    u <- d6_eval(samples, J, util, diagnostic, 16L)$joint
    index <- 1L + floor(size * innovations$q)
    rho <- draw$rho[index]
    values <- array(0, c(future_count, length(ids), length(minimums)))
    checked <- logical(length(ids))
    for (k in seq_along(ids)) {
      a <- ids[k]
      ft <- draw$mu_T[index, a] + draw$sT[index] * innovations$zt
      fe <- draw$mu_E[index, a] + draw$sE[index] *
        (rho * innovations$zt + sqrt(1 - rho^2) * innovations$ze)
      next_state <- numerics$decision_reweight(
        draw$mu_T, draw$mu_E, draw$sT, draw$sE, draw$rho, u,
        pt >= .20, pe >= .30, pt >= .35, a, ft, fe,
        rep(0L, future_count), zeros, zeros
      )
      checked[k] <- min(next_state$ess) >= 8 && quantile(next_state$ess, .05) >= 64
      if (!checked[k]) next
      eligible <- next_state$toxic < cutoffs["toxicity"] &
        next_state$inactive < cutoffs["inactivity"] & next_state$toxic[, 1L] <= settings$pi_T_stop
      next_count <- count
      next_count[a] <- next_count[a] + 3L
      for (m in seq_along(minimums)) {
        accepted <- sweep(eligible, 2L, next_count >= minimums[m], "&")
        score <- replace(next_state$utility, !accepted, 0)
        values[, k, m] <- apply(score, 1L, max)
      }
    }
    if (all(checked)) break
  }
  if (!all(checked)) return(list(dose = rep(baseline, 2L), weight_failure = TRUE))
  critical <- qt(1 - .05 / (2 * (length(ids) - 1L)), df = half - 1L)
  chosen <- vapply(seq_along(minimums), function(m) {
    pair <- (values[seq_len(half), , m] + values[half + seq_len(half), , m]) / 2
    d <- pair - pair[, match(baseline, ids)]
    gain <- colMeans(d)
    passed <- gain - critical * apply(d, 2L, sd) / sqrt(half) > margin
    if (any(passed)) ids[which.max(ifelse(passed, gain, -Inf))] else baseline
  }, integer(1))
  list(dose = chosen, weight_failure = FALSE)
}

make_engine <- function(start, anticipated, util, fit_cache) {
  prior <- a3_prior(5L, "shared_working")
  engine <- a5_tight_learning_backend(prior, second_hard = .60, candidate_futility = .65,
                                     first_cap = 9L, native = native, reference_model = model,
                                     fit_cache = fit_cache)
  fit_environment <- environment(engine$fit_laplace)
  assign("a3_reference_fallback", d6_general_reference_fallback, fit_environment)
  state <- fit_environment$state
  engine <- set_start(engine, start)
  recorder <- new.env(parent = emptyenv())
  recorder$choices <- list()
  recorder$final_utility <- NULL
  engine$recorder <- recorder
  engine$.conditional_utilities <- function(samples, M, util, J, criterion) {
    d6_eval(samples, J, util, diagnostic, 20L)$joint
  }
  original_risk <- engine$posterior_admissibility
  engine$posterior_admissibility <- function(samples, J, ...) {
    if (length(state$last$data$doses) == settings$N_trial) {
      recorder$final_utility <- colMeans(d6_eval(samples, J, util, diagnostic, 20L)$joint)
    }
    original_risk(samples, J, ...)
  }
  engine$.allocation_probabilities <- function(values, allowed, allocation, scores = NULL) {
    greedy <- which.max(ifelse(allowed, colMeans(values), -Inf))
    choice <- list(dose = rep(greedy, 2L), weight_failure = FALSE)
    if (sum(allowed) > 1L) {
      choice <- forecast(state, allowed, greedy, util)
      count <- tabulate(state$last$data$doses, nbins = length(allowed))
      recorder$choices[[length(recorder$choices) + 1L]] <- data.frame(
        n = sum(count), without = choice$dose[1L], with = choice$dose[2L],
        without_untried = count[choice$dose[1L]] == 0L, with_untried = count[choice$dose[2L]] == 0L,
        weight_failure = choice$weight_failure
      )
    }
    as.numeric(seq_along(allowed) == choice$dose[match(anticipated, minimums)])
  }
  engine
}

terminal_decision <- function(trial, scores, minimum) {
  last <- tail(trial$decisions, 1L)[[1L]]
  eligible <- rep(FALSE, length(trial$n_dose))
  if (identical(last$stage, "final") && last$fit_ok && last$tox_evidence[1L] <= settings$pi_T_stop) {
    eligible <- last$n_dose >= minimum & last$risks$p_tox_excess < cutoffs["toxicity"] &
      last$risks$p_inactive_excess < cutoffs["inactivity"]
  }
  selected <- if (any(eligible)) which.max(ifelse(eligible, scores, -Inf)) else NA_integer_
  list(selected = selected, eligible = eligible)
}

batch <- function(i, group) {
  case <- names(cases)[i]
  cache_file <- file.path(out, "cases", sprintf("%s_%03d.rds", case, min(group)))
  if (file.exists(cache_file)) return(readRDS(cache_file))
  dgp <- cases[[case]]
  t <- truth[[case]]
  result <- lapply(group, function(rep) {
    set.seed(seeds["outcomes"] + 10000L * i + rep)
    potential <- t7_potential(dgp, rnorm(settings$N_trial), rnorm(settings$N_trial))
    run_seed <- seeds["decisions"] + 10000L * i + rep
    fit_caches <- lapply(starts, function(x) new.env(parent = emptyenv()))
    rows <- list()
    decisions <- list()
    for (s in seq_along(starts)) for (m in minimums) {
      start <- starts[s]
      engine <- make_engine(start, m, dgp$scen$util, fit_caches[[s]])
      engine <- t7_inject_clinical(engine, potential)
      set.seed(run_seed)
      trial <- do.call(engine$run, c(list(scen = dgp$scen), settings))
      stopifnot(all(head(trial$dose_history, 3L) == start))
      recorder <- engine$recorder
      term <- lapply(minimums, function(fin) terminal_decision(trial, recorder$final_utility, fin))
      dis <- !identical(term[[1L]]$selected, term[[2L]]$selected)
      untried <- !is.na(term[[1L]]$selected) && trial$n_dose[term[[1L]]$selected] == 0L
      stopifnot(dis == untried)
      has_lower <- if (start > 1L) any(trial$dose_history < start) else NA
      has_upper <- any(trial$dose_history > start)
      keys <- data.frame(case = case, active = !is.na(t$obd), replicate = rep,
                         start = start, anticipated = m)
      for (j in seq_along(minimums)) {
        rows[[length(rows) + 1L]] <- cbind(keys, data.frame(
          terminal_minimum = minimums[j], fit_failure = trial$stopped_fit,
          reference_fits = sum(trial$inference_diagnostics$method == "reference_mcmc"),
          tried_lower = has_lower, tried_higher = has_upper, replay_change = dis,
          chose_untried_lower_without_minimum = untried && term[[1L]]$selected < start,
          as.list(t7_metrics(trial, t, term[[j]]))
        ))
      }
      if (length(recorder$choices)) {
        decision <- do.call(rbind, recorder$choices)
        decisions[[length(decisions) + 1L]] <- cbind(keys, decision)
      }
    }
    list(paths = do.call(rbind, rows), decisions = do.call(rbind, decisions))
  })
  rows <- lapply(c("paths", "decisions"), function(k) do.call(rbind, lapply(result, function(x) x[[k]])))
  names(rows) <- c("paths", "decisions")
  tmp <- paste0(cache_file, ".", Sys.getpid())
  saveRDS(rows, tmp)
  stopifnot(file.rename(tmp, cache_file))
  message(case, " ", max(group), "/", n)
  rows
}

groups <- split(seq_len(n), ceiling(seq_len(n) / 8L))
jobs <- expand.grid(case = seq_along(cases), group = seq_along(groups))
branches <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  batch(jobs$case[i], groups[[jobs$group[i]]])
}, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(!any(vapply(branches, inherits, logical(1), "try-error")))
for (key in c("paths", "decisions")) {
  z <- do.call(rbind, lapply(branches, function(x) x[[key]]))
  if (key == "paths") stopifnot(nrow(z) == length(cases) * n * 8L)
  write.csv(z, file.path(out, paste0("matched_start_", key, ".csv")), row.names = FALSE)
}
