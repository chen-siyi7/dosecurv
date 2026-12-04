sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:4, length(args) < 4L || args[4L] == "smoke")
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 8L
n <- if (length(args) == 4L) 2L else 240L
stopifnot(workers >= 1L)
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)
source(file.path(analysis, "eligibility_followup_scores.R"))

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (name in c("diagnostic_runtime", "diagnostic_references", "terminal_frontier", "terminal_robustness")) {
  source(file.path("inst/research", paste0(name, ".R")))
}
d6_prepare_runtime()
native <- a3_collapsed_native()
diagnostic <- d6_native()
numerics <- new.env(parent = globalenv())
jbs_source_cpp(file.path(analysis, "decision_numerics.cpp"), env = numerics)
model <- readRDS("output_A1/diagnostic_revision/general_reference_model.rds")
prior <- a3_prior(5L, "shared_working")
probe <- list(J = 5L, doses = rep(3L, 3L), Y_T = c(-1.3, -1, -.8),
              Y_E = c(.1, .4, .2))
set.seed(354000001L)
stopifnot(d6_general_reference_fallback(probe, prior, native, model)$ok)

matched <- readRDS(file.path(analysis, "results", "matched_start_definition.rds"))
settings <- matched$settings
starts <- matched$starts
cutoffs <- rbind(original = c(.45, .45), calibrated = c(.05, .10))
colnames(cutoffs) <- c("toxicity", "inactivity")
screens <- rownames(cutoffs)
minimums <- matched$minimum
policies <- c("fixed3", "updated3", "updated0")
margin <- matched$margin
future_count <- matched$futures
bank_sizes <- matched$bank
seeds <- c(outcomes = 363100000L, decisions = 363200000L)
utility <- dosecurv::make_utility(1, 1, 2)
cases <- lapply(matched$profiles, function(profile) t7_dgp(profile$q, profile$r, "gaussian", utility))
stopifnot(identical(lapply(cases, function(x) x[names(x) != "scen"]), matched$profiles))
truth <- lapply(cases, t7_dgp_truth)
stopifnot(identical(unname(vapply(truth, function(x) x$obd, integer(1))),
                    c(1L, 4L, 4L, NA_integer_, NA_integer_)))
plan <- list(replicates = n, settings = settings, starts = starts, cutoffs = cutoffs,
             policies = policies, minimums = minimums, margin = margin, bank = bank_sizes,
             futures = future_count, seeds = seeds, profiles = matched$profiles,
             source_md5 = setNames(tools::md5sum(file.path(analysis, c(
               "eligibility_followup_protocol.txt", "eligibility_followup_scores.R",
               "eligibility_followup_trial.R", "decision_numerics.cpp"
             ))), c("protocol", "scores", "trial", "numerics")))
manifest <- file.path(out, "eligibility_followup_definition.rds")
if (file.exists(manifest)) stopifnot(identical(readRDS(manifest), plan)) else saveRDS(plan, manifest)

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

forecast <- function(state, allowed, greedy, util, cache) {
  data <- state$last$data
  key <- digest::digest(list(data, allowed, greedy, .Random.seed), algo = "xxhash64")
  if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache))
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
    updates <- lapply(ids, function(a) {
      ft <- draw$mu_T[index, a] + draw$sT[index] * innovations$zt
      fe <- draw$mu_E[index, a] + draw$sE[index] *
        (rho * innovations$zt + sqrt(1 - rho^2) * innovations$ze)
      numerics$decision_reweight(draw$mu_T, draw$mu_E, draw$sT, draw$sE, draw$rho, u,
        pt >= .20, pe >= .30, pt >= .35, a, ft, fe, rep(0L, future_count), zeros, zeros)
    })
    checked <- vapply(updates, function(next_state) {
      min(next_state$ess) >= 8 && quantile(next_state$ess, .05) >= 64
    }, logical(1))
    if (all(checked)) break
  }
  risk <- state$last$importance$risks
  evaluate <- function(s) {
    cutoff <- cutoffs[s, ]
    eligible_now <- sum(count >= 3L & risk$p_excess < cutoff[1L] & risk$p_inactive < cutoff[2L])
    if (!all(checked)) {
      return(data.frame(fixed3 = greedy, updated3 = greedy, updated0 = greedy,
                        eligible_now = eligible_now, weight_failure = TRUE, margin_distance = NA_real_))
    }
    values <- lapply(seq_along(ids), function(k) {
      a <- ids[k]
      next_count <- count
      next_count[a] <- next_count[a] + 3L
      f <- updates[[k]]
      eligibility_forecast_values(f$utility, f$toxic, f$inactive, count, next_count,
                                  risk$p_excess, risk$p_inactive, cutoff, settings$pi_T_stop)$values
    })
    choice <- lapply(policies, function(policy) {
      v <- do.call(cbind, lapply(values, function(x) x[, policy]))
      eligibility_forecast_choice(v, ids, greedy, margin)
    })
    data.frame(fixed3 = choice[[1L]]$dose, updated3 = choice[[2L]]$dose,
               updated0 = choice[[3L]]$dose, eligible_now = eligible_now, weight_failure = FALSE,
               margin_distance = min(choice[[1L]]$distance, choice[[2L]]$distance))
  }
  ans <- setNames(lapply(screens, evaluate), screens)
  assign(key, ans, envir = cache)
  ans
}

make_engine <- function(start, screen, policy, util, fit_cache, forecast_cache) {
  engine <- a5_tight_learning_backend(prior, second_hard = .60, candidate_futility = .65,
                                     first_cap = 9L, native = native, reference_model = model,
                                     fit_cache = fit_cache)
  fit_environment <- environment(engine$fit_laplace)
  assign("a3_reference_fallback", d6_general_reference_fallback, fit_environment)
  state <- fit_environment$state
  engine <- set_start(engine, start)
  recorder <- new.env(parent = emptyenv())
  recorder$choices <- recorder$histories <- list()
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
    if (sum(allowed) == 1L) return(as.numeric(allowed))
    choice <- forecast(state, allowed, greedy, util, forecast_cache)[[screen]]
    if (policy == "updated3") {
      data <- state$last$data
      n <- length(data$doses)
      j <- length(recorder$choices) + 1L
      recorder$choices[[j]] <- cbind(n = n, n_allowed = sum(allowed), greedy = greedy, choice)
      if (screen == "calibrated") recorder$histories[[as.character(n)]] <- list(data = data, allowed = allowed)
    }
    as.numeric(seq_along(allowed) == choice[[policy]])
  }
  engine
}

terminal_decision <- function(trial, scores, minimum, screen) {
  last <- tail(trial$decisions, 1L)[[1L]]
  cutoff <- cutoffs[screen, ]
  eligible <- rep(FALSE, length(trial$n_dose))
  ranked <- identical(last$stage, "final") && last$fit_ok && last$tox_evidence[1L] <= settings$pi_T_stop
  if (ranked) {
    stopifnot(length(scores) == length(eligible), all(is.finite(scores)))
    eligible <- last$n_dose >= minimum & last$risks$p_tox_excess < cutoff[1L] &
      last$risks$p_inactive_excess < cutoff[2L]
  }
  selected <- if (any(eligible)) which.max(ifelse(eligible, scores, -Inf)) else NA_integer_
  list(selected = selected, eligible = eligible, ranked = ranked)
}

bind_rows <- function(x, key) do.call(rbind, lapply(x, function(z) z[[key]]))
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
    rows <- list()
    decisions <- list()
    histories <- list()
    for (start in starts) {
      fit_cache <- new.env(parent = emptyenv())
      forecast_cache <- new.env(parent = emptyenv())
      for (screen in screens) for (policy in policies) {
        engine <- make_engine(start, screen, policy, dgp$scen$util, fit_cache, forecast_cache)
        engine <- t7_inject_clinical(engine, potential)
        set.seed(run_seed)
        trial <- do.call(engine$run, c(list(scen = dgp$scen), settings))
        stopifnot(all(head(trial$dose_history, 3L) == start))
        recorder <- engine$recorder
        keys <- data.frame(case = case, active = !is.na(t$obd), replicate = rep,
                           start = start, planning_screen = screen, policy = policy)
        optimum_patients <- which(trial$dose_history == t$obd)
        enrolled <- length(trial$dose_history)
        last <- tail(trial$decisions, 1L)[[1L]]
        stop_detail <- if (trial$stopped_fut) {
          if (any(last$allowed)) "no_runin_assignment" else "no_allowed_dose"
        } else if (trial$stopped_tox || trial$stopped_fit) {
          trial$stop_reason
        } else {
          "reached_cap"
        }
        dose_path <- paste(trial$dose_history[seq.int(1L, enrolled, settings$cohort)], collapse = "")
        for (fin in screens) {
          term <- lapply(minimums, function(m) terminal_decision(trial, recorder$final_utility, m, fin))
          change <- !identical(term[[1L]]$selected, term[[2L]]$selected)
          untried <- !is.na(term[[1L]]$selected) && trial$n_dose[term[[1L]]$selected] == 0L
          stopifnot(change == untried)
          for (j in seq_along(minimums)) {
            selection <- term[[j]]
            rows[[length(rows) + 1L]] <- cbind(keys, data.frame(
              final_screen = fin, terminal_minimum = minimums[j], ranked = selection$ranked,
              replay_change = change, eligible_count = sum(selection$eligible),
              untried_eligible = any(selection$eligible & trial$n_dose == 0L),
              fit_failure = trial$stopped_fit, stop_detail = stop_detail, dose_path = dose_path,
              reference_fits = sum(trial$inference_diagnostics$method == "reference_mcmc"),
              tried_lower = if (start > 1L) any(trial$dose_history < start) else NA,
              tried_higher = any(trial$dose_history > start),
              first_optimum = if (length(optimum_patients)) optimum_patients[1L] else NA_integer_,
              as.list(t7_metrics(trial, t, selection))
            ))
          }
        }
        if (length(recorder$choices)) {
          recorded <- do.call(rbind, recorder$choices)
          d <- cbind(keys, id = paste(case, start, rep, recorded$n, sep = ":"), recorded)
          decisions[[length(decisions) + 1L]] <- d
          if (screen == "calibrated") {
            stopifnot(length(recorder$histories) == nrow(d))
            histories <- c(histories, setNames(recorder$histories, d$id))
          }
        }
      }
    }
    list(paths = do.call(rbind, rows), decisions = do.call(rbind, decisions), histories = histories)
  })
  rows <- list(paths = bind_rows(result, "paths"), decisions = bind_rows(result, "decisions"),
               histories = do.call(c, lapply(result, function(x) x$histories)))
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
stopifnot(!any(vapply(branches, function(x) is.null(x) || inherits(x, "try-error"), logical(1))))
paths <- bind_rows(branches, "paths")
decisions <- bind_rows(branches, "decisions")
histories <- do.call(c, lapply(branches, function(x) x$histories))
stopifnot(nrow(paths) == length(cases) * n * length(starts) * length(policies) * length(screens)^2 * length(minimums),
          identical(names(histories), decisions$id[decisions$planning_screen == "calibrated"]))
for (key in c("paths", "decisions")) {
  dest <- gzfile(file.path(out, paste0("eligibility_followup_", key, ".csv.gz")), "wt")
  write.csv(get(key), dest, row.names = FALSE)
  close(dest)
}
saveRDS(histories, file.path(out, "eligibility_followup_histories.rds"))
