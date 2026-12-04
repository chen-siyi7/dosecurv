args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:4, length(args) < 4L || args[4L] == "smoke")
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 8L
n <- if (length(args) == 4L) 2L else 240L
stopifnot(workers >= 1L)
dir.create(file.path(out, "reference_cases"), recursive = TRUE, showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (name in c("diagnostic_runtime", "diagnostic_references", "terminal_frontier", "terminal_robustness")) {
  source(file.path("inst/research", paste0(name, ".R")))
}
d6_prepare_runtime()
policy_functions <- new.env()
sys.source("inst/research/diagnostic_policy.R", envir = policy_functions)
d6_probability_best <- get("d6_probability_best", policy_functions)
native <- a3_collapsed_native()
diagnostic <- d6_native()
model <- readRDS("output_A1/diagnostic_revision/general_reference_model.rds")
prior <- a3_prior(5L, "shared_working")
probe <- list(J = 5L, doses = rep(3L, 3L), Y_T = c(-1.3, -1, -.8),
              Y_E = c(.1, .4, .2))
set.seed(354000001L)
stopifnot(d6_general_reference_fallback(probe, prior, native, model)$ok)

matched <- readRDS(file.path(analysis, "results", "matched_start_definition.rds"))
followup <- readRDS(file.path(analysis, "results", "eligibility_followup_definition.rds"))
settings <- matched$settings
starts <- matched$starts
cutoffs <- followup$cutoffs
screens <- rownames(cutoffs)
minimums <- matched$minimum
policies <- c("greedy", "probability_best")
seeds <- followup$seeds
stopifnot(identical(seeds, c(outcomes = 363100000L, decisions = 363200000L)),
          identical(followup$settings, settings), identical(followup$starts, starts),
          identical(followup$minimums, minimums))
utility <- dosecurv::make_utility(1, 1, 2)
cases <- lapply(matched$profiles, function(profile) t7_dgp(profile$q, profile$r, "gaussian", utility))
stopifnot(identical(lapply(cases, function(x) x[names(x) != "scen"]), matched$profiles),
          identical(matched$profiles, followup$profiles))
truth <- lapply(cases, t7_dgp_truth)
stopifnot(identical(unname(vapply(truth, function(x) x$obd, integer(1))),
                    c(1L, 4L, 4L, NA_integer_, NA_integer_)))
plan <- list(replicates = n, settings = settings, starts = starts, cutoffs = cutoffs,
             policies = policies, minimums = minimums, seeds = seeds, profiles = matched$profiles,
             source_md5 = setNames(tools::md5sum(file.path(analysis, "eligibility_followup_references.R")),
                                   "references"))
manifest <- file.path(out, "eligibility_followup_reference_definition.rds")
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

make_engine <- function(start, policy, util, fit_cache) {
  engine <- a5_tight_learning_backend(prior, second_hard = .60, candidate_futility = .65,
                                     first_cap = 9L, native = native, reference_model = model,
                                     fit_cache = fit_cache)
  fit_environment <- environment(engine$fit_laplace)
  assign("a3_reference_fallback", d6_general_reference_fallback, fit_environment)
  state <- fit_environment$state
  engine <- set_start(engine, start)
  recorder <- new.env(parent = emptyenv())
  recorder$final_utility <- NULL
  recorder$decisions <- 0L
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
    if (sum(allowed) > 1L) recorder$decisions <- recorder$decisions + 1L
    if (policy == "probability_best") return(d6_probability_best(values, allowed))
    greedy <- which.max(ifelse(allowed, colMeans(values), -Inf))
    as.numeric(seq_along(allowed) == greedy)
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

batch <- function(i, group) {
  case <- names(cases)[i]
  cache_file <- file.path(out, "reference_cases", sprintf("%s_%03d.rds", case, min(group)))
  if (file.exists(cache_file)) return(readRDS(cache_file))
  dgp <- cases[[case]]
  t <- truth[[case]]
  result <- lapply(group, function(rep) {
    set.seed(seeds["outcomes"] + 10000L * i + rep)
    potential <- t7_potential(dgp, rnorm(settings$N_trial), rnorm(settings$N_trial))
    run_seed <- seeds["decisions"] + 10000L * i + rep
    rows <- list()
    for (start in starts) {
      fit_cache <- new.env(parent = emptyenv())
      for (policy in policies) {
        engine <- make_engine(start, policy, dgp$scen$util, fit_cache)
        engine <- t7_inject_clinical(engine, potential)
        set.seed(run_seed)
        trial <- do.call(engine$run, c(list(scen = dgp$scen), settings))
        stopifnot(all(head(trial$dose_history, 3L) == start))
        keys <- data.frame(case = case, active = !is.na(t$obd), replicate = rep,
                           start = start, planning_screen = "none", policy = policy)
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
          term <- lapply(minimums, function(m) terminal_decision(trial, engine$recorder$final_utility, m, fin))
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
              as.list(t7_metrics(trial, t, selection)),
              multiple_allowed = engine$recorder$decisions
            ))
          }
        }
      }
    }
    do.call(rbind, rows)
  })
  rows <- do.call(rbind, result)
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
paths <- do.call(rbind, branches)
stopifnot(nrow(paths) == length(cases) * n * length(starts) * length(policies) * length(screens) * length(minimums))
dest <- gzfile(file.path(out, "eligibility_followup_reference_paths.csv.gz"), "wt")
write.csv(paths, dest, row.names = FALSE)
close(dest)
