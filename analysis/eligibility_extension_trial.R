sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:4, length(args) < 4L || args[4L] == "smoke")
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 8L
smoke <- length(args) == 4L
stopifnot(workers >= 1L)
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)
started <- Sys.time()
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
policy_functions <- new.env()
sys.source("inst/research/diagnostic_policy.R", envir = policy_functions)
d6_probability_best <- get("d6_probability_best", policy_functions)

matched <- readRDS(file.path(analysis, "results", "matched_start_definition.rds"))
followup <- readRDS(file.path(analysis, "results", "eligibility_followup_definition.rds"))
settings <- matched$settings
starts <- matched$starts
cutoffs <- followup$cutoffs
screens <- rownames(cutoffs)
minimums <- matched$minimum
future_count <- matched$futures
bank_sizes <- matched$bank
stopifnot(identical(followup$settings, settings), identical(followup$starts, starts),
          identical(followup$minimums, minimums), identical(followup$futures, future_count),
          identical(followup$bank, bank_sizes), identical(followup$margin, .001),
          identical(followup$policies, c("fixed3", "updated3", "updated0")),
          identical(followup$seeds, c(outcomes = 363100000L, decisions = 363200000L)))

arms <- data.frame(arm = c("fixed3", "updated3", "updated0", "fixed3_m0", "updated3_m0",
                           "fixed3_m2", "updated3_m2"),
                   rule = c("fixed3", "updated3", "updated0", "fixed3", "updated3",
                            "fixed3", "updated3"),
                   margin = c(.001, .001, .001, 0, 0, .002, .002))
references <- c("greedy", "probability_best")

utility <- dosecurv::make_utility(1, 1, 2)
new_profiles <- list(
  top_optimum     = list(q = c(.002, .005, .012, .025, .05), r = c(.28, .15, .06, .02, .003)),
  upper_toxic_top = list(q = c(.01, .03, .06, .11, .30), r = c(.28, .12, .05, .006, .002)),
  middle_optimum  = list(q = c(.03, .07, .12, .25, .40), r = c(.25, .10, .03, .02, .015)),
  plateau_second  = list(q = c(.05, .08, .17, .27, .40), r = c(.22, .05, .045, .04, .035))
)
old_cases <- lapply(matched$profiles, function(profile) t7_dgp(profile$q, profile$r, "gaussian", utility))
stopifnot(identical(lapply(old_cases, function(x) x[names(x) != "scen"]), matched$profiles),
          identical(matched$profiles, followup$profiles))
new_cases <- lapply(new_profiles, function(profile) t7_dgp(profile$q, profile$r, "gaussian", utility))
for (x in new_cases) {
  stopifnot(identical(x$type, "gaussian"), identical(x$shape, "normal"),
            all(x$st == .6), all(x$se == .6), all(x$rho == .25))
}
cases <- c(old_cases, new_cases)
truth <- lapply(cases, t7_dgp_truth)
stopifnot(identical(unname(vapply(truth, function(x) x$obd, integer(1))),
                    c(1L, 4L, 4L, NA_integer_, NA_integer_, 5L, 4L, 3L, 2L)))
acceptable <- lapply(truth[names(new_cases)], function(x) as.integer(x$admissible))
stopifnot(identical(unname(acceptable), list(c(1L, 1L, 1L, 1L, 1L), c(1L, 1L, 1L, 1L, 0L),
                                             c(1L, 1L, 1L, 0L, 0L), c(1L, 1L, 1L, 0L, 0L))))
near <- vapply(truth[names(new_cases)], function(x) {
  sum(x$admissible & x$utility >= max(x$utility[x$admissible]) - .02)
}, integer(1))
stopifnot(all(near == 1L))

layout <- data.frame(case = names(cases), part = rep(c("B", "A"), c(length(old_cases), length(new_cases))),
                     index = c(seq_along(old_cases), seq_along(new_cases)))
layout$replicates <- if (smoke) 2L else ifelse(layout$part == "B", 240L, 480L)
layout$outcome_seed <- ifelse(layout$part == "B", 363100000L, 366100000L)
layout$decision_seed <- ifelse(layout$part == "B", 363200000L, 366200000L)

plan <- list(smoke = smoke, layout = layout, settings = settings, starts = starts, cutoffs = cutoffs,
             arms = arms, references = references, minimums = minimums, bank = bank_sizes,
             futures = future_count, new_profiles = new_profiles, profiles = matched$profiles,
             source_md5 = setNames(tools::md5sum(file.path(analysis, c(
               "eligibility_extension_protocol.txt", "eligibility_followup_scores.R",
               "eligibility_extension_trial.R", "decision_numerics.cpp"
             ))), c("protocol", "scores", "trial", "numerics")))
stopifnot(identical(plan$source_md5[["protocol"]], "9286ee839ffe91091213142b3c2b61bd"))
manifest <- file.path(out, "eligibility_extension_definition.rds")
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
  if (exists(key, envir = cache, inherits = FALSE)) {
    ans <- get(key, envir = cache)
    ans$hit <- TRUE
    return(ans)
  }
  clock <- proc.time()[["elapsed"]]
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
      return(list(choice = setNames(rep(greedy, nrow(arms)), arms$arm),
                  eligible_now = eligible_now, weight_failure = TRUE))
    }
    values <- lapply(seq_along(ids), function(k) {
      a <- ids[k]
      next_count <- count
      next_count[a] <- next_count[a] + 3L
      f <- updates[[k]]
      eligibility_forecast_values(f$utility, f$toxic, f$inactive, count, next_count,
                                  risk$p_excess, risk$p_inactive, cutoff, settings$pi_T_stop)$values
    })
    by_rule <- lapply(setNames(nm = unique(arms$rule)), function(rule) {
      do.call(cbind, lapply(values, function(x) x[, rule]))
    })
    choice <- vapply(seq_len(nrow(arms)), function(k) {
      as.integer(eligibility_forecast_choice(by_rule[[arms$rule[k]]], ids, greedy, arms$margin[k])$dose)
    }, integer(1))
    list(choice = setNames(choice, arms$arm), eligible_now = eligible_now, weight_failure = FALSE)
  }
  ans <- list(screens = setNames(lapply(screens, evaluate), screens),
              seconds = proc.time()[["elapsed"]] - clock, hit = FALSE)
  assign(key, ans, envir = cache)
  ans
}

make_engine <- function(start, screen, arm, util, fit_cache, forecast_cache) {
  engine <- a5_tight_learning_backend(prior, second_hard = .60, candidate_futility = .65,
                                     first_cap = 9L, native = native, reference_model = model,
                                     fit_cache = fit_cache)
  fit_environment <- environment(engine$fit_laplace)
  assign("a3_reference_fallback", d6_general_reference_fallback, fit_environment)
  state <- fit_environment$state
  engine <- set_start(engine, start)
  recorder <- new.env(parent = emptyenv())
  recorder$rows <- list()
  recorder$decisions <- 0L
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
    if (arm %in% references) {
      if (sum(allowed) > 1L) recorder$decisions <- recorder$decisions + 1L
      if (arm == "probability_best") return(d6_probability_best(values, allowed))
      return(as.numeric(seq_along(allowed) == greedy))
    }
    if (sum(allowed) == 1L) return(as.numeric(allowed))
    f <- forecast(state, allowed, greedy, util, forecast_cache)
    r <- f$screens[[screen]]
    choice <- r$choice[[arm]]
    recorder$rows[[length(recorder$rows) + 1L]] <- data.frame(
      n = length(state$last$data$doses), n_allowed = sum(allowed), greedy = greedy,
      choice = choice, eligible_now = r$eligible_now, weight_failure = r$weight_failure,
      cache_hit = f$hit, seconds = f$seconds)
    as.numeric(seq_along(allowed) == choice)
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

run_path <- function(dgp, t, potential, run_seed, keys, start, screen, arm, fit_cache, forecast_cache) {
  engine <- make_engine(start, screen, arm, dgp$scen$util, fit_cache, forecast_cache)
  engine <- t7_inject_clinical(engine, potential)
  set.seed(run_seed)
  clock <- proc.time()[["elapsed"]]
  trial <- do.call(engine$run, c(list(scen = dgp$scen), settings))
  elapsed <- proc.time()[["elapsed"]] - clock
  stopifnot(all(head(trial$dose_history, 3L) == start))
  recorder <- engine$recorder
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
  decided <- if (length(recorder$rows)) do.call(rbind, recorder$rows) else NULL
  counts <- if (is.null(decided)) {
    data.frame(n_decisions = recorder$decisions, n_departures = 0L, n_up = 0L,
               n_weight_failure = 0L, forecast_seconds = 0)
  } else {
    data.frame(n_decisions = nrow(decided), n_departures = sum(decided$choice != decided$greedy),
               n_up = sum(decided$choice > decided$greedy),
               n_weight_failure = sum(decided$weight_failure),
               forecast_seconds = sum(decided$seconds))
  }
  rows <- list()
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
        as.list(t7_metrics(trial, t, selection)),
        counts, path_seconds = elapsed
      ))
    }
  }
  list(paths = do.call(rbind, rows),
       decisions = if (is.null(decided)) NULL else cbind(keys, decided))
}

batch <- function(i, group) {
  case <- layout$case[i]
  cache_file <- file.path(out, "cases", sprintf("%s_%03d.rds", case, min(group)))
  if (file.exists(cache_file)) return(readRDS(cache_file))
  dgp <- cases[[case]]
  t <- truth[[case]]
  index <- layout$index[i]
  result <- lapply(group, function(rep) {
    set.seed(layout$outcome_seed[i] + 10000L * index + rep)
    potential <- t7_potential(dgp, rnorm(settings$N_trial), rnorm(settings$N_trial))
    run_seed <- layout$decision_seed[i] + 10000L * index + rep
    rows <- list()
    decisions <- list()
    for (start in starts) {
      key <- function(screen, arm) {
        a <- match(arm, arms$arm)
        data.frame(case = case, part = layout$part[i], active = !is.na(t$obd), replicate = rep,
                   start = start, planning_screen = screen, policy = arm,
                   rule = if (is.na(a)) arm else arms$rule[a],
                   margin = if (is.na(a)) NA_real_ else arms$margin[a])
      }
      fit_cache <- new.env(parent = emptyenv())
      forecast_cache <- new.env(parent = emptyenv())
      for (screen in screens) for (arm in arms$arm[1:3]) {
        x <- run_path(dgp, t, potential, run_seed, key(screen, arm), start, screen, arm,
                      fit_cache, forecast_cache)
        rows[[length(rows) + 1L]] <- x$paths
        decisions[[length(decisions) + 1L]] <- x$decisions
      }
      for (screen in screens) for (arm in arms$arm[-(1:3)]) {
        x <- run_path(dgp, t, potential, run_seed, key(screen, arm), start, screen, arm,
                      fit_cache, forecast_cache)
        rows[[length(rows) + 1L]] <- x$paths
        decisions[[length(decisions) + 1L]] <- x$decisions
      }
      if (layout$part[i] == "A") {
        reference_cache <- new.env(parent = emptyenv())
        for (arm in references) {
          x <- run_path(dgp, t, potential, run_seed, key("none", arm), start, "none", arm,
                        reference_cache, NULL)
          rows[[length(rows) + 1L]] <- x$paths
        }
      }
    }
    list(paths = do.call(rbind, rows), decisions = do.call(rbind, decisions))
  })
  rows <- list(paths = do.call(rbind, lapply(result, `[[`, "paths")),
               decisions = do.call(rbind, lapply(result, `[[`, "decisions")))
  tmp <- paste0(cache_file, ".", Sys.getpid())
  saveRDS(rows, tmp)
  stopifnot(file.rename(tmp, cache_file))
  message(format(Sys.time(), "%H:%M:%S"), " ", case, " ", max(group), "/", layout$replicates[i])
  rows
}

jobs <- do.call(rbind, lapply(seq_len(nrow(layout)), function(i) {
  groups <- split(seq_len(layout$replicates[i]), ceiling(seq_len(layout$replicates[i]) / 8L))
  data.frame(case = i, group = seq_along(groups), first = vapply(groups, min, integer(1)),
             last = vapply(groups, max, integer(1)))
}))
jobs <- jobs[order(layout$part[jobs$case] != "A", jobs$group, jobs$case), ]
branches <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
  batch(jobs$case[k], seq.int(jobs$first[k], jobs$last[k]))
}, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(!any(vapply(branches, function(x) is.null(x) || inherits(x, "try-error"), logical(1))))
paths <- do.call(rbind, lapply(branches, `[[`, "paths"))
decisions <- do.call(rbind, lapply(branches, `[[`, "decisions"))
per_rep <- ifelse(layout$part == "A", length(starts) * (length(screens) * nrow(arms) + length(references)),
                  length(starts) * length(screens) * nrow(arms))
stopifnot(nrow(paths) == sum(layout$replicates * per_rep) * length(screens) * length(minimums))
for (key in c("paths", "decisions")) {
  dest <- gzfile(file.path(out, paste0("eligibility_extension_", key, ".csv.gz")), "wt")
  write.csv(get(key), dest, row.names = FALSE)
  close(dest)
}

archived <- read.csv(gzfile(file.path(analysis, "results", "eligibility_followup_paths.csv.gz")))
mine <- read.csv(gzfile(file.path(out, "eligibility_extension_paths.csv.gz")))
mine <- mine[mine$part == "B" & mine$policy %in% followup$policies, names(archived)]
archived <- archived[archived$replicate %in% unique(mine$replicate), ]
id <- c("case", "replicate", "start", "planning_screen", "policy", "final_screen", "terminal_minimum")
mine <- mine[do.call(order, mine[id]), ]
archived <- archived[do.call(order, archived[id]), ]
rownames(mine) <- rownames(archived) <- NULL
stopifnot(nrow(mine) == nrow(archived), isTRUE(all.equal(mine, archived)))

brand <- tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE), error = function(e) NA)
system_info <- Sys.info()[c("sysname", "release", "machine")]
writeLines(c(paste("R", getRversion()), paste(names(system_info), system_info, sep = ": "),
             paste("cpu:", brand), paste("cores:", parallel::detectCores()),
             paste("workers:", workers), paste("smoke:", smoke),
             paste("started:", format(started, "%Y-%m-%d %H:%M:%S %Z")),
             paste("finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             "follow-up 0.001 arms reproduced the archived paths: TRUE"),
           file.path(out, "eligibility_extension_environment.txt"))
