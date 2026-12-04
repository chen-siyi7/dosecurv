args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3, length(args) == 2L || args[3L] == "smoke")
out <- args[1L]
workers <- as.integer(args[2L])
n <- if (length(args) == 3L) 2L else 160L
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (name in c("diagnostic_runtime", "diagnostic_policy", "terminal_frontier", "terminal_robustness")) {
  source(file.path("inst/research", paste0(name, ".R")))
}
d6_prepare_runtime()
study <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(model)
native <- a3_collapsed_native()
diagnostic <- d6_native()
utility <- dosecurv::make_utility(1, 1, 2)

cases <- lapply(c("Z02_near", "Z04_seven_high", "Z09_broad", "Z11_toxic_near"), function(id) {
  scen <- study$evaluation[[id]]
  pop <- study$truth[[id]]
  dgp <- t7_dgp(pop$tox, pop$inactivity, "gaussian", utility)
  dgp$rho[] <- scen$rho
  dgp
})
names(cases) <- c("Z02_near", "Z04_seven_high", "Z09_broad", "Z11_toxic_near")
cases$boundary_unequal <- t7_dgp(c(.029, .073, .186, .295, .50),
                                 c(.480, .370, .284, .240, .160), "heteroscedastic", utility)
cases$boundary_unequal$rho <- c(-.45, -.15, .15, .45, .65)
cases$inactive_skew <- t7_dgp(c(.013, .035, .068, .103, .187),
                             c(.540, .430, .370, .331, .309), "skew", utility)
cases$inactive_skew$rho <- c(.50, .10, -.40, .45, -.25)
truth <- lapply(cases, t7_dgp_truth)

policy <- data.frame(arm = c("greedy", "probability_best", "plain0", "plain3", "joint0", "joint3"),
                     minimum = c(NA, NA, 0L, 3L, 0L, 3L),
                     adjusted = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
settings <- study$settings
seeds <- c(outcomes = 497100000L, decisions = 497200000L)
plan <- list(n = n, seeds = seeds, bank = c(4096L, 8192L), futures = 64L,
             margin = .001, policy = policy, case = lapply(cases, function(x) x[names(x) != "scen"]),
             settings = settings)
manifest <- file.path(out, "eligibility_trial_definition.rds")
if (file.exists(manifest)) stopifnot(identical(readRDS(manifest), plan)) else saveRDS(plan, manifest)
write.csv(do.call(rbind, lapply(names(cases), function(name) {
  d <- cases[[name]]
  pop <- truth[[name]]
  data.frame(case = name, shape = d$type, dose = seq_along(d$q),
             toxicity = d$q, inactivity = d$r, toxicity_scale = d$st,
             efficacy_scale = d$se, correlation = d$rho,
             utility = pop$utility, optimum = pop$obd)
})), file.path(out, "eligibility_trial_population.csv"), row.names = FALSE)

risk_indicators <- function(draw) {
  list(toxic = pnorm(draw$mu_T / draw$sT) >= .20,
       inactive = pnorm((-1 - draw$mu_E) / draw$sE) >= .30)
}

candidate_values <- function(state, allowed, util, minimum, adjusted) {
  data <- state$last$data
  J <- data$J
  counts <- tabulate(data$doses, nbins = J)
  ids <- which(allowed)
  F <- plan$futures
  values_at <- function(B) {
    samples <- d6_posterior_bank(state, native, B, "eligibility_factorial")
    draw <- unpack_samples(samples, J)
    risks <- risk_indicators(draw)
    scores <- d6_eval(samples, J, util, diagnostic, 16L)$joint
    if (adjusted) scores <- scores * (!risks$toxic & !risks$inactive)
    innovations <- d6_local_rng(d6_seed(data, "eligibility_factorial_futures"), {
      zt <- matrix(rnorm(F / 2L * 3L), F / 2L, 3L)
      ze <- matrix(rnorm(F / 2L * 3L), F / 2L, 3L)
      list(u = rep(runif(F / 2L), 2L), zt = rbind(zt, -zt), ze = rbind(ze, -ze))
    })
    index <- 1L + floor(B * innovations$u)
    ft <- fe <- matrix(0, length(ids) * F, 3L)
    for (k in seq_along(ids)) {
      ix <- (k - 1L) * F + seq_len(F)
      ft[ix, ] <- draw$mu_T[index, ids[k]] + draw$sT[index] * innovations$zt
      fe[ix, ] <- draw$mu_E[index, ids[k]] + draw$sE[index] *
        (draw$rho[index] * innovations$zt + sqrt(1 - draw$rho[index]^2) * innovations$ze)
    }
    future <- diagnostic$d6_lookahead(draw$mu_T, draw$mu_E, draw$sT, draw$sE, draw$rho,
      scores, 1 * risks$toxic, 1 * risks$inactive, counts, rep(ids, each = F),
      ft, fe, .45, minimum, 0)
    ess <- matrix(future$ess, F)
    result <- matrix(future$value, F)
    half <- seq_len(F / 2L)
    list(usable = min(ess) >= 8 && all(apply(ess, 2, quantile, .05) >= 64),
         pairs = (result[half, , drop = FALSE] + result[half + F / 2L, , drop = FALSE]) / 2)
  }
  result <- values_at(plan$bank[1L])
  if (!result$usable) result <- values_at(plan$bank[2L])
  result
}

make_engine <- function(prior, spec, J) {
  engine <- a5_tight_learning_backend(prior, second_hard = .60, candidate_futility = .65,
    first_cap = 9L, native = native, reference_model = model)
  fit_state <- environment(engine$fit_laplace)$state
  original_risk <- engine$posterior_admissibility
  recorder <- new.env(parent = emptyenv())
  engine$recorder <- recorder
  engine$posterior_admissibility <- function(samples, J, ...) {
    if (length(fit_state$last$data$doses) == settings$N_trial) recorder$final_draws <- samples
    original_risk(samples, J, ...)
  }
  engine$.conditional_utilities <- function(samples, M, util, J, criterion) {
    d6_eval(samples, J, util, diagnostic, 20L)$joint
  }
  engine$.allocation_probabilities <- function(values, allowed, allocation, scores = NULL) {
    if (spec$arm == "probability_best") return(d6_probability_best(values, allowed))
    chosen <- baseline <- which.max(ifelse(allowed, colMeans(values), -Inf))
    if (!is.na(spec$minimum) && sum(allowed) > 1L) {
      recorder$checks <- recorder$checks + 1L
      pred <- candidate_values(fit_state, allowed, recorder$util, spec$minimum, spec$adjusted)
      if (pred$usable) {
        ids <- which(allowed)
        delta <- pred$pairs - pred$pairs[, match(baseline, ids)]
        improvement <- colMeans(delta)
        se <- apply(delta, 2, sd) / sqrt(nrow(delta))
        critical <- qt(1 - .05 / (2 * (length(ids) - 1L)), nrow(delta) - 1L)
        passed <- improvement - critical * se > plan$margin
        if (any(passed)) chosen <- ids[which.max(ifelse(passed, improvement, -Inf))]
      } else {
        recorder$ess_failure <- recorder$ess_failure + 1L
      }
      recorder$changed <- recorder$changed + as.integer(chosen != baseline)
    }
    as.numeric(seq_len(J) == chosen)
  }
  engine
}

score_terminal <- function(trial, samples, adjusted, minimum, ct, ce, final_scores = NULL) {
  J <- length(trial$n_dose)
  final <- Filter(function(x) identical(x$stage, "final"), trial$decisions)
  if (!length(final) || is.null(samples) || final[[1L]]$tox_evidence[1L] > .85) {
    return(list(selected = NA_integer_, eligible = rep(FALSE, J)))
  }
  final <- final[[1L]]
  eligible <- final$n_dose >= minimum & final$risks$p_tox_excess < ct &
    final$risks$p_inactive_excess < ce
  values <- final_scores[, if (adjusted) "joint" else "plain"]
  list(selected = if (any(eligible)) which.max(ifelse(eligible, values, -Inf)) else NA_integer_,
       eligible = eligible)
}

run_case <- function(ci, batch_index) {
  name <- names(cases)[ci]
  dgp <- cases[[ci]]
  pop <- truth[[ci]]
  J <- length(dgp$q)
  prior <- a3_prior(J, "shared_working")
  engines <- lapply(seq_len(nrow(policy)), function(j) make_engine(prior, policy[j, ], J))
  chunks <- split(seq_len(n), ceiling(seq_len(n) / 10L))
  chunks <- chunks[batch_index]
  result <- lapply(chunks, function(batch) {
    path <- file.path(out, "cases", sprintf("%s_%03d.rds", name, min(batch)))
    if (file.exists(path)) return(readRDS(path))
    rows <- lapply(batch, function(i) {
      set.seed(seeds[["outcomes"]] + 10000L * ci + i)
      potential <- t7_potential(dgp, rnorm(54L), rnorm(54L))
      do.call(rbind, lapply(seq_len(nrow(policy)), function(j) {
        spec <- policy[j, ]
        engine <- t7_inject_clinical(engines[[j]], potential)
        rec <- engine$recorder
        rec$final_draws <- NULL
        rec$util <- dgp$scen$util
        rec$checks <- rec$changed <- rec$ess_failure <- 0L
        set.seed(seeds[["decisions"]] + 10000L * ci + i)
        trial <- do.call(engine$run, c(list(scen = dgp$scen), settings))
        terminal_values <- NULL
        if (!is.null(rec$final_draws)) {
          scores <- d6_eval(rec$final_draws, J, dgp$scen$util, diagnostic, 20L)$joint
          risk <- risk_indicators(unpack_samples(rec$final_draws, J))
          terminal_values <- cbind(plain = colMeans(scores),
                                   joint = colMeans(scores * (!risk$toxic & !risk$inactive)))
        }
        baseline <- score_terminal(trial, rec$final_draws, FALSE, 3L, .45, .45, terminal_values)
        stopifnot(identical(as.integer(baseline$selected), as.integer(trial$selected)))
        terminal_grid <- expand.grid(minimum = c(0L, 3L), adjusted = c(FALSE, TRUE),
                                     screen = c("original", "calibrated"))
        do.call(rbind, lapply(seq_len(nrow(terminal_grid)), function(k) {
          rule <- terminal_grid[k, ]
          cT <- if (rule$screen == "original") .45 else .05
          cE <- if (rule$screen == "original") .45 else .10
          terminal <- score_terminal(trial, rec$final_draws, rule$adjusted, rule$minimum, cT, cE, terminal_values)
          data.frame(case = name, active = !is.na(pop$obd), replicate = i, spec,
                     terminal_minimum = rule$minimum, terminal_adjusted = rule$adjusted, screen = rule$screen,
                     checks = rec$checks, switches = rec$changed, ess_failure = rec$ess_failure,
                     fit_failure = trial$stopped_fit,
                     as.list(t7_metrics(trial, pop, terminal)))
        }))
      }))
    })
    rows <- do.call(rbind, rows)
    temporary <- paste0(path, ".writing-", Sys.getpid())
    saveRDS(rows, temporary)
    stopifnot(file.rename(temporary, path))
    message(name, " ", max(batch), "/", n, " paired replicates")
    rows
  })
  do.call(rbind, result)
}
tasks <- expand.grid(case = seq_along(cases), batch = seq_len(ceiling(n / 10L)))
tasks$key <- sprintf("%s_%03d.rds", names(cases)[tasks$case], 10L * (tasks$batch - 1L) + 1L)
ord <- order(tasks$case %in% c(2L, 3L), decreasing = TRUE)
pending <- ord[!file.exists(file.path(out, "cases", tasks$key[ord]))]
parts <- parallel::mclapply(pending, function(i) {
  run_case(tasks$case[i], tasks$batch[i])
}, mc.cores = workers, mc.preschedule = FALSE)
successful <- vapply(parts, is.data.frame, logical(1))
if (!all(successful)) stop(paste(unlist(parts[!successful]), collapse = "\n"))
paths <- do.call(rbind, lapply(file.path(out, "cases", tasks$key), readRDS))
stopifnot(nrow(paths) == length(cases) * n * nrow(policy) * 8L,
          !anyDuplicated(paths[c("case", "replicate", "arm", "terminal_minimum", "terminal_adjusted", "screen")]))
paths <- paths[order(paths$case, paths$replicate, paths$arm, paths$terminal_minimum,
                     paths$terminal_adjusted, paths$screen), ]
write.csv(paths, file.path(out, "eligibility_trial_paths.csv"), row.names = FALSE)
