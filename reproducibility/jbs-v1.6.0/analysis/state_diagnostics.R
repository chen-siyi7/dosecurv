sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
loss_audit <- "--loss-audit" %in% args
args <- args[args != "--loss-audit"]
stopifnot(length(args) >= 2L)
analysis <- args[1]
out <- args[2]
workers <- if (length(args) > 2L) as.integer(args[3]) else 6L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "state_cases"), showWarnings = FALSE)
source("inst/research/diagnostic_methods.R")
d6_sources_load()
source("inst/research/diagnostic_runtime.R")
d6_prepare_runtime()
native <- a3_collapsed_native()
base_native <- d6_native()
new <- new.env(parent = globalenv())
cache <- file.path(tempdir(), "decision-numerics")
jbs_source_cpp(file.path(analysis, "decision_numerics.cpp"), env = new, cacheDir = cache)
reference_model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(reference_model)
quadratures <- lapply(c(32L, 64L, 128L, 160L), a1_normal_quadrature)
names(quadratures) <- c("32", "64", "128", "160")

archived <- readRDS("output_A1/decision_validation/definition.rds")$states
trial <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
close <- readRDS("output_A1/decision_validation/close_definition.rds")
logs <- read.csv("output_A1/decision_validation/actual_trigger_inputs.csv")
correlations <- list(constant = rep(.15, 5), increasing = c(-.5, -.25, 0, .4, .6),
                     crossing = c(.65, -.50, .35, -.45, .10))
patterns <- close$patterns[c("sparse12", "oracle_safe30")]
ids <- expand.grid(case = names(close$cases), pattern = names(patterns),
                   dependence = names(correlations), stringsAsFactors = FALSE)
definition <- list(archived = archived, new_histories = ids, patterns = patterns,
                   correlation = correlations, association_draws = 512L,
                   association_degrees = c(0L, 1L, 4L), bank_size = 8192L,
                   futures = 256L, banks = 2L, decision_margin = .001,
                   toxicity_limit = .2, inactivity_limit = .3, next_patient_weight = 54,
                   seeds = c(history = 428000000L, fit = 429000000L, future = 430000000L))
saveRDS(definition, file.path(out, "state_definition.rds"))

choose <- function(values, allowed) {
  if (any(allowed)) which.max(ifelse(allowed, values, -Inf)) else 0L
}

allocation_set <- function(counts, pt, pe, pg) {
  risks <- list(p_tox_excess = pt, p_inactive_excess = pe, p_gross_35 = pg)
  if (pt[1] > .85) return(rep(FALSE, length(counts)))
  ordinary <- dosecurv:::.posterior_gate(risks, counts, counts, .45, .20, 3L)
  gate <- a5_tight_gate(risks, ordinary, counts, .20, "frontier", 3L,
                        .45, .15, .50, .90, .65, 9L, .70, .50, .60)
  gate$admissible & seq_along(counts) <= max(which(counts > 0L)) + 1L
}

recommendation_set <- function(counts, pt, pe) {
  pt[1] <= .85 & counts >= 3L & pt < .45 & pe < .45
}

sample_bank <- function(post, number, seed) {
  set.seed(seed)
  importance <- post$importance
  ind <- sample.int(nrow(importance$samples), number, replace = TRUE, prob = importance$weights)
  do.call(native$a3_collapsed_eval,
          c(list(hyper = importance$samples[ind, , drop = FALSE]), post$fit$args, list(draw = TRUE)))$samples
}

row_winner <- function(values) max.col(values, ties.method = "first")
winner_probability <- function(winner, k) tabulate(winner, nbins = k) / length(winner)
decidable <- function(scores, radius, winner) {
  values <- scores + radius
  j <- cbind(seq_len(nrow(scores)), winner)
  values[j] <- -Inf
  (scores - radius)[j] > apply(values, 1L, max)
}

association_check <- function(x, case, panel, post, allowed, counts, seed) {
  bank <- sample_bank(post, definition$association_draws, seed)
  u <- unpack_samples(bank, length(allowed))
  mt <- u$mu_T[, allowed, drop = FALSE]
  me <- u$mu_E[, allowed, drop = FALSE]
  j <- ncol(mt)
  xdot <- seq(-1, 1, length.out = length(allowed))[allowed]
  coeffs <- list(pooled = rep(0, j), increasing = 1.15 * xdot, decreasing = -1.15 * xdot)
  stopifnot(j >= 2L)

  evaluate <- function(q, r, beta, lambda, subset = seq_len(nrow(mt)), reference = TRUE) {
    gh <- quadratures[[as.character(q)]]
    new$decision_spectrum(mt[subset, , drop = FALSE], me[subset, , drop = FALSE],
                          u$sT[subset], u$sE[subset], r[subset, , drop = FALSE],
                          gh$nodes, gh$weights, 1, beta, lambda, reference)
  }
  result <- list()
  for (pattern in names(coeffs)) for (profile in c("primary", "curved")) {
    beta <- if (profile == "primary") 1 else 2
    lambda <- if (profile == "primary") 2 else 3
    r <- tanh(atanh(u$rho) + matrix(rep(coeffs[[pattern]], each = nrow(mt)), nrow(mt)))
    strongest <- order(apply(abs(r), 1L, max), decreasing = TRUE)[1:8]
    rank_errors <- bound_errors <- 0L
    levels <- c(32L, 64L, 128L, 160L)
    for (level in seq_len(length(levels) - 1L)) {
      q <- levels[level]
      calc <- evaluate(q, r, beta, lambda)
      w4 <- row_winner(calc$fourth)
      wj <- row_winner(calc$reference)
      ok <- decidable(calc$fourth, calc$r4, w4)
      bad <- abs(calc$reference - calc$fourth) > calc$r4
      rankings <- t(apply(calc$reference, 1L, sort, decreasing = TRUE))
      smallgap <- order(rankings[, 1] - rankings[, 2])[1:8]
      verify <- sort(unique(c(strongest, smallgap, seq(1, nrow(mt), by = 64),
                              which(ok & wj != w4), which(rowSums(bad) > 0))))
      hi_ref <- evaluate(levels[level + 1L], r, beta, lambda, verify)
      verified_error <- max(abs(hi_ref$reference - calc$reference[verify, , drop = FALSE]))
      if (verified_error <= 1e-8 && !any(bad) && !any(ok & wj != w4)) break
      rank_errors <- rank_errors + sum(ok & wj != w4)
      bound_errors <- bound_errors + sum(bad)
    }
    stopifnot(verified_error <= 1e-8, !any(bad))

    screen <- evaluate(q, r, beta, lambda, reference = FALSE)
    w0 <- row_winner(screen$independent)
    reconstructed <- row_winner(screen$fourth)
    resolved <- decidable(screen$fourth, screen$r4, reconstructed)
    unresolved <- which(!resolved)
    if (length(unresolved)) {
      fallback <- evaluate(q, r, beta, lambda, unresolved)
      reconstructed[unresolved] <- row_winner(fallback$reference)
    }
    stopifnot(identical(ok, resolved))
    p0 <- winner_probability(w0, j)
    pj <- winner_probability(wj, j)
    tv <- sum(abs(p0 - pj)) / 2
    switched <- mean(w0 != wj)
    upper <- mean(!ok | w4 != w0)
    lower <- mean(ok & w4 != w0)
    stopifnot(tv <= switched + 1e-12, identical(as.integer(reconstructed), as.integer(wj)))
    stopifnot(switched >= lower - 1e-12, switched <= upper + 1e-12)
    result[[length(result) + 1L]] <- data.frame(
      state = x, case = case, panel = panel, dependence = pattern, utility = profile,
      eligible = j, has_untried = any(counts[allowed] == 0L),
      draws = nrow(mt), quadrature = q, check_error = verified_error,
      mean_flag = which.max(colMeans(calc$independent)) != which.max(colMeans(calc$first)),
      mean_winner_switch = which.max(colMeans(calc$independent)) != which.max(colMeans(calc$reference)),
      tv = tv, draw_switch = switched, lower_switch = lower, upper_switch = upper,
      direct_calls = sum(!ok), degree0 = mean(decidable(calc$independent, calc$r0, w0)),
      degree1 = mean(decidable(calc$first, calc$r1, row_winner(calc$first))),
      degree4 = mean(ok), preliminary_bound_violations = bound_errors,
      preliminary_rank_disagreements = rank_errors, score_bound_violations = sum(bad),
      max_fourth_error = max(abs(calc$reference - calc$fourth))
    )
  }
  do.call(rbind, result)
}

future_draws <- function(futures, bank_size, seed) {
  set.seed(seed)
  half <- futures / 2L
  paired <- function() {
    z <- matrix(rnorm(half * 3L), half)
    rbind(z, -z)
  }
  list(draw = rep(sample.int(bank_size, half, replace = TRUE), 2L),
       zt1 = paired(), ze1 = paired(), zt2 = paired(), ze2 = paired())
}

future_observations <- function(u, bank_index, doses, zt, ze) {
  e <- u$rho[bank_index]
  idx <- cbind(bank_index, pmax(doses, 1L))
  list(T = u$mu_T[idx] + u$sT[bank_index] * zt,
       E = u$mu_E[idx] + u$sE[bank_index] * (e * zt + sqrt(1 - e^2) * ze))
}

decomposition <- function(upd, counts, old, baseline, stop = FALSE, track_withdrawal = FALSE) {
  futures <- nrow(upd$utility)
  stop <- rep_len(stop, futures)
  select <- logical(length(counts[1, ]))
  components <- matrix(0, futures, 5L)
  if (track_withdrawal) withdrawn <- integer(futures)
  colnames(components) <- c("ranking", "added_eligibility", "removed_eligibility", "gain", "raw_value")
  for (i in seq_len(futures)) {
    s <- upd$utility[i, ]
    if (!stop[i]) {
      select <- recommendation_set(counts[i, ], upd$toxic[i, ], upd$inactive[i, ])
    } else {
      select[] <- FALSE
    }
    staying <- max(c(0, s[old & select]))
    previous <- max(c(0, s[old]))
    current <- max(c(0, s[select]))
    baseline_new <- if (baseline == 0L) 0 else s[baseline]
    rank <- previous - baseline_new
    addition <- current - staying
    removal <- previous - staying
    components[i, ] <- c(rank, addition, removal, current - baseline_new, current)
    if (track_withdrawal && removal > 0) {
      lost <- which(old & !select)
      withdrawn[i] <- lost[which.max(s[lost])]
    }
  }
  stopifnot(max(abs(components[, "ranking"] + components[, "added_eligibility"] -
                      components[, "removed_eligibility"] - components[, "gain"])) < 1e-12)
  stopifnot(min(components[, 1:3]) > -1e-12)
  if (track_withdrawal) attr(components, "withdrawn") <- withdrawn
  components
}

value_check <- function(x, case, panel, bank_id, post, allowed, counts, util, greedy, old, seed, acceptable = NULL) {
  samples <- sample_bank(post, definition$bank_size, seed)
  u <- unpack_samples(samples, length(counts))
  J <- length(counts)
  util_draws <- d6_eval(samples, J, util, base_native, quadrature = 20L)$joint
  qall <- pnorm(u$mu_T / u$sT)
  rall <- pnorm((-1 - u$mu_E) / u$sE)
  taxable <- qall > .20
  inactive <- rall > .30
  gross <- qall > .35
  F <- definition$futures
  means <- colMeans(util_draws)
  generated <- future_draws(F, nrow(samples), seed + 25L)
  zero <- matrix(0, F, 3L)
  update <- function(d, f1, next_dose, f2) {
    new$decision_reweight(u$mu_T, u$mu_E, u$sT, u$sE, u$rho, util_draws,
                          taxable, inactive, gross, d, f1$T, f1$E, next_dose, f2$T, f2$E)
  }
  if (!is.null(acceptable)) {
    d <- greedy$allocation
    f1 <- future_observations(u, generated$draw, d, generated$zt1, generated$ze1)
    first <- update(d, f1, rep(0L, F), list(T = zero, E = zero))
    inspected <- counts
    inspected[d] <- inspected[d] + 3L
    v <- decomposition(first, matrix(rep(inspected, each = F), F), old, greedy$terminal,
                       track_withdrawal = TRUE)
    withdrawn <- attr(v, "withdrawn")
    loss <- v[, "removed_eligibility"]
    is_acceptable <- c(FALSE, acceptable)[withdrawn + 1L]
    original <- subset(original_values, state == x & bank == bank_id & action == d)
    stopifnot(nrow(original) == 1L, greedy$terminal == original$current_terminal,
              abs(mean(loss) - original$removed) < 1e-9,
              abs(mean(v[, "gain"]) - original$gain) < 1e-9)
    return(data.frame(state = x, case = case, bank = bank_id, forecasts = F,
                      positive_loss = sum(loss > 0),
                      lost_acceptable = sum(is_acceptable),
                      lost_current_leader = sum(withdrawn > 0L & withdrawn == greedy$terminal),
                      loss_total = sum(loss), loss_acceptable = sum(loss * is_acceptable),
                      loss_from_global_stop = sum(loss * (first$toxic[, 1L] > .85))))
  }
  after_one <- lapply(which(allowed), function(d) {
    f1 <- future_observations(u, generated$draw, d, generated$zt1, generated$ze1)
    first <- update(d, f1, rep(0L, F), list(T = zero, E = zero))
    observed <- counts
    observed[d] <- observed[d] + 3L
    next_dose <- integer(F)
    if (sum(counts) <= 48L) {
      next_dose <- vapply(seq_len(F), function(i) {
        ok <- allocation_set(observed, first$toxic[i, ], first$inactive[i, ], first$gross[i, ])
        choose(first$utility[i, ], ok)
      }, integer(1))
    }
    m1 <- matrix(rep(observed, each = F), F)
    dest <- list(first = first, next_dose = next_dose,
                 one = decomposition(first, m1, old, greedy$terminal),
                 first_utility = rep(3 * means[d], F))
    if (sum(counts) <= 48L) {
      f2 <- future_observations(u, generated$draw, next_dose, generated$zt2, generated$ze2)
      second <- update(d, f1, next_dose, f2)
      m2 <- m1
      continuing <- which(next_dose > 0L)
      idx <- cbind(continuing, next_dose[continuing])
      m2[idx] <- m2[idx] + 3L
      dest$second <- second
      dest$two <- decomposition(second, m2, old, greedy$terminal, next_dose == 0L)
      dest$first_second_utility <- dest$first_utility
      dest$first_second_utility[continuing] <- dest$first_utility[continuing] + 3 * first$utility[idx]
    }
    dest
  })
  dseq <- which(allowed)
  g <- match(greedy$allocation, dseq)
  k <- length(dseq)
  crit <- qt(1 - .05 / (2 * (k - 1L)), (F / 2L) - 1L)
  antithetic <- function(a) (a[seq_len(F / 2L)] + a[F / 2L + seq_len(F / 2L)]) / 2
  se <- function(a) sd(antithetic(a)) / sqrt(F / 2L)
  good <- function(ess) min(ess) >= 8 && quantile(ess, .05, names = FALSE) >= 64
  out <- list()
  for (horizon in if (sum(counts) <= 48L) c("one", "two") else "one") {
    amt <- lapply(after_one, function(a) a[[horizon]])
    risk <- vapply(after_one, function(a) good(a$first$ess) &&
                    (horizon == "one" || good(a$second$ess)), logical(1))
    next_utility <- lapply(after_one, function(a) {
      if (horizon == "one") a$first_utility else a$first_second_utility
    })
    for (j in seq_along(dseq)) {
      v <- amt[[j]]
      diff <- v[, "gain"] - amt[[g]][, "gain"]
      benefit <- mean(diff)
      mcse <- se(diff)
      value_net <- diff + (next_utility[[j]] - next_utility[[g]]) / definition$next_patient_weight
      net <- mean(value_net)
      net_se <- se(value_net)
      out[[length(out) + 1L]] <- data.frame(
        state = x, case = case, panel = panel, n = sum(counts), bank = bank_id, horizon = horizon,
        action = dseq[j], greedy = dseq[g], current_terminal = greedy$terminal,
        risk_precision = risk[j] && risk[g], one_or_two_continued = if (horizon == "one") 1 else mean(after_one[[j]]$next_dose > 0L),
        ranking = mean(v[, "ranking"]), added = mean(v[, "added_eligibility"]),
        removed = mean(v[, "removed_eligibility"]), gain = mean(v[, "gain"]),
        empirical_martingale_error = mean(v[, "raw_value"] - v[, "gain"]) -
                                     if (greedy$terminal == 0L) 0 else means[greedy$terminal],
        extra_vs_greedy = benefit, lower = benefit - crit * mcse, upper = benefit + crit * mcse,
        net_vs_greedy = net, net_lower = net - crit * net_se, net_upper = net + crit * net_se,
        interim_utility_vs_greedy = mean(next_utility[[j]]) - mean(next_utility[[g]])
      )
    }
  }
  do.call(rbind, out)
}

new_state <- function(i) {
  d <- ids[i, ]
  law <- close$cases[[d$case]]
  counts <- patterns[[d$pattern]]
  doses <- rep(seq_along(counts), counts)
  set.seed(definition$seeds["history"] + match(d$case, names(close$cases)) * 10L +
             match(d$pattern, names(patterns)))
  zt <- rnorm(length(doses))
  ze <- rnorm(length(doses))
  rho <- correlations[[d$dependence]][doses]
  list(case = paste(d$case, d$pattern, d$dependence, sep = "_"),
       data = list(Y_T = law$mt[doses] + .6 * zt,
                   Y_E = law$me[doses] + .6 * (rho * zt + sqrt(1 - rho^2) * ze),
                   doses = doses, J = length(counts)))
}

process <- function(id) {
  path <- file.path(out, "state_cases",
                    sprintf(if (loss_audit) "loss_%03d.rds" else "state_%03d.rds", id))
  if (file.exists(path)) return(readRDS(path))
  main <- id <= length(archived)
  state <- if (main) archived[[id]] else new_state(id - length(archived))
  panel <- if (main) "archived" else "new"
  counts <- tabulate(state$data$doses, nbins = state$data$J)
  trial_case <- if (main) trial$evaluation[[state$case]] else NULL
  grid <- if (is.null(trial_case$dose_grid)) seq(0, 1, length.out = length(counts)) else trial_case$dose_grid
  engine <- a3_trial_backend(a3_prior(length(counts), "shared_working", grid),
                             native = native, reference_model = reference_model, particles = 8192L)
  set.seed(definition$seeds["fit"] + id)
  fit <- do.call(engine$fit_laplace, state$data)
  if (!fit$ok) fit <- do.call(engine$fit_laplace, state$data)
  report <- data.frame(state = id, case = state$case, panel = panel, n = sum(counts),
                       fit_success = fit$ok, actions = NA_integer_, terminal_options = NA_integer_,
                       trigger = NA, fit_method = NA_character_)
  if (!fit$ok) {
    result <- list(summary = report, association = NULL, value = NULL)
  } else {
    post <- environment(engine$fit_laplace)$state$last
    risks <- post$importance$risks
    old <- recommendation_set(counts, risks$p_excess, risks$p_inactive)
    allowed <- if (main) state$allowed else
      allocation_set(counts, risks$p_excess, risks$p_inactive, risks$p_gross)
    report$actions <- sum(allowed)
    report$terminal_options <- sum(old)
    report$fit_method <- post$importance$method
    association <- value <- NULL
    if (sum(allowed) >= 2L) {
      util <- if (main) trial_case$util else dosecurv::make_utility(1, 1, 2)
      seed <- definition$seeds["future"] + 100L * id
      if (!loss_audit) association <- association_check(id, state$case, panel, post, allowed, counts, seed)
      draw <- sample_bank(post, definition$bank_size, seed + 1L)
      diagnostics <- d6_diagnostics(draw, length(counts), util, base_native)
      pb <- winner_probability(row_winner(diagnostics$values$joint[, allowed, drop = FALSE]), sum(allowed))
      ranked <- list(allocation = choose(diagnostics$mean_joint, allowed),
                     terminal = choose(diagnostics$mean_joint, old))
      report$trigger <- if (main) logs$actual_trigger[match(id, logs$state)] else
        any(diagnostics$taylor[which(allowed)[pb >= .10]] <= -.005)
      acceptable <- NULL
      if (loss_audit) {
        if (main) {
          population <- trial$truth[[state$case]]
          acceptable <- population$tox < .20 & population$inactivity < .30
        } else {
          law <- close$cases[[ids[id - length(archived), "case"]]]
          acceptable <- pnorm(law$mt / .6) < .20 & pnorm((-1 - law$me) / .6) < .30
        }
      }
      value <- do.call(rbind, lapply(seq_len(definition$banks), function(i) {
        value_check(id, state$case, panel, i, post, allowed, counts, util, ranked, old, seed + 2L * i,
                    acceptable = acceptable)
      }))
    }
    result <- list(summary = report, association = association, value = value)
  }
  saveRDS(result, path)
  message("State ", id, " ", panel, ", allowed = ", report$actions)
  result
}

jobs <- seq_len(length(archived) + nrow(ids))
if (loss_audit) {
  original_values <- subset(read.csv(file.path(analysis, "results", "state_value.csv")),
                            horizon == "one" & action == greedy)
  archived_gain <- aggregate(gain ~ state, original_values, max)
  jobs <- archived_gain$state[archived_gain$gain < -.001]
  stopifnot(length(jobs) == 52L)
} else if (Sys.getenv("DOSECURV_PREFLIGHT") == "1") {
  jobs <- c(1L, length(archived) + 1L)
}
results <- parallel::mclapply(jobs, process, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(all(vapply(results, is.list, logical(1))))
if (loss_audit) {
  loss <- do.call(rbind, lapply(results, function(x) x$value))
  stopifnot(nrow(loss) == length(jobs) * definition$banks)
  write.csv(loss, file.path(out, "state_loss_attribution.csv"), row.names = FALSE)
} else for (key in c("summary", "association", "value")) {
  result <- do.call(rbind, lapply(results, "[[", key))
  write.csv(result, file.path(out, paste0("state_", key, ".csv")), row.names = FALSE)
}
