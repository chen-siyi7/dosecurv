sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 4:5)
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- as.integer(args[3L])
seed_offset <- as.integer(args[4L])
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)
margin <- 0.001
futures <- 2048L
half <- futures / 2L
results_dir <- file.path(analysis, "results")
old <- subset(read.csv(file.path(results_dir, "state_value.csv")), horizon == "one")
archived_value <- read.csv(file.path(results_dir, "state_cutoff_value.csv"))
settings <- expand.grid(score = c("ordinary", "adjusted"), cutoffs = c("original", "calibrated"),
                        stringsAsFactors = FALSE)
cutoff_values <- list(original = c(.45, .45), calibrated = c(.05, .10))
ids <- sort(unique(old$state))
stopifnot(length(ids) == 147L)
if (length(args) == 5L) ids <- as.integer(strsplit(args[5L], ",")[[1L]])

source("inst/research/diagnostic_methods.R")
d6_sources_load()
source("inst/research/diagnostic_runtime.R")
d6_prepare_runtime()
native <- a3_collapsed_native()
utility_native <- d6_native()
numerics <- new.env(parent = globalenv())
jbs_source_cpp(file.path(analysis, "decision_numerics.cpp"), env = numerics)
model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(model)
histories <- readRDS("output_A1/decision_validation/definition.rds")$states
study <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
manifest <- readRDS(file.path(results_dir, "state_definition.rds"))
profiles <- readRDS("output_A1/decision_validation/close_definition.rds")$cases

generate_history <- function(id) {
  design <- manifest$new_histories[id - length(histories), ]
  law <- profiles[[design$case]]
  counts <- manifest$patterns[[design$pattern]]
  doses <- rep(seq_along(counts), counts)
  set.seed(manifest$seeds["history"] + match(design$case, names(profiles)) * 10L +
             match(design$pattern, names(manifest$patterns)))
  zt <- rnorm(length(doses))
  ze <- rnorm(length(doses))
  rho <- manifest$correlation[[design$dependence]][doses]
  list(case = paste(design$case, design$pattern, design$dependence, sep = "_"),
       data = list(Y_T = law$mt[doses] + .6 * zt,
                   Y_E = law$me[doses] + .6 * (rho * zt + sqrt(1 - rho^2) * ze),
                   doses = doses, J = length(counts)))
}
score_draws <- function(draws, J, util) {
  joint <- d6_eval(draws, J, util, utility_native, 24L)$joint
  u <- unpack_samples(draws, J)
  list(ordinary = joint,
       adjusted = joint * (pnorm(u$mu_T / u$sT) < .20 & pnorm((-1 - u$mu_E) / u$sE) < .30))
}
interval <- function(x, critical) {
  paired <- (x[seq_len(half)] + x[half + seq_len(half)]) / 2
  est <- mean(paired)
  radius <- critical * sd(paired) / sqrt(half)
  c(estimate = est, lower = est - radius, upper = est + radius)
}

process <- function(id) {
  path <- file.path(out, "cases", sprintf("%03d.rds", id))
  if (file.exists(path)) return(readRDS(path))
  main <- id <= length(histories)
  state <- if (main) histories[[id]] else generate_history(id)
  data <- state$data
  J <- data$J
  counts <- tabulate(data$doses, nbins = J)
  scenario <- if (main) study$evaluation[[state$case]] else NULL
  util <- if (main) scenario$util else dosecurv::make_utility(1, 1, 2)
  grid <- if (is.null(scenario$dose_grid)) seq(0, 1, length.out = J) else scenario$dose_grid
  prior <- a3_prior(J, "shared_working", grid)
  acceptable <- if (main) {
    study$truth[[state$case]]$tox < .20 & study$truth[[state$case]]$inactivity < .30
  } else {
    law <- profiles[[manifest$new_histories[id - length(histories), "case"]]]
    pnorm(law$mt / .6) < .20 & pnorm((-1 - law$me) / .6) < .30
  }
  set.seed(532000000L + seed_offset + id)
  refs <- lapply(seq_len(4L), function(i) a3_reference_fallback(data, prior, native, model))
  if (!all(vapply(refs, function(r) r$ok, logical(1)))) {
    value <- list(result = cbind(settings, state = id, case = state$case, fit_ok = FALSE), gain = NULL)
    saveRDS(value, path)
    return(value)
  }
  fits <- lapply(refs, function(r) r$importance)
  draws <- do.call(rbind, lapply(refs, function(r) {
    do.call(native$a3_collapsed_eval, c(list(hyper = r$importance$samples), r$args, list(draw = TRUE)))$samples
  }))
  u <- unpack_samples(draws, J)
  scores <- score_draws(draws, J, util)
  toxic <- pnorm(u$mu_T / u$sT) > .20
  inactive <- pnorm((-1 - u$mu_E) / u$sE) > .30
  gross <- pnorm(u$mu_T / u$sT) > .35
  averaged_risk <- function(key) colMeans(do.call(rbind, lapply(fits, function(fit) fit$risks[[key]])))
  p_toxic <- averaged_risk("p_excess")
  p_inactive <- averaged_risk("p_inactive")
  allowed <- sort(unique(old$action[old$state == id]))
  stopifnot(all(old$case[old$state == id] == state$case), length(allowed) >= 2L)
  if (main) stopifnot(identical(allowed, as.integer(which(state$allowed))))
  k <- length(allowed)
  zeros <- matrix(0, futures, 3L)
  index <- rep(sample.int(nrow(draws), half, replace = TRUE), 2L)
  zt <- matrix(rnorm(half * 3L), half)
  ze <- matrix(rnorm(half * 3L), half)
  zt <- rbind(zt, -zt)
  ze <- rbind(ze, -ze)

  future_engine <- a3_trial_backend(prior, native = native, reference_model = model, particles = 8192L)
  future_state <- environment(future_engine$fit_laplace)$state
  forecasts <- lapply(allowed, function(dose) {
    future_t <- u$mu_T[index, dose] + u$sT[index] * zt
    rho <- u$rho[index]
    future_e <- u$mu_E[index, dose] + u$sE[index] * (rho * zt + sqrt(1 - rho^2) * ze)
    update <- lapply(scores, function(v) numerics$decision_reweight(
      u$mu_T, u$mu_E, u$sT, u$sE, u$rho, v, toxic, inactive, gross,
      dose, future_t, future_e, rep(0L, futures), zeros, zeros))
    ess <- update$ordinary$ess
    ess_05 <- unname(quantile(ess, .05))
    low_ess <- if (ess_05 < 64) which(ess < 64) else which(ess < 8)
    value <- list(utility = lapply(update, `[[`, "utility"), toxic = update$ordinary$toxic,
                  inactive = update$ordinary$inactive, refit = length(low_ess), failed = 0L)
    for (i in low_ess) {
      aug <- list(Y_T = c(data$Y_T, future_t[i, ]), Y_E = c(data$Y_E, future_e[i, ]),
                  doses = c(data$doses, rep(dose, 3L)), J = J)
      fit <- do.call(future_engine$fit_laplace, aug)
      if (!fit$ok) {
        value$failed <- value$failed + 1L
        next
      }
      updated <- score_draws(d6_posterior_bank(future_state, native, 8192L, "reference_forecast"), J, util)
      for (s in names(updated)) value$utility[[s]][i, ] <- colMeans(updated[[s]])
      value$toxic[i, ] <- future_state$last$importance$risks$p_excess
      value$inactive[i, ] <- future_state$last$importance$risks$p_inactive
    }
    value
  })
  good <- vapply(forecasts, function(v) v$failed == 0L, logical(1))
  refits <- sum(vapply(forecasts, `[[`, integer(1), "refit"))
  critical <- qt(1 - (.05 / (2 * choose(k, 2L) + k)) / 2, df = half - 1L)
  greedy_critical <- qt(1 - .05 / (2 * (k - 1L)), df = half - 1L)

  parts <- lapply(seq_len(nrow(settings)), function(s) {
    sc <- settings$score[s]
    cut <- cutoff_values[[settings$cutoffs[s]]]
    eligible <- function(count, pt, pe) pt[1] <= .85 & count >= 3L & pt < cut[1] & pe < cut[2]
    current <- which(eligible(counts, p_toxic, p_inactive))
    means <- colMeans(scores[[sc]])
    baseline <- if (length(current)) current[which.max(means[current])] else 0L
    values <- lapply(seq_len(k), function(j) {
      f <- forecasts[[j]]
      count <- counts
      count[allowed[j]] <- count[allowed[j]] + 3L
      t(vapply(seq_len(futures), function(i) {
        revised <- which(eligible(count, f$toxic[i, ], f$inactive[i, ]))
        new_scores <- f$utility[[sc]][i, ]
        anchor <- if (baseline > 0L) new_scores[baseline] else 0
        before <- max(c(0, new_scores[current]))
        retained <- max(c(0, new_scores[intersect(current, revised)]))
        after <- max(c(0, new_scores[revised]))
        c(fixed = before - anchor, updated = after - anchor, entry = after - retained,
          loss = before - retained)
      }, numeric(4)))
    })
    m <- do.call(rbind, lapply(values, colMeans))
    stopifnot(max(abs(m[, "fixed"] + m[, "entry"] - m[, "loss"] - m[, "updated"])) < 1e-12)
    reference <- unique(archived_value$greedy[archived_value$state == id & archived_value$score == sc &
                                                archived_value$cutoffs == settings$cutoffs[s]])
    stopifnot(length(reference) == 1L)
    ref <- match(reference, allowed)
    lost <- values[[ref]][, "loss"]
    positive <- which(lost > 0)
    withdrawn <- vapply(positive, function(i)
      current[which.max(forecasts[[ref]]$utility[[sc]][i, current])], integer(1))
    stopifnot(!length(positive) || all(withdrawn > 0L))
    gain <- do.call(rbind, lapply(seq_len(k), function(j) {
      own <- interval(values[[j]][, "updated"], critical)
      versus <- interval(values[[j]][, "updated"] - values[[ref]][, "updated"], greedy_critical)
      data.frame(settings[s, ], state = id, case = state$case, action = allowed[j], greedy = reference,
                 eligible_now = length(current), ranking = m[j, "fixed"], added = m[j, "entry"],
                 removed = m[j, "loss"], gain = own[["estimate"]], gain_lower = own[["lower"]],
                 gain_upper = own[["upper"]], extra_vs_greedy = versus[["estimate"]],
                 lower = versus[["lower"]], upper = versus[["upper"]], passes = good[j] && good[ref])
    }))
    pairwise <- function(rule, a, b) interval(values[[a]][, rule] - values[[b]][, rule], critical)
    best <- which.max(m[, "updated"])
    fixed_best <- which.max(m[, "fixed"])
    others <- setdiff(seq_len(k), best)
    above <- t(vapply(others, function(j) pairwise("updated", best, j), numeric(3)))
    below <- t(vapply(others, function(j) pairwise("fixed", j, best), numeric(3)))
    usable <- good[best] & good[others]
    result <- data.frame(
      settings[s, ], state = id, case = state$case, fit_ok = TRUE, current = paste(current, collapse = ";"),
      rhat = max(vapply(fits, function(f) f$rhat, numeric(1))),
      bulk_ess = min(vapply(fits, function(f) f$ess, numeric(1))),
      divergences = sum(vapply(fits, function(f) f$divergences, numeric(1))),
      risk_mcse = max(vapply(fits, function(f) f$mcse, numeric(1))), refits = refits,
      all_forecasts_pass = all(good), best_updated = allowed[best], best_fixed = allowed[fixed_best],
      confirmed_reversal = all(usable & above[, "lower"] > margin) &&
        any(usable & below[, "lower"] > margin),
      fixed_lead = NA_real_, fixed_lower = NA_real_, fixed_upper = NA_real_, updated_lead = NA_real_,
      updated_lower = NA_real_, updated_upper = NA_real_, entry = NA_real_, loss_avoided = NA_real_,
      greedy_loss_forecasts = length(positive), greedy_loss_not_leader = sum(withdrawn != baseline),
      greedy_loss_total = sum(lost), greedy_loss_acceptable = sum(lost[positive][acceptable[withdrawn]]),
      greedy_loss_global_stop = sum(lost[forecasts[[ref]]$toxic[, 1L] > .85]))
    if (best != fixed_best) {
      j <- match(fixed_best, others)
      result[c("fixed_lead", "fixed_lower", "fixed_upper")] <- below[j, ]
      result[c("updated_lead", "updated_lower", "updated_upper")] <- above[j, ]
      result$entry <- m[best, "entry"] - m[fixed_best, "entry"]
      result$loss_avoided <- m[fixed_best, "loss"] - m[best, "loss"]
    }
    list(result = result, gain = gain)
  })
  value <- list(result = do.call(rbind, lapply(parts, `[[`, "result")),
                gain = do.call(rbind, lapply(parts, `[[`, "gain")))
  saveRDS(value, path)
  value
}

parts <- parallel::mclapply(ids, process, mc.cores = workers, mc.preschedule = FALSE)
failed <- vapply(parts, inherits, logical(1), "try-error")
if (any(failed)) stop(paste(ids[failed], unlist(parts[failed]), collapse = "\n"))
bind <- function(key) {
  rows <- Filter(Negate(is.null), lapply(parts, `[[`, key))
  columns <- unique(unlist(lapply(rows, names)))
  x <- do.call(rbind, lapply(rows, function(r) {
    r[setdiff(columns, names(r))] <- NA
    r[columns]
  }))
  rownames(x) <- NULL
  x
}
result <- bind("result")
gain <- bind("gain")

run <- c("0" = "refit", "10000" = "replication")[as.character(seed_offset)]
if (!is.na(run)) {
  stems <- c(original_ordinary = "eligibility_material", original_adjusted = "eligibility_adjusted",
             calibrated_ordinary = "eligibility_calibrated",
             calibrated_adjusted = "eligibility_adjusted_calibrated")
  checked <- 0L
  for (key in names(stems)) {
    dir <- file.path(results_dir, paste(stems[[key]], run, sep = "_"))
    a <- read.csv(file.path(dir, "eligibility_switch_scores.csv"))
    r <- read.csv(file.path(dir, "eligibility_switch_result.csv"))
    b <- merge(a, gain[paste(gain$cutoffs, gain$score, sep = "_") == key, ], by = c("state", "action"))
    d <- merge(r, result[paste(result$cutoffs, result$score, sep = "_") == key, ], by = "state",
               suffixes = c(".old", ""))
    stopifnot(nrow(b) == sum(a$state %in% ids), nrow(d) == sum(r$state %in% ids),
              all(abs(b$estimate - b$gain) < 1e-12), all(abs(b$fixed - b$ranking) < 1e-12),
              all(abs(b$entry - b$added) < 1e-12), all(abs(b$loss - b$removed) < 1e-12),
              all(abs(b$lower.x - b$gain_lower) < 1e-12),
              all(d$confirmed_reversal == d$confirmed_reversal.old),
              all(d$best_updated == d$best_updated.old), all(d$best_fixed == d$best_fixed.old))
    checked <- checked + nrow(d)
  }
  message("Reproduced ", checked, " earlier refits.")
}
write.csv(gain, file.path(out, "refit_all_gain.csv"), row.names = FALSE)
write.csv(result, file.path(out, "refit_all_result.csv"), row.names = FALSE)
