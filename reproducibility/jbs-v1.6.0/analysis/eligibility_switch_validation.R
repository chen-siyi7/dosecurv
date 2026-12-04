sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
material <- "--material" %in% args
calibrated <- "--calibrated" %in% args
adjusted <- "--adjusted" %in% args
stopifnot(material || !(calibrated || adjusted))
args <- args[!args %in% c("--material", "--calibrated", "--adjusted")]
cutoff <- if (calibrated) c(.05, .10) else c(.45, .45)
stopifnot(length(args) %in% 2:4)
analysis <- normalizePath(args[1])
out <- args[2]
workers <- if (length(args) >= 3L) as.integer(args[3]) else 4L
seed_offset <- if (length(args) == 4L) as.integer(args[4]) else 0L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
margin <- 0.001
futures <- 2048L
half <- futures / 2L

old <- subset(read.csv(file.path(analysis, "results", "state_value.csv")), horizon == "one")
resolved <- read.csv(file.path(analysis, "results", "state_value_resolved.csv"))
rank <- aggregate(ranking ~ state + action, old, mean)
top <- aggregate(ranking ~ state, rank, max)
names(top)[2] <- "best_fixed"
screen <- merge(merge(resolved, rank), top)
screen$below_fixed <- screen$ranking < screen$best_fixed - 1e-12
write.csv(screen, file.path(out, "eligibility_switch_screen.csv"), row.names = FALSE)

archive <- subset(old, panel == "archived")
action <- do.call(rbind, lapply(split(archive, paste(archive$state, archive$action)), function(d) {
  stopifnot(nrow(d) == 2L)
  data.frame(state = d$state[1], action = d$action[1], greedy = d$greedy[1],
             upper_gain = max(d$gain), extra = mean(d$extra_vs_greedy),
             precision = all(d$risk_precision))
}))
reversal <- subset(screen, panel == "archived" & below_fixed)
active <- subset(reversal, !null_scenario)
null <- subset(reversal, null_scenario)
stable <- subset(screen, panel == "archived" & !below_fixed)
uncertain <- subset(action, action != greedy & !state %in% resolved$state)
weight <- subset(uncertain, !precision)
close <- subset(uncertain, precision)
negative <- subset(aggregate(upper_gain ~ state, action, max), upper_gain < -margin)
panel <- data.frame(
  stratum = c("large active reversal", "large null reversal", "small reversal",
              "resolved gain with same leader", "unresolved, failed weights",
              "unresolved, weights passed", "all negative nearest margin", "all negative farthest from margin"),
  state = c(active$state[which.max(active$gain)], null$state[which.max(null$gain)],
            reversal$state[which.min(reversal$gain)], stable$state[which.max(stable$gain)],
            weight$state[which.max(weight$extra)], close$state[which.max(close$extra)],
            negative$state[which.max(negative$upper_gain)], negative$state[which.min(negative$upper_gain)])
)
stopifnot(nrow(panel) == 8L, !anyDuplicated(panel$state))
if (material) {
  leaders <- read.csv(file.path(analysis, "results", "state_value_fixed_set.csv"))
  if (calibrated || adjusted) {
    leaders <- subset(read.csv(file.path(analysis, "results", "state_cutoff_leaders.csv")),
                      cutoffs == (if (calibrated) "calibrated" else "original") &
                        score == (if (adjusted) "adjusted" else "ordinary"))
  }
  expected <- if (adjusted) c(4L, 1L) else c(9L, 2L)
  selected <- subset(leaders, fixed_lead > margin & updated_lead > margin)
  panel <- data.frame(stratum = "both archived margins exceeded", state = selected$state)
  stopifnot(nrow(panel) == expected[1L + calibrated], !anyDuplicated(panel$state))
}
write.csv(panel, file.path(out, "eligibility_switch_panel.csv"), row.names = FALSE)
print(panel)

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

if (material) {
  manifest <- readRDS(file.path(analysis, "results", "state_definition.rds"))
  profiles <- readRDS("output_A1/decision_validation/close_definition.rds")$cases
}
generate_history <- function(id) {
  design <- manifest$new_histories[id - length(histories), ]
  law <- profiles[[design$case]]
  counts <- manifest$patterns[[design$pattern]]
  doses <- rep(seq_along(counts), counts)
  seed <- manifest$seeds["history"] +
    match(design$case, names(profiles)) * 10L + match(design$pattern, names(manifest$patterns))
  set.seed(seed)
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
  if (!adjusted) return(joint)
  u <- unpack_samples(draws, J)
  joint * (pnorm(u$mu_T / u$sT) < .20 & pnorm((-1 - u$mu_E) / u$sE) < .30)
}

interval <- function(x, critical) {
  paired <- (x[seq_len(half)] + x[half + seq_len(half)]) / 2
  est <- mean(paired)
  radius <- critical * sd(paired) / sqrt(half)
  c(estimate = est, lower = est - radius, upper = est + radius)
}

validate <- function(id) {
  archived <- id <= length(histories)
  state <- if (archived) histories[[id]] else generate_history(id)
  data <- state$data
  J <- data$J
  counts <- tabulate(data$doses, nbins = J)
  scenario <- if (archived) study$evaluation[[state$case]] else NULL
  util <- if (archived) scenario$util else dosecurv::make_utility(1, 1, 2)
  grid <- if (is.null(scenario$dose_grid)) seq(0, 1, length.out = J) else scenario$dose_grid
  prior <- a3_prior(J, "shared_working", grid)
  set.seed(532000000L + seed_offset + id)
  refs <- lapply(seq_len(4L), function(i) a3_reference_fallback(data, prior, native, model))
  if (!all(vapply(refs, function(r) r$ok, logical(1)))) {
    message("Reference criteria failed at state ", id)
    return(list(result = data.frame(state = id, case = state$case, fit_ok = FALSE)))
  }

  fits <- lapply(refs, function(r) r$importance)
  draws <- do.call(rbind, lapply(refs, function(r) {
    do.call(native$a3_collapsed_eval, c(list(hyper = r$importance$samples), r$args, list(draw = TRUE)))$samples
  }))
  u <- unpack_samples(draws, J)
  scores <- score_draws(draws, J, util)
  risk_t <- pnorm(u$mu_T / u$sT)
  risk_e <- pnorm((-1 - u$mu_E) / u$sE)
  toxic <- risk_t > .20
  inactive <- risk_e > .30
  gross <- risk_t > .35
  eligible <- function(count, pt, pe) pt[1] <= .85 & count >= 3L & pt < cutoff[1] & pe < cutoff[2]
  averaged_risk <- function(key) {
    colMeans(do.call(rbind, lapply(fits, function(fit) fit$risks[[key]])))
  }
  current <- which(eligible(counts, averaged_risk("p_excess"), averaged_risk("p_inactive")))
  means <- colMeans(scores)
  baseline <- if (length(current)) current[which.max(means[current])] else 0L
  allowed <- sort(unique(old$action[old$state == id]))
  stopifnot(all(old$case[old$state == id] == state$case), length(allowed) >= 2L)
  if (archived) stopifnot(identical(allowed, as.integer(which(state$allowed))))
  k <- length(allowed)
  zeros <- matrix(0, futures, 3L)
  index <- rep(sample.int(nrow(draws), half, replace = TRUE), 2L)
  zt <- matrix(rnorm(half * 3L), half)
  ze <- matrix(rnorm(half * 3L), half)
  zt <- rbind(zt, -zt)
  ze <- rbind(ze, -ze)

  future_engine <- a3_trial_backend(prior, native = native, reference_model = model,
                                    particles = 8192L)
  future_state <- environment(future_engine$fit_laplace)$state
  values <- lapply(allowed, function(dose) {
    future_t <- u$mu_T[index, dose] + u$sT[index] * zt
    rho <- u$rho[index]
    future_e <- u$mu_E[index, dose] + u$sE[index] * (rho * zt + sqrt(1 - rho^2) * ze)
    update <- numerics$decision_reweight(
      u$mu_T, u$mu_E, u$sT, u$sE, u$rho, scores, toxic, inactive, gross,
      dose, future_t, future_e, rep(0L, futures), zeros, zeros
    )
    count <- counts
    count[dose] <- count[dose] + 3L
    ess_min <- min(update$ess)
    ess_05 <- unname(quantile(update$ess, .05))
    low_ess <- if (ess_05 < 64) which(update$ess < 64) else which(update$ess < 8)
    failed <- 0L
    for (i in low_ess) {
      aug <- list(Y_T = c(data$Y_T, future_t[i, ]), Y_E = c(data$Y_E, future_e[i, ]),
                  doses = c(data$doses, rep(dose, 3L)), J = J)
      fit <- do.call(future_engine$fit_laplace, aug)
      if (!fit$ok) {
        failed <- failed + 1L
        next
      }
      updated_draws <- d6_posterior_bank(future_state, native, 8192L, "reference_forecast")
      update$utility[i, ] <- colMeans(score_draws(updated_draws, J, util))
      update$toxic[i, ] <- future_state$last$importance$risks$p_excess
      update$inactive[i, ] <- future_state$last$importance$risks$p_inactive
    }
    components <- t(vapply(seq_len(futures), function(i) {
      revised <- which(eligible(count, update$toxic[i, ], update$inactive[i, ]))
      new_scores <- update$utility[i, ]
      anchor <- if (baseline > 0L) new_scores[baseline] else 0
      before <- max(c(0, new_scores[current]))
      retained <- max(c(0, new_scores[intersect(current, revised)]))
      after <- max(c(0, new_scores[revised]))
      c(fixed = before - anchor, updated = after - anchor,
        entry = after - retained, loss = before - retained)
    }, numeric(4)))
    stopifnot(max(abs(components[, "fixed"] + components[, "entry"] -
                       components[, "loss"] - components[, "updated"])) < 1e-12)
    list(components = components, ess_min = ess_min, ess_05 = ess_05,
         refit = length(low_ess), failed_refit = failed)
  })
  good <- vapply(values, function(v) v$failed_refit == 0L, logical(1))
  level <- .05 / (2 * choose(k, 2L) + k)
  critical <- qt(1 - level / 2, df = half - 1L)
  actions <- do.call(rbind, lapply(seq_len(k), function(i) {
    v <- values[[i]]
    data.frame(state = id, action = allowed[i],
               as.list(interval(v$components[, "updated"], critical)),
               fixed = mean(v$components[, "fixed"]), entry = mean(v$components[, "entry"]),
               loss = mean(v$components[, "loss"]), ess_min = v$ess_min, ess_05 = v$ess_05,
               refit = v$refit, failed_refit = v$failed_refit, passes_weights = good[i])
  }))
  contrasts <- do.call(rbind, lapply(c("updated", "fixed"), function(rule) {
    do.call(rbind, lapply(seq_len(k), function(i) {
      do.call(rbind, lapply(setdiff(seq_len(k), i), function(j) {
        delta <- values[[i]]$components - values[[j]]$components
        data.frame(state = id, rule = rule, first = allowed[i], second = allowed[j],
                   as.list(interval(delta[, rule], critical)), entry = mean(delta[, "entry"]),
                   loss_avoided = -mean(delta[, "loss"]), passes_weights = good[i] && good[j])
      }))
    }))
  }))
  best <- allowed[which.max(actions$estimate)]
  best_fixed <- allowed[which.max(actions$fixed)]
  above <- subset(contrasts, rule == "updated" & first == best)
  fixed_margin <- if (material) margin else 0
  below <- subset(contrasts, rule == "fixed" & second == best & passes_weights & lower > fixed_margin)
  witness <- if (nrow(below)) below$first[which.max(below$estimate)] else NA_integer_
  result <- data.frame(
    state = id, case = state$case, fit_ok = TRUE, current = paste(current, collapse = ";"),
    rhat = max(vapply(fits, function(f) f$rhat, numeric(1))),
    bulk_ess = min(vapply(fits, function(f) f$ess, numeric(1))),
    draws = nrow(draws), divergences = sum(vapply(fits, function(f) f$divergences, numeric(1))),
    risk_mcse = max(vapply(fits, function(f) f$mcse, numeric(1))), all_forecasts_pass = all(good), best_updated = best,
    best_fixed = best_fixed, witness = witness,
    confirmed_reversal = all(above$passes_weights & above$lower > margin) && nrow(below) > 0L,
    confirmed_all_negative = all(good & actions$upper < -margin)
  )
  print(result)
  list(result = result, scores = actions, contrasts = contrasts)
}

results <- parallel::mclapply(panel$state, validate, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(!any(vapply(results, inherits, logical(1), "try-error")))
for (key in c("result", "scores", "contrasts")) {
  rows <- lapply(results, function(x) x[[key]])
  if (key == "result") {
    all_names <- unique(unlist(lapply(rows, names)))
    rows <- lapply(rows, function(row) {
      row[setdiff(all_names, names(row))] <- NA
      row[all_names]
    })
  }
  write.csv(do.call(rbind, rows), file.path(out, paste0("eligibility_switch_", key, ".csv")),
            row.names = FALSE)
}
