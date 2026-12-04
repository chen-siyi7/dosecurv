sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:5, length(args) < 5L || args[5L] == "smoke")
analysis <- normalizePath(args[1L])
trials <- normalizePath(args[2L])
out <- args[3L]
workers <- if (length(args) >= 4L) as.integer(args[4L]) else 8L
stopifnot(workers >= 1L)
sample_size <- if (length(args) == 5L) 1L else 8L
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)
source(file.path(analysis, "eligibility_followup_scores.R"))

plan <- readRDS(file.path(trials, "eligibility_followup_definition.rds"))
decisions <- read.csv(file.path(trials, "eligibility_followup_decisions.csv.gz"))
histories <- readRDS(file.path(trials, "eligibility_followup_histories.rds"))
decisions <- subset(decisions, planning_screen == "calibrated")
cutoff <- plan$cutoffs["calibrated", ]
margin <- plan$margin
toxicity_stop <- plan$settings$pi_T_stop
futures <- 2048L
half <- futures %/% 2L
seeds <- c(sample = 363400000L, fits = 363300000L)
candidates <- list(
  changed = subset(decisions, fixed3 != updated3),
  weight_failure = subset(decisions, weight_failure),
  near_margin = subset(decisions, fixed3 == updated3 & !weight_failure & margin_distance < .001)
)
set.seed(seeds["sample"])
sampled <- do.call(rbind, lapply(names(candidates), function(type) {
  d <- candidates[[type]]
  if (!nrow(d)) return(NULL)
  d <- d[sample.int(nrow(d)), , drop = FALSE]
  d <- d[!duplicated(d[c("case", "replicate")]), , drop = FALSE]
  d <- d[sample.int(nrow(d), min(nrow(d), sample_size)), , drop = FALSE]
  cbind(type = type, d)
}))
stopifnot(!is.null(sampled), all(sampled$id %in% names(histories)))
sampled$history_number <- seq_len(nrow(sampled))
manifest <- list(sample = sampled, seeds = seeds, futures = futures, trials = plan,
                 source_md5 = unname(tools::md5sum(file.path(analysis, "eligibility_followup_refit.R"))))
file <- file.path(out, "eligibility_followup_refit_definition.rds")
if (file.exists(file)) stopifnot(identical(readRDS(file), manifest)) else saveRDS(manifest, file)
write.csv(sampled, file.path(out, "eligibility_followup_refit_sample.csv"), row.names = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
source("inst/research/diagnostic_runtime.R")
source("inst/research/diagnostic_references.R")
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
utility <- dosecurv::make_utility(1, 1, 2)

audit <- function(i, run) {
  path <- file.path(out, "cases", sprintf("%02d_%d.rds", i, run))
  if (file.exists(path)) return(readRDS(path))
  record <- sampled[i, ]
  h <- histories[[record$id]]
  data <- h$data
  J <- data$J
  count <- tabulate(data$doses, nbins = J)
  allowed <- which(h$allowed)
  greedy <- record$greedy
  stopifnot(greedy %in% allowed, sum(count) == record$n, length(allowed) == record$n_allowed)
  set.seed(seeds["fits"] + 10000L * run + i)
  refs <- lapply(seq_len(4L), function(i) d6_general_reference_fallback(data, prior, native, model))
  fit_ok <- all(vapply(refs, function(r) r$ok, logical(1)))
  result <- data.frame(
    history_number = i, id = record$id, type = record$type, run = run,
    fit_ok = fit_ok, forecasts_ok = FALSE, rhat = NA_real_, risk_mcse = NA_real_,
    bulk_ess = NA_real_, forecast_refits = NA_integer_, failed_forecasts = NA_integer_,
    greedy = greedy, eligible_now = NA_character_, fixed3 = NA_integer_, updated3 = NA_integer_,
    fixed_lead_lower = NA_real_, updated_lead_lower = NA_real_,
    entry_gain = NA_real_, avoided_withdrawal = NA_real_
  )
  value <- list(result = result, gains = NULL)
  if (fit_ok) {
    fits <- lapply(refs, function(r) r$importance)
    draws <- do.call(rbind, lapply(refs, function(r) {
      do.call(native$a3_collapsed_eval, c(list(hyper = r$importance$samples), r$args, list(draw = TRUE)))$samples
    }))
    averaged_risk <- function(key) colMeans(do.call(rbind, lapply(fits, function(fit) fit$risks[[key]])))
    p_toxic <- averaged_risk("p_excess")
    p_inactive <- averaged_risk("p_inactive")
    eligible <- count >= 3L & p_toxic < cutoff[1L] & p_inactive < cutoff[2L]
    result$eligible_now <- paste(which(eligible), collapse = ",")
    result$rhat <- max(vapply(fits, function(fit) fit$rhat, numeric(1)))
    result$risk_mcse <- max(vapply(fits, function(fit) fit$mcse, numeric(1)))
    result$bulk_ess <- min(vapply(fits, function(fit) fit$ess, numeric(1)))
    draw <- unpack_samples(draws, J)
    u <- d6_eval(draws, J, utility, diagnostic, 24L)$joint
    pt <- pnorm(draw$mu_T / draw$sT)
    pe <- pnorm((-1 - draw$mu_E) / draw$sE)
    index <- rep(sample.int(nrow(draws), half, replace = TRUE), 2L)
    zt <- matrix(rnorm(half * 3L), half)
    ze <- matrix(rnorm(half * 3L), half)
    zt <- rbind(zt, -zt)
    ze <- rbind(ze, -ze)
    rho <- draw$rho[index]
    zeros <- matrix(0, futures, 3L)
    future_engine <- a3_trial_backend(prior, native = native, reference_model = model, particles = 8192L)
    fit_env <- environment(future_engine$fit_laplace)
    assign("a3_reference_fallback", d6_general_reference_fallback, fit_env)
    forecasts <- lapply(allowed, function(dose) {
      ft <- draw$mu_T[index, dose] + draw$sT[index] * zt
      fe <- draw$mu_E[index, dose] + draw$sE[index] * (rho * zt + sqrt(1 - rho^2) * ze)
      next_state <- numerics$decision_reweight(draw$mu_T, draw$mu_E, draw$sT, draw$sE, draw$rho, u,
        pt >= .20, pe >= .30, pt >= .35, dose, ft, fe, rep(0L, futures), zeros, zeros)
      low_ess <- if (quantile(next_state$ess, .05) < 64) which(next_state$ess < 64) else which(next_state$ess < 8)
      failed <- 0L
      for (k in low_ess) {
        augmented <- list(Y_T = c(data$Y_T, ft[k, ]), Y_E = c(data$Y_E, fe[k, ]),
                          doses = c(data$doses, rep(dose, 3L)), J = J)
        fit <- do.call(future_engine$fit_laplace, augmented)
        if (!fit$ok) {
          failed <- failed + 1L
          next
        }
        updated <- d6_posterior_bank(fit_env$state, native, 8192L, "followup_reference_forecast")
        next_state$utility[k, ] <- colMeans(d6_eval(updated, J, utility, diagnostic, 24L)$joint)
        next_state$toxic[k, ] <- fit_env$state$last$importance$risks$p_excess
        next_state$inactive[k, ] <- fit_env$state$last$importance$risks$p_inactive
      }
      next_count <- count
      next_count[dose] <- next_count[dose] + 3L
      score <- eligibility_forecast_values(next_state$utility, next_state$toxic, next_state$inactive,
        count, next_count, p_toxic, p_inactive, cutoff, toxicity_stop)
      stopifnot(max(abs(score$values[, "updated3"] - score$values[, "fixed3"] - score$entry + score$loss)) < 1e-12)
      c(score, list(refits = length(low_ess), failed = failed))
    })
    result$forecast_refits <- sum(vapply(forecasts, function(f) f$refits, integer(1)))
    result$failed_forecasts <- sum(vapply(forecasts, function(f) f$failed, integer(1)))
    result$forecasts_ok <- result$failed_forecasts == 0L
    if (result$forecasts_ok) {
      fixed <- do.call(cbind, lapply(forecasts, function(f) f$values[, "fixed3"]))
      updated <- do.call(cbind, lapply(forecasts, function(f) f$values[, "updated3"]))
      fixed_choice <- eligibility_forecast_choice(fixed, allowed, greedy, margin)
      updated_choice <- eligibility_forecast_choice(updated, allowed, greedy, margin)
      result$fixed3 <- fixed_choice$dose
      result$updated3 <- updated_choice$dose
      entry <- vapply(forecasts, function(f) mean(f$entry), numeric(1))
      loss <- vapply(forecasts, function(f) mean(f$loss), numeric(1))
      if (result$fixed3 != result$updated3) {
        a <- match(result$updated3, allowed)
        b <- match(result$fixed3, allowed)
        critical <- qt(1 - .05 / (2 * 2L * choose(length(allowed), 2L)), df = half - 1L)
        lower <- function(d) {
          paired <- (d[seq_len(half)] + d[half + seq_len(half)]) / 2
          mean(paired) - critical * sd(paired) / sqrt(half)
        }
        result$fixed_lead_lower <- lower(fixed[, b] - fixed[, a])
        result$updated_lead_lower <- lower(updated[, a] - updated[, b])
        result$entry_gain <- entry[a] - entry[b]
        result$avoided_withdrawal <- loss[b] - loss[a]
      }
      value$gains <- data.frame(history_number = i, id = record$id, type = record$type, run = run,
        dose = allowed, greedy = greedy, fixed = colMeans(fixed), updated = colMeans(updated),
        entry = entry, withdrawal = loss, fixed_over_greedy_lower = fixed_choice$lower,
        updated_over_greedy_lower = updated_choice$lower)
    }
  }
  value$result <- result
  tmp <- paste0(path, ".", Sys.getpid())
  saveRDS(value, tmp)
  stopifnot(file.rename(tmp, path))
  message("History ", i, " (", record$type, "), run ", run, ", forecast refits ", result$forecast_refits)
  value
}

jobs <- expand.grid(history = seq_len(nrow(sampled)), run = 1:2)
branches <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  audit(jobs$history[i], jobs$run[i])
}, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(!any(vapply(branches, function(x) is.null(x) || inherits(x, "try-error"), logical(1))))
for (key in c("result", "gains")) {
  z <- do.call(rbind, lapply(branches, function(x) x[[key]]))
  write.csv(z, file.path(out, paste0("eligibility_followup_refit_", key, ".csv")), row.names = FALSE)
}
