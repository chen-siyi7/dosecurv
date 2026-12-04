sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, length(args) == 3L || args[4L] == "smoke")
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- as.integer(args[3L])
smoke <- length(args) == 4L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("inst/research/diagnostic_methods.R")
d6_sources_load()
source("inst/research/diagnostic_runtime.R")
d6_prepare_runtime()
native <- a3_collapsed_native()
base_native <- d6_native()
new <- new.env(parent = globalenv())
jbs_source_cpp(file.path(analysis, "decision_numerics.cpp"), env = new,
                cacheDir = file.path(tempdir(), "decision-numerics"))
reference_model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(reference_model)
archived <- readRDS("output_A1/decision_validation/definition.rds")$states
trial <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
close <- readRDS("output_A1/decision_validation/close_definition.rds")
definition <- readRDS(file.path(analysis, "results", "state_definition.rds"))
original <- subset(read.csv(file.path(analysis, "results", "state_value.csv")), horizon == "one")
ids <- definition$new_histories
margin <- definition$decision_margin
cutoffs <- list(original = c(.45, .45), calibrated = c(.05, .10))
F <- definition$futures

choose <- function(values, allowed) if (any(allowed)) which.max(ifelse(allowed, values, -Inf)) else 0L
allocation_set <- function(counts, pt, pe, pg) {
  risks <- list(p_tox_excess = pt, p_inactive_excess = pe, p_gross_35 = pg)
  if (pt[1] > .85) return(rep(FALSE, length(counts)))
  ordinary <- dosecurv:::.posterior_gate(risks, counts, counts, .45, .20, 3L)
  gate <- a5_tight_gate(risks, ordinary, counts, .20, "frontier", 3L,
                        .45, .15, .50, .90, .65, 9L, .70, .50, .60)
  gate$admissible & seq_along(counts) <= max(which(counts > 0L)) + 1L
}
sample_bank <- function(post, number, seed) {
  set.seed(seed)
  importance <- post$importance
  ind <- sample.int(nrow(importance$samples), number, replace = TRUE, prob = importance$weights)
  do.call(native$a3_collapsed_eval,
          c(list(hyper = importance$samples[ind, , drop = FALSE]), post$fit$args, list(draw = TRUE)))$samples
}
future_draws <- function(bank_size, seed) {
  set.seed(seed)
  half <- F / 2L
  paired <- function() {
    z <- matrix(rnorm(half * 3L), half)
    rbind(z, -z)
  }
  list(draw = rep(sample.int(bank_size, half, replace = TRUE), 2L), zt = paired(), ze = paired())
}
acceptable_draws <- function(u) pnorm(u$mu_T / u$sT) < .20 & pnorm((-1 - u$mu_E) / u$sE) < .30

new_state <- function(i) {
  d <- ids[i, ]
  law <- close$cases[[d$case]]
  counts <- definition$patterns[[d$pattern]]
  doses <- rep(seq_along(counts), counts)
  set.seed(definition$seeds["history"] + match(d$case, names(close$cases)) * 10L +
             match(d$pattern, names(definition$patterns)))
  zt <- rnorm(length(doses))
  ze <- rnorm(length(doses))
  rho <- definition$correlation[[d$dependence]][doses]
  list(case = paste(d$case, d$pattern, d$dependence, sep = "_"),
       data = list(Y_T = law$mt[doses] + .6 * zt,
                   Y_E = law$me[doses] + .6 * (rho * zt + sqrt(1 - rho^2) * ze),
                   doses = doses, J = length(counts)))
}

components <- function(updated, counts, old, baseline, cut) {
  row_max <- function(keep) apply(cbind(0, ifelse(keep, updated$utility, -Inf)), 1L, max)
  now <- sweep(updated$toxic < cut[1L] & updated$inactive < cut[2L] & updated$toxic[, 1L] <= .85,
               2L, counts >= 3L, "&")
  keep_old <- matrix(rep(old, each = F), F)
  previous <- row_max(keep_old)
  staying <- row_max(keep_old & now)
  current <- row_max(now)
  anchor <- if (baseline == 0L) 0 else updated$utility[, baseline]
  cbind(ranking = previous - anchor, added = current - staying, removed = previous - staying,
        gain = current - anchor)
}

process <- function(id) {
  main <- id <= length(archived)
  state <- if (main) archived[[id]] else new_state(id - length(archived))
  J <- state$data$J
  counts <- tabulate(state$data$doses, nbins = J)
  trial_case <- if (main) trial$evaluation[[state$case]] else NULL
  grid <- if (is.null(trial_case$dose_grid)) seq(0, 1, length.out = J) else trial_case$dose_grid
  engine <- a3_trial_backend(a3_prior(J, "shared_working", grid), native = native,
                             reference_model = reference_model, particles = 8192L)
  set.seed(definition$seeds["fit"] + id)
  fit <- do.call(engine$fit_laplace, state$data)
  if (!fit$ok) fit <- do.call(engine$fit_laplace, state$data)
  stopifnot(fit$ok)
  post <- environment(engine$fit_laplace)$state$last
  risks <- post$importance$risks
  allowed <- if (main) state$allowed else
    allocation_set(counts, risks$p_excess, risks$p_inactive, risks$p_gross)
  if (sum(allowed) < 2L) return(NULL)
  util <- if (main) trial_case$util else dosecurv::make_utility(1, 1, 2)
  seed <- definition$seeds["future"] + 100L * id
  draw <- sample_bank(post, definition$bank_size, seed + 1L)
  now <- d6_diagnostics(draw, J, util, base_native)
  current <- list(ordinary = now$mean_joint,
                  adjusted = colMeans(now$values$joint * acceptable_draws(unpack_samples(draw, J))))
  old <- lapply(cutoffs, function(cut) risks$p_excess[1L] <= .85 & counts >= 3L &
                  risks$p_excess < cut[1L] & risks$p_inactive < cut[2L])
  doses <- which(allowed)
  k <- length(doses)
  critical <- qt(1 - .05 / (2 * (k - 1L)), F / 2L - 1L)
  antithetic <- function(a) (a[seq_len(F / 2L)] + a[F / 2L + seq_len(F / 2L)]) / 2
  do.call(rbind, lapply(seq_len(definition$banks), function(bank) {
    s <- seed + 2L * bank
    samples <- sample_bank(post, definition$bank_size, s)
    u <- unpack_samples(samples, J)
    joint <- d6_eval(samples, J, util, base_native, quadrature = 20L)$joint
    score <- list(ordinary = joint, adjusted = joint * acceptable_draws(u))
    toxic <- pnorm(u$mu_T / u$sT)
    inactive <- pnorm((-1 - u$mu_E) / u$sE) > .30
    g <- future_draws(nrow(samples), s + 25L)
    zero <- matrix(0, F, 3L)
    updates <- lapply(doses, function(d) {
      idx <- cbind(g$draw, d)
      yt <- u$mu_T[idx] + u$sT[g$draw] * g$zt
      ye <- u$mu_E[idx] + u$sE[g$draw] * (u$rho[g$draw] * g$zt + sqrt(1 - u$rho[g$draw]^2) * g$ze)
      lapply(score, function(v) new$decision_reweight(u$mu_T, u$mu_E, u$sT, u$sE, u$rho, v,
        toxic > .20, inactive, toxic > .35, d, yt, ye, rep(0L, F), zero, zero))
    })
    precise <- vapply(updates, function(x) {
      ess <- x$ordinary$ess
      min(ess) >= 8 && quantile(ess, .05, names = FALSE) >= 64
    }, logical(1))
    do.call(rbind, lapply(names(cutoffs), function(cut) do.call(rbind, lapply(names(score), function(sc) {
      greedy <- choose(current[[sc]], allowed)
      terminal <- choose(current[[sc]], old[[cut]])
      v <- lapply(seq_len(k), function(j) {
        after <- counts
        after[doses[j]] <- after[doses[j]] + 3L
        components(updates[[j]][[sc]], after, old[[cut]], terminal, cutoffs[[cut]])
      })
      ref <- match(greedy, doses)
      do.call(rbind, lapply(seq_len(k), function(j) {
        difference <- v[[j]][, "gain"] - v[[ref]][, "gain"]
        radius <- critical * sd(antithetic(difference)) / sqrt(F / 2L)
        m <- colMeans(v[[j]])
        data.frame(state = id, case = state$case, panel = if (main) "archived" else "new",
                   n = sum(counts), bank = bank, cutoffs = cut, score = sc, action = doses[j],
                   greedy = greedy, current_terminal = terminal, eligible_now = sum(old[[cut]]),
                   risk_precision = precise[j] && precise[ref], ranking = m[["ranking"]],
                   added = m[["added"]], removed = m[["removed"]], gain = m[["gain"]],
                   extra_vs_greedy = mean(difference), lower = mean(difference) - radius,
                   upper = mean(difference) + radius)
      }))
    }))))
  }))
}

jobs <- if (smoke) c(1L, 28L, length(archived) + 1L) else seq_len(length(archived) + nrow(ids))
parts <- parallel::mclapply(jobs, process, mc.cores = workers, mc.preschedule = FALSE)
failed <- vapply(parts, inherits, logical(1), "try-error")
if (any(failed)) stop(paste(unlist(parts[failed]), collapse = "\n"))
value <- do.call(rbind, parts)
rownames(value) <- NULL

check <- merge(subset(value, cutoffs == "original" & score == "ordinary"), original,
               by = c("state", "bank", "action"), suffixes = c("", ".old"))
stopifnot(nrow(check) == sum(original$state %in% value$state), all(check$greedy == check$greedy.old),
          all(check$current_terminal == check$current_terminal.old),
          all(check$risk_precision == check$risk_precision.old))
for (key in c("ranking", "added", "removed", "gain", "extra_vs_greedy", "lower", "upper")) {
  stopifnot(max(abs(check[[key]] - check[[paste0(key, ".old")]])) < 1e-9)
}
message("Reproduced ", nrow(check), " archived one-cohort values at ", length(unique(check$state)), " histories.")
write.csv(value, file.path(out, "state_cutoff_value.csv"), row.names = FALSE)

summarize <- function(one) {
  greedy <- one[one$action == one$greedy, c("state", "bank", "ranking", "added", "removed")]
  names(greedy)[-(1:2)] <- paste0("greedy_", names(greedy)[-(1:2)])
  a <- merge(one[one$action != one$greedy, ], greedy, by = c("state", "bank"))
  a$reranking_difference <- a$ranking - a$greedy_ranking
  a$entry_difference <- a$added - a$greedy_added
  a$withdrawal_difference <- a$removed - a$greedy_removed
  stopifnot(max(abs(a$extra_vs_greedy - a$reranking_difference - a$entry_difference +
                      a$withdrawal_difference)) < 1e-12)
  a$res <- as.numeric(a$lower > margin & a$risk_precision)
  a$none <- as.numeric(a$upper <= margin & a$risk_precision)
  low <- aggregate(cbind(res, none) ~ state + action, a, min)
  any_gain <- tapply(low$res, low$state, max) == 1
  no_gain <- !any_gain & tapply(low$none, low$state, min) == 1
  per <- aggregate(cbind(extra_vs_greedy, reranking_difference, entry_difference, withdrawal_difference) ~
                     state + case + action + eligible_now, a, mean)
  per <- merge(per, low[low$res == 1, c("state", "action")])
  best <- do.call(rbind, lapply(split(per, per$state), function(x) x[which.max(x$extra_vs_greedy), ]))
  if (is.null(best)) best <- per
  best$eligibility_difference <- best$entry_difference - best$withdrawal_difference
  best$eligibility_larger <- abs(best$eligibility_difference) > abs(best$reranking_difference)
  best$entry_larger <- best$entry_difference > -best$withdrawal_difference
  best$null_scenario <- grepl("^Z1[1-6]_", best$case)
  worst <- aggregate(gain ~ state + action + greedy, one, max)
  m <- aggregate(cbind(ranking, gain) ~ state + case + action, one, mean)
  lead <- do.call(rbind, lapply(split(m, m$state), function(x) {
    u <- which.max(x$gain)
    f <- which.max(x$ranking)
    data.frame(state = x$state[1L], case = x$case[1L], updated_leader = x$action[u], fixed_leader = x$action[f],
               updated_lead = x$gain[u] - max(x$gain[-u]), fixed_lead = x$ranking[f] - x$ranking[u])
  }))
  now <- unique(one[c("state", "eligible_now")])
  has_eligible <- best$eligible_now > 0L
  list(best = best, leaders = lead, summary = data.frame(
    histories = nrow(now), no_eligible_dose_now = sum(now$eligible_now == 0L),
    resolved = sum(any_gain), no_material_gain = sum(no_gain), unresolved = sum(!any_gain & !no_gain),
    resolved_eligibility_larger = sum(best$eligibility_larger),
    resolved_entry_larger = sum(best$eligibility_larger & best$entry_larger),
    resolved_with_eligible_dose = sum(has_eligible),
    resolved_with_eligible_dose_eligibility_larger = sum(has_eligible & best$eligibility_larger),
    resolved_null_scenario = sum(best$null_scenario),
    reranking_max_at_most_margin = sum(tapply(m$ranking, m$state, max) <= margin),
    greedy_negative = sum(worst$action == worst$greedy & worst$gain < -margin),
    all_negative = sum(tapply(worst$gain < -margin, worst$state, all)),
    both_leads_above_margin = sum(lead$fixed_lead > margin & lead$updated_lead > margin)))
}
keys <- expand.grid(score = c("ordinary", "adjusted"), cutoffs = names(cutoffs), stringsAsFactors = FALSE)
results <- lapply(seq_len(nrow(keys)), function(i)
  summarize(value[value$score == keys$score[i] & value$cutoffs == keys$cutoffs[i], ]))
table <- cbind(keys[c("cutoffs", "score")], do.call(rbind, lapply(results, `[[`, "summary")))
write.csv(table, file.path(out, "state_cutoff_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(seq_len(nrow(keys)), function(i)
  cbind(keys[rep(i, nrow(results[[i]]$leaders)), c("cutoffs", "score")], results[[i]]$leaders))),
  file.path(out, "state_cutoff_leaders.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  b <- results[[i]]$best
  if (nrow(b)) cbind(keys[rep(i, nrow(b)), c("cutoffs", "score")], b) else NULL
})), file.path(out, "state_cutoff_resolved.csv"), row.names = FALSE)
print(t(table), quote = FALSE)

name <- c(original = "Original", calibrated = "Calibrated")
rows <- sprintf("%s & %s & %d & %d & %d & %d & %d & %d \\\\",
                ifelse(table$score == "ordinary", name[table$cutoffs], ""),
                ifelse(table$score == "ordinary", "Ordinary", "Adjusted"), table$no_eligible_dose_now,
                table$resolved, table$resolved_eligibility_larger, table$resolved_entry_larger,
                table$greedy_negative, table$both_leads_above_margin)
writeLines(append(rows, "\\addlinespace", 2L), file.path(out, "state_cutoff_table.tex"))
