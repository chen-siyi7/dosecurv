args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
trials <- args[1L]
audit <- args[2L]
out <- args[3L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_trial <- function(key, ...) {
  read.csv(file.path(trials, paste0("eligibility_followup_", key, ".csv.gz")), ...)
}
write_result <- function(x, key) {
  write.csv(x, file.path(out, paste0("eligibility_followup_", key, ".csv")), row.names = FALSE)
}
groups <- function(x, keys) {
  split(x, interaction(x[keys], drop = TRUE, lex.order = TRUE))
}
upper_binomial <- function(x, n) if (x == n) 1 else qbeta(.95, x + 1L, n - x)

plan <- readRDS(file.path(trials, "eligibility_followup_definition.rds"))
paths <- read_trial("paths", colClasses = c(dose_path = "character"))
decisions <- read_trial("decisions")
path_key <- c("case", "replicate", "start", "planning_screen", "policy")
stopifnot(nrow(paths) == length(plan$profiles) * plan$replicates * length(plan$starts) *
            length(plan$policies) * nrow(plan$cutoffs)^2 * length(plan$minimums),
          !anyDuplicated(paths[c(path_key, "final_screen", "terminal_minimum")]))
paths$acceptable <- 1L - paths$no_recommendation - paths$false_recommendation
analysis <- subset(paths, final_screen == planning_screen & terminal_minimum == 3L)
stopifnot(all(analysis$start == substr(analysis$dose_path, 1L, 1L)),
          all(analysis$enrolled == nchar(analysis$dose_path) * plan$settings$cohort),
          !any(analysis$ranked & (analysis$fit_failure | analysis$stop_detail == "toxicity")),
          all(is.na(analysis$selected) | analysis$ranked),
          all(is.na(analysis$first_optimum) | analysis$first_optimum <= analysis$enrolled),
          all(is.na(analysis$never_optimal[!analysis$active])))

metrics <- c("near02", "correct", "acceptable", "loss", "overdose_patients", "overdose",
             "false_recommendation", "no_recommendation", "enrolled", "never_optimal")
trial_keys <- c("case", "active", "planning_screen", "start", "policy")
trial_summary <- lapply(groups(analysis, trial_keys), function(x) {
  y <- x[1L, trial_keys]
  y$n <- nrow(x)
  stopifnot(y$n == plan$replicates)
  for (m in metrics) y[[m]] <- mean(x[[m]])
  y$reached_cap <- sum(x$enrolled == plan$settings$N_trial)
  y$ranked <- sum(x$ranked)
  y$false_count <- sum(x$false_recommendation)
  y$false_upper95 <- upper_binomial(y$false_count, y$n)
  y$reference_fits <- sum(x$reference_fits)
  y$failed_paths <- sum(x$fit_failure)
  y
})
write_result(do.call(rbind, trial_summary), "summary")

pair_keys <- c("case", "active", "start", "planning_screen", "replicate")
updated <- subset(analysis, policy == "updated3")
comparisons <- lapply(c("fixed3", "updated0"), function(reference) {
  control <- subset(analysis, policy == reference)
  compare <- merge(updated[c(pair_keys, metrics, "dose_path")], control[c(pair_keys, metrics, "dose_path")],
                   by = pair_keys, suffixes = c(".new", ".ref"))
  stopifnot(nrow(compare) == nrow(updated), nrow(compare) == nrow(control))
  decisions$differs <- decisions[[reference]] != decisions$updated3
  trigger <- unique(subset(decisions, differs)[pair_keys])
  trigger$decision_change <- rep(TRUE, nrow(trigger))
  compare <- merge(compare, trigger, by = pair_keys, all.x = TRUE, sort = FALSE)
  stopifnot(all((compare$dose_path.new != compare$dose_path.ref) == !is.na(compare$decision_change)))
  delta <- compare[pair_keys]
  delta$reference <- reference
  delta$different_path <- compare$dose_path.new != compare$dose_path.ref
  for (m in metrics) delta[[m]] <- compare[[paste0(m, ".new")]] - compare[[paste0(m, ".ref")]]
  stopifnot(all(rowSums(abs(delta[!delta$different_path, metrics]), na.rm = TRUE) == 0))
  delta
})
delta <- do.call(rbind, comparisons)
contrast_keys <- c("reference", "planning_screen", "start")
contrast <- function(x, keys, population) {
  do.call(rbind, lapply(groups(x, keys), function(d) {
    do.call(rbind, lapply(metrics, function(m) {
      values <- split(d[[m]], d$case)
      if (all(is.na(d[[m]]))) return(NULL)
      stopifnot(!anyNA(d[[m]]), length(unique(lengths(values))) == 1L)
      est <- mean(vapply(values, mean, numeric(1)))
      profile_se <- vapply(values, function(x) sd(x) / sqrt(length(x)), numeric(1))
      se <- sqrt(sum(profile_se^2)) / length(values)
      data.frame(d[1L, keys, drop = FALSE], population = population, metric = m, n = nrow(d),
                 changed_outcome = sum(d[[m]] != 0), changed_path = sum(d$different_path),
                 estimate = est, mcse = se, lower = est - qnorm(.975) * se, upper = est + qnorm(.975) * se)
    }))
  }))
}
write_result(contrast(subset(delta, active), contrast_keys, "active"), "paired_contrasts")
write_result(contrast(delta, c(contrast_keys, "case"), "profile"), "paired_by_profile")

by_cutoff <- subset(delta, reference == "updated0")
difference_keys <- c("case", "active", "start", "replicate")
across <- merge(subset(by_cutoff, planning_screen == "calibrated")[c(difference_keys, metrics, "different_path")],
                subset(by_cutoff, planning_screen == "original")[c(difference_keys, metrics, "different_path")],
                by = difference_keys, suffixes = c(".cal", ".original"))
stopifnot(nrow(across) * 2L == nrow(by_cutoff))
difference <- across[difference_keys]
difference$different_path <- across$different_path.cal | across$different_path.original
for (m in metrics) difference[[m]] <- across[[paste0(m, ".cal")]] - across[[paste0(m, ".original")]]
write_result(contrast(subset(difference, active), "start", "active"), "screen_interaction")

stopifnot(!anyDuplicated(decisions[c("id", "planning_screen")]), all(decisions$n_allowed > 1L),
          all(decisions$fixed3[decisions$eligible_now == 0L] == decisions$greedy[decisions$eligible_now == 0L]),
          all(decisions$fixed3[decisions$weight_failure] == decisions$greedy[decisions$weight_failure]),
          all(decisions$updated3[decisions$weight_failure] == decisions$greedy[decisions$weight_failure]))
tally <- function(d, all_trials) {
  d$changed <- d$fixed3 != d$updated3
  d$changed_minimum <- d$updated0 != d$updated3
  z <- all_trials[c("case", "replicate")]
  counts <- c("decisions", "changed", "changed_minimum", "failures")
  z[counts] <- 0L
  if (nrow(d)) {
    by_trial <- aggregate(cbind(decisions = rep(1L, nrow(d)), changed = d$changed,
                               changed_minimum = d$changed_minimum, failures = d$weight_failure),
                          by = d[c("case", "replicate")], FUN = sum)
    z <- merge(z[c("case", "replicate")], by_trial, all.x = TRUE)
    for (key in counts) z[[key]][is.na(z[[key]])] <- 0L
  }
  stopifnot(nrow(z) == length(plan$profiles) * plan$replicates)
  rate <- function(num, den) {
    if (!sum(den)) return(c(rate = NA_real_, mcse = NA_real_))
    r <- sum(num) / sum(den)
    residual <- split(num - r * den, z$case)
    c(rate = r, mcse = sqrt(sum(vapply(residual, function(v) length(v) * var(v), numeric(1)))) / sum(den))
  }
  decision_effect <- rate(z$changed, z$decisions)
  trial_effect <- rate(z$changed > 0L, rep(1L, nrow(z)))
  data.frame(n = nrow(z), decisions = sum(z$decisions), changes = sum(z$changed),
             any_change = sum(z$changed > 0L), failures = sum(z$failures),
             fallback_trials = sum(z$failures > 0L),
             decision_rate = decision_effect[["rate"]], decision_mcse = decision_effect[["mcse"]],
             trial_rate = trial_effect[["rate"]], trial_mcse = trial_effect[["mcse"]],
             minimum_changes = sum(z$changed_minimum), minimum_trials = sum(z$changed_minimum > 0L))
}
decision_summary <- lapply(groups(updated, c("planning_screen", "start")), function(x) {
  d <- subset(decisions, planning_screen == x$planning_screen[1L] & start == x$start[1L])
  bins <- list(all = d, empty = subset(d, eligible_now == 0L), nonempty = subset(d, eligible_now > 0L))
  do.call(rbind, lapply(names(bins), function(s) {
    cbind(x[1L, c("planning_screen", "start")], current_set = s, tally(bins[[s]], x))
  }))
})
write_result(do.call(rbind, decision_summary), "decision_summary")

replay <- lapply(groups(subset(paths, terminal_minimum == 0L), c("planning_screen", "final_screen", "start", "policy")), function(x) {
  stopifnot(all(!x$replay_change | (x$ranked & x$untried_eligible)))
  cbind(x[1L, c("planning_screen", "final_screen", "start", "policy")],
        n = nrow(x), reached_cap = sum(x$enrolled == plan$settings$N_trial), ranked = sum(x$ranked),
        untried_eligible = sum(x$untried_eligible), selection_changes = sum(x$replay_change))
})
write_result(do.call(rbind, replay), "replay")

access <- subset(analysis, active)
access$reached_cap <- access$enrolled == plan$settings$N_trial
access$never_optimal <- access$never_optimal > 0L
access$stop_n <- ifelse(access$reached_cap, plan$settings$N_trial, access$enrolled)
access <- aggregate(list(paths = access$replicate),
  by = access[c("case", "start", "planning_screen", "policy", "never_optimal", "stop_detail", "stop_n")],
  FUN = length)
write_result(access, "access")

result_path <- file.path(audit, "eligibility_followup_refit_result.csv")
if (file.exists(result_path)) {
  refs <- read.csv(result_path, colClasses = c(eligible_now = "character"))
  sampled <- read.csv(file.path(audit, "eligibility_followup_refit_sample.csv"))
  stopifnot(nrow(refs) == 2L * nrow(sampled), !anyDuplicated(refs[c("history_number", "run")]))
  one <- subset(refs, run == 1L)
  two <- subset(refs, run == 2L)
  keys <- c("history_number", "type", "id")
  z <- merge(one, two, by = keys, suffixes = c(".one", ".two"))
  z <- merge(z, sampled[c(keys, "fixed3", "updated3")], by = keys)
  ok <- z$fit_ok.one & z$fit_ok.two & z$forecasts_ok.one & z$forecasts_ok.two
  agree <- ok & z$fixed3.one == z$fixed3.two & z$updated3.one == z$updated3.two
  change <- ok & z$fixed3.one != z$updated3.one & z$fixed3.two != z$updated3.two
  same_nominal <- agree & z$fixed3.one == z$fixed3 & z$updated3.one == z$updated3
  strict <- change & z$fixed_lead_lower.one > plan$margin & z$fixed_lead_lower.two > plan$margin &
    z$updated_lead_lower.one > plan$margin & z$updated_lead_lower.two > plan$margin
  z <- cbind(z[keys], usable = ok, agree = agree, both_change = change, agree_on_change = agree & change,
             same_nominal = same_nominal, strict = strict,
             eligible_now_agree = ok & z$eligible_now.one == z$eligible_now.two)
  write_result(z, "refit_agreement")
}
