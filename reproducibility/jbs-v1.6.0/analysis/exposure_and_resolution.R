args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript --vanilla exposure_and_resolution.R <data-files-root> <output-directory>", call. = FALSE)
}
root <- normalizePath(args[[1L]], mustWork = TRUE)
out <- args[[2L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, mustWork = TRUE)

data <- file.path(root, "dosecurv", "output_A1")
results <- file.path(data, "diagnostic_revision")
posthoc <- read.csv(file.path(data, "manuscript_salvage", "exposure_matched_reference.csv"))
policy_pairs <- c(trigger_pb = "pb_joint", trigger_kg = "kg_joint")
greedy_policy <- "greedy_joint"
policies <- c(greedy_policy, names(policy_pairs), unname(policy_pairs))
outcomes <- c("correct", "near02", "loss")
exposure <- "overdose_patients"
metrics <- c(outcomes, exposure)
tolerance <- 1e-12

mixture_interval <- function(greedy_cost, routine_cost, cap) {
  if (min(greedy_cost, routine_cost) > cap + tolerance) return(numeric())
  if (max(greedy_cost, routine_cost) <= cap + tolerance) return(c(0, 1))
  weight <- max(0, min(1, (cap - greedy_cost) / (routine_cost - greedy_cost)))
  if (routine_cost > greedy_cost) c(0, weight) else c(weight, 1)
}

trials <- read.csv(file.path(results, "full_metrics.csv"))
trials <- subset(trials, substr(scenario, 1L, 3L) <= "Z10" & arm %in% policies)
cases <- split(trials, trials$scenario)
stopifnot(length(cases) == 10L)
estimates <- lapply(cases, function(case) {
  arms <- split(case, case$arm)[policies]
  keys <- lapply(arms, function(arm) unique(paste(arm$replicate, arm$seed, sep = ":")))
  stopifnot(length(keys[[1L]]) == 500L,
            all(vapply(keys, setequal, logical(1L), y = keys[[1L]])))
  lapply(arms, function(arm) colMeans(arm[metrics]))
})

casewise <- list()
common <- list()
for (triggered in names(policy_pairs)) {
  routine <- policy_pairs[[triggered]]
  weights <- posthoc$mixture_probability[posthoc$triggered == triggered & posthoc$always == routine]
  stopifnot(length(weights) > 0L)
  pooled_weight <- tail(weights, 1L)
  minimum <- 0
  maximum <- 1
  all_feasible <- TRUE

  for (case in names(estimates)) {
    g <- estimates[[case]][[greedy_policy]]
    a <- estimates[[case]][[routine]]
    t <- estimates[[case]][[triggered]]
    change <- a[outcomes] - g[outcomes]
    cap <- t[[exposure]]
    interval <- mixture_interval(g[[exposure]], a[[exposure]], cap)
    supported <- length(interval) == 2L
    local_weight <- local_cost <- local_reference <- NA_real_

    if (supported) {
      minimum <- max(minimum, interval[[1L]])
      maximum <- min(maximum, interval[[2L]])
      low <- g[outcomes] + interval[[1L]] * change
      high <- g[outcomes] + interval[[2L]] * change
      use_upper <- ifelse(outcomes == "loss", high < low, high > low)
      local_weight <- ifelse(use_upper, interval[[2L]], interval[[1L]])
      local_reference <- g[outcomes] + local_weight * change
      local_cost <- g[[exposure]] + local_weight * (a[[exposure]] - g[[exposure]])
      stopifnot(all(local_cost <= cap + tolerance))
    } else {
      all_feasible <- FALSE
    }

    casewise[[length(casewise) + 1L]] <- data.frame(
      case = case, triggered = triggered, routine = routine, metric = outcomes,
      greedy = g[outcomes], routine_value = a[outcomes], triggered_value = t[outcomes],
      greedy_cost = g[[exposure]], routine_cost = a[[exposure]], triggered_cost = cap,
      pooled_weight = pooled_weight,
      pooled_difference = t[outcomes] - (g[outcomes] + pooled_weight * change),
      reference_supported = supported, local_weight = local_weight, local_cost = local_cost,
      local_reference = local_reference, local_difference = t[outcomes] - local_reference
    )
  }

  common[[triggered]] <- data.frame(
    triggered = triggered, minimum_weight = minimum, maximum_weight = maximum,
    common_weight_feasible = all_feasible && minimum <= maximum + tolerance
  )
}

casewise <- do.call(rbind, casewise)
common <- do.call(rbind, common)
for (row in seq_len(nrow(posthoc))) {
  matches <- casewise$triggered == posthoc$triggered[[row]] & casewise$metric == posthoc$metric[[row]]
  if (any(matches)) {
    stopifnot(abs(mean(casewise$pooled_difference[matches]) - posthoc$difference[[row]]) <= tolerance)
  }
}

summary_rows <- list()
for (triggered in names(policy_pairs)) {
  for (metric in outcomes) {
    rows <- casewise[casewise$triggered == triggered & casewise$metric == metric, ]
    matched <- rows[rows$reference_supported, ]
    direction <- if (metric == "loss") -1 else 1
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      triggered = triggered, routine = policy_pairs[[triggered]], metric = metric,
      supported_cases = nrow(matched),
      pooled_difference_all = mean(rows$pooled_difference),
      pooled_difference_excluding_z09 = mean(rows$pooled_difference[!startsWith(rows$case, "Z09")]),
      local_mean_difference = mean(matched$local_difference),
      local_cases_favor_trigger = sum(direction * matched$local_difference > tolerance)
    )
  }
}

access <- subset(read.csv(file.path(results, "access_information_decomposition.csv")),
                 arm %in% c(greedy_policy, "pb_joint", "trigger_pb"))
bins <- c("never", "tried_without_final_classification", "tried_ineligible", "eligible")
stopifnot(all(access$eligible >= access$correct), all(rowSums(access[bins]) == access$N))
access <- data.frame(
  case = access$scenario, arm = access$arm, paths = access$N, access[c(bins, "correct")],
  eligible_not_selected = access$eligible - access$correct
)

thresholds <- c(toxicity = 0.20, inactivity = 0.30)
offsets <- c(0.002, 0.01, 0.025, 0.05)
rho <- 0.15
bound <- do.call(rbind, lapply(names(thresholds), function(endpoint) {
  threshold <- thresholds[[endpoint]]
  separation <- (qnorm(threshold + offsets) - qnorm(threshold - offsets)) / sqrt(1 - rho^2)
  data.frame(
    endpoint = endpoint, threshold = threshold, offset = offsets, correlation = rho,
    power_upper_n54_false_go_10pct = pnorm(qnorm(0.10) + sqrt(54) * separation),
    minimum_n_for_80pct_power = ceiling(((qnorm(0.80) - qnorm(0.10)) / separation)^2)
  )
}))

outputs <- list(
  casewise_exposure = casewise,
  common_exposure_weight = common,
  casewise_exposure_summary = do.call(rbind, summary_rows),
  access_decomposition = access,
  boundary_resolution = bound
)
for (name in names(outputs)) {
  table <- outputs[[name]]
  logical_columns <- vapply(table, is.logical, logical(1L))
  table[logical_columns] <- lapply(table[logical_columns], function(value) ifelse(value, "True", "False"))
  write.csv(table, file.path(out, paste0(name, ".csv")), row.names = FALSE, quote = FALSE, na = "")
}
