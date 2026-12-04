args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
root <- args[1]
out <- args[2]
raw <- read.csv(file.path(root, "dosecurv/output_A1/diagnostic_revision/full_metrics.csv"))
raw <- subset(raw, substr(scenario, 1, 3) <= "Z10")
metrics <- c("correct", "near02", "loss", "overdose_patients")
policies <- list(trigger_pb = "pb_joint", trigger_kg = "kg_joint")
mu <- read.csv(file.path(out, "casewise_exposure_summary.csv"))
set.seed(620481L)
cases <- split(raw, raw$scenario)
stopifnot(length(cases) == 10, !anyDuplicated(unique(raw[c("scenario", "replicate", "seed")])$seed))
draws <- 4000L

bootstrap_means <- lapply(cases, function(d) {
  n <- length(unique(d$replicate))
  stopifnot(n == 500L)
  freq <- t(vapply(seq_len(draws), function(i) tabulate(sample.int(n, n, TRUE), n), integer(n))) / n
  lapply(split(d, d$arm), function(x) {
    stopifnot(nrow(x) == n, identical(sort(x$replicate), seq_len(n)))
    freq %*% as.matrix(x[order(x$replicate), metrics])
  })
})

matched <- function(base, routine, triggered) {
  g <- base[, "overdose_patients"]
  r <- routine[, "overdose_patients"]
  cap <- triggered[, "overdose_patients"]
  feasible <- pmin(g, r) <= cap + 1e-12
  endpoints <- pmin(1, pmax(0, (cap - g) / ifelse(r == g, 1, r - g)))
  wmin <- ifelse(r < g & cap < g, endpoints, 0)
  wmax <- ifelse(r > g & cap < r, endpoints, 1)
  at_min <- base + wmin * (routine - base)
  at_max <- base + wmax * (routine - base)
  selection_cols <- setdiff(colnames(base), c("loss", "overdose_patients"))
  best <- cbind(pmax(at_min[, selection_cols, drop = FALSE],
                    at_max[, selection_cols, drop = FALSE]),
                loss = pmin(at_min[, "loss"], at_max[, "loss"]))
  result <- triggered[, colnames(best)] - best
  result[!feasible, ] <- NA
  result
}

intervals <- do.call(rbind, lapply(names(policies), function(arm) {
  result <- lapply(bootstrap_means, function(x) matched(x$greedy_joint, x[[policies[[arm]]]], x[[arm]]))
  overall <- Reduce("+", result) / length(result)
  passing <- complete.cases(overall)
  stopifnot(any(passing))
  est <- mu[mu$triggered == arm, ]
  qs <- apply(overall[passing, , drop = FALSE], 2, quantile, c(.025, .975))
  data.frame(triggered = arm, metric = colnames(overall),
             estimate = est$local_mean_difference[match(colnames(overall), est$metric)],
             lower = qs[1, ], upper = qs[2, ], all_cases_supported = sum(passing),
             draws = draws)
}))
write.csv(intervals, file.path(out, "casewise_exposure_intervals.csv"), row.names = FALSE)

pair <- function(data, group, armcol, first, second, metrics) {
  data <- data[order(data$case, data$replicate), ]
  x <- data[data[[armcol]] == first, ]
  y <- data[data[[armcol]] == second, ]
  stopifnot(identical(x$case, y$case), identical(x$replicate, y$replicate))
  do.call(rbind, lapply(metrics, function(k) {
    strata <- split(x[[k]] - y[[k]], x$case)
    if (!all(vapply(strata, function(d) all(is.finite(d)), logical(1)))) return(NULL)
    estimate <- mean(vapply(strata, mean, numeric(1)))
    se <- sqrt(sum(vapply(strata, function(d) var(d) / length(d), numeric(1)))) / length(strata)
    data.frame(group = group, first = first, second = second, metric = k, n = nrow(x),
               estimate = estimate, lower = estimate - 1.96 * se, upper = estimate + 1.96 * se)
  }))
}

boundary <- read.csv(file.path(out, "boundary_paths.csv"))
boundary_ci <- do.call(rbind, lapply(split(boundary, boundary$base), function(x) {
  pair(x, x$base[1], "rule", "calibrated", "original",
       c("correct", "false_recommendation", "loss", "optimal_eligible", "overdose_patients"))
}))
write.csv(boundary_ci, file.path(out, "boundary_paired_intervals.csv"), row.names = FALSE)

close_path <- file.path(out, "close_paths.csv")
if (file.exists(close_path)) {
  close <- read.csv(close_path)
  groups <- c(list(all = close), split(close, sub("_[^_]+$", "", close$case)))
  close_ci <- do.call(rbind, lapply(names(groups), function(group) {
    do.call(rbind, lapply(c("greedy_joint", "pb_joint"), function(reference) {
      pair(groups[[group]], group, "arm", "trigger_pb", reference,
           c("correct", "near01", "near02", "loss", "overdose_patients", "never_optimal"))
    }))
  }))
  write.csv(close_ci, file.path(out, "close_paired_intervals.csv"), row.names = FALSE)
  close_metrics <- c("correct", "near01", "near02", "loss", "overdose_patients")
  close_casewise <- lapply(split(close, close$case), function(x) {
    d <- lapply(split(x, x$arm), function(arm) {
      obs <- colMeans(arm[close_metrics])
      matrix(obs, nrow = 1L, dimnames = list(NULL, names(obs)))
    })
    data.frame(case = x$case[1], matched(d$greedy_joint, d$pb_joint, d$trigger_pb))
  })
  write.csv(do.call(rbind, close_casewise), file.path(out, "close_casewise_exposure.csv"),
            row.names = FALSE)
}
