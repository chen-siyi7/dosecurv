args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
d <- read.csv(file.path(out, "eligibility_trial_paths.csv"))
pop <- read.csv(file.path(out, "eligibility_trial_population.csv"))
d$acceptable <- 1 - d$no_recommendation - d$false_recommendation
stopifnot(all(d$acceptable %in% 0:1), all(d$no_recommendation == is.na(d$selected)))
limits <- merge(d[!is.na(d$selected), c("case", "selected", "acceptable", "terminal_minimum")],
                pop[c("case", "dose", "toxicity", "inactivity")],
                by.x = c("case", "selected"), by.y = c("case", "dose"))
stopifnot(all(limits$acceptable == (limits$toxicity < .20 & limits$inactivity < .30)))
metrics <- c("acceptable", "correct", "near02", "false_recommendation",
             "no_recommendation", "loss", "overdose_patients", "enrolled")
keys <- c("case", "active", "arm", "terminal_minimum", "terminal_adjusted", "screen")
means <- aggregate(d[metrics], d[keys], mean)
write.csv(means, file.path(out, "eligibility_trial_casewise.csv"), row.names = FALSE)

select <- function(arm, minimum, adjusted, screen) {
  z <- d[d$arm == arm & d$terminal_minimum == minimum & d$terminal_adjusted == adjusted &
           d$screen == screen, ]
  z[order(z$case, z$replicate), ]
}
protocol <- data.frame(
  arm = c("greedy", "greedy", "probability_best", "probability_best", "plain0", "plain3", "joint0", "joint3"),
  minimum = rep(c(0L, 3L), 4L), adjusted = rep(c(FALSE, TRUE), c(6L, 2L))
)
summarize <- function(z, labels, screen) {
  do.call(rbind, lapply(c("active", "null"), function(family) {
    x <- if (family == "active") z[z$active, ] else z[!z$active, ]
    by_case <- aggregate(x[metrics], x["case"], mean)
    data.frame(as.list(labels), screen = screen, family = family,
               cases = nrow(by_case), trials = nrow(x), as.list(colMeans(by_case[metrics])))
  }))
}
summaries <- do.call(rbind, lapply(c("original", "calibrated"), function(screen) {
  do.call(rbind, lapply(seq_len(nrow(protocol)), function(i) {
    p <- protocol[i, ]
    summarize(select(p$arm, p$minimum, p$adjusted, screen), p, screen)
  }))
}))
write.csv(summaries, file.path(out, "eligibility_trial_protocols.csv"), row.names = FALSE)

contrast_spec <- data.frame(
  contrast = c("observation_rule_on_greedy_paths", "observation_rule_on_pb_paths",
               "anticipating_experience_plain", "anticipating_experience_joint",
               "adjusted_value_allocation_only", "adjusted_value_terminal_only",
               "adjusted_value_both", "experience_and_allocation_plain", "experience_and_allocation_joint"),
  first = c("greedy", "probability_best", "plain3", "joint3", "joint3", "plain3", "joint3", "plain3", "joint3"),
  second = c("greedy", "probability_best", "plain0", "joint0", "plain3", "plain3", "plain3", "plain0", "joint0"),
  first_min = 3L,
  second_min = c(0L, 0L, 3L, 3L, 3L, 3L, 3L, 0L, 0L),
  first_adjust = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
  second_adjust = c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE)
)
align <- function(x,y) {
  stopifnot(nrow(x) > 0, identical(as.list(x[c("case", "replicate", "active")]),
                                   as.list(y[c("case", "replicate", "active")])))
}
contrasts <- do.call(rbind, lapply(c("original", "calibrated"), function(screen) {
  do.call(rbind, lapply(seq_len(nrow(contrast_spec)), function(i) {
    p <- contrast_spec[i, ]
    a <- select(p$first, p$first_min, p$first_adjust, screen)
    b <- select(p$second, p$second_min, p$second_adjust, screen)
    align(a,b)
    delta <- a[metrics] - b[metrics]
    do.call(rbind, lapply(c("active", "null"), function(family) {
      use <- a$active == (family == "active")
      estimates <- lapply(split(delta[use, ], a$case[use]), function(x) {
        cbind(mean = colMeans(x), variance = vapply(x, var, numeric(1)) / nrow(x))
      })
      center <- Reduce("+", lapply(estimates, function(e) e[, "mean"])) / length(estimates)
      se <- sqrt(Reduce("+", lapply(estimates, function(e) e[, "variance"]))) / length(estimates)
      data.frame(contrast = p$contrast, screen = screen, family = family,
                 metric = names(center), estimate = unname(center),
                 lower = unname(center - 1.96 * se), upper = unname(center + 1.96 * se))
    }))
  }))
}))
write.csv(contrasts, file.path(out, "eligibility_trial_contrasts.csv"), row.names = FALSE)

set.seed(497300001L)
B <- 4000L
exposure <- "overdose_patients"
outcome_specific <- c("correct_vs_best", "near02_vs_best", "loss_vs_best")
reference <- lapply(split(d[d$active, ], d$case[d$active]), function(x) {
  ids <- sort(unique(x$replicate))
  counts <- t(replicate(B, tabulate(sample.int(length(ids), length(ids), TRUE), length(ids))))
  resample <- function(z) {
    z <- z[z$case == x$case[1L], ]
    stopifnot(identical(z$replicate, ids))
    vals <- as.matrix(z[metrics])
    rbind(colMeans(vals), counts %*% vals / length(ids))
  }
  do.call(rbind, lapply(c("original", "calibrated"), function(screen) {
    do.call(rbind, lapply(5L:8L, function(i) {
      p <- protocol[i, ]
      a <- resample(select(p$arm, p$minimum, p$adjusted, screen))
      g <- resample(select("greedy", p$minimum, p$adjusted, screen))
      r <- resample(select("probability_best", p$minimum, p$adjusted, screen))
      cap <- a[, exposure]
      ge <- g[, exposure]
      re <- r[, exposure]
      feasible <- pmin(ge, re) <= cap + 1e-12
      slope <- re - ge
      bound <- pmin(1, pmax(0, (cap - ge) / ifelse(slope == 0, 1, slope)))
      lower <- ifelse(slope < 0, bound, 0)
      upper <- ifelse(slope > 0, bound, 1)
      w <- ifelse(r[, "acceptable"] > g[, "acceptable"] |
                    (r[, "acceptable"] == g[, "acceptable"] & slope < 0), upper, lower)
      mixture <- g + w * (r - g)
      stopifnot(all(mixture[feasible, exposure] <= cap[feasible] + 1e-12))
      low <- g + lower * (r - g)
      high <- g + upper * (r - g)
      differences <- cbind(a - mixture,
        correct_vs_best = a[, "correct"] - pmax(low[, "correct"], high[, "correct"]),
        near02_vs_best = a[, "near02"] - pmax(low[, "near02"], high[, "near02"]),
        loss_vs_best = a[, "loss"] - pmin(low[, "loss"], high[, "loss"]))
      differences[!feasible, ] <- NA_real_
      data.frame(as.list(p), screen = screen, sample = 0:B, feasible = feasible, pb_weight = w,
                 candidate_exposure = cap, greedy_exposure = ge, pb_exposure = re,
                 reference_exposure = unname(mixture[, exposure]), as.data.frame(differences, optional = TRUE))
    }))
  }))
})
case_rows <- do.call(rbind, lapply(names(reference), function(case) {
  x <- reference[[case]]
  x <- x[x$sample == 0L, ]
  data.frame(case = case, x)
}))
write.csv(case_rows, file.path(out, "eligibility_trial_exposure_casewise.csv"), row.names = FALSE)
matched <- do.call(rbind, lapply(c("original", "calibrated"), function(screen) {
  do.call(rbind, lapply(5L:8L, function(i) {
    p <- protocol[i, ]
    selected <- lapply(reference, function(x) x[x$arm == p$arm & x$screen == screen, ])
    included <- vapply(selected, function(x) x$feasible[1L], logical(1))
    if (!any(included)) return(NULL)
    selected <- selected[included]
    valid <- Reduce("&", lapply(selected, function(x) x$feasible))
    results <- c(metrics, outcome_specific)
    delta <- Reduce("+", lapply(selected, function(x) as.matrix(x[results]))) / length(selected)
    ranges <- apply(delta[which(valid[-1L]) + 1L, , drop = FALSE], 2, quantile,
                    probs = c(.025, .975), names = FALSE)
    data.frame(as.list(p), screen = screen, supported_cases = sum(included),
               active_cases = length(reference), jointly_feasible_bootstrap = mean(valid[-1L]),
               metric = results, estimate = unname(delta[1L, ]),
               lower = unname(ranges[1L, ]), upper = unname(ranges[2L, ]))
  }))
}))
write.csv(matched, file.path(out, "eligibility_trial_exposure_contrasts.csv"), row.names = FALSE)

unique_path <- d[d$screen == "original" & d$terminal_minimum == 3L & !d$terminal_adjusted, ]
check <- aggregate(unique_path[c("checks", "switches", "ess_failure", "fit_failure")],
                   unique_path[c("case", "arm")], sum)
write.csv(check, file.path(out, "eligibility_trial_precision.csv"), row.names = FALSE)

set.seed(497300011L)
active <- split(d[d$active, ], d$case[d$active])
weights <- lapply(active, function(x) {
  n <- length(unique(x$replicate))
  t(replicate(B, tabulate(sample.int(n, n, TRUE), n))) / n
})
resample_active <- function(z) {
  parts <- lapply(names(active), function(case) {
    m <- as.matrix(z[z$case == case, metrics])
    stopifnot(nrow(m) == ncol(weights[[case]]))
    rbind(colMeans(m), weights[[case]] %*% m)
  })
  Reduce("+", parts) / length(parts)
}
pooled <- do.call(rbind, lapply(c("original", "calibrated"), function(screen) {
  do.call(rbind, lapply(5L:8L, function(i) {
    p <- protocol[i, ]
    a <- resample_active(select(p$arm, p$minimum, p$adjusted, screen))
    g <- resample_active(select("greedy", p$minimum, p$adjusted, screen))
    r <- resample_active(select("probability_best", p$minimum, p$adjusted, screen))
    cap <- a[, exposure]
    ge <- g[, exposure]
    re <- r[, exposure]
    feasible <- cap >= pmin(ge, re) - 1e-12 & cap <= pmax(ge, re) + 1e-12
    same <- abs(re - ge) < 1e-12
    w <- ifelse(same, as.numeric(r[, "acceptable"] > g[, "acceptable"]),
                (cap - ge) / ifelse(same, 1, re - ge))
    w <- pmax(0, pmin(1, w))
    mix <- g + w * (r - g)
    stopifnot(all(abs(mix[feasible, exposure] - cap[feasible]) <= 1e-12))
    delta <- a - mix
    delta[!feasible, ] <- NA_real_
    bounds <- apply(delta[which(feasible[-1L]) + 1L, , drop = FALSE], 2, quantile,
                    probs = c(.025, .975), names = FALSE)
    data.frame(as.list(p), screen = screen, metric = metrics, feasible = feasible[1L],
               pb_weight = w[1L], feasible_bootstrap = mean(feasible[-1L]),
               estimate = unname(delta[1L, ]), lower = unname(bounds[1L, ]), upper = unname(bounds[2L, ]))
  }))
}))
write.csv(pooled, file.path(out, "eligibility_trial_exposure_pooled.csv"), row.names = FALSE)
