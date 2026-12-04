args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
paths <- read.csv(file.path(out, "eligibility_trial_paths.csv"), stringsAsFactors = FALSE)
metrics <- c("acceptable", "correct", "near02", "false_recommendation",
             "no_recommendation", "loss", "overdose_patients", "enrolled")
paths$acceptable <- as.numeric(!is.na(paths$selected) &
                                 paths$false_recommendation == 0 & paths$active)
paths$correct <- as.numeric(paths$correct)

key <- c("case", "replicate", "arm", "terminal_adjusted", "screen")
zero <- paths[paths$terminal_minimum == 0L, c(key, "selected")]
three <- paths[paths$terminal_minimum == 3L, c(key, "selected")]
both <- merge(zero, three, by = key, suffixes = c("_zero", "_three"))
stopifnot(nrow(both) == nrow(zero), nrow(both) == nrow(three))
same <- (is.na(both$selected_zero) & is.na(both$selected_three)) |
  (!is.na(both$selected_zero) & !is.na(both$selected_three) &
     both$selected_zero == both$selected_three)
write.csv(data.frame(comparisons = nrow(both), identical = sum(same),
                     distinct_paths = nrow(unique(both[c("case", "replicate", "arm")]))),
          file.path(out, "eligibility_trial_observation_rule_check.csv"), row.names = FALSE)
stopifnot(all(same))

use <- paths[paths$terminal_minimum == 3L, ]
groups <- c("arm", "terminal_adjusted", "screen", "active")
by_case <- aggregate(use[metrics], use[c(groups, "case")], mean)
summary <- aggregate(by_case[metrics], by_case[groups], mean)
summary$cases <- aggregate(by_case$case, by_case[groups], length)$x
summary$family <- ifelse(summary$active, "active", "null")
summary <- summary[order(summary$screen, summary$family, summary$arm, summary$terminal_adjusted), ]
write.csv(summary[c("arm", "terminal_adjusted", "screen", "family", "cases", metrics)],
          file.path(out, "eligibility_trial_revision_summary.csv"), row.names = FALSE)


pick <- function(arm, adjusted, screen) {
  z <- paths[paths$arm == arm & paths$terminal_minimum == 3L &
               paths$terminal_adjusted == adjusted & paths$screen == screen, ]
  z[order(z$case, z$replicate), ]
}
allocation <- do.call(rbind, lapply(c("original", "calibrated"), function(screen) {
  a <- pick("joint3", FALSE, screen)
  b <- pick("plain3", FALSE, screen)
  stopifnot(nrow(a) == nrow(b), all(a$case == b$case), all(a$replicate == b$replicate))
  delta <- a[metrics] - b[metrics]
  do.call(rbind, lapply(c(TRUE, FALSE), function(active) {
    use <- a$active == active
    est <- lapply(split(delta[use, ], a$case[use]), function(x)
      cbind(mean = colMeans(x), variance = vapply(x, var, numeric(1)) / nrow(x)))
    center <- Reduce("+", lapply(est, function(e) e[, "mean"])) / length(est)
    se <- sqrt(Reduce("+", lapply(est, function(e) e[, "variance"]))) / length(est)
    data.frame(contrast = "adjusted_allocation_ordinary_final", screen = screen,
               family = if (active) "active" else "null", metric = names(center),
               estimate = unname(center), lower = unname(center - 1.96 * se),
               upper = unname(center + 1.96 * se))
  }))
}))
write.csv(allocation, file.path(out, "eligibility_trial_allocation_contrast.csv"), row.names = FALSE)
print(allocation[allocation$family == "active", ], digits = 3)

use$full <- as.numeric(use$enrolled == 54L)
use$stopped_early <- 1 - use$full
use$stopped_run_in <- as.numeric(use$enrolled <= 9L)
use$no_recommendation_full <- as.numeric(use$no_recommendation == 1 & use$full == 1)
profile_metrics <- c(metrics, "stopped_early", "stopped_run_in", "no_recommendation_full")
arms <- c("greedy", "probability_best", "plain3", "joint3")
keep <- use[use$arm %in% arms, ]
profile <- aggregate(keep[profile_metrics], keep[c("case", "active", "arm", "terminal_adjusted", "screen")], mean)
profile$trials <- aggregate(keep$replicate, keep[c("case", "active", "arm", "terminal_adjusted", "screen")], length)$x
profile <- profile[order(profile$screen, !profile$active, profile$case,
                         match(profile$arm, arms), profile$terminal_adjusted), ]
write.csv(profile, file.path(out, "eligibility_trial_profile_summary.csv"), row.names = FALSE)

stopping <- do.call(rbind, lapply(split(keep[keep$active, ],
                                        keep[keep$active, c("arm", "terminal_adjusted", "screen")], drop = TRUE),
  function(x) data.frame(arm = x$arm[1L], terminal_adjusted = x$terminal_adjusted[1L], screen = x$screen[1L],
                         trials = nrow(x), no_recommendation = sum(x$no_recommendation),
                         stopped_before_54 = sum(x$no_recommendation == 1 & x$full == 0),
                         stopped_in_run_in = sum(x$no_recommendation == 1 & x$stopped_run_in == 1),
                         reached_54 = sum(x$no_recommendation_full))))
stopping <- stopping[order(stopping$screen, match(stopping$arm, arms), stopping$terminal_adjusted), ]
stopifnot(all(stopping$stopped_before_54 + stopping$reached_54 == stopping$no_recommendation))
write.csv(stopping, file.path(out, "eligibility_trial_stopping.csv"), row.names = FALSE)
print(stopping, row.names = FALSE)
