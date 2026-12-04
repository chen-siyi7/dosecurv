args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
read <- function(f) read.csv(file.path(out, f), stringsAsFactors = FALSE)
save <- function(rows, f) {
  writeLines(rows, file.path(out, f))
  cat(f, rows, "", sep = "\n")
}
number <- function(v, digits) {
  s <- sprintf(paste0("%.", digits, "f"), floor(10^digits * abs(v) + .5 + 1e-8) / 10^digits)
  if (v < 0 && as.numeric(s) != 0) sprintf("\\(-%s\\)", s) else s
}
interval <- function(z, scale, digits = 2L) {
  stopifnot(nrow(z) == 1L)
  v <- vapply(scale * c(z$estimate, z$lower, z$upper), number, character(1), digits = digits)
  sprintf("%s (%s, %s)", v[1L], v[2L], v[3L])
}

s <- read("refit_all_summary.csv")
stopifnot(nrow(s) == 4L, identical(s$cutoffs, rep(c("original", "calibrated"), each = 2L)),
          identical(s$score, rep(c("ordinary", "adjusted"), 2L)), all(s$fitted == 147L))
resolved <- read("refit_all_resolved.csv")
near_tie <- mapply(function(a, b) sum(abs(resolved$reranking_difference[resolved$cutoffs == a & resolved$score == b]) <= .001),
                   s$cutoffs, s$score)
stopifnot(identical(as.integer(table(factor(paste(resolved$cutoffs, resolved$score), paste(s$cutoffs, s$score)))),
                    s$resolved))
count <- function(label, v) paste0(label, " & ", paste(v, collapse = " & "), " \\\\")
share <- function(label, v) paste0(label, " & ", paste(vapply(100 * v, number, character(1), digits = 1L),
                                                       collapse = " & "), " \\\\")
save(c(
  "\\multicolumn{5}{@{}l}{Resolved gains over greedy} \\\\",
  count("\\quad No material gain", s$no_material_gain),
  count("\\quad Resolved gain in a null scenario", s$resolved_null_scenario),
  count("\\quad\\quad Eligibility larger", s$resolved_null_eligibility_larger),
  count("\\quad Resolved gain where a dose qualified", s$resolved_with_eligible_dose),
  count("\\quad\\quad Eligibility larger", s$resolved_with_eligible_dose_eligibility_larger),
  count("\\quad Reranking gain within 0.001 of greedy's", near_tie),
  count("\\quad Largest reranking gain at most 0.001 (all histories)", s$ranking_max_at_most_margin),
  "\\addlinespace",
  "\\multicolumn{5}{@{}l}{Negative one-cohort value} \\\\",
  count("\\quad Greedy negative, active scenario", s$greedy_negative_active),
  count("\\quad Every allowed assignment negative", s$all_negative),
  "\\addlinespace",
  "\\multicolumn{5}{@{}l}{Greedy withdrawal loss in those active scenarios (\\%)} \\\\",
  share("\\quad From acceptable doses", s$greedy_loss_acceptable_share),
  share("\\quad From the global toxicity stop", s$greedy_loss_global_stop_share),
  share("\\quad Forecasts withdrawing a dose other than the leader", s$greedy_loss_not_leader_share)),
  "refit_all_detail_table.tex")

b <- read("boundary_paired_intervals.csv")
v <- read("cost_validation_paired_intervals.csv")
pairs <- list(list("Calibrated minus original cutoffs", b, "calibrated", "original"),
              list("Cost \\(\\kappa=2.85\\) minus calibrated cutoffs", v, "cost_calibrated", "calibrated"))
groups <- c(clear_active = "Clear active", boundary_active = "Boundary active", toxicity_null = "Toxicity null",
            inactivity_null = "Inactivity null")
save(unlist(lapply(seq_along(pairs), function(k) {
  p <- pairs[[k]]
  pick <- function(g, m) p[[2L]][p[[2L]]$group == g & p[[2L]]$first == p[[3L]] & p[[2L]]$second == p[[4L]] &
                                   p[[2L]]$metric == m, ]
  c(if (k > 1L) "\\addlinespace", sprintf("\\multicolumn{4}{@{}l}{%s} \\\\", p[[1L]]),
    vapply(names(groups), function(g) {
      null <- endsWith(g, "null")
      paste0("\\quad ", groups[[g]], " & ", if (null) "" else interval(pick(g, "correct"), 100), " & ",
             interval(pick(g, "false_recommendation"), 100), " & ",
             if (null) "" else interval(pick(g, "loss"), 1000), " \\\\")
    }, character(1)))
})), "validation_contrast_table.tex")

terminal <- read("eligibility_trial_contrasts.csv")
allocation <- read("eligibility_trial_allocation_contrast.csv")
metrics <- c(acceptable = "Acceptable", correct = "Correct", near02 = "Near-optimal",
             loss = "Utility loss \\(\\times 10^3\\)", overdose_patients = "Above-limit patients")
scale <- c(acceptable = 100, correct = 100, near02 = 100, loss = 1000, overdose_patients = 1, overdose = 1)
pick <- function(x, contrast, screen, metric) x[x$contrast == contrast & x$screen == screen & x$family == "active" &
                                                  x$metric == metric, ]
save(unlist(lapply(c("original", "calibrated"), function(screen) c(
  if (screen == "calibrated") "\\addlinespace",
  sprintf("\\multicolumn{4}{@{}l}{%s cutoffs at completion} \\\\", c(original = "Original", calibrated = "Calibrated")[[screen]]),
  vapply(if (screen == "original") names(metrics) else names(metrics)[1:4], function(m) paste0("\\quad ", metrics[[m]], " & ", paste(
    interval(pick(allocation, "adjusted_allocation_ordinary_final", screen, m), scale[[m]]),
    interval(pick(terminal, "adjusted_value_terminal_only", screen, m), scale[[m]]),
    interval(pick(terminal, "adjusted_value_both", screen, m), scale[[m]]), sep = " & "), " \\\\"), character(1))))),
  "adjusted_contrast_table.tex")

paths <- read("matched_start_paths.csv")
paired <- read("matched_start_paired_contrasts.csv")
check <- read("matched_start_selection_checks.csv")
starts <- c(1L, 3L)
by_start <- function(f) vapply(starts, f, character(1))
display_count <- function(x) format(x, big.mark = ",", trim = TRUE)
ratio <- function(a, b) paste0(display_count(a), "/", display_count(b))
stage <- function(title) sprintf("\\multicolumn{3}{@{}l}{%s} \\\\", title)
at_three <- paths[paths$terminal_minimum == 3L, ]
stopifnot(nrow(at_three) == 2400L)
eligibility_count <- function(metric) by_start(function(start) {
  d <- check[check$start == start & check$anticipated == 3L, ]
  ratio(sum(d[[metric]]), sum(d$multiple_assignments))
})
replay_count <- by_start(function(start) {
  d <- at_three[at_three$start == start & at_three$enrolled == 30L, ]
  ratio(sum(d$replay_change), nrow(d))
})
acceptable_discordance <- by_start(function(start) {
  d <- at_three[at_three$start == start & at_three$active, ]
  zero <- d[d$anticipated == 0L, ]
  three <- d[d$anticipated == 3L, ]
  key <- c("case", "replicate")
  stopifnot(!anyDuplicated(zero[key]), !anyDuplicated(three[key]))
  both <- merge(zero, three, by = key, suffixes = c(".zero", ".three"))
  stopifnot(nrow(both) == nrow(zero), nrow(both) == nrow(three), nrow(both) == 360L)
  acceptable <- function(no_recommendation, false_recommendation) !no_recommendation & !false_recommendation
  ratio(sum(acceptable(both$no_recommendation.zero, both$false_recommendation.zero) !=
            acceptable(both$no_recommendation.three, both$false_recommendation.three)), nrow(both))
})
correct_change <- by_start(function(start) {
  d <- paired[paired$start == start & paired$case %in% c("lower_optimum", "upper_optimum", "boundary_active") &
                paired$metric == "correct", ]
  stopifnot(nrow(d) == 3L, all(d$n == 120L))
  est <- mean(d$estimate)
  se <- sqrt(sum(d$variance)) / 3
  interval(data.frame(estimate = est, lower = est - 1.96 * se, upper = est + 1.96 * se), 100)
})
lower_optimum <- function(f) by_start(function(start) {
  d <- at_three[at_three$start == start & at_three$case == "lower_optimum" & at_three$anticipated == 3L, ]
  stopifnot(nrow(d) == 120L)
  as.character(sum(f(d)))
})
save(c(
  stage("All five profiles"),
  count("Cohort proposal changed by anticipating three observations", eligibility_count("changed")),
  count("Forecast weight checks kept the greedy proposal", eligibility_count("weight_failure")),
  count("Final choice changed by the observation requirement", replay_count),
  "\\addlinespace",
  stage("Three active profiles, anticipating three versus zero observations"),
  count("Pairs with different acceptable-recommendation status", acceptable_discordance),
  count("Difference in correct selection (points)", correct_change),
  "\\addlinespace",
  stage("Lower optimum, 120 trials per start with three observations anticipated"),
  count("Tried dose 1", lower_optimum(function(d) !d$never_optimal)),
  count("Reached 30 patients", lower_optimum(function(d) d$enrolled == 30L)),
  count("Recommended dose 1", lower_optimum(function(d) d$correct))
), "matched_start_table.tex")

pooled <- read("eligibility_followup_paired_contrasts.csv")
profiles <- read("eligibility_followup_paired_by_profile.csv")
profile_names <- c(lower_optimum = "Lower optimum", upper_optimum = "Upper optimum", boundary_active = "Boundary optimum")
forecast_row <- function(data, label, reference, screen) {
  fields <- expand.grid(metric = c("near02", "overdose_patients"), start = starts)
  scale <- c(near02 = 100, overdose_patients = 1)
  cells <- vapply(seq_len(nrow(fields)), function(i) {
    x <- data[data$reference == reference & data$planning_screen == screen & data$start == fields$start[i] &
                data$metric == fields$metric[i], ]
    stopifnot(nrow(x) == 1L)
    v <- vapply(scale[[x$metric]] * c(x$estimate, x$lower, x$upper), number, character(1), digits = 2L)
    if (x$changed_outcome == 0L) v[1L] else sprintf("\\shortstack{%s \\\\ (%s, %s)}", v[1L], v[2L], v[3L])
  }, character(1))
  count(label, cells)
}
cutoff_names <- c(calibrated = "Calibrated cutoffs", original = "Original cutoffs")
updated_rows <- lapply(names(cutoff_names), function(screen) c(
  if (screen == "original") "\\addlinespace",
  sprintf("\\multicolumn{5}{@{}l}{Update eligibility with %s} \\\\", tolower(cutoff_names[[screen]])),
  vapply(names(profile_names), function(profile)
    forecast_row(profiles[profiles$case == profile, ], profile_names[[profile]], "fixed3", screen), character(1)),
  forecast_row(pooled, "Active-profile mean", "fixed3", screen)
))
observation_rows <- vapply(names(cutoff_names), function(screen)
  forecast_row(pooled, cutoff_names[[screen]], "updated0", screen), character(1))
save(c(unlist(updated_rows), "\\addlinespace",
       "\\multicolumn{5}{@{}l}{Anticipate three observations, active-profile means} \\\\",
       observation_rows), "eligibility_followup_table.tex")

exposure <- read("eligibility_trial_exposure_pooled.csv")
capped <- read("eligibility_trial_exposure_contrasts.csv")
endpoints <- c(acceptable = "Acceptable", correct = "Correct", near02 = "Near-optimal", loss = "Utility loss \\(\\times 10^3\\)")
scales <- c(acceptable = 100, correct = 100, near02 = 100, loss = 1000)
mixture_rows <- function(source, label, per_profile) {
  vapply(seq_along(endpoints), function(i) {
    metric <- names(endpoints)[i]
    field <- if (per_profile && metric != "acceptable") paste0(metric, "_vs_best") else metric
    rows <- source[source$screen == "original" & source$minimum == 3L & source$metric == field, ]
    cells <- c(interval(rows[rows$arm == "plain3" & !rows$adjusted, ], scales[[metric]]),
               interval(rows[rows$arm == "joint3" & rows$adjusted, ], scales[[metric]]))
    count(if (i == 1L) label else "", c(endpoints[[metric]], cells))
  }, character(1))
}
save(c(mixture_rows(exposure, "Pooled exposure match", FALSE), "\\addlinespace",
       mixture_rows(capped, "Best mixture in each profile", TRUE)), "matched_exposure_table.tex")

cost <- read("eligibility_trial_cost_contrasts.csv")
names(metrics)[5L] <- "overdose"
blocks <- list(
  list("Final rule only, on the ordinary-lookahead paths",
       c("\\(\\kappa=1\\) minus original cutoffs", "\\(\\kappa=1\\) minus calibrated cutoffs",
         "\\(\\kappa=2.85\\) minus calibrated cutoffs"),
       c("cost_final_vs_original_screen_on_ordinary_lookahead", "cost_final_vs_calibrated_screen_on_ordinary_lookahead",
         "calibrated_cost_final_vs_calibrated_screen_on_ordinary_lookahead")),
  list("Cost lookahead and cost at completion",
       c("\\(\\kappa=1\\) minus ordinary lookahead, same final cost", "\\(\\kappa=1\\) minus ordinary lookahead, calibrated cutoffs",
         "\\(\\kappa=2.85\\) minus ordinary lookahead, calibrated cutoffs"),
       c("cost_lookahead_vs_ordinary_lookahead_cost_final", "cost_design_vs_ordinary_lookahead_calibrated_screen",
         "calibrated_cost_design_vs_ordinary_lookahead_calibrated_screen")))
save(unlist(lapply(seq_along(blocks), function(k) {
  b <- blocks[[k]]
  c(if (k > 1L) "\\midrule", sprintf("%s & %s \\\\", b[[1L]], paste(b[[2L]], collapse = " & ")), "\\midrule",
    vapply(if (k == 1L) names(metrics)[1:4] else names(metrics), function(m) paste0(metrics[[m]], " & ", paste(vapply(b[[3L]], function(a)
      interval(cost[cost$contrast == a & cost$family == "active" & cost$metric == m, ], scale[[m]]), character(1)),
      collapse = " & "), " \\\\"), character(1)))
})), "cost_contrast_table.tex")
