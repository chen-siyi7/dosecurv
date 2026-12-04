args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
read <- function(key) read.csv(gzfile(file.path(out, paste0("eligibility_followup_", key, ".csv.gz"))),
                               colClasses = c(dose_path = "character"), stringsAsFactors = FALSE)
plan <- readRDS(file.path(out, "eligibility_followup_definition.rds"))
reference_plan <- readRDS(file.path(out, "eligibility_followup_reference_definition.rds"))
stopifnot(identical(plan$seeds, reference_plan$seeds), identical(plan$profiles, reference_plan$profiles),
          reference_plan$replicates == plan$replicates)
lookahead <- read("paths")
reference <- read("reference_paths")
reference$multiple_allowed <- NULL
decisions <- read.csv(gzfile(file.path(out, "eligibility_followup_decisions.csv.gz")), stringsAsFactors = FALSE)
departed <- unique(subset(decisions, updated3 != greedy)[c("case", "replicate", "start", "planning_screen")])
departed$departed <- TRUE
same <- merge(subset(lookahead, policy == "updated3"), departed, all.x = TRUE)
same <- subset(same, is.na(departed))
same <- merge(same, subset(reference, policy == "greedy"),
              by = c("case", "replicate", "start", "final_screen", "terminal_minimum"), suffixes = c("", ".greedy"))
for (v in c("dose_path", "stop_detail", "selected", "near02", "loss", "overdose_patients", "enrolled", "ranked"))
  stopifnot(identical(same[[v]], same[[paste0(v, ".greedy")]]))
message("Set-updated paths that never departed from greedy, all equal to greedy: ",
        nrow(unique(same[c("case", "replicate", "start", "planning_screen")])))
lookahead <- subset(lookahead, final_screen == planning_screen & terminal_minimum == 3L)
reference <- subset(reference, terminal_minimum == 3L)
reference$planning_screen <- reference$final_screen
x <- rbind(lookahead, reference[names(lookahead)])
x$acceptable <- 1L - x$no_recommendation - x$false_recommendation
x$tried_optimum <- 1 - x$never_optimal
x$cutoffs <- x$planning_screen
policies <- c(greedy = "Greedy", probability_best = "Probability-best", fixed3 = "Lookahead, set fixed",
              updated0 = "Lookahead, set updated, zero observations",
              updated3 = "Lookahead, set updated")
count <- table(x$case, x$start, x$cutoffs, x$policy)
stopifnot(all(count == plan$replicates), setequal(unique(x$policy), names(policies)),
          !anyDuplicated(x[c("case", "replicate", "start", "cutoffs", "policy")]))

metrics <- c("near02", "correct", "acceptable", "loss", "overdose_patients", "false_recommendation",
             "no_recommendation", "enrolled", "tried_optimum")
keys <- c("case", "active", "start", "cutoffs", "policy")
summary <- do.call(rbind, lapply(split(x, interaction(x[keys], drop = TRUE, lex.order = TRUE)), function(z) {
  y <- z[1L, keys]
  y$n <- nrow(z)
  for (m in metrics) y[[m]] <- mean(z[[m]])
  y$false_count <- sum(z$false_recommendation)
  y$reached_cap <- sum(z$enrolled == plan$settings$N_trial)
  y
}))
rownames(summary) <- NULL
archived <- read.csv(file.path(out, "eligibility_followup_summary.csv"), stringsAsFactors = FALSE)
archived$cutoffs <- archived$planning_screen
check <- merge(summary, archived, by = c("case", "start", "cutoffs", "policy"), suffixes = c("", ".archived"))
stopifnot(nrow(check) == nrow(archived))
for (m in c("near02", "correct", "acceptable", "loss", "overdose_patients", "false_recommendation", "enrolled"))
  stopifnot(max(abs(check[[m]] - check[[paste0(m, ".archived")]])) < 1e-12)
write.csv(summary, file.path(out, "eligibility_followup_reference_summary.csv"), row.names = FALSE)

pair <- c("case", "active", "start", "cutoffs", "replicate")
comparisons <- rbind(c("updated3", "greedy"), c("fixed3", "greedy"), c("updated3", "probability_best"))
contrast_metrics <- c("near02", "correct", "acceptable", "loss", "overdose_patients", "tried_optimum")
contrasts <- do.call(rbind, lapply(seq_len(nrow(comparisons)), function(k) {
  a <- subset(x, policy == comparisons[k, 1L])
  b <- subset(x, policy == comparisons[k, 2L])
  m <- merge(a[c(pair, contrast_metrics)], b[c(pair, contrast_metrics)], by = pair, suffixes = c(".a", ".b"))
  stopifnot(nrow(m) == nrow(a), nrow(m) == nrow(b))
  m <- subset(m, active)
  do.call(rbind, lapply(split(m, interaction(m[c("start", "cutoffs")], drop = TRUE)), function(d) {
    do.call(rbind, lapply(contrast_metrics, function(metric) {
      diff <- d[[paste0(metric, ".a")]] - d[[paste0(metric, ".b")]]
      values <- split(diff, d$case)
      stopifnot(length(values) == 3L, length(unique(lengths(values))) == 1L)
      by_profile <- vapply(values, mean, numeric(1))
      profile_se <- vapply(values, function(v) sd(v) / sqrt(length(v)), numeric(1))
      est <- mean(by_profile)
      se <- sqrt(sum(profile_se^2)) / length(values)
      rbind(data.frame(policy = comparisons[k, 1L], reference = comparisons[k, 2L], start = d$start[1L],
                       cutoffs = d$cutoffs[1L], metric = metric, case = names(values),
                       estimate = by_profile, lower = by_profile - qnorm(.975) * profile_se,
                       upper = by_profile + qnorm(.975) * profile_se, row.names = NULL),
            data.frame(policy = comparisons[k, 1L], reference = comparisons[k, 2L], start = d$start[1L],
                       cutoffs = d$cutoffs[1L], metric = metric, case = "active_mean",
                       estimate = est, lower = est - qnorm(.975) * se, upper = est + qnorm(.975) * se))
    }))
  }))
}))
rownames(contrasts) <- NULL
write.csv(contrasts, file.path(out, "eligibility_followup_reference_contrasts.csv"), row.names = FALSE)

half_up <- function(v, digits) sprintf(paste0("%.", digits, "f"), floor(10^digits * v + .5 + 1e-8) / 10^digits)
number <- function(v, digits) {
  s <- half_up(abs(v), digits)
  if (v < 0 && as.numeric(s) != 0) sprintf("\\(-%s\\)", s) else s
}
profiles <- c(lower_optimum = "Lower optimum", upper_optimum = "Upper optimum",
              boundary_active = "Boundary optimum")
order <- c("greedy", "probability_best", "fixed3", "updated3")
short <- c(greedy = "Greedy", probability_best = "Probability-best", fixed3 = "Set fixed",
           updated3 = "Set updated")
cell <- function(case, start, policy, cutoff = "calibrated") {
  z <- summary[summary$case == case & summary$start == start & summary$policy == policy &
                 summary$cutoffs == cutoff, ]
  stopifnot(nrow(z) == 1L)
  c(half_up(100 * z$near02, 1), half_up(100 * z$tried_optimum, 1), half_up(z$overdose_patients, 2))
}
rows <- unlist(lapply(names(profiles), function(case) {
  c(sprintf("\\multicolumn{7}{@{}l}{%s} \\\\", profiles[[case]]),
    vapply(order, function(p) paste0("\\quad ", short[[p]], " & ",
                                     paste(c(cell(case, 1L, p), cell(case, 3L, p)), collapse = " & "), " \\\\"),
           character(1)), if (case != tail(names(profiles), 1L)) "\\addlinespace")
}))
nulls <- c(toxicity_null = "Toxicity null", inactivity_null = "Inactivity null")
false_cell <- function(case, start, policy) {
  z <- summary[summary$case == case & summary$start == start & summary$policy == policy &
                 summary$cutoffs == "calibrated", ]
  stopifnot(nrow(z) == 1L)
  as.character(z$false_count)
}
null_rows <- c("\\addlinespace", "\\multicolumn{7}{@{}l}{False recommendations in 240 null-profile trials, toxicity null and inactivity null} \\\\",
               vapply(order, function(p) paste0("\\quad ", short[[p]], " & \\multicolumn{3}{c}{",
                                                paste(vapply(names(nulls), false_cell, character(1), start = 1L, policy = p), collapse = " and "),
                                                "} & \\multicolumn{3}{c@{}}{",
                                                paste(vapply(names(nulls), false_cell, character(1), start = 3L, policy = p), collapse = " and "),
                                                "} \\\\"), character(1)))
writeLines(c(rows, null_rows), file.path(out, "eligibility_followup_reference_table.tex"))
cat(c(rows, null_rows), sep = "\n")

ci <- function(policy, reference, start, cutoff, metric, case = "active_mean", scale = 100, digits = 2L,
               stack = FALSE) {
  z <- contrasts[contrasts$policy == policy & contrasts$reference == reference & contrasts$start == start &
                   contrasts$cutoffs == cutoff & contrasts$metric == metric & contrasts$case == case, ]
  stopifnot(nrow(z) == 1L)
  v <- vapply(scale * c(z$estimate, z$lower, z$upper), number, character(1), digits = digits)
  if (z$estimate == 0 && z$lower == 0 && z$upper == 0) return(v[1L])
  if (stack) sprintf("\\shortstack{%s \\\\ (%s, %s)}", v[1L], v[2L], v[3L]) else sprintf("%s (%s, %s)", v[1L], v[2L], v[3L])
}
labels <- list(c("updated3", "greedy", "Set updated minus greedy"),
               c("fixed3", "greedy", "Set fixed minus greedy"),
               c("updated3", "probability_best", "Set updated minus probability-best"))
block <- function(cutoff, stack) vapply(labels, function(l) paste0(if (stack) "" else "\\quad ", l[3L], " & ",
  paste(c(ci(l[1L], l[2L], 1L, cutoff, "near02", stack = stack),
          ci(l[1L], l[2L], 1L, cutoff, "overdose_patients", scale = 1, stack = stack),
          ci(l[1L], l[2L], 3L, cutoff, "near02", stack = stack),
          ci(l[1L], l[2L], 3L, cutoff, "overdose_patients", scale = 1, stack = stack)), collapse = " & "),
  " \\\\"), character(1))
main_rows <- c("\\multicolumn{5}{@{}l}{Against greedy and probability-best, calibrated cutoffs, active-profile means} \\\\",
               block("calibrated", TRUE))
writeLines(main_rows, file.path(out, "eligibility_followup_reference_main_rows.tex"))
cat(main_rows, sep = "\n")
contrast_rows <- block("original", TRUE)
writeLines(contrast_rows, file.path(out, "eligibility_followup_reference_contrast_table.tex"))
cat(contrast_rows, sep = "\n")

departures <- do.call(rbind, lapply(split(decisions, interaction(decisions[c("planning_screen", "start", "case")],
                                                                     drop = TRUE, lex.order = TRUE)), function(d) {
  data.frame(cutoffs = d$planning_screen[1L], start = d$start[1L], case = d$case[1L], decisions = nrow(d),
             no_dose_eligible = sum(d$eligible_now == 0L), weight_failure = sum(d$weight_failure),
             fixed_departs = sum(d$fixed3 != d$greedy), fixed_higher = sum(d$fixed3 > d$greedy),
             updated_departs = sum(d$updated3 != d$greedy), updated_higher = sum(d$updated3 > d$greedy))
}))
rownames(departures) <- NULL
stopifnot(all(decisions$fixed3[decisions$eligible_now == 0L] == decisions$greedy[decisions$eligible_now == 0L]))
write.csv(departures, file.path(out, "eligibility_followup_reference_departures.csv"), row.names = FALSE)
print(aggregate(cbind(decisions, fixed_departs, updated_departs, updated_higher) ~ cutoffs + start, departures, sum))
