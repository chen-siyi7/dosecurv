options(width = 200)
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, length(args) == 3L || args[4L] == "smoke")
run <- args[1L]
results <- args[2L]
out <- args[3L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read <- function(file) read.csv(gzfile(file), colClasses = c(dose_path = "character"),
                                stringsAsFactors = FALSE)
plan <- readRDS(file.path(run, "eligibility_extension_definition.rds"))
followup <- readRDS(file.path(results, "eligibility_followup_definition.rds"))
reference_plan <- readRDS(file.path(results, "eligibility_followup_reference_definition.rds"))
stopifnot(plan$smoke == (length(args) == 4L), identical(plan$profiles, followup$profiles),
          identical(reference_plan$seeds, followup$seeds))
paths <- read(file.path(run, "eligibility_extension_paths.csv.gz"))
decisions <- read.csv(gzfile(file.path(run, "eligibility_extension_decisions.csv.gz")),
                      stringsAsFactors = FALSE)
archived_reference <- read(file.path(results, "eligibility_followup_reference_paths.csv.gz"))
archived_reference$multiple_allowed <- NULL

layout <- plan$layout
old <- layout$case[layout$part == "B"]
new <- layout$case[layout$part == "A"]
lookahead_arms <- plan$arms$arm

reference <- rbind(
  subset(paths, policy %in% plan$references)[names(archived_reference)],
  archived_reference[archived_reference$case %in% old &
                       archived_reference$replicate %in% paths$replicate[paths$part == "B"], ])
stopifnot(!anyDuplicated(reference[c("case", "replicate", "start", "policy", "final_screen",
                                     "terminal_minimum")]))

id <- c("case", "replicate", "start", "final_screen", "terminal_minimum")
same <- merge(subset(paths, policy %in% lookahead_arms & n_departures == 0L),
              subset(reference, policy == "greedy"), by = id, suffixes = c("", ".greedy"))
stopifnot(nrow(same) == sum(paths$policy %in% lookahead_arms & paths$n_departures == 0L))
for (v in c("dose_path", "stop_detail", "selected", "near02", "loss", "overdose_patients", "enrolled", "ranked"))
  stopifnot(identical(same[[v]], same[[paste0(v, ".greedy")]]))
equal_paths <- nrow(unique(same[c("case", "replicate", "start", "planning_screen", "policy")]))
all_paths <- nrow(unique(subset(paths, policy %in% lookahead_arms)[c("case", "replicate", "start",
                                                                     "planning_screen", "policy")]))

x <- subset(paths, policy %in% lookahead_arms & final_screen == planning_screen & terminal_minimum == 3L)
r <- subset(reference, terminal_minimum == 3L)
r$planning_screen <- r$final_screen
common <- intersect(names(x), names(r))
x <- rbind(x[common], r[common])
x$cutoffs <- x$planning_screen
x$acceptable <- 1L - x$no_recommendation - x$false_recommendation
x$tried_optimum <- 1 - x$never_optimal
x$stopped_no_allowed <- as.integer(x$stop_detail == "no_allowed_dose")
x$group <- ifelse(x$case %in% new, "new", "followup")
replicates <- setNames(layout$replicates, layout$case)
count <- table(x$case, x$start, x$cutoffs, x$policy)
for (case in layout$case) stopifnot(all(count[case, , , ] == replicates[[case]]))
stopifnot(!anyDuplicated(x[c("case", "replicate", "start", "cutoffs", "policy")]))

metrics <- c("near02", "correct", "acceptable", "loss", "overdose_patients", "false_recommendation",
             "no_recommendation", "stopped_no_allowed", "enrolled", "tried_optimum")
keys <- c("group", "case", "active", "start", "cutoffs", "policy")
summary <- do.call(rbind, lapply(split(x, interaction(x[keys], drop = TRUE, lex.order = TRUE)), function(z) {
  y <- z[1L, keys]
  y$n <- nrow(z)
  for (m in metrics) y[[m]] <- mean(z[[m]])
  y$false_count <- sum(z$false_recommendation)
  y$reached_cap <- sum(z$enrolled == plan$settings$N_trial)
  y
}))
rownames(summary) <- NULL
write.csv(summary, file.path(out, "eligibility_extension_summary.csv"), row.names = FALSE)

pair <- c("group", "case", "active", "start", "cutoffs", "replicate")
comparisons <- rbind(
  c("updated3", "fixed3"), c("updated3", "greedy"), c("updated3", "probability_best"),
  c("fixed3", "greedy"), c("fixed3", "probability_best"),
  c("fixed3_m0", "greedy"), c("fixed3_m2", "greedy"), c("updated3_m0", "greedy"),
  c("updated3_m2", "greedy"), c("updated3_m0", "probability_best"), c("updated3_m2", "probability_best"),
  c("fixed3_m0", "fixed3"), c("fixed3_m2", "fixed3"),
  c("updated3_m0", "updated3"), c("updated3_m2", "updated3"), c("updated3", "updated0"))
contrast_metrics <- c("near02", "correct", "acceptable", "loss", "overdose_patients", "tried_optimum",
                      "no_recommendation")
contrasts <- do.call(rbind, lapply(seq_len(nrow(comparisons)), function(k) {
  a <- subset(x, policy == comparisons[k, 1L])
  b <- subset(x, policy == comparisons[k, 2L])
  m <- merge(a[c(pair, contrast_metrics)], b[c(pair, contrast_metrics)], by = pair, suffixes = c(".a", ".b"))
  stopifnot(nrow(m) == nrow(a), nrow(m) == nrow(b))
  m <- subset(m, active)
  do.call(rbind, lapply(split(m, interaction(m[c("group", "start", "cutoffs")], drop = TRUE)), function(d) {
    do.call(rbind, lapply(contrast_metrics, function(metric) {
      diff <- d[[paste0(metric, ".a")]] - d[[paste0(metric, ".b")]]
      values <- split(diff, d$case)
      stopifnot(length(unique(lengths(values))) == 1L)
      by_profile <- vapply(values, mean, numeric(1))
      profile_se <- vapply(values, function(v) sd(v) / sqrt(length(v)), numeric(1))
      est <- mean(by_profile)
      se <- sqrt(sum(profile_se^2)) / length(values)
      base <- data.frame(policy = comparisons[k, 1L], reference = comparisons[k, 2L], group = d$group[1L],
                         start = d$start[1L], cutoffs = d$cutoffs[1L], metric = metric)
      rbind(cbind(base, data.frame(case = names(values), estimate = by_profile,
                                   lower = by_profile - qnorm(.975) * profile_se,
                                   upper = by_profile + qnorm(.975) * profile_se, row.names = NULL)),
            cbind(base, data.frame(case = paste0(d$group[1L], "_mean"), estimate = est,
                                   lower = est - qnorm(.975) * se, upper = est + qnorm(.975) * se)))
    }))
  }))
}))
rownames(contrasts) <- NULL
write.csv(contrasts, file.path(out, "eligibility_extension_contrasts.csv"), row.names = FALSE)

arm_paths <- subset(paths, policy %in% lookahead_arms & final_screen == planning_screen & terminal_minimum == 3L)
arm_paths$group <- ifelse(arm_paths$case %in% new, "new", "followup")
departures <- aggregate(cbind(n_decisions, n_departures, n_up, n_weight_failure) ~ group + cutoffs + start + policy,
                        transform(arm_paths, cutoffs = planning_screen), sum)
departures$departure_rate <- departures$n_departures / departures$n_decisions
departures$trials_with_departure <- aggregate(n_departures ~ group + cutoffs + start + policy,
                                              transform(arm_paths, cutoffs = planning_screen),
                                              function(v) mean(v > 0))$n_departures
write.csv(departures, file.path(out, "eligibility_extension_departures.csv"), row.names = FALSE)

fresh <- subset(decisions, !cache_hit)
q <- function(v) c(n = length(v), median = median(v), p95 = unname(quantile(v, .95)), mean = mean(v),
                   max = max(v))
standalone <- subset(arm_paths, policy == "updated3")
greedy_paths <- subset(paths, policy == "greedy" & final_screen == "calibrated" & terminal_minimum == 3L)
timing <- rbind(
  data.frame(quantity = "seconds per forecast decision", t(q(fresh$seconds))),
  data.frame(quantity = "forecast seconds per set-updated trial", t(q(standalone$forecast_seconds))),
  data.frame(quantity = "seconds per greedy trial (no forecast)", t(q(greedy_paths$path_seconds))))
write.csv(timing, file.path(out, "eligibility_extension_timing.csv"), row.names = FALSE)

pct <- function(v) sprintf("%.1f", 100 * v)
show <- function(pol, ref, grp, cut, met, scale = 100, digits = 1) {
  z <- contrasts[contrasts$policy == pol & contrasts$reference == ref & contrasts$group == grp &
                   contrasts$cutoffs == cut & contrasts$metric == met, ]
  if (!nrow(z)) return(character(0))
  z <- z[order(z$case != paste0(grp, "_mean"), z$case, z$start), ]
  sprintf("  %-18s start %d: %7s (%s, %s)", z$case, z$start, formatC(scale * z$estimate, format = "f", digits = digits),
          formatC(scale * z$lower, format = "f", digits = digits), formatC(scale * z$upper, format = "f", digits = digits))
}
digest <- c(
  sprintf("Lookahead paths that never departed from greedy and equal the greedy path: %d of %d",
          equal_paths, all_paths),
  "", "Near-optimal selection by profile, start and policy, calibrated cutoffs (%):",
  capture.output(print(reshape(subset(summary, cutoffs == "calibrated" & active &
                                         policy %in% c("greedy", "probability_best", "fixed3", "updated3"),
                                       c("case", "start", "policy", "near02")),
                               idvar = c("case", "start"), timevar = "policy", direction = "wide"),
                       row.names = FALSE, digits = 3)),
  "", "Above-limit patients per trial, calibrated cutoffs:",
  capture.output(print(reshape(subset(summary, cutoffs == "calibrated" & active &
                                         policy %in% c("greedy", "probability_best", "fixed3", "updated3"),
                                       c("case", "start", "policy", "overdose_patients")),
                               idvar = c("case", "start"), timevar = "policy", direction = "wide"),
                       row.names = FALSE, digits = 3)),
  "", "No recommendation and stops with no allowed dose, set updated, calibrated cutoffs (%):",
  capture.output(print(transform(subset(summary, cutoffs == "calibrated" & active & policy == "updated3",
                                        c("case", "start", "no_recommendation", "stopped_no_allowed")),
                                 no_recommendation = pct(no_recommendation),
                                 stopped_no_allowed = pct(stopped_no_allowed)), row.names = FALSE)))
for (cut in c("calibrated", "original")) {
  for (cmp in list(c("updated3", "fixed3"), c("updated3", "greedy"), c("fixed3", "greedy"),
                   c("updated3", "probability_best"))) {
    digest <- c(digest, "", sprintf("%s minus %s, %s cutoffs: near-optimal (points)", cmp[1], cmp[2], cut),
                show(cmp[1], cmp[2], "new", cut, "near02"), show(cmp[1], cmp[2], "followup", cut, "near02"),
                sprintf("%s minus %s, %s cutoffs: above-limit patients", cmp[1], cmp[2], cut),
                show(cmp[1], cmp[2], "new", cut, "overdose_patients", 1, 2),
                show(cmp[1], cmp[2], "followup", cut, "overdose_patients", 1, 2),
                sprintf("%s minus %s, %s cutoffs: utility loss (x 1000)", cmp[1], cmp[2], cut),
                show(cmp[1], cmp[2], "new", cut, "loss", 1000), show(cmp[1], cmp[2], "followup", cut, "loss", 1000),
                sprintf("%s minus %s, %s cutoffs: acceptable recommendation (points)", cmp[1], cmp[2], cut),
                show(cmp[1], cmp[2], "new", cut, "acceptable"), show(cmp[1], cmp[2], "followup", cut, "acceptable"),
                sprintf("%s minus %s, %s cutoffs: no recommendation (points)", cmp[1], cmp[2], cut),
                show(cmp[1], cmp[2], "new", cut, "no_recommendation"),
                show(cmp[1], cmp[2], "followup", cut, "no_recommendation"))
  }
}
digest <- c(digest, "", "updated3 minus updated0 (anticipating three observations), new profiles: near-optimal (points)",
            show("updated3", "updated0", "new", "calibrated", "near02"),
            show("updated3", "updated0", "new", "original", "near02"))
for (p in c("fixed3_m0", "fixed3_m2", "updated3_m0", "updated3_m2")) {
  base <- sub("_m[02]$", "", p)
  for (g in c("new", "followup")) {
    z <- subset(contrasts, policy == p & reference %in% c("greedy", base) & group == g &
                  cutoffs == "calibrated" & metric %in% c("near02", "overdose_patients") &
                  case == paste0(g, "_mean"))
    digest <- c(digest, "", sprintf("Margin arm %s, %s profiles, calibrated cutoffs (group means):", p, g),
                sprintf("  minus %-16s %-17s start %d: %7.3f (%.3f, %.3f)", z$reference, z$metric, z$start,
                        z$estimate, z$lower, z$upper))
  }
}
digest <- c(digest, "", "Departures from greedy at multiple-allowed decisions:",
            capture.output(print(transform(departures, departure_rate = round(departure_rate, 3),
                                           trials_with_departure = round(trials_with_departure, 3)),
                                 row.names = FALSE)),
            "", "False recommendations in null profiles (counts of 240), by arm:",
            capture.output(print(reshape(subset(summary, !active, c("case", "start", "cutoffs", "policy", "false_count")),
                                         idvar = c("case", "start", "cutoffs"), timevar = "policy",
                                         direction = "wide"), row.names = FALSE)),
            "", "Computing time (seconds):", capture.output(print(timing, row.names = FALSE, digits = 3)))
writeLines(digest, file.path(out, "eligibility_extension_digest.txt"))
cat(digest, sep = "\n")

half_up <- function(v, digits) sprintf(paste0("%.", digits, "f"), floor(10^digits * v + .5 + 1e-8) / 10^digits)
number <- function(v, digits) {
  s <- half_up(abs(v), digits)
  if (v < 0 && as.numeric(s) != 0) sprintf("\\(-%s\\)", s) else s
}
names_new <- c(top_optimum = "Top optimum", upper_toxic_top = "Toxic top dose",
               middle_optimum = "Middle optimum", plateau_second = "Second-dose optimum")
stacked <- function(z, scale, digits) {
  if (z$lower == z$upper && z$estimate == 0) return(number(0, digits))
  sprintf("\\shortstack{%s \\\\ (%s, %s)}", number(scale * z$estimate, digits),
          number(scale * z$lower, digits), number(scale * z$upper, digits))
}
inline <- function(z, scale, digits) {
  if (z$lower == z$upper && z$estimate == 0) return(number(0, digits))
  sprintf("%s (%s, %s)", number(scale * z$estimate, digits), number(scale * z$lower, digits),
          number(scale * z$upper, digits))
}
contrast_cell <- function(pol, ref, case, start, metric, cut = "calibrated", form = stacked) {
  z <- contrasts[contrasts$policy == pol & contrasts$reference == ref & contrasts$cutoffs == cut &
                   contrasts$case == case & contrasts$start == start & contrasts$metric == metric, ]
  stopifnot(nrow(z) == 1L)
  switch(metric, overdose_patients = form(z, 1, 2), loss = form(z, 1000, 1), form(z, 100, 1))
}
contrast_row <- function(label, pol, ref, case, start, cut) {
  cells <- vapply(c("near02", "loss", "overdose_patients"),
                  function(metric) contrast_cell(pol, ref, case, start, metric, cut, inline), character(1))
  paste0(label, " & ", paste(cells, collapse = " & "), " \\\\")
}
block <- function(title, pol, ref, start, cut) {
  c(sprintf("\\multicolumn{4}{@{}l}{%s, start at dose %d} \\\\", title, start),
    vapply(c(names(names_new), "new_mean"), function(case) {
      contrast_row(paste0("\\quad ", if (case == "new_mean") "Four-profile mean" else names_new[[case]]),
                   pol, ref, case, start, cut)
    }, character(1)))
}
contrast_table <- function(cut) {
  c(block("Set updated minus greedy", "updated3", "greedy", 1L, cut), "\\addlinespace",
    block("Set updated minus greedy", "updated3", "greedy", 3L, cut), "\\addlinespace",
    block("Set updated minus probability-best", "updated3", "probability_best", 1L, cut), "\\addlinespace",
    block("Set updated minus probability-best", "updated3", "probability_best", 3L, cut), "\\addlinespace",
    "\\multicolumn{4}{@{}l}{Set fixed minus greedy, four-profile mean} \\\\",
    vapply(c(1L, 3L), function(start)
      contrast_row(sprintf("\\quad Start at dose %d", start), "fixed3", "greedy", "new_mean", start, cut),
      character(1)))
}
main_rows <- contrast_table("calibrated")
writeLines(main_rows, file.path(out, "eligibility_extension_main_rows.tex"))
writeLines(contrast_table("original"), file.path(out, "eligibility_extension_original_rows.tex"))

names_followup <- c(lower_optimum = "Lower optimum", upper_optimum = "Upper optimum",
                    boundary_active = "Boundary optimum", followup_mean = "Active-profile mean")
followup_loss_rows <- unlist(lapply(c(1L, 3L), function(start) {
  c(sprintf("\\multicolumn{3}{@{}l}{Start at dose %d} \\\\", start),
    vapply(names(names_followup), function(case) {
      cells <- vapply(c("greedy", "probability_best"),
                      function(ref) contrast_cell("updated3", ref, case, start, "loss", form = inline), character(1))
      paste0("\\quad ", names_followup[[case]], " & ", paste(cells, collapse = " & "), " \\\\")
    }, character(1)),
    if (start == 1L) "\\addlinespace")
}))
writeLines(unname(followup_loss_rows), file.path(out, "eligibility_extension_followup_loss_rows.tex"))

order <- c("greedy", "probability_best", "fixed3", "updated3")
short <- c(greedy = "Greedy", probability_best = "Probability-best", fixed3 = "Set fixed",
           updated3 = "Set updated")
rate_cell <- function(case, start, policy) {
  z <- summary[summary$case == case & summary$start == start & summary$policy == policy &
                 summary$cutoffs == "calibrated", ]
  stopifnot(nrow(z) == 1L)
  c(half_up(100 * z$near02, 1), half_up(100 * z$tried_optimum, 1), half_up(z$overdose_patients, 2),
    half_up(100 * z$no_recommendation, 1))
}
rate_rows <- unlist(lapply(names(names_new), function(case) {
  c(sprintf("\\multicolumn{9}{@{}l}{%s} \\\\", names_new[[case]]),
    vapply(order, function(p) paste0("\\quad ", short[[p]], " & ",
                                     paste(c(rate_cell(case, 1L, p), rate_cell(case, 3L, p)), collapse = " & "),
                                     " \\\\"), character(1)),
    if (case != tail(names(names_new), 1L)) "\\addlinespace")
}))
writeLines(rate_rows, file.path(out, "eligibility_extension_rates_table.tex"))

margin_cell <- function(pol, group, start) {
  z <- contrasts[contrasts$policy == pol & contrasts$reference == "greedy" & contrasts$cutoffs == "calibrated" &
                   contrasts$case == paste0(group, "_mean") & contrasts$start == start &
                   contrasts$metric == "near02", ]
  d <- departures[departures$policy == pol & departures$group == group & departures$cutoffs == "calibrated" &
                    departures$start == start, ]
  stopifnot(nrow(z) == 1L, nrow(d) == 1L)
  c(inline(z, 100, 1), half_up(100 * d$departure_rate, 1))
}
margin_labels <- c(fixed3 = "Set fixed", updated3 = "Set updated")
margin_suffix <- c("0" = "_m0", "0.001" = "", "0.002" = "_m2")
margin_rows <- unlist(lapply(c("followup", "new"), function(g) {
  title <- if (g == "followup") "Three follow-up active profiles, 240 replicates" else
    "Four further profiles, 480 replicates"
  rows <- unlist(lapply(names(margin_labels), function(rule) {
    vapply(names(margin_suffix), function(m) {
      pol <- paste0(rule, margin_suffix[[m]])
      paste0("\\quad ", margin_labels[[rule]], ", margin ", m, " & ",
             paste(c(margin_cell(pol, g, 1L), margin_cell(pol, g, 3L)), collapse = " & "), " \\\\")
    }, character(1))
  }))
  c(sprintf("\\multicolumn{5}{@{}l}{%s} \\\\", title), unname(rows), if (g == "followup") "\\addlinespace")
}))
writeLines(margin_rows, file.path(out, "eligibility_extension_margin_table.tex"))
cat("", main_rows, "", rate_rows, "", margin_rows, sep = "\n")
