suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- args[1L]
dirs <- file.path(out, c("refit_all_first", "refit_all_second"))
null_case <- function(case) grepl("^Z1[1-6]_", case)
margin <- 0.001
read <- function(name) do.call(rbind, lapply(1:2, function(r)
  cbind(run = r, read.csv(file.path(dirs[r], name), stringsAsFactors = FALSE, colClasses = c(current = "character")[
    grepl("result", name)]))))
gain <- read("refit_all_gain.csv")
result <- read("refit_all_result.csv")
archived <- read.csv(file.path(out, "state_cutoff_resolved.csv"), stringsAsFactors = FALSE)
archived_summary <- read.csv(file.path(out, "state_cutoff_summary.csv"), stringsAsFactors = FALSE)
leaders <- read.csv(file.path(out, "state_cutoff_leaders.csv"), stringsAsFactors = FALSE)
keys <- expand.grid(score = c("ordinary", "adjusted"), cutoffs = c("original", "calibrated"),
                    stringsAsFactors = FALSE)
pick <- function(d, i) d[d$score == keys$score[i] & d$cutoffs == keys$cutoffs[i], ]

one <- function(i) {
  g <- pick(gain, i)
  r <- pick(result, i)
  fitted <- tapply(r$fit_ok, r$state, all)
  usable <- as.integer(names(fitted)[fitted])
  g <- g[g$state %in% usable, ]
  r <- r[r$state %in% usable, ]
  greedy <- g[g$action == g$greedy, c("run", "state", "ranking", "added", "removed")]
  names(greedy)[-(1:2)] <- paste0("greedy_", names(greedy)[-(1:2)])
  a <- merge(g[g$action != g$greedy, ], greedy, by = c("run", "state"))
  a$reranking_difference <- a$ranking - a$greedy_ranking
  a$entry_difference <- a$added - a$greedy_added
  a$withdrawal_difference <- a$removed - a$greedy_removed
  stopifnot(max(abs(a$extra_vs_greedy - a$reranking_difference - a$entry_difference +
                      a$withdrawal_difference)) < 1e-12)
  a$res <- as.numeric(a$lower > margin & a$passes)
  a$none <- as.numeric(a$upper <= margin & a$passes)
  low <- aggregate(cbind(res, none) ~ state + action, a, min)
  any_gain <- tapply(low$res, low$state, max) == 1
  no_gain <- !any_gain & tapply(low$none, low$state, min) == 1
  per <- aggregate(cbind(extra_vs_greedy, reranking_difference, entry_difference, withdrawal_difference) ~
                     state + case + action, a, mean)
  per <- merge(per, low[low$res == 1, c("state", "action")])
  best <- do.call(rbind, lapply(split(per, per$state), function(x) x[which.max(x$extra_vs_greedy), ]))
  eligible <- tapply(g$eligible_now, g$state, max)
  best$eligible_now <- as.integer(eligible[as.character(best$state)])
  best$eligibility_larger <- abs(best$entry_difference - best$withdrawal_difference) > abs(best$reranking_difference)
  best$entry_larger <- best$entry_difference > -best$withdrawal_difference
  best$null_scenario <- null_case(best$case)
  worst <- aggregate(gain ~ state + case + action + greedy, g, max)
  negative <- worst[worst$action == worst$greedy & worst$gain < -margin, ]
  negative_active <- negative[!null_case(negative$case), ]
  loss <- r[r$state %in% negative_active$state, ]
  ranking_max <- tapply(g$ranking, list(g$state, g$action), mean)
  ranking_max <- apply(ranking_max, 1L, max, na.rm = TRUE)

  first <- r[r$run == 1L, ]
  second <- r[r$run == 2L, ]
  second <- second[match(first$state, second$state), ]
  both <- first$confirmed_reversal & second$confirmed_reversal & first$best_updated == second$best_updated
  stopifnot(!any(first$confirmed_reversal & second$confirmed_reversal & !both))
  reversals <- merge(first[both, ], second[both, ], by = c("cutoffs", "score", "state", "case"),
                     suffixes = c("_first", "_second"))
  l <- pick(leaders, i)
  candidate <- l$state[l$fixed_lead > margin & l$updated_lead > margin]
  if (nrow(reversals)) {
    reversals$archived_candidate <- reversals$state %in% candidate
    reversals$mainly_entry <- reversals$entry_first > reversals$loss_avoided_first &
      reversals$entry_second > reversals$loss_avoided_second
  }
  old <- pick(archived, i)
  agreement <- merge(data.frame(state = old$state, archived_larger = old$eligibility_larger, archived_entry = old$entry_larger),
                     data.frame(state = best$state, refit_larger = best$eligibility_larger, refit_entry = best$entry_larger), all = TRUE)
  summary <- data.frame(
    fitted = length(usable), all_forecasts_pass = sum(tapply(r$all_forecasts_pass, r$state, all)),
    current_set_differs = sum(first$current != second$current),
    no_eligible_dose_now = sum(eligible == 0L), resolved = sum(any_gain), no_material_gain = sum(no_gain),
    unresolved = sum(!any_gain & !no_gain), resolved_eligibility_larger = sum(best$eligibility_larger),
    resolved_entry_larger = sum(best$eligibility_larger & best$entry_larger),
    resolved_with_eligible_dose = sum(best$eligible_now > 0L),
    resolved_with_eligible_dose_eligibility_larger = sum(best$eligible_now > 0L & best$eligibility_larger),
    resolved_null_scenario = sum(best$null_scenario),
    resolved_null_eligibility_larger = sum(best$null_scenario & best$eligibility_larger),
    ranking_max_at_most_margin = sum(ranking_max <= margin), ranking_max_median = median(ranking_max),
    greedy_negative = nrow(negative), greedy_negative_active = nrow(negative_active),
    greedy_loss_acceptable_share = sum(loss$greedy_loss_acceptable) / sum(loss$greedy_loss_total),
    greedy_loss_not_leader_share = sum(loss$greedy_loss_not_leader) / sum(loss$greedy_loss_forecasts),
    greedy_loss_global_stop_share = sum(loss$greedy_loss_global_stop) / sum(loss$greedy_loss_total),
    all_negative = sum(tapply(worst$gain < -margin, worst$state, all)),
    reversals_one_run_only = sum(xor(first$confirmed_reversal, second$confirmed_reversal)),
    reversals = nrow(reversals), reversals_mainly_entry = if (nrow(reversals)) sum(reversals$mainly_entry) else 0L,
    reversals_not_archived_candidates = if (nrow(reversals)) sum(!reversals$archived_candidate) else 0L,
    archived_resolved = nrow(old), archived_resolved_still_resolved = sum(old$state %in% best$state),
    archived_resolved_same_larger_term = with(agreement, sum(archived_larger == refit_larger, na.rm = TRUE)))
  tag <- function(d) if (nrow(d)) cbind(keys[rep(i, nrow(d)), c("cutoffs", "score")], d, row.names = NULL) else NULL
  if (i == 1L) figure <<- list(best = best, greedy = merge(
    unique(g[c("state", "case")]), aggregate(cbind(ranking, added, removed) ~ state, g[g$action == g$greedy, ], mean)))
  list(summary = cbind(keys[i, c("cutoffs", "score")], summary), best = tag(best), reversals = reversals,
       agreement = tag(agreement))
}
parts <- lapply(seq_len(nrow(keys)), one)
bind <- function(key) do.call(rbind, lapply(parts, `[[`, key))
write.csv(bind("summary"), file.path(out, "refit_all_summary.csv"), row.names = FALSE)
write.csv(bind("best"), file.path(out, "refit_all_resolved.csv"), row.names = FALSE)
write.csv(bind("reversals"), file.path(out, "refit_all_reversals.csv"), row.names = FALSE)
write.csv(bind("agreement"), file.path(out, "refit_all_agreement.csv"), row.names = FALSE)
print(t(bind("summary")), quote = FALSE)

distinct <- bind("reversals")
distinct_states <- split(distinct$mainly_entry, distinct$state)
message(length(distinct_states), " distinct histories with a confirmed reversal; ",
        sum(vapply(distinct_states, all, logical(1))), " mainly entry in every setting where confirmed.")

table <- bind("summary")
name <- c(original = "Original", calibrated = "Calibrated")
ordinary <- table$score == "ordinary"
rows <- sprintf("%s & %s & %d & %d & %d & %d & %d & %d & %d \\\\", ifelse(ordinary, name[table$cutoffs], ""),
                ifelse(ordinary, "Ordinary", "Adjusted"), table$no_eligible_dose_now, table$unresolved,
                table$resolved, table$resolved_eligibility_larger, table$resolved_entry_larger,
                table$greedy_negative, table$reversals)
writeLines(append(rows, "\\addlinespace", 2L), file.path(out, "refit_all_table.tex"))
num <- function(x) {
  x <- sprintf("%.2f", 1000 * x)
  x[x == "-0.00"] <- "0.00"
  sub("^-(.*)$", "\\\\(-\\1\\\\)", x)
}
heading <- function(i) sprintf("%s cutoffs, %s score", name[[keys$cutoffs[i]]], keys$score[i])
for (run in c("first", "second")) {
  lines <- unlist(lapply(seq_len(nrow(keys)), function(i) {
    x <- pick(distinct, i)
    x <- x[order(x$state), ]
    v <- function(key) x[[paste(key, run, sep = "_")]]
    c(if (i > 1L) "\\addlinespace", sprintf("\\multicolumn{7}{@{}l}{%s} \\\\", heading(i)),
      sprintf("%d & %d & %d & %s (%s, %s) & %s (%s, %s) & %s & %s \\\\", x$state, v("best_fixed"), v("best_updated"),
              num(v("fixed_lead")), num(v("fixed_lower")), num(v("fixed_upper")), num(v("updated_lead")),
              num(v("updated_lower")), num(v("updated_upper")), num(v("entry")), num(v("loss_avoided"))))
  }))
  writeLines(lines, file.path(out, sprintf("refit_reversal_table_%s.tex", run)))
}

kind <- function(case) ifelse(null_case(case), "No acceptable dose", "Active scenario")
pa <- data.frame(x = figure$best$reranking_difference,
                 y = figure$best$entry_difference - figure$best$withdrawal_difference, group = kind(figure$best$case))
pb <- data.frame(x = figure$greedy$ranking + figure$greedy$added, y = figure$greedy$removed,
                 group = kind(figure$greedy$case))
lim_a <- range(c(pa$x, pa$y, 0)); lim_b <- c(0, max(c(pb$x, pb$y)))
theme_set(theme_bw(base_size = 9, base_family = "Helvetica"))
common <- list(scale_shape_manual(values = c(`Active scenario` = 16, `No acceptable dose` = 21), name = NULL),
               theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                     plot.title = element_text(size = 9)))
p1 <- ggplot(pa, aes(x, y, shape = group)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = .3) +
  geom_abline(slope = -1, intercept = 0, colour = "grey60", linewidth = .3) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = .3) + geom_vline(xintercept = 0, colour = "grey80", linewidth = .3) +
  geom_point(size = 1.9, fill = "white", stroke = .6) + coord_equal(xlim = lim_a, ylim = lim_a) +
  annotate("text", x = lim_a[2], y = .95 * lim_a[2], label = "Above the grey lines:\neligibility term larger",
           hjust = 1, vjust = 1, size = 2.6, colour = "grey30") +
  labs(x = "Difference in reranking gain R", y = "Difference in net eligibility value G - L",
       title = "(a) Resolved gains: best alternative minus greedy") + common +
  theme(legend.position = c(.70, .62), legend.background = element_rect(fill = "white", colour = "grey70"))
p2 <- ggplot(pb, aes(x, y, shape = group)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = .3) +
  geom_point(size = 1.5, fill = "white", stroke = .5, alpha = .85) + coord_equal(xlim = lim_b, ylim = lim_b) +
  annotate("text", x = .02 * lim_b[2], y = .98 * lim_b[2], label = "Negative value", hjust = 0, vjust = 1,
           size = 2.6, colour = "grey30") +
  annotate("text", x = .98 * lim_b[2], y = .28 * lim_b[2], label = "Positive value", hjust = 1, vjust = 0,
           size = 2.6, colour = "grey30") +
  labs(x = "Expected gains R + G", y = "Expected withdrawal loss L",
       title = "(b) Greedy assignment at every history") + common + theme(legend.position = "none")
save_pdf <- function(plots, path, width, height) {
  raw <- tempfile(fileext = ".pdf")
  pdf(raw, width = width, height = height, family = "Helvetica", useDingbats = FALSE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
  print(plots[[1L]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(plots[[2L]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  invisible(dev.off())
  status <- system2(tools::find_gs_cmd(), c("-q", "-dNOPAUSE", "-dBATCH", "-dNOSAFER", "-sDEVICE=pdfwrite",
    "-dPDFSETTINGS=/prepress", "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-dAutoRotatePages=/None",
    paste0("-sOutputFile=", shQuote(path)),
    "-c", shQuote("<< /NeverEmbed [ ] /AlwaysEmbed [/Helvetica /Helvetica-Bold /Symbol] >> setdistillerparams"),
    "-f", shQuote(raw)))
  if (status != 0) stop("Ghostscript could not embed the fonts.")
}
save_pdf(list(p1, p2), args[2L], 6.5, 3.3)
cat("wrote", args[2L], "\n")
