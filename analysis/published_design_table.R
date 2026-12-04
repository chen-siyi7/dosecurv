args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- args[2L]
x <- read.csv(file.path(args[1L], "dosecurv/output_A1/diagnostic_revision/full_metrics.csv"),
              stringsAsFactors = FALSE)
arms <- c(greedy_joint = "Greedy", pb_joint = "Probability-best", kg_joint = "Routine lookahead",
          boin12_native = "BOIN12", gboinet_native = "gBOIN-ET", united_continuous = "UNITED")
x <- x[x$arm %in% names(arms), ]
null <- paste0("Z", 11:16)
x$null <- substr(x$scenario, 1L, 3L) %in% null
stopifnot(all(table(x$arm, x$scenario) == 500L), length(unique(x$scenario)) == 16L)
mean_by <- function(arm, family, metric) {
  z <- x[x$arm == arm & x$null == (family == "null"), ]
  mean(tapply(z[[metric]], z$scenario, mean))
}
common <- unique(x[x$arm == "greedy_joint", c("scenario", "native_target")])
own_differs <- function(arm) {
  own <- unique(x[x$arm == arm & !x$null, c("scenario", "native_target")])
  z <- merge(own, common, by = "scenario")
  stopifnot(nrow(z) == 10L)
  sum(z$native_target.x != z$native_target.y)
}
summary <- do.call(rbind, lapply(names(arms), function(a) data.frame(
  design = arms[[a]], correct = mean_by(a, "active", "correct"), near02 = mean_by(a, "active", "near02"),
  loss = mean_by(a, "active", "loss"), above_limit = mean_by(a, "active", "overdose_patients"),
  own_target = mean_by(a, "active", "native_correct"), own_target_differs = own_differs(a),
  null_recommendation = 1 - mean_by(a, "null", "no_recommendation"),
  null_above_limit = mean_by(a, "null", "overdose_patients"))))
stopifnot(abs(100 * summary$correct[1:3] - c(44.98, 60.04, 62.22)) < 1e-6,
          abs(100 * summary$near02[1:3] - c(46.60, 67.14, 69.42)) < 1e-6)
write.csv(summary, file.path(out, "published_design_summary.csv"), row.names = FALSE)
pct <- function(v) sprintf("%.1f", floor(1000 * v + .5 + 1e-8) / 10)
rows <- with(summary, paste0(paste(design, pct(correct), pct(near02), sprintf("%.3f", loss),
                                   sprintf("%.2f", above_limit), pct(own_target), pct(null_recommendation),
                                   sprintf("%.1f", null_above_limit), sep = " & "), " \\\\"))
rows <- c(rows[1:3], "\\addlinespace", rows[4:6])
writeLines(rows, file.path(out, "published_design_table.tex"))
cat(rows, sep = "\n")
print(summary)
