args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
results <- read.csv(file.path(out, "eligibility_trial_revision_summary.csv"), stringsAsFactors = FALSE)
contrasts <- read.csv(file.path(out, "eligibility_trial_allocation_contrast.csv"), stringsAsFactors = FALSE)

arms <- c(greedy = "Greedy", probability_best = "Probability-best",
          plain3 = "Ordinary lookahead", joint3 = "Adjusted lookahead")
cutoffs <- c(original = "Original cutoffs (0.45, 0.45)", calibrated = "Calibrated cutoffs (0.05, 0.10)")
pct <- function(x) sprintf("%.1f", floor(1000 * x + .5 + 1e-8) / 10)

arm_row <- function(arm, adjusted, screen) {
  x <- results[results$arm == arm & results$terminal_adjusted == adjusted & results$screen == screen, ]
  active <- x[x$family == "active", ]
  null <- x[x$family == "null", ]
  stopifnot(nrow(active) == 1L, nrow(null) == 1L, active$cases == 4L, null$cases == 2L)
  rank <- if (adjusted) "Adjusted" else "Ordinary"
  sprintf("%s & %s & %s & %s & %s & %.3f & %.2f & %s \\\\",
          arms[[arm]], rank, pct(active$acceptable), pct(active$correct), pct(active$near02),
          active$loss, active$overdose_patients, pct(null$false_recommendation))
}

rows <- lapply(names(cutoffs), function(screen) c(
  if (screen == "calibrated") "\\addlinespace",
  sprintf("\\multicolumn{8}{@{}l}{%s at completion} \\\\", cutoffs[[screen]]),
  arm_row("greedy", FALSE, screen),
  arm_row("probability_best", FALSE, screen),
  arm_row("plain3", FALSE, screen),
  arm_row("plain3", TRUE, screen),
  arm_row("joint3", FALSE, screen),
  arm_row("joint3", TRUE, screen)
))
writeLines(unlist(rows), file.path(out, "acceptability_table.tex"))

signed <- function(x) {
  s <- sprintf("%.2f", x)
  if (s == "-0.00") return("0.00")
  if (x < 0) sprintf("\\(%s\\)", s) else s
}
paired_cell <- function(screen, metric, scale) {
  x <- contrasts[contrasts$screen == screen & contrasts$metric == metric & contrasts$family == "active" &
                   contrasts$contrast == "adjusted_allocation_ordinary_final", ]
  stopifnot(nrow(x) == 1L)
  v <- vapply(scale * c(x$estimate, x$lower, x$upper), signed, character(1))
  sprintf("%s (%s, %s)", v[1L], v[2L], v[3L])
}
rows <- vapply(names(cutoffs), function(screen)
  sprintf("%s & %s & %s \\\\", cutoffs[[screen]],
          paired_cell(screen, "near02", 100), paired_cell(screen, "overdose_patients", 1)), character(1))
writeLines(rows, file.path(out, "acceptability_paired_table.tex"))
