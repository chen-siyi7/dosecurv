args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
d <- read.csv(file.path(out, "eligibility_trial_paths.csv"), stringsAsFactors = FALSE)
d$acceptable <- 1 - d$no_recommendation - d$false_recommendation
metrics <- c(acceptable = "Acceptable", correct = "Correct", near02 = "Near-optimal",
             loss = "Loss \\(\\times 10^3\\)", overdose_patients = "Above limit")
paths <- function(arm, screen) {
  z <- d[d$arm == arm & d$terminal_minimum == 3L & !d$terminal_adjusted & d$screen == screen & d$active, ]
  z <- z[order(z$case, z$replicate), ]
  stopifnot(nrow(z) == 640L, all(table(z$case) == 160L))
  z
}
compare <- function(first, second, screen) {
  a <- paths(first, screen)
  b <- paths(second, screen)
  stopifnot(identical(a$case, b$case), identical(a$replicate, b$replicate))
  by_case <- split(a[names(metrics)] - b[names(metrics)], a$case)
  center <- rowMeans(vapply(by_case, colMeans, numeric(length(metrics))))
  variance <- vapply(by_case, function(x) vapply(x, var, numeric(1)) / nrow(x), numeric(length(metrics)))
  se <- sqrt(rowSums(variance)) / length(by_case)
  data.frame(screen = screen, policy = first, reference = second, metric = names(metrics),
             estimate = center, lower = center - 1.96 * se, upper = center + 1.96 * se, row.names = NULL)
}
grid <- expand.grid(reference = c("greedy", "probability_best"), policy = c("plain3", "joint3"),
                    screen = c("original", "calibrated"), stringsAsFactors = FALSE)
contrasts <- do.call(rbind, Map(compare, grid$policy, grid$reference, grid$screen))
rownames(contrasts) <- NULL

means <- read.csv(file.path(out, "eligibility_trial_revision_summary.csv"), stringsAsFactors = FALSE)
reported <- function(arm, screen, metric) {
  x <- means[[metric]][means$arm == arm & !means$terminal_adjusted & means$screen == screen &
                         means$family == "active"]
  stopifnot(length(x) == 1L)
  x
}
check <- mapply(function(p, r, s, m) reported(p, s, m) - reported(r, s, m),
                contrasts$policy, contrasts$reference, contrasts$screen, contrasts$metric)
stopifnot(length(check) == 40L, !anyNA(check), max(abs(check - contrasts$estimate)) < 1e-10)
write.csv(contrasts, file.path(out, "allocation_reference_contrasts.csv"), row.names = FALSE)

scale <- c(acceptable = 100, correct = 100, near02 = 100, loss = 1000, overdose_patients = 1)
number <- function(x, digits) {
  s <- sprintf("%.*f", digits, sign(x) * floor(10^digits * abs(x) + .5 + 1e-8) / 10^digits)
  if (as.numeric(s) == 0) s <- sub("^-", "", s)
  if (startsWith(s, "-")) paste0("\\(", s, "\\)") else s
}
cell <- function(policy, reference, screen, metric) {
  x <- contrasts[contrasts$policy == policy & contrasts$reference == reference &
                   contrasts$screen == screen & contrasts$metric == metric, ]
  stopifnot(nrow(x) == 1L)
  v <- scale[[metric]] * c(x$estimate, x$lower, x$upper)
  digits <- if (metric == "overdose_patients") 2L else 1L
  sprintf("%s (%s, %s)", number(v[1L], digits), number(v[2L], digits), number(v[3L], digits))
}
block <- function(screen) {
  use <- if (screen == "original") names(metrics) else setdiff(names(metrics), "overdose_patients")
  c(sprintf("\\multicolumn{5}{@{}l}{%s cutoffs at completion} \\\\", c(original = "Original", calibrated = "Calibrated")[[screen]]),
    vapply(use, function(m) paste0(paste(c(metrics[[m]], cell("plain3", "greedy", screen, m), cell("plain3", "probability_best", screen, m),
                                           cell("joint3", "greedy", screen, m), cell("joint3", "probability_best", screen, m)),
                                         collapse = " & "), " \\\\"), character(1)))
}
rows <- c(block("original"), "\\addlinespace", block("calibrated"))
writeLines(rows, file.path(out, "allocation_reference_table.tex"))
cat(rows, sep = "\n")
