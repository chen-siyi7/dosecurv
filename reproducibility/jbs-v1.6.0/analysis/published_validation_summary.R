args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2, length(args) == 1L || args[2L] == "smoke")
out <- args[1L]
reps <- if (length(args) == 2L) 4L else 500L
x <- read.csv(gzfile(file.path(out, "published_validation_trials.csv.gz")), stringsAsFactors = FALSE)
chosen <- read.csv(file.path(out, "published_calibration_selected.csv"), stringsAsFactors = FALSE)
designs <- c(greedy_joint = "Greedy", pb_joint = "Probability-best", kg_joint = "Routine lookahead",
             boin12_native = "BOIN12", gboinet_native = "gBOIN-ET", united_continuous = "UNITED")
smoke <- length(args) == 2L
if (!smoke) {
  x <- rbind(x, read.csv(gzfile(file.path(out, "published_validation_refined_trials.csv.gz")), stringsAsFactors = FALSE))
  fine <- read.csv(file.path(out, "published_calibration_refined.csv"), stringsAsFactors = FALSE)
  chosen <- rbind(chosen[c("design", "mode", "cT", "cE")], data.frame(design = fine$design, mode = "refined", cT = fine$cT, cE = fine$cE))
}
count <- table(interaction(x$set, x$case, x$design, x$version, drop = TRUE))
stopifnot(setequal(unique(x$design), names(designs)), all(count == reps),
          !anyNA(x[setdiff(names(x), "selected")]))
failed <- unique(x[x$fit_failure, c("set", "case", "replicate")])
stopifnot(all(is.na(x$selected[x$fit_failure])), !any(x$design %in% names(designs)[4:6] & x$fit_failure))
message("Trials with a failed working-model fit: ", nrow(failed))
cases <- unique(x[c("set", "case", "active")])
stopifnot(sum(cases$set == "reference" & cases$active) == 10L, sum(cases$set == "reference" & !cases$active) == 6L,
          sum(cases$set == "validation" & cases$active) == 6L, sum(cases$set == "validation" & !cases$active) == 6L)
means <- function(z, metric) tapply(as.numeric(z[[metric]]), z$case, mean)
summary <- do.call(rbind, lapply(split(x, x[c("set", "design", "version")], drop = TRUE), function(z) {
  a <- z[z$active, ]
  n <- z[!z$active, ]
  false <- means(n, "false_recommendation")
  data.frame(z[1L, c("set", "design", "version")], correct = mean(means(a, "correct")),
             near02 = mean(means(a, "near02")), loss = mean(means(a, "loss")),
             above_limit = mean(means(a, "above_limit")), unacceptable = mean(means(a, "false_recommendation")),
             own_optimum = mean(means(a, "own_optimum")), null_false = mean(false), null_worst = max(false),
             null_worst_upper = { k <- round(max(false) * reps); if (k == reps) 1 else qbeta(.95, k + 1, reps - k) },
             null_above_limit = mean(means(n, "above_limit")), row.names = NULL)
}))
rownames(summary) <- NULL
write.csv(summary, file.path(out, "published_validation_summary.csv"), row.names = FALSE)

metrics <- c(near02 = "Near-optimal selection", loss = "Utility loss \\(\\times 10^3\\)",
             above_limit = "Above-limit patients", null_false = "False recommendation",
             null_above_limit = "Above-limit patients")
column <- c(near02 = "near02", loss = "loss", above_limit = "above_limit", null_false = "false_recommendation",
            null_above_limit = "above_limit")
select <- function(set, design, version, active) {
  z <- x[x$set == set & x$design == design & x$version == version & x$active == active, ]
  z[order(z$case, z$replicate), ]
}
difference <- function(set, design, version, metric) {
  active <- !startsWith(metric, "null")
  a <- select(set, "kg_joint", "final_screen", active)
  b <- select(set, design, version, active)
  stopifnot(nrow(a) > 0L, identical(a$case, b$case), identical(a$replicate, b$replicate))
  d <- split(as.numeric(a[[column[[metric]]]]) - as.numeric(b[[column[[metric]]]]), a$case)
  center <- mean(vapply(d, mean, numeric(1)))
  se <- sqrt(sum(vapply(d, function(v) var(v) / length(v), numeric(1)))) / length(d)
  data.frame(set = set, design = design, version = version, metric = metric, estimate = center,
             lower = center - 1.96 * se, upper = center + 1.96 * se)
}
others <- unique(x[x$design != "kg_joint" & x$version != "default", c("design", "version")])
grid <- merge(merge(others, data.frame(set = c("reference", "validation"))), data.frame(metric = names(metrics)))
contrasts <- do.call(rbind, Map(difference, grid$set, grid$design, grid$version, grid$metric))
rownames(contrasts) <- NULL
contrasts <- contrasts[order(contrasts$set, contrasts$design, contrasts$version,
                             match(contrasts$metric, names(metrics))), ]
reported <- function(set, design, version, metric)
  summary[[metric]][summary$set == set & summary$design == design & summary$version == version]
check <- mapply(function(s, d, v, k) reported(s, "kg_joint", "final_screen", k) - reported(s, d, v, k),
                contrasts$set, contrasts$design, contrasts$version, contrasts$metric)
stopifnot(max(abs(check - contrasts$estimate)) < 1e-10)
write.csv(contrasts, file.path(out, "published_validation_contrasts.csv"), row.names = FALSE)

half_up <- function(v, digits) sprintf(paste0("%.", digits, "f"), floor(10^digits * v + .5 + 1e-8) / 10^digits)
cutoffs <- function(design, version) {
  z <- chosen[chosen$design == design & chosen$mode == version, ]
  stopifnot(nrow(z) == 1L)
  sprintf("%.2f, %.2f", z$cT, z$cE)
}
line <- function(set, design, version, label = designs[[design]]) {
  z <- summary[summary$set == set & summary$design == design & summary$version == version, ]
  stopifnot(nrow(z) == 1L)
  paste0(paste(label, cutoffs(design, version), half_up(100 * z$correct, 1), half_up(100 * z$near02, 1),
               half_up(z$loss, 3), half_up(z$above_limit, 2), half_up(100 * z$null_false, 1),
               half_up(100 * z$null_worst, 1), half_up(z$null_above_limit, 1), sep = " & "), " \\\\")
}
block <- function(set, title) c(
  sprintf("\\multicolumn{9}{@{}l}{%s} \\\\", title),
  vapply(names(designs), function(d) line(set, d, "final_screen"), character(1)))
rows <- c(block("reference", "Reference scenarios, new patients (10 active, six null)"), "\\addlinespace",
          block("validation", "Validation profiles (six active cells, six null cells)"))
writeLines(rows, file.path(out, "published_validation_table.tex"))
cat(rows, sep = "\n")
variant <- function(d, v) {
  part <- function(set) {
    z <- summary[summary$set == set & summary$design == d & summary$version == v, ]
    stopifnot(nrow(z) == 1L)
    c(half_up(100 * z$near02, 1), half_up(z$loss, 3), half_up(z$above_limit, 2), half_up(100 * z$null_worst, 1))
  }
  paste0(paste(c(designs[[d]], cutoffs(d, v), part("reference"), part("validation")), collapse = " & "), " \\\\")
}
published <- names(designs)[4:6]
if (!smoke) {
  rows <- c("\\multicolumn{10}{@{}l}{Both cutoffs replaced at every stage} \\\\",
            vapply(published, variant, character(1), v = "every_stage"), "\\addlinespace",
            "\\multicolumn{10}{@{}l}{Final screen on a grid with steps of 0.01 (added after the protocol)} \\\\",
            vapply(published, variant, character(1), v = "refined"))
  writeLines(rows, file.path(out, "published_variant_table.tex"))
  cat(rows, sep = "\n")
}

number <- function(v, digits) {
  s <- half_up(abs(v), digits)
  if (v < 0 && as.numeric(s) != 0) sprintf("\\(-%s\\)", s) else s
}
scale <- c(near02 = 100, loss = 1000, above_limit = 1, null_false = 100, null_above_limit = 1)
digits <- c(near02 = 1L, loss = 1L, above_limit = 1L, null_false = 1L, null_above_limit = 1L)
cell <- function(set, design, metric) {
  z <- contrasts[contrasts$set == set & contrasts$design == design & contrasts$version == "final_screen" &
                   contrasts$metric == metric, ]
  stopifnot(nrow(z) == 1L)
  v <- vapply(scale[[metric]] * c(z$estimate, z$lower, z$upper), number, character(1), digits = digits[[metric]])
  sprintf("%s (%s, %s)", v[1L], v[2L], v[3L])
}
contrast_block <- function(set, title) {
  row <- function(k) paste0(metrics[[k]], " & ",
                            paste(vapply(names(designs)[4:6], function(d) cell(set, d, k), character(1)),
                                  collapse = " & "), " \\\\")
  c(sprintf("\\multicolumn{4}{@{}l}{%s, active} \\\\", title), vapply(names(metrics)[1:3], row, character(1)),
    sprintf("\\multicolumn{4}{@{}l}{%s, null} \\\\", title), vapply(names(metrics)[4:5], row, character(1)))
}
rows <- c(contrast_block("reference", "Reference scenarios"), "\\addlinespace",
          contrast_block("validation", "Validation profiles"))
writeLines(rows, file.path(out, "published_validation_contrast_table.tex"))
cat(rows, sep = "\n")
