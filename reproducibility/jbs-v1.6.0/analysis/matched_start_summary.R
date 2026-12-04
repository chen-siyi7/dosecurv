args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
p <- read.csv(file.path(out, "matched_start_paths.csv"))
d <- read.csv(file.path(out, "matched_start_decisions.csv"))
p <- subset(p, terminal_minimum == 3L)
p$acceptable <- 1 - p$no_recommendation - p$false_recommendation
p$complete <- p$enrolled == 30L
p$correct <- ifelse(p$active, p$correct, NA)
p$near02 <- ifelse(p$active, p$near02, NA)
stopifnot(all(p$acceptable %in% 0:1),
          !anyDuplicated(p[c("case", "start", "anticipated", "replicate")]))
keys <- c("case", "active", "start", "anticipated")
metrics <- c("acceptable", "correct", "near02", "false_recommendation",
             "no_recommendation", "loss", "overdose_patients", "enrolled", "complete",
             "fit_failure", "reference_fits", "tried_lower", "tried_higher",
             "replay_change", "chose_untried_lower_without_minimum")
means <- aggregate(p[metrics], p[keys], mean, na.rm = TRUE)
count <- aggregate(replicate ~ case + active + start + anticipated, p, length)
names(count)[5L] <- "trials"
means <- merge(means, count, by = keys)
means$false_upper <- mapply(function(f, n) {
  binom.test(round(f * n), n, alternative = "less")$conf.int[2L]
}, means$false_recommendation, means$trials)
write.csv(means, file.path(out, "matched_start_summary.csv"), row.names = FALSE)

first <- subset(p, anticipated == 3L)
second <- subset(p, anticipated == 0L)
j <- merge(first, second, by = c("case", "active", "start", "replicate"),
           suffixes = c(".three", ".zero"))
stopifnot(2L * nrow(j) == nrow(p))
vars <- c("acceptable", "correct", "near02", "false_recommendation", "loss",
          "overdose_patients", "enrolled")
data <- do.call(rbind, lapply(vars, function(key) data.frame(
  j[c("case", "active", "start", "replicate")], metric = key,
  difference = j[[paste0(key, ".three")]] - j[[paste0(key, ".zero")]])))
x <- subset(data, is.finite(difference))
a <- do.call(rbind, lapply(split(x, list(x$case, x$start, x$metric), drop = TRUE), function(z) {
  data.frame(z[1L, c("case", "active", "start", "metric")],
             n = nrow(z), estimate = mean(z$difference), variance = var(z$difference) / nrow(z))
}))
pooled <- do.call(rbind, lapply(split(a, list(a$active, a$start, a$metric), drop = TRUE), function(z) {
  data.frame(case = "Equal-profile average", z[1L, c("active", "start", "metric")],
             n = sum(z$n), estimate = mean(z$estimate), variance = sum(z$variance) / nrow(z)^2)
}))
a <- rbind(a, pooled)
a$lower <- a$estimate - qnorm(.975) * sqrt(a$variance)
a$upper <- a$estimate + qnorm(.975) * sqrt(a$variance)
write.csv(a, file.path(out, "matched_start_paired_contrasts.csv"), row.names = FALSE)

d$changed <- d$without != d$with
d$to_untried <- d$changed & d$with_untried
d$to_lower <- d$changed & d$with < d$without
check <- aggregate(cbind(changed, to_untried, to_lower, weight_failure) ~ case + start + anticipated, d, sum)
included <- aggregate(replicate ~ case + start + anticipated, d, length)
names(included)[4L] <- "multiple_assignments"
check <- merge(check, included, by = c("case", "start", "anticipated"))
write.csv(check, file.path(out, "matched_start_selection_checks.csv"), row.names = FALSE)
