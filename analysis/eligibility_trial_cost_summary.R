suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- args[1L]
terminal <- read.csv(file.path(out, "eligibility_trial_cost_terminal.csv"), stringsAsFactors = FALSE)
rerun <- read.csv(file.path(out, "eligibility_trial_cost_calibrated_terminal.csv"), stringsAsFactors = FALSE)
same_arm <- function(x) {
  x <- x[x$arm == "cost3", ]
  x <- x[order(x$case, x$replicate, x$dose), ]
  rownames(x) <- NULL
  x
}
stopifnot(identical(same_arm(rerun), same_arm(terminal)), setequal(unique(rerun$arm), c("cost3", "cost3_calibrated")))
terminal <- rbind(terminal, rerun[rerun$arm == "cost3_calibrated", ])
pop <- read.csv(file.path(out, "eligibility_trial_population.csv"), stringsAsFactors = FALSE)
archived <- read.csv(file.path(out, "eligibility_trial_paths.csv"), stringsAsFactors = FALSE)
pop$acceptable <- pop$toxicity < .20 & pop$inactivity < .30
calibration <- read.csv(file.path(out, "cost_calibration.csv"))
kappa_star <- calibration$kappa[calibration$chosen]
stopifnot(length(kappa_star) == 1L)

terminal <- terminal[order(terminal$case, terminal$arm, terminal$replicate, terminal$dose), ]
profiles <- lapply(split(terminal, terminal$case), function(x) {
  J <- max(x$dose)
  first <- x[x$dose == 1L, ]
  field <- function(v) matrix(x[[v]], ncol = J, byrow = TRUE)
  truth <- pop[pop$case == x$case[1L], ]
  truth <- truth[order(truth$dose), ]
  stopifnot(nrow(truth) == J)
  best <- if (any(truth$acceptable)) max(truth$utility[truth$acceptable]) else NA_real_
  list(case = x$case[1L], active = first$active[1L], arm = first$arm, replicate = first$replicate,
       recorded = first$recorded_selected, overdose = first$overdose_patients,
       enrolled = first$enrolled, usable = first$available & !first$lowest_unsafe,
       n = field("n_dose"), tox = field("p_tox_excess"), inactive = field("p_inactive_excess"),
       plain = field("plain"), joint = field("joint"), acceptability = field("acceptability"),
       utility = truth$utility, acceptable = truth$acceptable, optimum = truth$optimum[1L], best = best)
})
stopifnot(all(vapply(profiles, function(p) identical(!is.na(p$optimum), p$active), logical(1))))

pick <- function(value, ok) {
  value[!ok | is.na(value)] <- -Inf
  chosen <- max.col(value, ties.method = "first")
  chosen[rowSums(ok, na.rm = TRUE) == 0] <- NA_integer_
  chosen
}
usable <- function(p, minimum) {
  ok <- p$n >= minimum & matrix(p$usable, nrow(p$n), ncol(p$n))
  ok[is.na(ok)] <- FALSE
  ok
}
screen_rule <- function(p, cT, cE, score, minimum = 3L) {
  ok <- usable(p, minimum) & p$tox < cT & p$inactive < cE
  ok[is.na(ok)] <- FALSE
  pick(p[[score]], ok)
}
cost_rule <- function(p, kappa) {
  ok <- usable(p, 3L)
  payoff <- p$joint - kappa * (1 - p$acceptability)
  chosen <- pick(payoff, ok)
  value <- ifelse(is.na(chosen), -Inf, payoff[cbind(seq_along(chosen), ifelse(is.na(chosen), 1L, chosen))])
  chosen[!is.na(chosen) & !(value > 0)] <- NA_integer_
  chosen
}
metrics <- function(p, chosen) {
  none <- is.na(chosen)
  good <- !none & p$acceptable[ifelse(none, 1L, chosen)]
  u <- ifelse(good, p$utility[ifelse(none, 1L, chosen)], 0)
  data.frame(acceptable = as.numeric(good),
             correct = as.numeric(!none & p$active & chosen %in% p$optimum),
             near02 = as.numeric(good & p$active & p$best - u <= .02 + 1e-12),
             false = as.numeric(!none & !good), none = as.numeric(none),
             acceptable_utility = u, loss = if (p$active) p$best - u else NA_real_,
             overdose = p$overdose)
}

rules <- expand.grid(minimum = c(0L, 3L), adjusted = c(FALSE, TRUE), screen = c("original", "calibrated"),
                     stringsAsFactors = FALSE)
checked <- 0L
for (p in profiles) for (k in seq_len(nrow(rules))) {
  r <- rules[k, ]
  cut <- if (r$screen == "original") c(.45, .45) else c(.05, .10)
  chosen <- screen_rule(p, cut[1L], cut[2L], if (r$adjusted) "joint" else "plain", r$minimum)
  for (arm in c("greedy", "probability_best", "plain3", "joint3")) {
    a <- archived[archived$case == p$case & archived$arm == arm & archived$terminal_minimum == r$minimum &
                    archived$terminal_adjusted == r$adjusted & archived$screen == r$screen, ]
    a <- a[order(a$replicate), ]
    rows <- which(p$arm == arm)
    stopifnot(nrow(a) == length(rows), identical(a$replicate, p$replicate[rows]),
              identical(as.integer(a$selected), as.integer(chosen[rows])),
              max(abs(a$overdose_patients - p$overdose[rows])) < 1e-12,
              identical(as.integer(a$enrolled), as.integer(p$enrolled[rows])))
    m <- metrics(p, chosen)[rows, ]
    if (p$active) stopifnot(max(abs(a$loss - m$loss)) < 1e-9)
    stopifnot(identical(as.numeric(a$false_recommendation), m$false))
    if (r$minimum == 3L && !r$adjusted && r$screen == "original")
      stopifnot(identical(as.integer(a$selected), as.integer(p$recorded[rows])))
    checked <- checked + length(rows)
  }
}
message("Reproduced ", checked, " archived final decisions.")

grid <- c(.05, .10, .20, .30, .45)
family <- rbind(
  data.frame(family = "screen", score = "plain", expand.grid(cT = grid, cE = grid), kappa = NA),
  data.frame(family = "screen", score = "joint", expand.grid(cT = grid, cE = grid), kappa = NA),
  data.frame(family = "cost", score = "cost", cT = NA, cE = NA,
             kappa = sort(unique(round(c(seq(0, 5, by = .05), kappa_star), 2)))))
paths <- function(rule) do.call(rbind, lapply(profiles, function(p) {
  chosen <- if (rule$family == "cost") cost_rule(p, rule$kappa) else
    screen_rule(p, rule$cT, rule$cE, rule$score)
  data.frame(case = p$case, active = p$active, arm = p$arm, replicate = p$replicate, metrics(p, chosen))
}))
average <- function(x) {
  by_case <- aggregate(x[c("acceptable", "correct", "near02", "false", "none", "acceptable_utility",
                           "loss", "overdose")], x[c("arm", "case", "active")], mean)
  split_mean <- function(v, use) tapply(v[use], by_case$arm[use], mean)
  arms <- sort(unique(by_case$arm))
  data.frame(arm = arms,
             active_acceptable = split_mean(by_case$acceptable, by_case$active)[arms],
             active_correct = split_mean(by_case$correct, by_case$active)[arms],
             active_near02 = split_mean(by_case$near02, by_case$active)[arms],
             active_loss = split_mean(by_case$loss, by_case$active)[arms],
             active_false = split_mean(by_case$false, by_case$active)[arms],
             active_overdose = split_mean(by_case$overdose, by_case$active)[arms],
             null_false = split_mean(by_case$false, !by_case$active)[arms],
             false = split_mean(by_case$false, rep(TRUE, nrow(by_case)))[arms],
             acceptable_utility = split_mean(by_case$acceptable_utility, rep(TRUE, nrow(by_case)))[arms],
             row.names = NULL)
}
frontier <- do.call(rbind, lapply(seq_len(nrow(family)), function(i)
  data.frame(family[i, ], average(paths(family[i, ])), row.names = NULL)))
write.csv(frontier, file.path(out, "eligibility_trial_cost_frontier.csv"), row.names = FALSE)

dominance <- do.call(rbind, lapply(split(frontier, frontier$arm), function(f) {
  s <- f[f$family == "screen", ]
  k <- f[f$family == "cost", ]
  weak <- function(x, by) vapply(seq_len(nrow(x)), function(i)
    any(by$acceptable_utility >= x$acceptable_utility[i] - 1e-12 & by$false <= x$false[i] + 1e-12),
    logical(1))
  strict <- function(x, by) vapply(seq_len(nrow(x)), function(i)
    any(by$acceptable_utility > x$acceptable_utility[i] + 1e-12 & by$false < x$false[i] - 1e-12),
    logical(1))
  tested <- s$score == "plain" & ((s$cT == .45 & s$cE == .45) | (s$cT == .05 & s$cE == .10))
  data.frame(arm = f$arm[1L], cost_rules = nrow(k), screen_rules = nrow(s),
             cost_matched_by_ordinary_screen = sum(weak(k, s[s$score == "plain", ])),
             screens_strictly_beaten_by_cost = sum(strict(s, k)),
             tested_pairs_strictly_beaten_by_cost = sum(strict(s[tested, ], k)))
}))
write.csv(dominance, file.path(out, "eligibility_trial_cost_dominance.csv"), row.names = FALSE)
print(dominance, row.names = FALSE)

rule_paths <- function(rule, arm) {
  x <- paths(rule)
  x <- x[x$arm == arm, ]
  x[order(x$case, x$replicate), ]
}
cost1 <- data.frame(family = "cost", score = "cost", cT = NA, cE = NA, kappa = 1)
cost_star <- data.frame(family = "cost", score = "cost", cT = NA, cE = NA, kappa = kappa_star)
calibrated <- data.frame(family = "screen", score = "plain", cT = .05, cE = .10, kappa = NA)
original <- data.frame(family = "screen", score = "plain", cT = .45, cE = .45, kappa = NA)
contrast <- function(label, a, b) {
  stopifnot(identical(a$case, b$case), identical(a$replicate, b$replicate))
  measures <- c("acceptable", "correct", "near02", "loss", "false", "overdose", "acceptable_utility")
  do.call(rbind, lapply(c(TRUE, FALSE), function(active) {
    use <- a$active == active
    delta <- a[use, measures] - b[use, measures]
    est <- lapply(split(delta, a$case[use]), function(x)
      cbind(mean = colMeans(x), variance = vapply(x, var, numeric(1)) / nrow(x)))
    center <- Reduce("+", lapply(est, function(e) e[, "mean"])) / length(est)
    se <- sqrt(Reduce("+", lapply(est, function(e) e[, "variance"]))) / length(est)
    data.frame(contrast = label, family = if (active) "active" else "null", metric = measures,
               estimate = unname(center), lower = unname(center - 1.96 * se),
               upper = unname(center + 1.96 * se))
  }))
}
contrasts <- rbind(
  contrast("cost_final_vs_calibrated_screen_on_ordinary_lookahead",
           rule_paths(cost1, "plain3"), rule_paths(calibrated, "plain3")),
  contrast("cost_final_vs_original_screen_on_ordinary_lookahead",
           rule_paths(cost1, "plain3"), rule_paths(original, "plain3")),
  contrast("cost_lookahead_vs_ordinary_lookahead_cost_final",
           rule_paths(cost1, "cost3"), rule_paths(cost1, "plain3")),
  contrast("cost_design_vs_ordinary_lookahead_calibrated_screen",
           rule_paths(cost1, "cost3"), rule_paths(calibrated, "plain3")),
  contrast("calibrated_cost_final_vs_calibrated_screen_on_ordinary_lookahead",
           rule_paths(cost_star, "plain3"), rule_paths(calibrated, "plain3")),
  contrast("calibrated_cost_final_vs_original_screen_on_ordinary_lookahead",
           rule_paths(cost_star, "plain3"), rule_paths(original, "plain3")),
  contrast("calibrated_cost_final_vs_cost_one_on_ordinary_lookahead",
           rule_paths(cost_star, "plain3"), rule_paths(cost1, "plain3")),
  contrast("calibrated_cost_final_vs_calibrated_screen_on_cost_lookahead",
           rule_paths(cost_star, "cost3"), rule_paths(calibrated, "cost3")),
  contrast("calibrated_cost_design_vs_cost_design",
           rule_paths(cost_star, "cost3_calibrated"), rule_paths(cost1, "cost3")),
  contrast("calibrated_cost_design_vs_ordinary_lookahead_calibrated_screen",
           rule_paths(cost_star, "cost3_calibrated"), rule_paths(calibrated, "plain3")),
  contrast("calibrated_cost_lookahead_vs_ordinary_lookahead_calibrated_cost_final",
           rule_paths(cost_star, "cost3_calibrated"), rule_paths(cost_star, "plain3")))
write.csv(contrasts, file.path(out, "eligibility_trial_cost_contrasts.csv"), row.names = FALSE)
show <- frontier[(frontier$family == "cost" & frontier$kappa %in% c(0, .25, .5, 1, 2, kappa_star)) |
                   (frontier$family == "screen" & frontier$score == "plain" &
                      ((frontier$cT == .45 & frontier$cE == .45) | (frontier$cT == .05 & frontier$cE == .10))), ]
print(show[order(show$arm, show$family), c("arm", "family", "cT", "cE", "kappa", "active_acceptable",
           "active_correct", "active_near02", "active_loss", "active_false", "null_false", "false",
           "acceptable_utility", "active_overdose")], digits = 3, row.names = FALSE)
print(contrasts, digits = 3, row.names = FALSE)

pct <- function(x) sprintf("%.1f", 100 * x)
alloc <- c(plain3 = "Ordinary lookahead", joint3 = "Adjusted lookahead", cost3 = "Cost lookahead, \\(\\kappa=1\\)",
           cost3_calibrated = sprintf("Cost lookahead, \\(\\kappa=%s\\)", format(kappa_star)))
final <- list(list("Original cutoffs", frontier$family == "screen" & frontier$score == "plain" &
                     frontier$cT == .45 & frontier$cE == .45),
              list("Calibrated cutoffs", frontier$family == "screen" & frontier$score == "plain" &
                     frontier$cT == .05 & frontier$cE == .10),
              list("Cost, \\(\\kappa=1\\)", frontier$family == "cost" & frontier$kappa == 1),
              list(sprintf("Cost, \\(\\kappa=%s\\)", format(kappa_star)),
                   frontier$family == "cost" & frontier$kappa == kappa_star))
rows <- unlist(lapply(names(alloc), function(a) c(if (a != "plain3") "\\addlinespace",
  vapply(seq_along(final), function(k) {
    x <- frontier[final[[k]][[2L]] & frontier$arm == a, ]
    stopifnot(nrow(x) == 1L)
    paste0(paste(if (k == 1L) alloc[[a]] else "", final[[k]][[1L]], pct(x$active_acceptable),
                 pct(x$active_correct), pct(x$active_near02), sprintf("%.3f", x$active_loss),
                 sprintf("%.2f", x$active_overdose), pct(x$null_false), sep = " & "), " \\\\")
  }, character(1)))))
writeLines(rows, file.path(out, "eligibility_trial_cost_table.tex"))

arm_label <- c(plain3 = "Ordinary~lookahead", joint3 = "Adjusted~lookahead",
               cost3 = "Cost~lookahead*','~kappa==1",
               cost3_calibrated = sprintf("Cost~lookahead*','~kappa==%s", format(kappa_star)))
f <- frontier[frontier$arm %in% names(arm_label), ]
f$panel <- factor(arm_label[f$arm], levels = arm_label)
f$design <- factor(c(plain = "Screen, ordinary score", joint = "Screen, adjusted score",
                     cost = "Cost, no screen")[f$score],
                   levels = c("Screen, ordinary score", "Screen, adjusted score", "Cost, no screen"))
curve <- f[f$family == "cost", ]
curve <- curve[order(curve$panel, curve$kappa), ]
points <- f[f$family == "screen", ]
marks <- rbind(
  transform(f[f$family == "screen" & f$score == "plain" & f$cT == .45 & f$cE == .45, ], text = "Original"),
  transform(f[f$family == "screen" & f$score == "plain" & f$cT == .05 & f$cE == .10, ], text = "Calibrated"),
  transform(f[f$family == "cost" & f$kappa == 1, ], text = "kappa == 1"),
  transform(f[f$family == "cost" & f$kappa == kappa_star, ], text = sprintf("kappa == %s", format(kappa_star))))
plot <- ggplot() +
  geom_point(data = points, aes(100 * false, acceptable_utility, shape = design), size = 1.3,
             colour = "grey45", stroke = .4) +
  geom_path(data = curve, aes(100 * false, acceptable_utility, linetype = design), linewidth = .45,
            colour = "grey15") +
  geom_point(data = marks, aes(100 * false, acceptable_utility), shape = 1, size = 3, stroke = .6) +
  geom_text(data = marks, aes(100 * false, acceptable_utility, label = text,
                              hjust = ifelse(text == "Original", 1.25, -.25),
                              vjust = ifelse(text == sprintf("kappa == %s", format(kappa_star)), -.9, 1.4)),
            parse = TRUE, size = 2.4, colour = "grey15") +
  facet_wrap(~panel, nrow = 2, labeller = label_parsed) +
  scale_shape_manual(values = c(4, 2), name = NULL) +
  scale_linetype_manual(values = "solid", name = NULL) +
  scale_x_continuous("False recommendation (%)", expand = expansion(mult = c(.04, .12))) +
  scale_y_continuous("Mean utility of acceptable recommendations") +
  theme_bw(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = "grey60"),
        legend.key.width = unit(2, "lines"))
raw <- tempfile(fileext = ".pdf")
pdf(raw, width = 6.5, height = 5.4, family = "Helvetica", useDingbats = FALSE)
print(plot)
invisible(dev.off())
status <- system2(tools::find_gs_cmd(), c("-q", "-dNOPAUSE", "-dBATCH", "-dNOSAFER", "-sDEVICE=pdfwrite",
  "-dPDFSETTINGS=/prepress", "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-dAutoRotatePages=/None",
  paste0("-sOutputFile=", shQuote(args[2L])),
  "-c", shQuote("<< /NeverEmbed [ ] /AlwaysEmbed [/Helvetica /Helvetica-Bold /Symbol] >> setdistillerparams"),
  "-f", shQuote(raw)))
if (status != 0) stop("Ghostscript could not embed the fonts.")
