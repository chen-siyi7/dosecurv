args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2, length(args) == 1L || args[2L] == "smoke")
out <- args[1L]
smoke <- length(args) == 2L
dev <- read.csv(file.path(out, "cost_development_terminal.csv"), stringsAsFactors = FALSE)
pop <- read.csv(file.path(out, "cost_development_population.csv"), stringsAsFactors = FALSE)
val <- read.csv(file.path(out, "cost_validation_terminal.csv"), stringsAsFactors = FALSE)
archived_calibration <- read.csv(file.path(out, "boundary_calibration.csv"))
archived_paths <- read.csv(file.path(out, "boundary_paths.csv"), stringsAsFactors = FALSE)
scenarios <- read.csv(file.path(out, "boundary_scenarios.csv"), stringsAsFactors = FALSE)

upper95 <- function(x, n) if (x == n) 1 else qbeta(.95, x + 1, n - x)

profiles <- function(terminal, truth_of) {
  terminal <- terminal[order(terminal$case, terminal$replicate, terminal$dose), ]
  lapply(split(terminal, terminal$case), function(x) {
    J <- max(x$dose)
    first <- x[x$dose == 1L, ]
    field <- function(v) matrix(x[[v]], ncol = J, byrow = TRUE)
    eligible <- field("eligible")
    eligible[is.na(eligible)] <- FALSE
    c(list(case = x$case[1L], replicate = first$replicate, recorded = first$recorded_selected,
           final = first$final_present, any_eligible = rowSums(eligible) > 0,
           usable = first$available & !first$lowest_unsafe, eligible = eligible,
           n = field("n_dose"), tox = field("p_tox_excess"), inactive = field("p_inactive_excess"),
           utility_mean = field("utility"), joint = field("joint"), acceptability = field("acceptability"),
           base = if ("base" %in% names(first)) first$base[1L] else NA, shape = if ("shape" %in% names(first))
             first$shape[1L] else NA),
      truth_of(x$case[1L], J))
  })
}
development_truth <- function(case, J) {
  t <- pop[pop$case == case, ]
  t <- t[order(t$dose), ]
  stopifnot(nrow(t) == J)
  list(utility = t$utility, acceptable = as.logical(t$acceptable), optimum = t$optimum[1L],
       best = t$best[1L], active = t$active[1L])
}
validation_truth <- function(case, J) {
  t <- scenarios[scenarios$case == case, ]
  t <- t[order(t$dose), ]
  stopifnot(nrow(t) == J)
  ok <- t$toxicity < .20 & t$inactivity < .30
  optimum <- if (any(ok)) which.max(ifelse(ok, t$utility, -Inf)) else NA_integer_
  stopifnot(identical(as.integer(optimum), as.integer(t$optimum[1L])))
  list(utility = t$utility, acceptable = ok, optimum = optimum,
       best = if (is.na(optimum)) 0 else t$utility[optimum], active = !is.na(optimum))
}
pick <- function(value, ok) {
  value[!ok | is.na(value)] <- -Inf
  chosen <- max.col(value, ties.method = "first")
  chosen[rowSums(ok) == 0] <- NA_integer_
  chosen
}
screen_rule <- function(p, cT, cE) {
  ok <- p$n >= 3L & p$tox < cT & p$inactive < cE
  ok[is.na(ok)] <- FALSE
  ok[!(p$final & p$any_eligible), ] <- FALSE
  stopifnot(!any(ok & !p$eligible))
  pick(p$utility_mean, ok)
}
cost_rule <- function(p, kappa) {
  ok <- p$n >= 3L & matrix(p$usable, nrow(p$n), ncol(p$n))
  ok[is.na(ok)] <- FALSE
  payoff <- p$joint - kappa * (1 - p$acceptability)
  chosen <- pick(payoff, ok)
  value <- payoff[cbind(seq_along(chosen), ifelse(is.na(chosen), 1L, chosen))]
  chosen[!is.na(chosen) & !(value > 0)] <- NA_integer_
  chosen
}
metrics <- function(p, chosen) {
  none <- is.na(chosen)
  valid <- !none & p$acceptable[ifelse(none, 1L, chosen)]
  u <- ifelse(valid, p$utility[ifelse(none, 1L, chosen)], 0)
  data.frame(correct = as.numeric(if (p$active) !none & chosen %in% p$optimum else none),
             near02 = as.numeric(if (p$active) valid & p$best - u <= .02 + 1e-12 else none),
             loss = p$best - u, false_recommendation = as.numeric(!none & !valid),
             no_recommendation = as.numeric(none), selected = chosen)
}
summarize_rule <- function(ps, chooser) do.call(rbind, lapply(ps, function(p) {
  m <- metrics(p, chooser(p))
  x <- sum(m$false_recommendation)
  data.frame(case = p$case, active = p$active, n = nrow(m), loss = mean(m$loss), correct = mean(m$correct),
             false_rate = x / nrow(m), false_upper = upper95(x, nrow(m)))
}))
calibrate <- function(by_case) {
  active <- by_case$active
  stopifnot(sum(active) == 10L, sum(!active) == 6L)
  data.frame(active_loss = mean(by_case$loss[active]), active_correct = mean(by_case$correct[active]),
             worst_null_rate = max(by_case$false_rate[!active]),
             worst_null_upper = max(by_case$false_upper[!active]))
}

development <- profiles(dev, development_truth)
stopifnot(length(development) == 16L,
          all(vapply(development, function(p) identical(!is.na(p$optimum), p$active), logical(1))))
grid <- c(.05, .10, .20, .30, .45)
cuts <- expand.grid(cT = grid, cE = grid)
for (p in development)
  stopifnot(identical(as.integer(screen_rule(p, .45, .45)), as.integer(p$recorded)))
replayed <- do.call(rbind, lapply(seq_len(nrow(cuts)), function(k)
  data.frame(cuts[k, ], calibrate(summarize_rule(development, function(p)
    screen_rule(p, cuts$cT[k], cuts$cE[k]))))))
if (!smoke) {
  a <- archived_calibration[order(archived_calibration$cE, archived_calibration$cT), ]
  r <- replayed[order(replayed$cE, replayed$cT), ]
  stopifnot(max(abs(as.matrix(a[c("cT", "cE", "active_loss", "active_correct", "worst_null_rate",
                                   "worst_null_upper")]) -
                      as.matrix(r[c("cT", "cE", "active_loss", "active_correct", "worst_null_rate",
                                   "worst_null_upper")]))) < 1e-12)
  message("Reproduced the 25 rows of boundary_calibration.csv.")
}
kappas <- round(seq(0, 5, by = .05), 2)
calibration <- do.call(rbind, lapply(kappas, function(k)
  data.frame(kappa = k, calibrate(summarize_rule(development, function(p) cost_rule(p, k))))))
calibration$pass <- calibration$worst_null_upper <= .10
if (smoke) calibration$pass[] <- TRUE
stopifnot(any(calibration$pass), tail(calibration$pass, 1L))
passing <- calibration[calibration$pass, ]
chosen <- passing[order(passing$active_loss, passing$worst_null_upper, passing$kappa), ][1L, ]
calibration$chosen <- calibration$kappa == chosen$kappa
write.csv(calibration, file.path(out, "cost_calibration.csv"), row.names = FALSE)
kappa_star <- chosen$kappa
message("Calibrated cost: ", kappa_star, " (", sum(calibration$pass), " of ", nrow(calibration),
        " costs pass; smallest passing cost ", min(passing$kappa), ").")
print(chosen)
cutoff_chosen <- archived_calibration[archived_calibration$pass, ]
cutoff_chosen <- cutoff_chosen[order(cutoff_chosen$active_loss), ][1L, ]
message("Calibrated cutoffs on the same profiles: loss ", signif(cutoff_chosen$active_loss, 5),
        ", correct ", cutoff_chosen$active_correct, ", worst null upper ", signif(cutoff_chosen$worst_null_upper, 4))

validation <- profiles(val, validation_truth)
stopifnot(length(validation) == 12L)
rules <- list(original = function(p) screen_rule(p, .45, .45),
              calibrated = function(p) screen_rule(p, .05, .10),
              cost_one = function(p) cost_rule(p, 1),
              cost_calibrated = function(p) cost_rule(p, kappa_star))
paths <- do.call(rbind, lapply(validation, function(p) do.call(rbind, lapply(names(rules), function(rule) {
  m <- metrics(p, rules[[rule]](p))
  a <- archived_paths[archived_paths$case == p$case & archived_paths$rule == rule, ]
  a <- a[order(a$replicate), ]
  if (nrow(a)) {
    a <- a[a$replicate %in% p$replicate, ]
    stopifnot(nrow(a) == nrow(m), smoke || nrow(a) == 120L, identical(a$replicate, p$replicate), identical(as.integer(a$selected), as.integer(m$selected)),
              identical(as.numeric(a$correct), m$correct),
              identical(as.numeric(a$false_recommendation), m$false_recommendation),
              max(abs(a$loss - m$loss)) < 1e-9)
  }
  base <- archived_paths[archived_paths$case == p$case & archived_paths$rule == "original", ]
  base <- base[match(p$replicate, base$replicate), ]
  data.frame(case = p$case, base = p$base, shape = p$shape, replicate = p$replicate, rule = rule, m,
             never_optimal = base$never_optimal, overdose_patients = base$overdose_patients)
}))))
message("Reproduced the archived final decisions on ", nrow(paths) / length(rules), " validation paths.")
cells <- aggregate(paths[c("correct", "near02", "loss", "false_recommendation", "no_recommendation",
                           "never_optimal", "overdose_patients")], paths[c("case", "base", "shape", "rule")], mean)
cells$n <- aggregate(paths$correct, paths[c("case", "base", "shape", "rule")], length)$x
cells$false_upper <- mapply(upper95, round(cells$false_recommendation * cells$n), cells$n)
cells <- cells[order(cells$base, cells$shape, cells$rule), ]
write.csv(cells, file.path(out, "cost_validation_summary.csv"), row.names = FALSE)

pair <- function(data, group, first, second, metrics) {
  data <- data[order(data$case, data$replicate), ]
  x <- data[data$rule == first, ]
  y <- data[data$rule == second, ]
  stopifnot(identical(x$case, y$case), identical(x$replicate, y$replicate))
  do.call(rbind, lapply(metrics, function(k) {
    strata <- split(x[[k]] - y[[k]], x$case)
    estimate <- mean(vapply(strata, mean, numeric(1)))
    se <- sqrt(sum(vapply(strata, function(d) var(d) / length(d), numeric(1)))) / length(strata)
    data.frame(group = group, first = first, second = second, metric = k, n = nrow(x),
               estimate = estimate, lower = estimate - 1.96 * se, upper = estimate + 1.96 * se)
  }))
}
intervals <- do.call(rbind, lapply(split(paths, paths$base), function(x) do.call(rbind, lapply(
  list(c("cost_calibrated", "calibrated"), c("cost_calibrated", "original"), c("cost_one", "calibrated")),
  function(r) pair(x, x$base[1L], r[1L], r[2L],
                   c("correct", "near02", "loss", "false_recommendation", "no_recommendation"))))))
write.csv(intervals, file.path(out, "cost_validation_paired_intervals.csv"), row.names = FALSE)

labels <- c(clear_active = "Clear active", boundary_active = "Boundary active",
            toxicity_null = "Toxicity null", inactivity_null = "Inactivity null")
shapes <- c(gaussian = "Gaussian", heteroscedastic = "Unequal variance", skew = "Skewed")
lines <- character()
for (b in names(labels)) {
  for (s in names(shapes)) {
    x <- cells[cells$base == b & cells$shape == s, ]
    value <- function(rule) {
      y <- x[x$rule == rule, ]
      sprintf("%.1f", 100 * if (grepl("active", b)) y$correct else y$false_recommendation)
    }
    o <- x[x$rule == "original", ]
    untried <- if (grepl("active", b)) sprintf("%.1f", 100 * o$never_optimal) else ""
    lines <- c(lines, sprintf("%s & %s & %s & %s & %s & %s & %.2f \\\\",
                              if (s == "gaussian") labels[[b]] else "", shapes[[s]], value("original"),
                              value("calibrated"), value("cost_calibrated"), untried,
                              round(o$overdose_patients + 1e-9, 2)))
  }
  if (b != tail(names(labels), 1L)) lines <- c(lines, "\\addlinespace")
}
writeLines(lines, file.path(out, "cost_validation_table.tex"))
by_base <- aggregate(cells[c("correct", "false_recommendation", "loss", "no_recommendation")],
                     cells[c("base", "rule")], mean)
print(by_base[order(by_base$base, by_base$rule), ], digits = 4)
print(intervals, digits = 3)

draws <- if (smoke) 200L else 2000L
set.seed(20261202L)
grid_rules <- rbind(data.frame(family = "cutoffs", cT = cuts$cT, cE = cuts$cE, kappa = NA_real_),
                    data.frame(family = "cost", cT = NA_real_, cE = NA_real_, kappa = kappas))
per_profile <- lapply(development, function(p) {
  chosen <- cbind(vapply(seq_len(nrow(cuts)), function(k) as.integer(screen_rule(p, cuts$cT[k], cuts$cE[k])),
                         integer(length(p$replicate))),
                  vapply(kappas, function(k) as.integer(cost_rule(p, k)), integer(length(p$replicate))))
  m <- lapply(seq_len(ncol(chosen)), function(j) metrics(p, chosen[, j]))
  list(active = p$active, false = vapply(m, `[[`, numeric(nrow(chosen)), "false_recommendation"),
       loss = vapply(m, `[[`, numeric(nrow(chosen)), "loss"))
})
n_trials <- unique(vapply(per_profile, function(x) nrow(x$loss), integer(1)))
stopifnot(length(n_trials) == 1L)
upper_matrix <- function(x, n) {
  u <- qbeta(.95, x + 1, pmax(n - x, 1))
  u[x >= n] <- 1
  u
}
summarize_weights <- function(freq) {
  worst <- matrix(0, nrow(freq), nrow(grid_rules))
  loss <- matrix(0, nrow(freq), nrow(grid_rules))
  for (x in per_profile) {
    if (x$active) loss <- loss + (freq %*% x$loss) / n_trials / 10
    else worst <- pmax(worst, upper_matrix(freq %*% x$false, n_trials))
  }
  list(worst = worst, loss = loss)
}
check <- summarize_weights(matrix(1L, 1L, n_trials))
is_cost <- grid_rules$family == "cost"
stopifnot(max(abs(check$worst[1L, is_cost] - calibration$worst_null_upper)) < 1e-12,
          max(abs(check$loss[1L, is_cost] - calibration$active_loss)) < 1e-12,
          max(abs(check$worst[1L, !is_cost] - replayed$worst_null_upper)) < 1e-12,
          max(abs(check$loss[1L, !is_cost] - replayed$active_loss)) < 1e-12)
boot <- summarize_weights(t(vapply(seq_len(draws), function(i)
  tabulate(sample.int(n_trials, n_trials, TRUE), n_trials), integer(n_trials))))
pick_rule <- function(b, family) {
  use <- which(grid_rules$family == family & boot$worst[b, ] <= .10)
  if (!length(use)) return(NA_integer_)
  key <- grid_rules[use, ]
  use[order(boot$loss[b, use], boot$worst[b, use], key$kappa, key$cT, key$cE)[1L]]
}
chosen_cost <- vapply(seq_len(draws), pick_rule, integer(1), family = "cost")
chosen_cut <- vapply(seq_len(draws), pick_rule, integer(1), family = "cutoffs")
bootstrap <- data.frame(grid_rules, pass_share = colMeans(boot$worst <= .10),
                        chosen_share = tabulate(c(chosen_cost, chosen_cut), nrow(grid_rules)) / draws)
write.csv(bootstrap, file.path(out, "cost_calibration_bootstrap.csv"), row.names = FALSE)
kappa_boot <- grid_rules$kappa[chosen_cost]
message("Bootstrap (", draws, " resamples): no passing cost in ", sum(is.na(chosen_cost)),
        "; chosen cost median ", median(kappa_boot, na.rm = TRUE), ", 2.5% to 97.5% quantiles ",
        paste(quantile(kappa_boot, c(.025, .975), na.rm = TRUE, type = 1), collapse = " to "),
        "; calibrated cost chosen in ", sum(kappa_boot == kappa_star, na.rm = TRUE), ", passes in ",
        sum(boot$worst[, is_cost][, kappas == kappa_star] <= .10), ", kappa = 1 passes in ",
        sum(boot$worst[, is_cost][, kappas == 1] <= .10), ".")
cut_share <- bootstrap[!is_cost & bootstrap$chosen_share > 0, c("cT", "cE", "pass_share", "chosen_share")]
print(cut_share[order(-cut_share$chosen_share), ], row.names = FALSE)

by_rule <- do.call(rbind, lapply(seq_len(nrow(grid_rules)), function(r) {
  rule <- grid_rules[r, ]
  m <- do.call(rbind, lapply(validation, function(p) {
    chosen <- if (rule$family == "cost") cost_rule(p, rule$kappa) else screen_rule(p, rule$cT, rule$cE)
    x <- metrics(p, chosen)
    data.frame(case = p$case, base = p$base, correct = mean(x$correct), loss = mean(x$loss),
               false = mean(x$false_recommendation), upper = upper95(sum(x$false_recommendation), nrow(x)))
  }))
  null <- grepl("null", m$base)
  data.frame(rule,
             clear_correct = mean(m$correct[m$base == "clear_active"]),
             boundary_correct = mean(m$correct[m$base == "boundary_active"]),
             active_loss = mean(m$loss[!null]),
             toxicity_null_false = mean(m$false[m$base == "toxicity_null"]),
             inactivity_null_false = mean(m$false[m$base == "inactivity_null"]),
             worst_null_false = max(m$false[null]), worst_null_upper = max(m$upper[null]))
}))
write.csv(by_rule, file.path(out, "cost_validation_by_rule.csv"), row.names = FALSE)
