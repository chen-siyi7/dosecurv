args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
d <- read.csv(file.path(out, "state_value.csv"))
margin <- .001
null_case <- function(case) grepl("^Z1[1-6]_", case)

classify <- function(horizon, lower, upper) {
  x <- d[d$horizon == horizon & d$action != d$greedy, ]
  x$res <- x[[lower]] > margin & x$risk_precision
  x$none <- x[[upper]] <= margin & x$risk_precision
  per <- aggregate(cbind(res, none) ~ state + panel + action, x, min)
  st <- aggregate(cbind(res, none) ~ state + panel, per, function(v) c(any = max(v), all = min(v)))
  st <- do.call(data.frame, st)
  st$class <- ifelse(st$res.any == 1, "gain", ifelse(st$none.all == 1, "no_material_gain", "unresolved"))
  st[c("state", "panel", "class")]
}
counts <- do.call(rbind, lapply(list(c("one", "lower", "upper", "terminal"),
                                     c("one", "net_lower", "net_upper", "patient_utility"),
                                     c("two", "lower", "upper", "terminal"),
                                     c("two", "net_lower", "net_upper", "patient_utility")), function(s) {
  z <- classify(s[1L], s[2L], s[3L])
  tab <- as.data.frame(table(panel = z$panel, class = z$class))
  data.frame(horizon = s[1L], objective = s[4L], tab)
}))

one <- d[d$horizon == "one", ]
g <- one[one$action == one$greedy, c("state", "bank", "ranking", "added", "removed", "gain")]
names(g)[-(1:2)] <- paste0("greedy_", names(g)[-(1:2)])
a <- merge(one[one$action != one$greedy, ], g, by = c("state", "bank"))
a$reranking_difference <- a$ranking - a$greedy_ranking
a$eligibility_difference <- (a$added - a$removed) - (a$greedy_added - a$greedy_removed)
stopifnot(max(abs(a$extra_vs_greedy - a$reranking_difference - a$eligibility_difference)) < 1e-12)
a$res <- a$lower > margin & a$risk_precision
per <- aggregate(cbind(res, extra_vs_greedy, reranking_difference, eligibility_difference) ~
                   state + case + panel + action, a, function(v) c(min = min(v), mean = mean(v)))
per <- do.call(data.frame, per)
resolved <- per[per$res.min == 1, ]
best <- do.call(rbind, lapply(split(resolved, resolved$state), function(x) x[which.max(x$extra_vs_greedy.mean), ]))
best <- data.frame(state = best$state, case = best$case, panel = best$panel, action = best$action,
                   null_scenario = null_case(best$case), gain = best$extra_vs_greedy.mean,
                   reranking_difference = best$reranking_difference.mean,
                   eligibility_difference = best$eligibility_difference.mean)
best$eligibility_larger <- abs(best$eligibility_difference) > abs(best$reranking_difference)
write.csv(best, file.path(out, "state_value_resolved.csv"), row.names = FALSE)

gv <- aggregate(cbind(gain, ranking, added, removed) ~ state + case + action + greedy, one, max)
greedy_negative <- gv[gv$action == gv$greedy & gv$gain < -margin, ]
all_negative <- tapply(gv$gain < -margin, gv$state, all)
example <- one[one$state == 28L & one$action == one$greedy, "gain"]

mv <- aggregate(cbind(ranking, gain) ~ state + case + action, one, mean)
leaders <- do.call(rbind, lapply(split(mv, mv$state), function(x) {
  u <- which.max(x$gain); f <- which.max(x$ranking)
  data.frame(state = x$state[1L], case = x$case[1L], reranking_max = x$ranking[f],
             reranking_max_tied = sum(abs(x$ranking - x$ranking[f]) < 1e-12) > 1L,
             updated_leader = x$action[u], fixed_leader = x$action[f],
             updated_lead = x$gain[u] - max(x$gain[-u]), fixed_lead = x$ranking[f] - x$ranking[u])
}))
best$reranking_max <- leaders$reranking_max[match(best$state, leaders$state)]
best$fixed_shortfall <- best$reranking_max - mv$ranking[match(paste(best$state, best$action),
                                                               paste(mv$state, mv$action))]
write.csv(leaders, file.path(out, "state_value_fixed_set.csv"), row.names = FALSE)
differ <- leaders$updated_leader != leaders$fixed_leader

reference <- list(
  Z01 = list(c(.0400, .1600, .2800, .4400, .6200), c(-.40, .60, .88, .90, .70)),
  Z02 = list(c(.1150, .1860, .2900, .4600, .6500), c(-.15, .61, .86, .93, .80)),
  Z03 = list(c(.0070, .0260, .0750, .1650, .3200), c(-1.50, -.88, .06, .99, .94)),
  Z04 = list(c(.0045, .0140, .0380, .0790, .1290, .1820, .3400), c(-1.30, -.78, -.14, .42, .88, 1.20, 1.00)),
  Z05 = list(c(.0110, .0310, .0890, .1740, .2900, .4600, .6600), c(-1.00, -.18, .39, 1.00, .93, .65, .15)),
  Z06 = list(c(.0650, .3100, .4900, .6600, .8300), c(.19, .55, .91, 1.14, 1.24)),
  Z07 = list(c(.0025, .0140, .0480, .1200, .2600), c(-1.10, .50, .56, .56, .50)),
  Z08 = list(c(.0120, .0360, .1080, .1800, .3200), c(-.93, .15, .75, .85, .73)),
  Z09 = list(c(.0008, .0035, .0110, .0290, .0700), c(-.55, .10, .62, 1.10, 1.31)),
  Z10 = list(c(.0071, .0144, .0385, .1437, .4013), c(-.78, .17, .73, 1.06, .90)))
acceptable_dose <- function(case, dose) {
  if (dose < 1L || null_case(case)) return(FALSE)
  if (grepl("^(clear|near)_", case)) return(dose <= 4L)
  z <- reference[[substr(case, 1L, 3L)]]
  stopifnot(!is.null(z))
  z[[1L]][dose] < .20 && pnorm((-1 - z[[2L]][dose]) / .60) < .30
}
leader <- unique(one[c("state", "current_terminal")])
greedy_negative$leader <- leader$current_terminal[match(greedy_negative$state, leader$state)]
greedy_negative$leader_acceptable <- mapply(acceptable_dose, greedy_negative$case, greedy_negative$leader)
active_negative <- greedy_negative[!null_case(greedy_negative$case), ]
key <- data.frame(
  quantity = c("histories", "resolved_one_cohort", "eligibility_larger", "resolved_in_null_scenarios",
               "null_resolved_eligibility_larger", "greedy_negative_both_runs",
               "greedy_negative_null_scenarios", "null_histories", "every_assignment_negative_both_runs",
               "inactivity_null_example_greedy_value",
               "reranking_max_at_most_margin", "reranking_max_median",
               "resolved_reranking_max_at_most_margin", "resolved_below_reranking_max",
               "resolved_reranking_shortfall_above_margin",
               "reranking_max_tied", "fixed_lead_above_margin",
               "fixed_lead_and_updated_lead_above_margin",
               "greedy_negative_active_scenarios", "greedy_negative_active_leader_acceptable"),
  value = c(length(unique(one$state)), nrow(best), sum(best$eligibility_larger), sum(best$null_scenario),
            sum(best$null_scenario & best$eligibility_larger), nrow(greedy_negative),
            sum(null_case(greedy_negative$case)), sum(null_case(unique(one[c("state", "case")])$case)),
            sum(all_negative), mean(example),
            sum(leaders$reranking_max <= margin), median(leaders$reranking_max),
            sum(best$reranking_max <= margin), sum(best$fixed_shortfall > 1e-12),
            sum(best$fixed_shortfall > margin),
            sum(leaders$reranking_max_tied), sum(differ & leaders$fixed_lead > margin),
            sum(differ & leaders$updated_lead > margin & leaders$fixed_lead > margin),
            nrow(active_negative), sum(active_negative$leader_acceptable)))
write.csv(rbind(data.frame(horizon = NA, objective = NA, panel = NA, class = key$quantity, Freq = key$value),
                counts), file.path(out, "state_value_revision_summary.csv"), row.names = FALSE)
print(key, row.names = FALSE)
print(counts, row.names = FALSE)
