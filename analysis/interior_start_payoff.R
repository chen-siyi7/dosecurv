args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1]
profile <- c("lower optimum", "middle optimum", "upper optimum",
             "toxicity boundary", "inactivity boundary", "toxicity null", "inactivity null")
tox <- rbind(c(.08,.18,.33), c(.12,.24,.43), c(.11,.20,.31),
             c(.37,.41,.53), c(.12,.22,.33), c(.42,.54,.68), c(.10,.19,.30))
eff <- rbind(c(.72,.68,.65), c(.36,.71,.72), c(.29,.51,.77),
             c(.62,.68,.73), c(.44,.46,.53), c(.59,.70,.76), c(.30,.39,.43))
prior <- rep(1 / length(profile), length(profile))
utility <- (1 + eff - tox) / 2
acceptable <- tox < .40 & eff > .45
optimum <- apply(ifelse(acceptable, utility, -Inf), 1L, function(u) if (all(u == -Inf)) 0L else which.max(u))

patterns <- as.matrix(expand.grid(neither = 0:3, activity = 0:3, dlt = 0:3, both = 0:3))
patterns <- patterns[rowSums(patterns) == 3L, ]
likelihoods <- lapply(1:3, function(j) {
  cells <- cbind((1 - eff[, j]) * (1 - tox[, j]), eff[, j] * (1 - tox[, j]),
                 (1 - eff[, j]) * tox[, j], eff[, j] * tox[, j])
  vapply(seq_len(nrow(patterns)), function(z)
    vapply(seq_along(profile), function(i) dmultinom(patterns[z, ], prob = cells[i, ]), numeric(1)),
    numeric(length(profile)))
})

payoff <- function(score, outside) if (score == "ordinary") utility else outside + acceptable * (utility - outside)

values <- function(post, count, minimum, outside, score) {
  possible <- drop(crossprod(post, eff > .45)) > .03 & drop(crossprod(post, tox < .40)) > .05 & count >= minimum
  scores <- drop(crossprod(post, payoff(score, outside)))
  c(choice = which.max(c(outside, ifelse(possible, scores, -Inf))) - 1L, score = max(c(outside, scores[possible])))
}

paths <- list()
assignments <- list()
for (score in c("ordinary", "adjusted")) for (start in 1:2) for (outside in c(0, .65))
  for (z in seq_len(nrow(patterns))) {
    first_law <- likelihoods[[start]][, z]
    post <- prior * first_law / sum(prior * first_law)
    count <- integer(3L)
    count[start] <- 3L
    allowed <- which(abs(1:3 - start) <= 1L & drop(crossprod(post, tox < .40)) >= .5 &
                       drop(crossprod(post, eff > .45)) > .03)
    evaluated <- lapply(allowed, function(a) {
      joint <- likelihoods[[a]] * post
      mass <- colSums(joint)
      updated_count <- count
      updated_count[a] <- updated_count[a] + 3L
      lapply(c(0L, 3L), function(m) {
        v <- vapply(seq_len(ncol(joint)), function(k)
          values(joint[, k] / mass[k], updated_count, m, outside, score), numeric(2))
        list(choice = v["choice", ], value = sum(v["score", ] * mass))
      })
    })
    winner <- vapply(1:2, function(rule) {
      if (!length(allowed)) return(0L)
      quality <- vapply(evaluated, function(x) x[[rule]]$value, numeric(1))
      allowed[which(quality >= max(quality) - 1e-12)[1L]]
    }, integer(1))
    assignments[[length(assignments) + 1L]] <- data.frame(
      score = score, start = start, outside = outside, first_pattern = z,
      anticipated = c(0L, 3L), selected = winner)
    for (rule in 1:2) {
      a <- winner[rule]
      for (p in seq_along(profile)) {
        law <- first_law[p] * if (a > 0L) likelihoods[[a]][p, ] else 1
        for (final in 1:2) {
          selected <- if (a > 0L) evaluated[[match(a, allowed)]][[final]]$choice else 0L
          other <- if (a > 0L) evaluated[[match(a, allowed)]][[3L - final]]$choice else 0L
          good <- c(FALSE, acceptable[p, ])[selected + 1L]
          paths[[length(paths) + 1L]] <- data.frame(
            score = score, profile = profile[p], start = start, outside = outside,
            anticipated = (rule - 1L) * 3L, final_minimum = (final - 1L) * 3L,
            mass = sum(law), assignment_change = sum(law) * (winner[1L] != winner[2L]),
            recommended = sum(law * (selected > 0L)), acceptable = sum(law * good),
            correct = sum(law * (selected > 0L & selected == optimum[p])),
            false = sum(law * (selected > 0L & !good)),
            acceptable_utility = sum(law * ifelse(good, c(0, utility[p, ])[selected + 1L], 0)),
            recommended_utility = sum(law * c(0, utility[p, ])[selected + 1L]),
            replay_change = sum(law * (selected != other)),
            expected_dlt = sum(law) * 3 * (tox[p, start] + c(0, tox[p, ])[a + 1L]))
        }
      }
    }
  }
assignments <- do.call(rbind, assignments)
middle <- subset(assignments, start == 2L & outside == 0 & anticipated == 3L)
paired_middle <- merge(subset(middle, score == "ordinary"), subset(middle, score == "adjusted"),
                       by = "first_pattern", suffixes = c(".ordinary", ".adjusted"))
stopifnot(nrow(paired_middle) == nrow(patterns),
          all(paired_middle$selected.ordinary == paired_middle$selected.adjusted))
write.csv(assignments, file.path(out, "interior_trial_assignment_check.csv"), row.names = FALSE)
paths <- do.call(rbind, paths)
group <- c("score", "profile", "start", "outside", "anticipated", "final_minimum")
measure <- setdiff(names(paths), group)
profiles <- aggregate(paths[measure], paths[group], sum)
stopifnot(max(abs(profiles$mass - 1)) < 1e-12,
          max(abs(profiles$recommended - profiles$acceptable - profiles$false)) < 1e-12)

archived <- read.csv(file.path(out, "interior_trial_summary.csv"))
check <- merge(archived, profiles[profiles$score == "ordinary", ],
               by = c("profile", "start", "outside", "anticipated", "final_minimum"))
stopifnot(nrow(check) == nrow(archived))
for (v in c("recommended", "acceptable", "correct", "false", "assignment_change", "replay_change", "expected_dlt"))
  stopifnot(max(abs(check[[paste0(v, ".x")]] - check[[paste0(v, ".y")]])) < 1e-12)

summary <- aggregate(profiles[setdiff(measure, "mass")], profiles[setdiff(group, "profile")], mean)
write.csv(profiles, file.path(out, "interior_trial_payoff_profiles.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "interior_trial_payoff_summary.csv"), row.names = FALSE)
show <- summary[summary$outside == 0 & summary$final_minimum == 3L, ]
print(show[order(show$score, show$start, show$anticipated), ], digits = 4, row.names = FALSE)

pct <- function(x) sprintf("%.1f", 100 * x)
label <- c(ordinary = "Ordinary", adjusted = "Adjusted")
plan <- c(`0` = "Ignored", `3` = "Anticipated")
rows <- unlist(lapply(1:2, function(st) {
  x <- show[show$start == st, ]
  x <- x[order(match(x$score, names(label)), x$anticipated), ]
  c(if (st == 2L) "\\addlinespace",
    paste0("\\multicolumn{7}{@{}l}{", c("Lowest", "Middle")[st], " starting dose} \\\\"),
    paste0(paste(label[x$score], plan[as.character(x$anticipated)], pct(x$acceptable), pct(x$correct),
                 pct(x$false), sprintf("%.3f", x$acceptable_utility), sprintf("%.2f", x$expected_dlt),
                 sep = " & "), " \\\\"))
}))
writeLines(rows, file.path(out, "interior_trial_payoff_table.tex"))

pp <- profiles[profiles$outside == 0 & profiles$final_minimum == 3L, ]
policy <- list(c("ordinary", 0L), c("ordinary", 3L), c("adjusted", 3L))
G <- vapply(profile, function(pr) {
  cells <- unlist(lapply(1:2, function(st) vapply(policy, function(k) {
    y <- pp[pp$profile == pr & pp$start == st & pp$score == k[1L] & pp$anticipated == as.integer(k[2L]), ]
    stopifnot(nrow(y) == 1L)
    pct(if (optimum[match(pr, profile)] > 0L) y$correct else y$false)
  }, character(1))))
  paste(c(paste0(toupper(substring(pr, 1, 1)), substring(pr, 2)), cells), collapse = " & ")
}, character(1))
writeLines(paste0(G, " \\\\"), file.path(out, "interior_trial_payoff_profile_table.tex"))
