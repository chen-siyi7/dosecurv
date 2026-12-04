args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
profile <- c("lower optimum", "middle optimum", "upper optimum",
             "toxicity boundary", "inactivity boundary", "toxicity null", "inactivity null")
tox <- rbind(c(.08,.18,.33), c(.12,.24,.43), c(.11,.20,.31),
             c(.37,.41,.53), c(.12,.22,.33), c(.42,.54,.68), c(.10,.19,.30))
eff <- rbind(c(.72,.68,.65), c(.36,.71,.72), c(.29,.51,.77),
             c(.62,.68,.73), c(.44,.46,.53), c(.59,.70,.76), c(.30,.39,.43))
prior <- rep(1 / length(profile), length(profile))
utility <- (1 + eff - tox) / 2
acceptable <- tox < .40 & eff > .45
optimum <- apply(ifelse(acceptable, utility, -Inf), 1L, function(u) {
  if (all(u == -Inf)) 0L else which.max(u)
})
write.csv(data.frame(profile = rep(profile, times = 3L), dose = rep(1:3, each = length(profile)),
                     toxicity = as.vector(tox), activity = as.vector(eff),
                     optimum = rep(optimum, times = 3L)),
          file.path(out, "interior_trial_profiles.csv"), row.names = FALSE)

patterns <- as.matrix(expand.grid(neither = 0:3, activity = 0:3, dlt = 0:3, both = 0:3))
patterns <- patterns[rowSums(patterns) == 3L, ]
likelihoods <- lapply(1:3, function(j) {
  e <- eff[, j]
  t <- tox[, j]
  cells <- cbind((1-e)*(1-t), e*(1-t), (1-e)*t, e*t)
  result <- vapply(seq_len(nrow(patterns)), function(z) {
    vapply(seq_along(profile), function(i) dmultinom(patterns[z, ], prob = cells[i, ]), numeric(1))
  }, numeric(length(profile)))
  stopifnot(max(abs(rowSums(result) - 1)) < 1e-14)
  result
})

values <- function(post, count, minimum, outside, retain = NULL) {
  activity <- drop(crossprod(post, eff > .45))
  toxicity <- drop(crossprod(post, tox < .40))
  possible <- if (is.null(retain)) activity > .03 & toxicity > .05 & count >= minimum else retain
  scores <- drop(crossprod(post, utility))
  proposed <- which.max(c(outside, ifelse(possible, scores, -Inf))) - 1L
  list(choice = proposed, score = max(c(outside, scores[possible])), possible = possible)
}

branches <- list()
paths <- list()
for (start in 1:2) for (outside in c(0, .65)) for (z in seq_len(nrow(patterns))) {
  first_law <- likelihoods[[start]][, z]
  post <- prior * first_law / sum(prior * first_law)
  count <- integer(3L)
  count[start] <- 3L
  allowed <- which(abs(1:3 - start) <= 1L &
                     drop(crossprod(post, tox < .40)) >= .5 &
                     drop(crossprod(post, eff > .45)) > .03)
  evaluated <- lapply(allowed, function(a) {
    likelihood <- likelihoods[[a]]
    unnormalized <- likelihood * post
    mass <- colSums(unnormalized)
    posterior <- sweep(unnormalized, 2L, mass, "/")
    updated_count <- count
    updated_count[a] <- updated_count[a] + 3L
    result <- lapply(c(0L, 3L), function(m) {
      old <- values(post, count, m, outside)$possible
      outputs <- vapply(seq_len(ncol(posterior)), function(k) {
        d <- posterior[, k]
        updated <- values(d, updated_count, m, outside)
        fixed <- values(d, count, m, outside, retain = old)$score
        common <- values(d, count, m, outside, retain = old & updated$possible)$score
        c(choice = updated$choice, updated = updated$score, fixed = fixed,
          entry = updated$score - common, loss = fixed - common)
      }, numeric(5))
      stopifnot(max(abs(outputs["updated", ] - outputs["fixed", ] -
                         outputs["entry", ] + outputs["loss", ])) < 1e-14)
      list(choice = unname(outputs["choice", ]),
           score = drop(outputs[-1L, , drop = FALSE] %*% mass))
    })
    result
  })
  winner <- vapply(seq_len(2L), function(rule) {
    if (!length(allowed)) return(0L)
    quality <- vapply(evaluated, function(x) x[[rule]]$score["updated"], numeric(1))
    allowed[which(quality >= max(quality) - 1e-12)[1L]]
  }, integer(1))
  for (i in seq_along(allowed)) for (rule in seq_len(2L)) {
    val <- evaluated[[i]][[rule]]$score
    branches[[length(branches) + 1L]] <- data.frame(
      start = start, outside = outside, first_pattern = z, as.list(patterns[z, ]),
      action = allowed[i], minimum = (rule - 1L) * 3L,
      updated_value = val["updated"], fixed_value = val["fixed"], entry = val["entry"],
      loss = val["loss"], chosen = allowed[i] == winner[rule],
      predictive_first_mass = sum(prior * first_law), row.names = NULL
    )
  }
  for (rule in seq_len(2L)) {
    a <- winner[rule]
    i <- match(a, allowed)
    for (p in seq_along(profile)) {
      law <- first_law[p] * if (a > 0L) likelihoods[[a]][p, ] else 1
      selected0 <- if (a > 0L) evaluated[[i]][[1L]]$choice else 0L
      selected3 <- if (a > 0L) evaluated[[i]][[2L]]$choice else 0L
      for (minimum in c(0L, 3L)) {
        selected <- if (minimum == 0L) selected0 else selected3
        good <- c(FALSE, acceptable[p, ])[selected + 1L]
        correct <- selected > 0L & selected == optimum[p]
        failure <- selected > 0L & !good
        paths[[length(paths) + 1L]] <- data.frame(
          profile = profile[p], start = start, outside = outside,
          anticipated = (rule - 1L) * 3L, final_minimum = minimum, first_pattern = z,
          mass = sum(law), second_dose = a, assignment_change = winner[1L] != winner[2L],
          recommended = sum(law * (selected > 0L)), acceptable = sum(law * good),
          correct = sum(law * correct), false = sum(law * failure),
          replay_change = sum(law * (selected0 != selected3)),
          expected_dlt = sum(law) * 3 * (tox[p, start] + c(0, tox[p, ])[a + 1L])
        )
      }
    }
  }
}
paths <- do.call(rbind, paths)
paths$assignment_change <- paths$mass * paths$assignment_change
group <- c("profile", "start", "outside", "anticipated", "final_minimum")
output <- c("mass", "recommended", "acceptable", "correct", "false",
            "assignment_change", "replay_change", "expected_dlt")
summary <- aggregate(paths[output], paths[group], sum)
stopifnot(max(abs(summary$mass - 1)) < 1e-14,
          max(abs(summary$recommended - summary$acceptable - summary$false)) < 1e-14)
write.csv(do.call(rbind, branches), file.path(out, "interior_trial_first_branches.csv"), row.names = FALSE)
write.csv(paths, file.path(out, "interior_trial_path_contributions.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "interior_trial_summary.csv"), row.names = FALSE)
