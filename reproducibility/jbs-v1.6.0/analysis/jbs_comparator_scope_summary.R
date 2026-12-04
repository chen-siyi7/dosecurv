args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
folder <- args[1L]
mode <- if (length(args) == 2L) args[2L] else "all"
stopifnot(mode %in% c("comparison", "scope", "development", "all"))
read_result <- function(name) read.csv(file.path(folder, name), stringsAsFactors = FALSE)
output <- function(x, name) write.csv(x, file.path(folder, name), row.names = FALSE)
upper <- function(x, n) ifelse(x == n, 1, qbeta(.95, x + 1, pmax(1, n - x)))
estimate <- function(differences) {
  n <- sum(lengths(differences))
  stopifnot(n > 1L, all(lengths(differences) > 1L), all(is.finite(unlist(differences))))
  means <- vapply(differences, mean, numeric(1))
  variance <- vapply(differences, function(x) var(x) / length(x), numeric(1))
  value <- mean(means)
  error <- sqrt(sum(variance)) / length(variance)
  c(estimate = value, lo = value - qnorm(.975) * error, hi = value + qnorm(.975) * error, n = n)
}

if (mode %in% c("comparison", "all")) {
  paths <- read_result("jbs_comparator_paths.csv.gz")
  cutoffs <- read_result("jbs_comparator_cutoffs.csv")
  targets <- read_result("jbs_comparator_targets.csv")
  metrics <- c("near", "correct", "loss", "above", "enrolled", "false", "none")
  current <- paths[paths$id == "updated", ]
  n_profile <- table(current$case)
  stopifnot(length(n_profile) == 9L, sum(n_profile) == 3120L,
            !anyDuplicated(current[c("case", "replicate")]), nrow(cutoffs) == 8L)
  panels <- split(paths, paths[c("id", "ranking", "comparison")], drop = TRUE)
  assemble <- function(x) {
    truth <- split(x, x$case)
    stopifnot(identical(as.integer(n_profile[names(truth)]), unname(vapply(truth, nrow, integer(1)))))
    do.call(rbind, lapply(truth, function(cell) {
      k <- nrow(cell)
      nfalse <- sum(cell$false)
      data.frame(cell[1L, c("case", "active", "id", "ranking", "comparison")], n = k,
                 as.list(colMeans(cell[metrics])), false_count = nfalse, false_upper = upper(nfalse, k))
    }))
  }
  cells <- do.call(rbind, lapply(panels, assemble))
  rownames(cells) <- NULL
  output(cells, "jbs_comparator_by_profile.csv")
  summarize <- function(x) {
    active <- x[x$active, ]
    null <- x[!x$active, ]
    stopifnot(nrow(active) == 7L, nrow(null) == 2L)
    data.frame(x[1L, c("id", "ranking", "comparison")], as.list(colMeans(active[metrics])),
               worst_null = max(null$false), worst_null_upper = max(null$false_upper))
  }
  rates <- do.call(rbind, lapply(split(cells, cells[c("id", "ranking", "comparison")], drop = TRUE), summarize))
  rates <- merge(rates, cutoffs[c("id", "ranking", "cT", "cE", "upper", "passing")],
                 by = c("id", "ranking"), all.x = TRUE)
  rates <- merge(rates, targets[c("id", "efficacy_target")], by = "id", all.x = TRUE)
  rates$cT[rates$id == "updated"] <- .05
  rates$cE[rates$id == "updated"] <- .10
  output(rates, "jbs_comparator_rates.csv")

  contrasts <- lapply(panels, function(x) {
    pair <- merge(x, current, by = c("case", "replicate", "active"), suffixes = c(".published", ".updated"))
    stopifnot(nrow(pair) == nrow(current))
    pair <- pair[pair$active, ]
    tag <- x[1L, c("id", "ranking", "comparison")]
    do.call(rbind, lapply(metrics, function(name) {
      difference <- pair[[paste0(name, ".updated")]] - pair[[paste0(name, ".published")]]
      data.frame(tag, outcome = name, as.list(estimate(split(difference, pair$case))))
    }))
  })
  contrasts <- do.call(rbind, contrasts)
  rownames(contrasts) <- NULL
  output(contrasts, "jbs_comparator_paired.csv")
  matched_rankings <- function(x) {
    u <- merge(x[x$ranking == "weighted", ], x[x$ranking == "efficacy", ],
               by = c("case", "replicate", "active", "id", "comparison"), suffixes = c(".weighted", ".efficacy"))
    stopifnot(nrow(u) == nrow(current), all(u$enrolled.weighted == u$enrolled.efficacy),
              all(u$above.weighted == u$above.efficacy))
    a <- replace(u$selected.weighted, is.na(u$selected.weighted), 0L)
    b <- replace(u$selected.efficacy, is.na(u$selected.efficacy), 0L)
    data.frame(u[1L, c("id", "comparison")], changed = sum(a != b), n = nrow(u),
               near_changed = sum(u$near.weighted != u$near.efficacy))
  }
  ranking <- do.call(rbind, lapply(split(paths[grepl("^gboin", paths$id), ],
                                       list(paths$id[grepl("^gboin", paths$id)],
                                            paths$comparison[grepl("^gboin", paths$id)]), drop = TRUE),
                                  matched_rankings))
  output(ranking, "jbs_comparator_ranking.csv")
  print(rates[rates$comparison == "calibrated",
              c("id", "ranking", "efficacy_target", "cT", "cE", "near", "loss", "above", "worst_null", "worst_null_upper")],
        row.names = FALSE)
  print(ranking, row.names = FALSE)
  print(contrasts[contrasts$id %in% c("united", "boin12", "gboin_00", "gboin_60") &
                    contrasts$ranking != "weighted" & contrasts$comparison == "calibrated" &
                    contrasts$outcome %in% c("near", "above", "loss"), ], row.names = FALSE)
}
if (mode %in% c("scope", "all")) {
  paths <- read_result("jbs_scope_paths.csv.gz")
  risks <- read_result("jbs_scope_population.csv")
  stopifnot(nrow(paths) == 4L * 2L * 2L * 480L,
            !anyDuplicated(paths[c("case", "start", "policy", "replicate")]),
            all(paths$above == 0), all(!paths$false), all(!paths$correct | paths$eligible),
            all(!paths$eligible | paths$seen_at_ranking), all(!paths$seen_at_ranking | paths$tried))
  stopifnot(all(paths$eligible == (paths$toxicity_pass & paths$inactivity_pass)))
  paths <- merge(paths, risks[risks$dose == 5L, c("case", "toxicity")], by = "case")
  keys <- c("toxicity", "start", "policy")
  outcomes <- c("tried", "seen_at_ranking", "eligible", "correct", "loss")
  rates <- do.call(rbind, lapply(split(paths, paths[keys]), function(x) {
    seen <- x$seen_at_ranking
    n <- sum(seen)
    data.frame(x[1L, keys], n = nrow(x), as.list(colMeans(x[outcomes])),
               seen_n = n, pass_n = sum(x$toxicity_pass),
               pass_given_seen = if (n) sum(x$toxicity_pass) / n else NA_real_)
  }))
  rownames(rates) <- NULL
  rates <- rates[order(rates$toxicity, rates$start, rates$policy), ]
  output(rates, "jbs_scope_rates.csv")
  paired <- merge(paths[paths$policy == "updated3", ], paths[paths$policy == "fixed3", ],
                  by = c("case", "replicate", "start", "toxicity"), suffixes = c(".updated", ".fixed"))
  stopifnot(nrow(paired) == nrow(paths) / 2L)
  crossed <- do.call(rbind, lapply(split(paired, paired[c("toxicity", "start")]), function(z) {
    do.call(rbind, lapply(outcomes, function(name) {
      difference <- z[[paste0(name, ".updated")]] - z[[paste0(name, ".fixed")]]
      data.frame(z[1L, c("toxicity", "start")], outcome = name, as.list(estimate(list(difference))))
    }))
  }))
  rownames(crossed) <- NULL
  output(crossed, "jbs_scope_paired.csv")
  corners <- merge(paired[paired$toxicity == .19, ], paired[paired$toxicity == .05, ],
                   by = c("replicate", "start"), suffixes = c(".near", ".clear"))
  difference <- do.call(rbind, lapply(split(corners, corners$start), function(z) {
    do.call(rbind, lapply(outcomes, function(name) {
      near <- z[[paste0(name, ".updated.near")]] - z[[paste0(name, ".fixed.near")]]
      clear <- z[[paste0(name, ".updated.clear")]] - z[[paste0(name, ".fixed.clear")]]
      data.frame(start = z$start[1L], outcome = name, as.list(estimate(list(near - clear))))
    }))
  }))
  output(difference, "jbs_scope_gradient_contrasts.csv")
  print(rates, row.names = FALSE)
  print(crossed[crossed$outcome %in% c("tried", "eligible", "correct"), ], row.names = FALSE)
  print(difference, row.names = FALSE)
}
if (mode %in% c("development", "all")) {
  dev <- read_result("jbs_current_null_paths.csv.gz")
  stopifnot(nrow(dev) == 6L * 500L, !anyDuplicated(dev[c("case", "replicate")]))
  null <- do.call(rbind, lapply(split(dev, dev$case), function(x) {
    n <- nrow(x)
    data.frame(case = x$case[1L], n = n, false = sum(x$false), rate = mean(x$false), upper = upper(sum(x$false), n))
  }))
  output(null, "jbs_current_null_summary.csv")
  print(null, row.names = FALSE)
}
