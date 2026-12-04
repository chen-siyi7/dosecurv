args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, length(args) == 3L || args[4L] == "smoke")
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- as.integer(args[3L])
smoke <- length(args) == 4L
stopifnot(workers >= 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (name in c("diagnostic_comparators", "terminal_robustness")) {
  source(file.path("inst/research", paste0(name, ".R")))
}
study <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
extension <- readRDS(file.path(analysis, "results", "eligibility_extension_definition.rds"))
stopifnot(extension$settings$N_trial == 30L,
          identical(as.numeric(extension$cutoffs["calibrated", ]), c(.05, .10)))
base_targets <- d6_external_targets()
gh <- a1_normal_quadrature(60L)
ids <- c("boin12", "gboin_00", "gboin_30", "gboin_60", "united")
methods <- setNames(c("boin12_native", rep("gboinet_native", 3L), "united_continuous"), ids)
means <- c(boin12 = NA_real_, gboin_00 = 0, gboin_30 = .30, gboin_60 = .60, united = NA_real_)
targets <- lapply(ids, function(id) {
  t <- base_targets
  if (!is.na(means[id])) t$delta <- sum(gh$weights * plogis(means[id] + .60 * gh$nodes))
  t
})
names(targets) <- ids
stopifnot(identical(targets$gboin_30, base_targets))
external <- setNames(lapply(ids, function(id) {
  e <- d6_external_environment()
  if (methods[id] == "gboinet_native") {
    e$boundaries <- do.call(e$gridoptim, targets[[id]][c("phi", "phi1", "phi2", "delta", "delta1")])
  }
  e
}), ids)

defaults <- list(boin12_native = c(.95, .90), gboinet_native = c(.95, .99), united_continuous = c(.90, .90))
values <- c(.01, .05, .10, .20, .30, .45, .60, .75, .90, .95, .99)
grids <- setNames(lapply(ids, function(id) {
  d <- defaults[[methods[id]]]
  expand.grid(cT = values[values <= d[1L]], cE = values[values <= d[2L]])
}), ids)
rankings <- setNames(lapply(ids, function(id) {
  if (methods[id] == "gboinet_native") c("efficacy", "weighted") else "native"
}), ids)
reps <- if (smoke) 4L else 500L

potential_outcomes <- function(scenario, seed) {
  set.seed(seed)
  zt <- rnorm(30L)
  ze <- rnorm(30L)
  j <- seq_along(scenario$mu_T)
  rho <- rep(scenario$rho, length.out = length(j))
  st <- rep(scenario$sigma_T, length.out = length(j))
  se <- rep(scenario$sigma_E, length.out = length(j))
  list(T = sapply(j, function(k) scenario$mu_T[k] + st[k] * zt),
       E = sapply(j, function(k) scenario$mu_E[k] + se[k] * (rho[k] * zt + sqrt(1 - rho[k]^2) * ze)))
}

run_trial <- function(id, scenario, potential, decision_seed, engine) {
  engine <- t7_inject_external(engine, potential)
  set.seed(decision_seed)
  trial <- engine$d6_external_trial(scenario, methods[[id]], external[[id]], targets[[id]], N = 30L)
  stopifnot(identical(trial$Y_T[1:3], potential$T[1:3, 1L]),
            identical(trial$Y_E[1:3], potential$E[1:3, 1L]),
            all(trial$dose_history[1:3] == 1L), length(trial$dose_history) <= 30L)
  trial
}

final_inputs <- function(trial, id) {
  if (trial$stop_reason != "complete") return(NULL)
  method <- methods[[id]]
  n <- trial$n_dose
  J <- length(n)
  tried <- which(n >= 3L)
  by_dose <- function(y) lapply(seq_len(J), function(j) y[trial$dose_history == j])
  yt <- by_dose(trial$Y_T)
  ye <- by_dose(trial$Y_E)
  sums <- function(y, f) vapply(y, function(x) sum(f(x)), numeric(1))
  if (method == "boin12_native") {
    t <- sums(yt, function(x) x > 0)
    e <- sums(ye, function(x) x > -1)
    pT <- pbeta(.20, 1 + t[tried], 1 + n[tried] - t[tried], lower.tail = FALSE)
    pE <- pbeta(.70, 1 + e[tried], 1 + n[tried] - e[tried])
    distance <- abs(Iso::pava(t[tried] / n[tried]) - .20)
    mtd <- max(tried[distance <= min(distance) + 1e-10])
    return(list(tried = tried, pT = pT, pE = pE, native = d6_boin12_admissible(n, t, e)[tried] & tried <= mtd,
                score = (1 + .6 * e[tried] + .4 * (n[tried] - t[tried])) / (n[tried] + 2)))
  }
  if (method == "united_continuous") {
    d <- d6_united_decision(n, yt, ye, tail(trial$dose_history, 1L), targets[[id]], TRUE)
    if (is.na(d$selected)) return(NULL)
    return(list(tried = tried, pT = d$tox_evidence[tried], pE = d$eff_evidence[tried],
                native = tried %in% d$admissible, score = -d$aic[match(tried, which(n > 0L))]))
  }
  target <- targets[[id]]
  t <- sums(yt, plogis)[tried]
  e <- sums(ye, plogis)[tried]
  nt <- n[tried]
  pT <- pbeta(target$phi, 1 + t, 1 + nt - t)
  pE <- pbeta(target$delta1, 1 + e, 1 + nt - e, lower.tail = FALSE)
  list(tried = tried, pT = pT, pE = pE, native = pT >= .05 & pE >= .01,
       toxicity = Iso::pava(t / nt), efficacy = e / nt)
}

rank_screen <- function(inputs, id, grid) {
  choices <- matrix(NA_integer_, nrow(grid), length(rankings[[id]]), dimnames = list(NULL, rankings[[id]]))
  if (is.null(inputs)) return(choices)
  method <- methods[[id]]
  if (method == "boin12_native") {
    pass <- outer(inputs$pT, grid$cT, "<") & outer(inputs$pE, grid$cE, "<")
  } else if (method == "united_continuous") {
    pass <- outer(inputs$pT, grid$cT, "<=") & outer(inputs$pE, grid$cE, "<=")
  } else {
    pass <- outer(inputs$pT, 1 - grid$cT, ">=") & outer(inputs$pE, 1 - grid$cE, ">=")
  }
  pass <- pass & inputs$native
  keys <- colSums(pass * 2^(seq_along(inputs$tried) - 1L))
  for (key in setdiff(unique(keys), 0)) {
    cols <- which(keys == key)
    allowed <- which(pass[, cols[1L]])
    if (method == "gboinet_native") {
      t <- targets[[id]]
      for (rank in rankings[[id]]) {
        args <- c(list(probt = inputs$toxicity, probe = inputs$efficacy,
                       method = if (rank == "efficacy") "max.effprob" else "utility.weighted"),
                  t[c("phi", "phi1", "phi2", "delta", "delta1")],
                  list(tterm = as.numeric(pass[, cols[1L]]), eterm = rep(1, length(inputs$tried)),
                       stopT = .95, stopE = .99, w1 = .33, w2 = 1.09, plow.ast = t$phi1,
                       pupp.ast = t$phi2, qlow.ast = t$delta1 / 2, qupp.ast = t$delta, psi00 = 40, psi11 = 60))
        best <- do.call(external[[id]]$obd.select, args)
        stopifnot(length(best) == 1L, best %in% allowed)
        choices[cols, rank] <- inputs$tried[best]
      }
    } else {
      tolerance <- if (method == "boin12_native") 1e-12 else 0
      score <- inputs$score[allowed]
      choices[cols, "native"] <- inputs$tried[allowed[which(score >= max(score) - tolerance)[1L]]]
    }
  }
  choices
}

check_default <- function(selection, trial, id, grid) {
  d <- defaults[[methods[[id]]]]
  same <- which(grid$cT == d[1L] & grid$cE == d[2L])
  stopifnot(length(same) == 1L, identical(unname(selection[same, 1L]), as.integer(trial$selected)))
}

upper <- function(x, n) ifelse(x == n, 1, qbeta(.95, x + 1, pmax(1, n - x)))
development <- expand.grid(id = ids, index = seq_along(study$evaluation), stringsAsFactors = FALSE)
learn <- function(k) {
  j <- development[k, ]
  id <- j$id
  s <- study$evaluation[[j$index]]
  t <- study$truth[[j$index]]
  grid <- grids[[id]]
  engine <- t7_external_config(defaults[[methods[[id]]]][1L], defaults[[methods[[id]]]][2L],
                               methods[[id]], external[[id]])
  loss <- false <- matrix(0, nrow(grid), length(rankings[[id]]))
  offset <- 10000L * j$index
  for (i in seq_len(reps)) {
    potential <- potential_outcomes(s, 367100000L + offset + i)
    trial <- run_trial(id, s, potential, 367200000L + offset + i, engine)
    sel <- rank_screen(final_inputs(trial, id), id, grid)
    check_default(sel, trial, id, grid)
    at <- replace(sel, is.na(sel), 1L)
    admissible <- matrix(t$admissible[at], nrow = nrow(sel))
    value <- matrix(t$utility[at], nrow = nrow(sel))
    false <- false + (!is.na(sel) & !admissible)
    loss <- loss + t$best - ifelse(!is.na(sel) & admissible, value, 0)
  }
  label <- names(study$evaluation)[j$index]
  do.call(rbind, lapply(seq_along(rankings[[id]]), function(i) {
    data.frame(id = id, ranking = rankings[[id]][i], case = label, active = !is.na(t$obd),
               n = reps, grid, loss = loss[, i] / reps, false = false[, i])
  }))
}
pieces <- parallel::mclapply(seq_len(nrow(development)), learn, mc.cores = workers)
stopifnot(all(vapply(pieces, is.data.frame, logical(1))))
calibration <- do.call(rbind, pieces)
keys <- c("id", "ranking", "cT", "cE")
dev_active <- aggregate(loss ~ id + ranking + cT + cE, calibration[calibration$active, ], mean)
null <- calibration[!calibration$active, ]
null$upper <- upper(null$false, null$n)
dev_null <- aggregate(upper ~ id + ranking + cT + cE, null, max)
criteria <- merge(dev_active, dev_null, by = keys)
criteria$pass <- criteria$upper <= .10
selected <- do.call(rbind, lapply(split(criteria, criteria[c("id", "ranking")], drop = TRUE), function(x) {
  good <- x[x$pass, ]
  if (!nrow(good)) {
    y <- x[1L, ]
    y[c("cT", "cE", "loss", "upper")] <- NA_real_
  } else {
    y <- good[order(good$loss, good$upper, good$cT, good$cE), ][1L, ]
  }
  y$passing <- nrow(good)
  y$smallest_upper <- min(x$upper)
  if (smoke) {
    y$cT <- defaults[[methods[[y$id]]]][1L]
    y$cE <- defaults[[methods[[y$id]]]][2L]
  }
  y
}))
rownames(selected) <- NULL
write_gzip <- function(x, basename) {
  con <- gzfile(file.path(out, basename), "wt")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE)
}
write_gzip(calibration, "jbs_comparator_development.csv.gz")
write.csv(selected, file.path(out, "jbs_comparator_cutoffs.csv"), row.names = FALSE)
target_table <- do.call(rbind, lapply(ids[!is.na(means)], function(id) {
  data.frame(id = id, efficacy_mean = means[id], efficacy_target = targets[[id]]$delta,
             efficacy_minimum = targets[[id]]$delta1, external[[id]]$boundaries)
}))
write.csv(target_table, file.path(out, "jbs_comparator_targets.csv"), row.names = FALSE)
print(selected, row.names = FALSE)
message("Calibration complete.")

archived <- read.csv(gzfile(file.path(analysis, "results", "eligibility_extension_paths.csv.gz")))
archived <- archived[archived$start == 1L & archived$policy == "updated3" &
                       archived$planning_screen == "calibrated" & archived$final_screen == "calibrated" &
                       archived$terminal_minimum == 3L, ]
layout <- extension$layout
stopifnot(nrow(archived) == sum(layout$replicates))
if (smoke) archived <- archived[archived$replicate <= 4L, ]
profiles <- c(extension$profiles, extension$new_profiles)
u <- dosecurv::make_utility(1, 1, 2)
cases <- lapply(profiles, function(p) t7_dgp(p$q, p$r, "gaussian", u))
truth <- lapply(cases, t7_dgp_truth)
base <- selected[selected$id == "gboin_30" & selected$ranking == "efficacy", ]
stopifnot(nrow(base) == 1L)
scheduled <- expand.grid(id = ids, k = seq_len(nrow(layout)), stringsAsFactors = FALSE)

evaluate <- function(k) {
  id <- scheduled$id[k]
  j <- layout[scheduled$k[k], ]
  d <- cases[[j$case]]
  t <- truth[[j$case]]
  design <- methods[[id]]
  engine <- t7_external_config(defaults[[design]][1L], defaults[[design]][2L], design, external[[id]])
  grid <- selected[selected$id == id, ]
  grid$comparison <- "calibrated"
  if (design == "gboinet_native") {
    other <- grid
    other$cT <- base$cT
    other$cE <- base$cE
    other$comparison <- "common_gboin"
    grid <- rbind(grid, other)
  }
  grid <- grid[is.finite(grid$cT) & is.finite(grid$cE), ]
  if (!nrow(grid)) return(NULL)
  offset <- 10000L * j$index
  use <- if (smoke) 4L else j$replicates
  active <- !is.na(t$obd)
  tmp <- lapply(seq_len(use), function(i) {
    set.seed(j$outcome_seed + offset + i)
    potential <- t7_potential(d, rnorm(30L), rnorm(30L))
    trial <- run_trial(id, d$scen, potential, j$decision_seed + offset + i, engine)
    d_default <- data.frame(cT = defaults[[design]][1L], cE = defaults[[design]][2L])
    sel <- rank_screen(final_inputs(trial, id), id, rbind(grid[c("cT", "cE")], d_default))
    stopifnot(identical(unname(sel[nrow(sel), 1L]), as.integer(trial$selected)))
    selected <- sel[cbind(seq_len(nrow(grid)), match(grid$ranking, colnames(sel)))]
    dose_index <- replace(selected, is.na(selected), 1L)
    valid <- !is.na(selected) & t$admissible[dose_index]
    loss <- t$best - ifelse(valid, t$utility[dose_index], 0)
    stopifnot(all(is.na(selected) | trial$n_dose[dose_index] >= 3L))
    data.frame(case = j$case, replicate = i, active = active, id = id, ranking = grid$ranking,
               comparison = grid$comparison, selected = selected, correct = active & valid & selected == t$obd,
               near = active & valid & loss <= .02 + 1e-12, loss = loss,
               above = sum(t$tox[trial$dose_history] >= .20), enrolled = length(trial$dose_history),
               false = !is.na(selected) & !valid, none = is.na(selected))
  })
  do.call(rbind, tmp)
}
pieces <- parallel::mclapply(seq_len(nrow(scheduled)), evaluate, mc.cores = workers)
stopifnot(all(vapply(pieces, function(x) is.null(x) || is.data.frame(x), logical(1))))
validation <- do.call(rbind, pieces)
current <- data.frame(case = archived$case, replicate = archived$replicate, active = archived$active,
                      id = "updated", ranking = "native", comparison = "calibrated",
                      selected = archived$selected, correct = archived$active & archived$correct == 1L,
                      near = archived$active & archived$near02 == 1L, loss = archived$loss,
                      above = archived$overdose_patients, enrolled = archived$enrolled,
                      false = archived$false_recommendation == 1L, none = is.na(archived$selected))
validation <- rbind(validation, current)
key <- c("case", "replicate", "id", "ranking", "comparison")
stopifnot(!anyDuplicated(validation[key]), all(complete.cases(validation[setdiff(names(validation), "selected")])))
validation <- validation[do.call(order, validation[key]), ]
write_gzip(validation, "jbs_comparator_paths.csv.gz")
message("Paired comparison complete.")
