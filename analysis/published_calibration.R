args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, args[1L] %in% c("develop", "validate", "refine"))
out <- args[2L]
workers <- as.integer(args[3L])
smoke <- length(args) == 4L && args[4L] == "smoke"
script <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]), fixed = TRUE)
protocol <- file.path(dirname(script), "published_calibration_protocol.txt")
stopifnot(file.exists(protocol))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (f in c("diagnostic_policy.R", "diagnostic_comparators.R", "diagnostic_study.R", "diagnostic_runtime.R",
            "terminal_frontier.R", "terminal_robustness.R")) source(file.path("inst/research", f))
root <- "output_A1/diagnostic_revision"
m <- readRDS(file.path(root, "study_definition.rds"))
external <- d6_external_environment()
targets <- d6_external_targets()
external$boundaries <- do.call(external$gridoptim, targets[c("phi", "phi1", "phi2", "delta", "delta1")])
published <- m$external
default <- list(boin12_native = c(.95, .90), gboinet_native = c(.95, .99), united_continuous = c(.90, .90))
stopifnot(setequal(published, names(default)))
values <- c(.05, .10, .20, .30, .45, .60, .75, .90, .95, .99)
grid_for <- function(method) {
  d <- default[[method]]
  expand.grid(cT = values[values <= d[1L]], cE = values[values <= d[2L]])
}

every_stage <- lapply(setNames(published, published), function(method) function(cT, cE) {
  e <- t7_external_config(cT, cE, method, external)
  changed <- switch(method, boin12_native = list(e$d6_boin12_admissible),
                    gboinet_native = list(e$d6_gboinet_decision, e$d6_gboinet_final),
                    united_continuous = list(e$d6_united_decision))
  for (f in changed) {
    words <- all.names(body(f))
    stopifnot("cT" %in% words, "cE" %in% words)
  }
  e
})
stopifnot(sum(all.names(body(every_stage$united_continuous(.5, .5)$d6_united_decision)) == "cT") == 2L)

final_screen <- function(trial, method, cT, cE) {
  if (trial$stop_reason != "complete") return(NA_integer_)
  J <- length(trial$n_dose)
  n <- trial$n_dose
  by_dose <- function(y) lapply(seq_len(J), function(j) y[trial$dose_history == j])
  yt <- by_dose(trial$Y_T)
  ye <- by_dose(trial$Y_E)
  if (method == "united_continuous") {
    d <- d6_united_decision(n, yt, ye, tail(trial$dose_history, 1L), targets, TRUE)
    if (is.na(d$selected)) return(NA_integer_)
    given <- which(n > 0L)
    ok <- intersect(intersect(d$admissible, given), which(d$tox_evidence <= cT & d$eff_evidence <= cE))
    if (!length(ok)) return(NA_integer_)
    return(as.integer(ok[which.min(d$aic[match(ok, given)])]))
  }
  score <- function(y, f) vapply(y, function(v) sum(f(v)), numeric(1))
  if (method == "boin12_native") {
    t <- score(yt, function(v) v > 0)
    e <- score(ye, function(v) v > -1)
    given <- which(n > 0L)
    ok <- which(d6_boin12_admissible(n, t, e) & n > 0L)
    distance <- abs(Iso::pava(t[given] / n[given]) - .20)
    ok <- ok[ok <= max(given[distance <= min(distance) + 1e-10])]
    ok <- ok[pbeta(.20, 1 + t[ok], 1 + n[ok] - t[ok], lower.tail = FALSE) < cT &
               pbeta(.70, 1 + e[ok], 1 + n[ok] - e[ok]) < cE]
    if (!length(ok)) return(NA_integer_)
    value <- (1 + .6 * e[ok] + .4 * (n[ok] - t[ok])) / (n[ok] + 2)
    return(as.integer(ok[which(value >= max(value) - 1e-12)[1L]]))
  }
  every_stage$gboinet_native(cT, cE)$d6_gboinet_final(n, score(yt, plogis), score(ye, plogis), targets, external)
}

if (args[1L] == "develop") {
  upper <- function(x, n) if (x == n) 1 else qbeta(.95, x + 1, n - x)
  recorded <- read.csv(file.path(root, "full_metrics.csv"), stringsAsFactors = FALSE)
  recorded <- recorded[recorded$arm %in% published, c("scenario", "replicate", "arm", "selected")]
  tasks <- expand.grid(s = seq_along(m$evaluation), method = published, stringsAsFactors = FALSE)
  one <- function(k) {
    s <- tasks$s[k]
    method <- tasks$method[k]
    key <- names(m$evaluation)[s]
    scen <- m$evaluation[[s]]
    truth <- m$truth[[s]]
    g <- grid_for(method)
    old <- recorded[recorded$scenario == key & recorded$arm == method, ]
    old <- old$selected[order(old$replicate)]
    stopifnot(length(old) == m$evaluation_reps)
    run <- function(e, i) {
      set.seed(m$evaluation_seed + 100000L * s + i)
      e$d6_external_trial(scen, method, external, targets)
    }
    trials <- lapply(seq_len(m$evaluation_reps), function(i) run(globalenv(), i))
    stopifnot(identical(vapply(trials, function(r) as.integer(r$selected), integer(1)), as.integer(old)))
    add <- function(mode, j, selected, above) {
      none <- is.na(selected)
      valid <- !none & truth$admissible[replace(selected, none, 1L)]
      gain <- ifelse(valid, truth$utility[replace(selected, none, 1L)], 0)
      data.frame(design = method, mode = mode, cT = g$cT[j], cE = g$cE[j], scenario = key,
                 active = !is.na(truth$obd), trials = length(selected), loss = mean(truth$best - gain),
                 correct = if (is.na(truth$obd)) mean(none) else mean(!none & selected == truth$obd),
                 false_recommendations = sum(!none & !valid), above_limit = mean(above))
    }
    exposure <- function(r) sum(truth$tox[r$dose_history] >= .20)
    above <- vapply(trials, exposure, numeric(1))
    is_default <- g$cT == default[[method]][1L] & g$cE == default[[method]][2L]
    stopifnot(sum(is_default) == 1L)
    rows <- lapply(seq_len(nrow(g)), function(j) {
      screened <- vapply(trials, final_screen, integer(1), method = method, cT = g$cT[j], cE = g$cE[j])
      e <- every_stage[[method]](g$cT[j], g$cE[j])
      whole <- lapply(seq_len(m$evaluation_reps), function(i) run(e, i))
      selected <- vapply(whole, function(r) as.integer(r$selected), integer(1))
      if (is_default[j]) stopifnot(identical(screened, as.integer(old)), identical(selected, as.integer(old)))
      rbind(add("final_screen", j, screened, above),
            add("every_stage", j, selected, vapply(whole, exposure, numeric(1))))
    })
    do.call(rbind, rows)
  }
  parts <- parallel::mclapply(seq_len(nrow(tasks)), one, mc.cores = workers, mc.preschedule = FALSE)
  failed <- !vapply(parts, is.data.frame, logical(1))
  if (any(failed)) stop(paste(unlist(parts[failed]), collapse = "\n"))
  cells <- do.call(rbind, parts)
  own <- read.csv("output_A1/terminal_revision/scenario_summary.csv", stringsAsFactors = FALSE)
  own <- own[own$arm %in% c("greedy_joint", "pb_joint", "kg_joint"), ]
  stopifnot(all(own$n == 500L), nrow(own) == 3L * 25L * 16L)
  cells <- rbind(cells, data.frame(design = own$arm, mode = "final_screen", cT = own$cT, cE = own$cE,
                                   scenario = own$case, active = own$family == "active", trials = own$n,
                                   loss = own$loss, correct = own$correct,
                                   false_recommendations = round(own$n * own$false_recommendation),
                                   above_limit = own$overdose_patients))
  table <- do.call(rbind, lapply(split(cells, cells[c("design", "mode", "cT", "cE")], drop = TRUE), function(x) {
    null <- x[!x$active, ]
    stopifnot(nrow(null) == 6L, sum(x$active) == 10L, all(x$trials == 500L))
    data.frame(x[1L, c("design", "mode", "cT", "cE")], active_loss = mean(x$loss[x$active]),
               active_correct = mean(x$correct[x$active]), active_above_limit = mean(x$above_limit[x$active]),
               worst_null_rate = max(null$false_recommendations / null$trials),
               worst_null_upper = max(mapply(upper, null$false_recommendations, null$trials)),
               null_rate = mean(null$false_recommendations / null$trials))
  }))
  table$pass <- table$worst_null_upper <= .10
  old <- read.csv(file.path(out, "boundary_calibration.csv"))
  pb <- merge(table[table$design == "pb_joint", ], old, by = c("cT", "cE"), suffixes = c("", ".old"))
  stopifnot(nrow(pb) == 25L, all(abs(pb$active_loss - pb$active_loss.old) < 1e-12),
            all(abs(pb$worst_null_upper - pb$worst_null_upper.old) < 1e-12))
  table <- table[order(table$design, table$mode, table$cT, table$cE), ]
  write.csv(table, file.path(out, "published_calibration.csv"), row.names = FALSE)
  selected <- do.call(rbind, lapply(split(table, table[c("design", "mode")], drop = TRUE), function(x) {
    p <- x[x$pass, ]
    if (nrow(p)) p <- p[order(p$active_loss, p$worst_null_upper, p$cT, p$cE), ][1L, ]
    data.frame(design = x$design[1L], mode = x$mode[1L], pairs = nrow(x), passing = sum(x$pass),
               smallest_upper = min(x$worst_null_upper),
               cT = if (nrow(p)) p$cT else NA, cE = if (nrow(p)) p$cE else NA,
               active_loss = if (nrow(p)) p$active_loss else NA,
               active_correct = if (nrow(p)) p$active_correct else NA,
               worst_null_upper = if (nrow(p)) p$worst_null_upper else NA)
  }))
  write.csv(selected, file.path(out, "published_calibration_selected.csv"), row.names = FALSE)
  print(selected, row.names = FALSE)
  quit(save = "no")
}

if (args[1L] == "refine") {
  upper <- function(x, n) if (x == n) 1 else qbeta(.95, x + 1, n - x)
  evidence <- function(trial, method) {
    J <- length(trial$n_dose)
    n <- trial$n_dose
    by_dose <- function(y) lapply(seq_len(J), function(j) y[trial$dose_history == j])
    yt <- by_dose(trial$Y_T)
    ye <- by_dose(trial$Y_E)
    if (method == "united_continuous") {
      d <- d6_united_decision(n, yt, ye, tail(trial$dose_history, 1L), targets, TRUE)
      return(list(t = d$tox_evidence, e = d$eff_evidence))
    }
    score <- function(y, f) vapply(y, function(v) sum(f(v)), numeric(1))
    if (method == "boin12_native") {
      t <- score(yt, function(v) v > 0)
      e <- score(ye, function(v) v > -1)
      return(list(t = pbeta(.20, 1 + t, 1 + n - t, lower.tail = FALSE), e = pbeta(.70, 1 + e, 1 + n - e)))
    }
    t <- score(yt, plogis)
    e <- score(ye, plogis)
    list(t = pbeta(targets$phi, 1 + t, 1 + n - t, lower.tail = FALSE), e = pbeta(targets$delta1, 1 + e, 1 + n - e))
  }
  screen_all <- function(trial, method, cT, cE) {
    if (trial$stop_reason != "complete") return(matrix(NA_integer_, length(cT), length(cE)))
    v <- evidence(trial, method)
    tried <- which(trial$n_dose > 0L)
    bits <- function(p, cut) vapply(cut, function(a) sum(2^(seq_along(tried) - 1) * (p[tried] < a)), numeric(1))
    key_t <- bits(v$t, cT)
    key_e <- bits(v$e, cE)
    result <- matrix(NA_integer_, length(cT), length(cE))
    for (a in unique(key_t)) for (b in unique(key_e)) {
      i <- which(key_t == a)
      j <- which(key_e == b)
      result[i, j] <- final_screen(trial, method, cT[i[1L]], cE[j[1L]])
    }
    result
  }
  coarse <- read.csv(file.path(out, "published_calibration.csv"), stringsAsFactors = FALSE)
  tasks <- expand.grid(s = seq_along(m$evaluation), method = published, stringsAsFactors = FALSE)
  steps <- function(to) seq_len(round(100 * to)) / 100
  parts <- parallel::mclapply(seq_len(nrow(tasks)), function(k) {
    s <- tasks$s[k]
    method <- tasks$method[k]
    truth <- m$truth[[s]]
    cT <- steps(default[[method]][1L])
    cE <- steps(default[[method]][2L])
    active <- !is.na(truth$obd)
    loss <- correct <- false <- matrix(0, length(cT), length(cE))
    for (i in seq_len(m$evaluation_reps)) {
      set.seed(m$evaluation_seed + 100000L * s + i)
      sel <- screen_all(d6_external_trial(m$evaluation[[s]], method, external, targets), method, cT, cE)
      none <- is.na(sel)
      at <- replace(sel, none, 1L)
      valid <- !none & matrix(truth$admissible[at], nrow(sel))
      loss <- loss + truth$best - ifelse(valid, matrix(truth$utility[at], nrow(sel)), 0)
      correct <- correct + (active & !none & matrix(at == truth$obd, nrow(sel)) %in% TRUE)
      false <- false + (!none & !valid)
    }
    data.frame(design = method, scenario = names(m$evaluation)[s], active = active,
               cT = rep(cT, length(cE)), cE = rep(cE, each = length(cT)), loss = c(loss) / m$evaluation_reps,
               correct = c(correct) / m$evaluation_reps, false = c(false))
  }, mc.cores = workers, mc.preschedule = FALSE)
  failed <- !vapply(parts, is.data.frame, logical(1))
  if (any(failed)) stop(paste(unique(unlist(parts[failed])), collapse = "\n"))
  n <- m$evaluation_reps
  table <- do.call(rbind, lapply(published, function(a) {
    p <- parts[tasks$method == a]
    active <- vapply(p, function(z) z$active[1L], logical(1))
    stopifnot(sum(active) == 10L, sum(!active) == 6L)
    worst <- do.call(pmax, lapply(p[!active], `[[`, "false"))
    data.frame(design = a, cT = p[[1L]]$cT, cE = p[[1L]]$cE,
               active_loss = rowMeans(vapply(p[active], `[[`, numeric(nrow(p[[1L]])), "loss")),
               active_correct = rowMeans(vapply(p[active], `[[`, numeric(nrow(p[[1L]])), "correct")),
               worst_null_upper = vapply(worst, upper, numeric(1), n = n))
  }))
  both <- merge(transform(table, kT = round(100 * cT), kE = round(100 * cE)),
                transform(coarse[coarse$mode == "final_screen" & coarse$design %in% published, ],
                          kT = round(100 * cT), kE = round(100 * cE)),
                by = c("design", "kT", "kE"), suffixes = c("", ".coarse"))
  stopifnot(nrow(both) == 72L + 90L + 64L, all(abs(both$active_loss - both$active_loss.coarse) < 1e-10),
            all(abs(both$active_correct - both$active_correct.coarse) < 1e-10),
            all(abs(both$worst_null_upper - both$worst_null_upper.coarse) < 1e-10))
  refined <- do.call(rbind, lapply(published, function(a) {
    p <- table[table$design == a & table$worst_null_upper <= .10, ]
    data.frame(pairs = sum(table$design == a), passing = nrow(p),
               p[order(p$active_loss, p$worst_null_upper, p$cT, p$cE), ][1L, ])
  }))
  write.csv(refined, file.path(out, "published_calibration_refined.csv"), row.names = FALSE)
  print(refined, row.names = FALSE)
}

selected <- read.csv(file.path(out, "published_calibration_selected.csv"), stringsAsFactors = FALSE)
boundary <- readRDS(file.path(out, "boundary_definition.rds"))
allocations <- c("greedy_joint", "pb_joint", "kg_joint")
reps <- if (smoke) 4L else 500L
definition <- list(protocol_md5 = unname(tools::md5sum(protocol)), selected = selected, reps = reps,
                   reference_seed = 851000000L, outcome_seed = 861000000L, decision_seed = 871000000L)
path <- file.path(out, "published_validation_definition.rds")
if (file.exists(path)) stopifnot(identical(readRDS(path), definition)) else saveRDS(definition, path)

settings_list <- c(lapply(seq_along(m$evaluation), function(s) list(set = "reference", s = s)),
                   lapply(seq_along(boundary$cases), function(s) list(set = "validation", s = s)))
describe <- function(z) {
  if (z$set == "reference") {
    scen <- m$evaluation[[z$s]]
    list(name = names(m$evaluation)[z$s], scen = scen, truth = m$truth[[z$s]],
         own = vapply(published, function(a) d6_native_truth(scen, a, targets, external), integer(1)))
  } else {
    d <- boundary$cases[[z$s]]
    truth <- t7_dgp_truth(d)
    list(name = names(boundary$cases)[z$s], scen = d$scen, truth = truth, dgp = d,
         own = vapply(published, function(a) t7_native_population_target(d, truth, a, targets, external), integer(1)))
  }
}
cases <- lapply(settings_list, describe)
write.csv(do.call(rbind, lapply(seq_along(cases), function(k) {
  z <- cases[[k]]
  data.frame(set = settings_list[[k]]$set, case = z$name, active = !is.na(z$truth$obd),
             optimum = z$truth$obd, t(z$own))
})), file.path(out, "published_validation_population.csv"), row.names = FALSE)

if (args[1L] == "refine") {
  recorded <- read.csv(gzfile(file.path(out, "published_validation_trials.csv.gz")), stringsAsFactors = FALSE)
  work <- expand.grid(k = seq_along(cases), a = published, stringsAsFactors = FALSE)
  parts <- parallel::mclapply(seq_len(nrow(work)), function(w) {
    k <- work$k[w]
    a <- work$a[w]
    z <- cases[[k]]
    s <- settings_list[[k]]$s
    tr <- z$truth
    p <- unlist(refined[refined$design == a, c("cT", "cE")])
    old <- recorded[recorded$set == settings_list[[k]]$set & recorded$case == z$name & recorded$design == a &
                      recorded$version == "default", ]
    old <- old[order(old$replicate), ]
    stopifnot(nrow(old) == reps)
    do.call(rbind, lapply(seq_len(reps), function(i) {
      if (settings_list[[k]]$set == "reference") {
        e <- globalenv()
        seed <- definition$reference_seed + 100000L * s + i
      } else {
        set.seed(definition$outcome_seed + 10000L * s + i)
        e <- t7_inject_external(every_stage[[a]](default[[a]][1L], default[[a]][2L]),
                                t7_potential(z$dgp, rnorm(54L), rnorm(54L)))
        seed <- definition$decision_seed + 10000L * s + i
      }
      set.seed(seed)
      r <- e$d6_external_trial(z$scen, a, external, targets)
      stopifnot(identical(as.integer(r$selected), as.integer(old$selected[i])),
                sum(tr$tox[r$dose_history] >= .20) == old$above_limit[i])
      sel <- as.integer(final_screen(r, a, p[[1L]], p[[2L]]))
      none <- is.na(sel)
      valid <- !none && tr$admissible[sel]
      active <- !is.na(tr$obd)
      data.frame(set = settings_list[[k]]$set, case = z$name, active = active, replicate = i, design = a,
                 version = "refined", selected = sel, correct = active && !none && sel == tr$obd,
                 near02 = active && valid && tr$best - tr$utility[sel] <= .02 + 1e-12,
                 loss = tr$best - if (valid) tr$utility[sel] else 0, false_recommendation = !none && !valid,
                 own_optimum = identical(sel, as.integer(z$own[[a]])), above_limit = old$above_limit[i],
                 enrolled = old$enrolled[i], fit_failure = FALSE)
    }))
  }, mc.cores = workers, mc.preschedule = FALSE)
  failed <- !vapply(parts, is.data.frame, logical(1))
  if (any(failed)) stop(paste(unique(unlist(parts[failed])), collapse = "\n"))
  connection <- gzfile(file.path(out, "published_validation_refined_trials.csv.gz"), "w")
  write.csv(do.call(rbind, parts), connection, row.names = FALSE)
  close(connection)
  quit(save = "no")
}

d6_prepare_runtime()
native <- a3_collapsed_native()
dn <- d6_native()
model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(model)

dir.create(file.path(out, "published_validation_cases"), showWarnings = FALSE)
chunk <- function(k, start) {
  z <- cases[[k]]
  s <- settings_list[[k]]$s
  reference <- settings_list[[k]]$set == "reference"
  file <- file.path(out, "published_validation_cases", sprintf("%s_%s_%04d.rds", settings_list[[k]]$set, z$name, start))
  if (file.exists(file)) return(readRDS(file))
  tr <- z$truth
  scen <- z$scen
  J <- length(scen$mu_T)
  grid <- if (is.null(scen$dose_grid)) seq(0, 1, length.out = J) else scen$dose_grid
  prior <- a3_prior(J, "shared_working", grid)
  cache <- new.env(parent = emptyenv())
  engines <- lapply(setNames(allocations, allocations), function(a)
    d6_policy_backend(prior, a, native, dn, model, cache, m$taylor_threshold, m$lookahead_bank, m$lookahead_futures))
  native_rules <- lapply(setNames(published, published), function(a)
    every_stage[[a]](default[[a]][1L], default[[a]][2L]))
  stage <- selected[selected$mode == "every_stage" & !is.na(selected$cT), ]
  stage_rules <- lapply(setNames(stage$design, stage$design), function(a)
    every_stage[[a]](stage$cT[stage$design == a], stage$cE[stage$design == a]))
  pair <- function(a) unlist(selected[selected$design == a & selected$mode == "final_screen", c("cT", "cE")])
  rows <- list()
  add <- function(i, a, version, r, sel) {
    sel <- as.integer(sel)
    none <- is.na(sel)
    valid <- !none && tr$admissible[sel]
    active <- !is.na(tr$obd)
    rows[[length(rows) + 1L]] <<- data.frame(
      set = settings_list[[k]]$set, case = z$name, active = active, replicate = i, design = a, version = version,
      selected = sel, correct = active && !none && sel == tr$obd,
      near02 = active && valid && tr$best - tr$utility[sel] <= .02 + 1e-12,
      loss = tr$best - if (valid) tr$utility[sel] else 0, false_recommendation = !none && !valid,
      own_optimum = if (a %in% published) identical(sel, as.integer(z$own[[a]])) else active && !none && sel == tr$obd,
      above_limit = sum(tr$tox[r$dose_history] >= .20), enrolled = length(r$dose_history),
      fit_failure = isTRUE(r$stopped_fit))
  }
  for (i in seq.int(start, min(reps, start + 24L))) {
    rm(list = ls(cache, all.names = TRUE), envir = cache)
    if (reference) {
      seed <- definition$reference_seed + 100000L * s + i
      prepare_engine <- prepare_rules <- identity
    } else {
      set.seed(definition$outcome_seed + 10000L * s + i)
      potential <- t7_potential(z$dgp, rnorm(54L), rnorm(54L))
      seed <- definition$decision_seed + 10000L * s + i
      prepare_engine <- function(e) t7_inject_clinical(e, potential)
      prepare_rules <- function(e) t7_inject_external(e, potential)
    }
    for (a in allocations) {
      engine <- prepare_engine(engines[[a]])
      set.seed(seed)
      r <- do.call(engine$run, c(list(scen = scen), m$settings))
      original <- t7_terminal(r, a, .45, .45)$selected
      stopifnot(identical(as.integer(original), as.integer(r$selected)))
      add(i, a, "default", r, original)
      p <- pair(a)
      if (!anyNA(p)) add(i, a, "final_screen", r, t7_terminal(r, a, p[[1L]], p[[2L]])$selected)
    }
    for (a in published) {
      e <- prepare_rules(native_rules[[a]])
      set.seed(seed)
      r <- e$d6_external_trial(scen, a, external, targets)
      add(i, a, "default", r, r$selected)
      stopifnot(identical(final_screen(r, a, default[[a]][1L], default[[a]][2L]), as.integer(r$selected)))
      p <- pair(a)
      if (!anyNA(p)) add(i, a, "final_screen", r, final_screen(r, a, p[[1L]], p[[2L]]))
      if (a %in% names(stage_rules)) {
        e <- prepare_rules(stage_rules[[a]])
        set.seed(seed)
        r <- e$d6_external_trial(scen, a, external, targets)
        add(i, a, "every_stage", r, r$selected)
      }
    }
  }
  result <- do.call(rbind, rows)
  saveRDS(result, file)
  result
}
work <- expand.grid(start = if (smoke) 1L else seq.int(1L, reps, by = 25L), k = seq_along(cases))
parts <- parallel::mclapply(seq_len(nrow(work)), function(w) chunk(work$k[w], work$start[w]),
                            mc.cores = workers, mc.preschedule = FALSE)
failed <- !vapply(parts, is.data.frame, logical(1))
if (any(failed)) stop(paste(unique(unlist(parts[failed])), collapse = "\n"))
x <- do.call(rbind, parts)
x <- x[order(x$set, x$case, x$design, x$version, x$replicate), ]
stopifnot(all(table(interaction(x$set, x$case, x$design, x$version, drop = TRUE)) == reps))
connection <- gzfile(file.path(out, "published_validation_trials.csv.gz"), "w")
write.csv(x, connection, row.names = FALSE)
close(connection)
message("Fresh trials: ", length(cases), " cases, ", reps, " replicates, ", nrow(x), " design results; fit failures ",
        sum(x$fit_failure))
