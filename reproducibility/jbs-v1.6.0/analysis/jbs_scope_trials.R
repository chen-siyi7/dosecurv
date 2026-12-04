sys.source("inst/research/jbs_native.R", envir = environment())

args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, length(args) == 3L || args[4L] %in% c("smoke", "fill"))
analysis <- normalizePath(args[1L])
out <- args[2L]
workers <- as.integer(args[3L])
smoke <- length(args) == 4L && args[4L] == "smoke"
fill <- length(args) == 4L && args[4L] == "fill"
stopifnot(workers >= 1L)
dir.create(file.path(out, "scope_checkpoints"), recursive = TRUE, showWarnings = FALSE)
source(file.path(analysis, "eligibility_followup_scores.R"))
source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (name in c("diagnostic_runtime", "diagnostic_references", "terminal_frontier", "terminal_robustness")) {
  source(file.path("inst/research", paste0(name, ".R")))
}
d6_prepare_runtime()
native <- a3_collapsed_native()
diagnostic <- d6_native()
numerics <- new.env(parent = globalenv())
jbs_source_cpp(file.path(analysis, "decision_numerics.cpp"), env = numerics)
model <- readRDS("output_A1/diagnostic_revision/general_reference_model.rds")
prior <- a3_prior(5L, "shared_working")
probe <- list(J = 5L, doses = rep(3L, 3L), Y_T = c(-1.3, -1, -.8), Y_E = c(.1, .4, .2))
set.seed(354000001L)
stopifnot(d6_general_reference_fallback(probe, prior, native, model)$ok)

matched <- readRDS(file.path(analysis, "results", "matched_start_definition.rds"))
extension <- readRDS(file.path(analysis, "results", "eligibility_extension_definition.rds"))
study <- readRDS("output_A1/diagnostic_revision/study_definition.rds")
settings <- matched$settings
starts <- matched$starts
screens <- "calibrated"
cutoffs <- extension$cutoffs[screens, , drop = FALSE]
arms <- data.frame(arm = c("fixed3", "updated3"), rule = c("fixed3", "updated3"), margin = matched$margin)
references <- character()
future_count <- matched$futures
bank_sizes <- matched$bank
stopifnot(settings$N_trial == 30L, identical(starts, c(1L, 3L)), matched$margin == .001,
          identical(as.numeric(cutoffs), c(.05, .10)), future_count == 64L)

driver <- file.path(analysis, "eligibility_extension_trial.R")
needed <- c("set_start", "forecast", "make_engine", "terminal_decision")
definitions <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                        is.symbol(x[[2L]]) && as.character(x[[2L]]) %in% needed,
                      as.list(parse(driver)))
stopifnot(setequal(vapply(definitions, function(x) as.character(x[[2L]]), character(1)), needed),
          length(definitions) == length(needed))
for (definition in definitions) eval(definition, envir = globalenv())

utility <- dosecurv::make_utility(1, 1, 2)
risk5 <- c(.05, .12, .17, .19)
gap <- .025
cases <- setNames(lapply(risk5, function(q5) {
  case <- function(r5) t7_dgp(c(.002, .005, .012, .025, q5),
                              c(.28, .15, .06, .02, r5), "gaussian", utility)
  objective <- function(r5) diff(tail(t7_dgp_truth(case(r5))$utility, 2L)) - gap
  case(uniroot(objective, c(1e-14, .02), tol = 1e-12)$root)
}), sprintf("toxicity_%02d", 100 * risk5))
truth <- lapply(cases, t7_dgp_truth)
names(truth) <- names(cases)
for (t in truth) {
  stopifnot(t$obd == 5L, all(t$admissible), sum(t$best - t$utility <= .02) == 1L,
            abs(t$utility[5L] - t$utility[4L] - gap) < 1e-9)
}
development_ids <- which(vapply(study$truth, function(x) is.na(x$obd), logical(1)))
stopifnot(length(development_ids) == 6L)
development <- study$evaluation[development_ids]
study_truth <- study$truth[development_ids]
stopifnot(all(vapply(development, function(s) length(s$mu_T) == 5L, logical(1))))

draw_potential <- function(scenario, zt, ze) {
  j <- seq_along(scenario$mu_T)
  rho <- rep(scenario$rho, length.out = length(j))
  st <- rep(scenario$sigma_T, length.out = length(j))
  se <- rep(scenario$sigma_E, length.out = length(j))
  list(T = sapply(j, function(k) scenario$mu_T[k] + st[k] * zt),
       E = sapply(j, function(k) scenario$mu_E[k] + se[k] * (rho[k] * zt + sqrt(1 - rho[k]^2) * ze)))
}

run_path <- function(scenario, t, potential, run_seed, start, arm, fit_cache, forecast_cache) {
  engine <- make_engine(start, screens, arm, scenario$util, fit_cache, forecast_cache)
  engine <- t7_inject_clinical(engine, potential)
  set.seed(run_seed)
  trial <- do.call(engine$run, c(list(scen = scenario), settings))
  stopifnot(all(head(trial$dose_history, 3L) == start), length(trial$dose_history) <= 30L)
  last <- tail(trial$decisions, 1L)[[1L]]
  term <- terminal_decision(trial, engine$recorder$final_utility, 3L, screens)
  rec <- term$selected
  active <- !is.na(t$obd)
  valid <- !is.na(rec) && t$admissible[rec]
  tried <- active && trial$n_dose[t$obd] >= 3L
  seen_at_ranking <- tried && term$ranked
  eligible <- seen_at_ranking && term$eligible[t$obd]
  correct <- active && !is.na(rec) && rec == t$obd
  stopifnot(!correct || eligible, is.na(rec) || (trial$n_dose[rec] >= 3L && term$ranked))
  data.frame(start = start, policy = arm, selected = rec, enrolled = length(trial$dose_history),
             dose_path = paste(trial$dose_history[seq(1L, length(trial$dose_history), by = 3L)], collapse = ""),
             ranked = term$ranked, tried = tried, seen_at_ranking = seen_at_ranking,
             eligible = eligible, correct = correct, false = !is.na(rec) && !valid,
             toxicity_pass = seen_at_ranking && last$risks$p_tox_excess[t$obd] < cutoffs[1L, 1L],
             inactivity_pass = seen_at_ranking && last$risks$p_inactive_excess[t$obd] < cutoffs[1L, 2L],
             loss = t$best - if (valid) t$utility[rec] else 0,
             above = sum(t$tox[trial$dose_history] >= .20), fit_failure = trial$stopped_fit)
}

old <- read.csv(gzfile(file.path(analysis, "results", "eligibility_extension_paths.csv.gz")))
audit <- old[old$case %in% c("boundary_active", "top_optimum") & old$replicate <= 3L &
               old$planning_screen == "calibrated" & old$final_screen == "calibrated" &
               old$terminal_minimum == 3L & old$policy %in% arms$arm, ]
stopifnot(nrow(audit) == 24L)
for (i in seq_len(nrow(audit))) {
  row <- audit[i, ]
  entry <- extension$layout[extension$layout$case == row$case, ]
  p <- c(extension$profiles, extension$new_profiles)[[row$case]]
  dgp <- t7_dgp(p$q, p$r, "gaussian", utility)
  offset <- 10000L * entry$index + row$replicate
  set.seed(entry$outcome_seed + offset)
  potential <- t7_potential(dgp, rnorm(settings$N_trial), rnorm(settings$N_trial))
  trial <- run_path(dgp$scen, t7_dgp_truth(dgp), potential, entry$decision_seed + offset,
                    row$start, row$policy, new.env(parent = emptyenv()), new.env(parent = emptyenv()))
  stopifnot(identical(as.character(trial$dose_path), as.character(row$dose_path)),
            identical(as.integer(trial$selected), as.integer(row$selected)), trial$ranked == row$ranked)
}
message("Reproduced 24 archived paths using the current forecast and final rule.")

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- gsub("~+~", " ", script, fixed = TRUE)
protocol <- file.path(dirname(script), "jbs_comparator_scope_protocol.txt")
manifest <- list(
  protocol = tools::md5sum(protocol),
  driver = unname(tools::md5sum(driver)), settings = settings, arms = arms, cutoffs = cutoffs,
  matched_seed = c(outcomes = 368100000L, decisions = 368200000L),
  development_seed = c(outcomes = 367100000L, decisions = 367200000L),
  profiles = cases, scope_reps = if (smoke) 3L else 480L, development_reps = if (smoke) 3L else 500L)
manifest$profiles <- lapply(cases, function(x) x[c("q", "r", "type")])
manifest$protocol <- unname(manifest$protocol)
stopifnot(length(manifest$protocol) == 1L, !is.na(manifest$protocol))
manifest_file <- file.path(out, "jbs_scope_definition.rds")
if (file.exists(manifest_file)) {
  stopifnot(identical(manifest, readRDS(manifest_file)))
} else {
  saveRDS(manifest, manifest_file)
}

jobs_for <- function(cases, phase, replicates) {
  first <- seq.int(1L, replicates, by = 16L)
  jobs <- expand.grid(case = cases, first = first, stringsAsFactors = FALSE)
  jobs$phase <- phase
  jobs$last <- pmin(jobs$first + 15L, replicates)
  jobs
}
jobs <- rbind(jobs_for(names(cases), "scope", manifest$scope_reps),
              jobs_for(names(development), "development", manifest$development_reps))

batch <- function(i) {
  j <- jobs[i, ]
  path <- file.path(out, "scope_checkpoints", sprintf("%s_%s_%03d.rds", j$phase, j$case, j$first))
  if (file.exists(path)) return(readRDS(path))
  is_scope <- j$phase == "scope"
  result <- lapply(seq.int(j$first, j$last), function(rep) {
    if (is_scope) {
      dgp <- cases[[j$case]]
      set.seed(manifest$matched_seed["outcomes"] + rep)
      potential <- t7_potential(dgp, rnorm(settings$N_trial), rnorm(settings$N_trial))
      run_seed <- manifest$matched_seed["decisions"] + rep
      settings_rows <- lapply(starts, function(start) {
        fit_cache <- new.env(parent = emptyenv())
        forecast_cache <- new.env(parent = emptyenv())
        do.call(rbind, lapply(arms$arm, function(arm) {
          run_path(dgp$scen, truth[[j$case]], potential, run_seed, start, arm, fit_cache, forecast_cache)
        }))
      })
      paths <- do.call(rbind, settings_rows)
    } else {
      s <- development[[j$case]]
      index <- match(j$case, names(study$evaluation))
      offset <- 10000L * index + rep
      set.seed(manifest$development_seed["outcomes"] + offset)
      potential <- draw_potential(s, rnorm(settings$N_trial), rnorm(settings$N_trial))
      paths <- run_path(s, study_truth[[j$case]], potential, manifest$development_seed["decisions"] + offset,
                        1L, "updated3", new.env(parent = emptyenv()), new.env(parent = emptyenv()))
    }
    cbind(phase = j$phase, case = j$case, replicate = rep, paths)
  })
  result <- do.call(rbind, result)
  temp <- paste0(path, ".", Sys.getpid())
  saveRDS(result, temp)
  stopifnot(file.rename(temp, path))
  if (j$last %% 80L == 0L || j$last %in% c(manifest$scope_reps, manifest$development_reps)) {
    message(j$phase, " ", j$case, " through replicate ", j$last)
  }
  result
}
if (fill) {
  per_replicate <- function(rep, labels) {
    set.seed(manifest$matched_seed["outcomes"] + rep)
    zt <- rnorm(settings$N_trial)
    ze <- rnorm(settings$N_trial)
    potential <- lapply(cases[labels], t7_potential, zt = zt, ze = ze)
    run_seed <- manifest$matched_seed["decisions"] + rep
    rows <- lapply(starts, function(start) {
      fit_cache <- new.env(parent = emptyenv())
      forecast_cache <- new.env(parent = emptyenv())
      lapply(labels, function(label) {
        scenario <- cases[[label]]$scen
        do.call(rbind, lapply(arms$arm, function(arm) {
          run_path(scenario, truth[[label]], potential[[label]], run_seed, start, arm, fit_cache, forecast_cache)
        }))
      })
    })
    setNames(lapply(seq_along(labels), function(i) {
      cbind(phase = "scope", case = labels[i], replicate = rep, do.call(rbind, lapply(rows, "[[", i)))
    }), labels)
  }
  checkpoint <- function(label, first) {
    file.path(out, "scope_checkpoints", sprintf("scope_%s_%03d.rds", label, first))
  }
  original <- lapply(names(cases), function(label) readRDS(checkpoint(label, 1L)))
  audited <- per_replicate(1L, names(cases))
  for (i in seq_along(original)) {
    x <- original[[i]][original[[i]]$replicate == 1L, ]
    stopifnot(isTRUE(all.equal(x, audited[[i]], check.attributes = FALSE)))
  }
  message("Reused caches reproduce the first replicate at all four risks.")
  later <- sort(unique(jobs$first[jobs$phase == "scope" & jobs$first >= 257L]), decreasing = TRUE)
  fill_one <- function(first) {
    files <- setNames(vapply(names(cases), checkpoint, character(1), first = first), names(cases))
    missing <- names(files)[!file.exists(files)]
    if (!length(missing)) return(TRUE)
    rows <- lapply(seq.int(first, first + 15L), per_replicate, labels = missing)
    for (label in missing) {
      x <- do.call(rbind, lapply(rows, "[[", label))
      path <- files[[label]]
      if (file.exists(path)) {
        stopifnot(isTRUE(all.equal(readRDS(path), x, check.attributes = FALSE)))
      } else {
        temp <- paste0(path, ".", Sys.getpid())
        saveRDS(x, temp)
        stopifnot(file.rename(temp, path))
      }
    }
    message("Saved later-profile paths for replicates ", first, "--", first + 15L)
    TRUE
  }
  filled <- parallel::mclapply(later, fill_one, mc.cores = workers, mc.preschedule = FALSE)
  stopifnot(all(vapply(filled, isTRUE, logical(1))))
  quit(save = "no")
}

results <- parallel::mclapply(seq_len(nrow(jobs)), batch, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
paths <- do.call(rbind, results)
stopifnot(nrow(paths) == length(cases) * length(starts) * nrow(arms) * manifest$scope_reps +
            length(development) * manifest$development_reps)
write.csv(do.call(rbind, lapply(names(cases), function(label) {
  d <- cases[[label]]
  data.frame(case = label, dose = seq_along(d$q), toxicity = d$q, inactivity = d$r,
             utility = truth[[label]]$utility)
})), file.path(out, "jbs_scope_population.csv"), row.names = FALSE)
for (phase in names(c(scope = 1L, development = 2L))) {
  filename <- if (phase == "scope") "jbs_scope_paths.csv.gz" else "jbs_current_null_paths.csv.gz"
  con <- gzfile(file.path(out, filename), "wt")
  write.csv(paths[paths$phase == phase, ], con, row.names = FALSE)
  close(con)
}
