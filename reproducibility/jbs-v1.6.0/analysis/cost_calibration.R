args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, length(args) == 3L || args[4L] == "smoke")
out <- args[1L]
workers <- as.integer(args[2L])
archive <- args[3L]
smoke <- length(args) == 4L
dir.create(file.path(out, "calibration_cases"), recursive = TRUE, showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (f in c("diagnostic_policy.R", "diagnostic_runtime.R", "terminal_frontier.R", "terminal_robustness.R"))
  source(file.path("inst/research", f))
d6_prepare_runtime()
root <- "output_A1/diagnostic_revision"
m <- readRDS(file.path(root, "study_definition.rds"))
native <- a3_collapsed_native()
dn <- d6_native()
model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(model)
boundary <- readRDS(file.path(archive, "boundary_definition.rds"))
boundary_paths <- read.csv(file.path(archive, "boundary_paths.csv"), stringsAsFactors = FALSE)
replays <- lapply(names(m$evaluation), function(key) {
  x <- readRDS(file.path("output_A1/terminal_revision/cases", paste0(key, ".rds")))
  x[x$arm == "pb_joint", c("replicate", "cT", "cE", "selected", "enrolled", "overdose_patients")]
})
names(replays) <- names(m$evaluation)
stopifnot(all(vapply(replays, nrow, integer(1)) == 25L * m$evaluation_reps))

write.csv(do.call(rbind, lapply(names(m$truth), function(key) {
  tr <- m$truth[[key]]
  data.frame(case = key, active = !is.na(tr$obd), dose = seq_along(tr$tox), toxicity = tr$tox,
             inactivity = tr$inactivity, utility = tr$utility, acceptable = tr$admissible,
             optimum = tr$obd, best = tr$best)
})), file.path(out, "cost_development_population.csv"), row.names = FALSE)

risk_indicators <- function(draw) {
  list(toxic = pnorm(draw$mu_T / draw$sT) >= .20,
       inactive = pnorm((-1 - draw$mu_E) / draw$sE) >= .30)
}
capture <- function(engine) {
  state <- environment(engine$fit_laplace)$state
  recorder <- new.env(parent = emptyenv())
  original <- engine$posterior_admissibility
  engine$posterior_admissibility <- function(samples, J, ...) {
    if (length(state$last$data$doses) == m$settings$N_trial) recorder$final <- samples
    original(samples, J, ...)
  }
  engine$recorder <- recorder
  engine
}
summarize <- function(trial, samples, util, tox) {
  J <- length(trial$n_dose)
  final <- Filter(function(d) identical(d$stage, "final"), trial$decisions)
  base <- data.frame(dose = seq_len(J), recorded_selected = as.integer(trial$selected),
                     enrolled = length(trial$dose_history),
                     overdose_patients = sum(tox[trial$dose_history] >= .20))
  if (!length(final)) {
    return(cbind(base, final_present = FALSE, available = FALSE, eligible = FALSE, lowest_unsafe = NA,
                 n_dose = NA_integer_, p_tox_excess = NA_real_, p_inactive_excess = NA_real_,
                 utility = NA_real_, plain = NA_real_, joint = NA_real_, acceptability = NA_real_))
  }
  d <- tail(final, 1L)[[1L]]
  eligible <- if (is.null(d$eligible)) rep(FALSE, J) else as.logical(d$eligible)
  if (is.null(samples)) {
    plain <- joint <- acceptability <- rep(NA_real_, J)
  } else {
    scores <- d6_eval(samples, J, util, dn, 20L)$joint
    risk <- risk_indicators(unpack_samples(samples, J))
    good <- !risk$toxic & !risk$inactive
    plain <- colMeans(scores)
    joint <- colMeans(scores * good)
    acceptability <- colMeans(good)
  }
  cbind(base, final_present = TRUE, available = !is.null(samples), eligible = eligible,
        lowest_unsafe = d$tox_evidence[1L] > .85, n_dose = as.integer(d$n_dose),
        p_tox_excess = d$risks$p_tox_excess, p_inactive_excess = d$risks$p_inactive_excess,
        utility = if (is.null(d$utility)) NA_real_ else d$utility, plain = plain, joint = joint,
        acceptability = acceptability)
}

development <- function(s, start) {
  key <- names(m$evaluation)[s]
  path <- file.path(out, "calibration_cases", sprintf("development_%s_%04d.rds", key, start))
  if (file.exists(path)) return(readRDS(path))
  scen <- m$evaluation[[s]]
  tr <- m$truth[[s]]
  J <- length(scen$mu_T)
  grid <- if (is.null(scen$dose_grid)) seq(0, 1, length.out = J) else scen$dose_grid
  prior <- a3_prior(J, "shared_working", grid)
  cache <- new.env(parent = emptyenv())
  engine <- capture(d6_policy_backend(prior, "pb_joint", native, dn, model, cache,
                                      m$taylor_threshold, m$lookahead_bank, m$lookahead_futures))
  ids <- seq.int(start, min(m$evaluation_reps, start + 24L))
  if (smoke) ids <- ids[1:2]
  rows <- lapply(ids, function(i) {
    rm(list = ls(cache, all.names = TRUE), envir = cache)
    engine$recorder$final <- NULL
    set.seed(m$evaluation_seed + 100000L * s + i)
    trial <- do.call(engine$run, c(list(scen = scen), m$settings))
    old <- replays[[key]][replays[[key]]$replicate == i, ]
    stopifnot(nrow(old) == 25L)
    replayed <- mapply(function(cT, cE) t7_terminal(trial, "pb_joint", cT, cE)$selected, old$cT, old$cE)
    stopifnot(identical(as.integer(replayed), as.integer(old$selected)),
              all(old$enrolled == length(trial$dose_history)),
              all(old$overdose_patients == sum(tr$tox[trial$dose_history] >= .20)))
    data.frame(case = key, replicate = i, summarize(trial, engine$recorder$final, scen$util, tr$tox))
  })
  result <- do.call(rbind, rows)
  saveRDS(result, path)
  result
}

validation <- function(ci) {
  name <- names(boundary$cases)[ci]
  path <- file.path(out, "calibration_cases", sprintf("validation_%s.rds", name))
  if (file.exists(path)) return(readRDS(path))
  d <- boundary$cases[[ci]]
  target <- t7_dgp_truth(d)
  engine <- capture(d6_policy_backend(a3_prior(5L, "shared_working"), "pb_joint", native, dn, model))
  ids <- seq_len(if (smoke) 2L else boundary$n)
  archived <- boundary_paths[boundary_paths$case == name, ]
  rows <- lapply(ids, function(i) {
    offset <- 10000L * ci + i
    set.seed(boundary$outcome_seed + offset)
    pot <- t7_potential(d, rnorm(54L), rnorm(54L))
    run <- t7_inject_clinical(engine, pot)
    run$recorder$final <- NULL
    set.seed(boundary$decision_seed + offset)
    trial <- do.call(run$run, c(list(scen = d$scen), m$settings))
    for (rule in c("original", "calibrated")) {
      cut <- if (rule == "original") c(.45, .45) else boundary$cutoff
      term <- t7_terminal(trial, "pb_joint", cut[1L], cut[2L])
      a <- archived[archived$replicate == i & archived$rule == rule, ]
      stopifnot(nrow(a) == 1L, identical(as.integer(a$selected), as.integer(term$selected)),
                identical(as.integer(a$enrolled), length(trial$dose_history)),
                identical(as.integer(a$overdose_patients), as.integer(sum(target$tox[trial$dose_history] >= .20))))
    }
    data.frame(case = name, base = d$base, shape = d$type, replicate = i,
               summarize(trial, run$recorder$final, d$scen$util, target$tox))
  })
  result <- do.call(rbind, rows)
  saveRDS(result, path)
  result
}

tasks <- c(lapply(seq_along(boundary$cases), function(ci) list(kind = "validation", ci = ci)),
           unlist(lapply(seq_along(m$evaluation), function(s)
             lapply(if (smoke) 1L else seq.int(1L, m$evaluation_reps, by = 25L),
                    function(start) list(kind = "development", s = s, start = start))), recursive = FALSE))
parts <- parallel::mclapply(tasks, function(t) {
  if (t$kind == "validation") validation(t$ci) else development(t$s, t$start)
}, mc.cores = workers, mc.preschedule = FALSE)
failed <- !vapply(parts, is.data.frame, logical(1))
if (any(failed)) stop(paste(unlist(parts[failed]), collapse = "\n"))
kind <- vapply(tasks, `[[`, character(1), "kind")
dev <- do.call(rbind, parts[kind == "development"])
val <- do.call(rbind, parts[kind == "validation"])
reps <- if (smoke) 2L else m$evaluation_reps
stopifnot(nrow(unique(dev[c("case", "replicate")])) == length(m$evaluation) * reps,
          nrow(unique(val[c("case", "replicate")])) == length(boundary$cases) * (if (smoke) 2L else boundary$n))
dev <- dev[order(dev$case, dev$replicate, dev$dose), ]
val <- val[order(val$case, val$replicate, val$dose), ]
write.csv(dev, file.path(out, "cost_development_terminal.csv"), row.names = FALSE)
write.csv(val, file.path(out, "cost_validation_terminal.csv"), row.names = FALSE)
message("Reproduced ", nrow(unique(dev[c("case", "replicate")])), " development and ",
        nrow(unique(val[c("case", "replicate")])), " validation trials.")
