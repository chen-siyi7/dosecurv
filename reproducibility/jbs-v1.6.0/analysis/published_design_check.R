args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[1L]) else 4L
source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (f in c("diagnostic_comparators.R", "diagnostic_study.R")) source(file.path("inst/research", f))
root <- "output_A1/diagnostic_revision"
m <- readRDS(file.path(root, "study_definition.rds"))
external <- d6_external_environment()
targets <- d6_external_targets()
external$boundaries <- do.call(external$gridoptim, targets[c("phi", "phi1", "phi2", "delta", "delta1")])
compare_columns <- c("selected", "enrolled", "overdose_patients", "no_recommendation", "correct",
                     "near02", "loss", "native_correct", "native_target")
runs <- parallel::mclapply(seq_along(m$evaluation), function(s) {
  key <- names(m$evaluation)[s]
  scen <- m$evaluation[[s]]
  truth <- m$truth[[s]]
  own <- vapply(m$external, function(a) d6_native_truth(scen, a, targets, external), integer(1))
  do.call(rbind, lapply(seq_len(m$evaluation_reps), function(i) {
    do.call(rbind, lapply(seq_along(m$external), function(a) {
      set.seed(m$evaluation_seed + 100000L * s + i)
      trial <- d6_external_trial(scen, m$external[a], external, targets)
      x <- d6_metrics(trial, truth, own[[a]], m$delta)
      data.frame(scenario = key, replicate = i, arm = m$external[a], t(x[compare_columns]))
    }))
  }))
}, mc.cores = workers)
failed <- !vapply(runs, is.data.frame, logical(1))
if (any(failed)) stop(paste(unlist(runs[failed]), collapse = "\n"))
new <- do.call(rbind, runs)
old <- read.csv(file.path(root, "full_metrics.csv"), stringsAsFactors = FALSE)
old <- old[old$arm %in% m$external, c("scenario", "replicate", "arm", compare_columns)]
both <- merge(new, old, by = c("scenario", "replicate", "arm"), suffixes = c("", ".recorded"))
stopifnot(nrow(new) == 3L * length(m$evaluation) * m$evaluation_reps, nrow(old) == nrow(new),
          nrow(both) == nrow(new))
for (v in compare_columns) {
  a <- both[[v]]
  b <- both[[paste0(v, ".recorded")]]
  stopifnot(identical(is.na(a), is.na(b)), all(abs(a - b) < 1e-9, na.rm = TRUE))
}
message("Reproduced all ", nrow(both), " published-design trials.")
