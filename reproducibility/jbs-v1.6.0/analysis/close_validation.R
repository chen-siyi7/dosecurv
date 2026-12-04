args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
out <- args[1]
workers <- if (length(args) >= 2L) as.integer(args[2]) else 6L
dir.create(file.path(out, "close_cases"), recursive = TRUE, showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (file in c("diagnostic_policy.R", "diagnostic_runtime.R",
               "terminal_frontier.R", "terminal_robustness.R")) {
  source(file.path("inst/research", file))
}
d6_prepare_runtime()

presets <- readRDS("output_A1/decision_validation/close_definition.rds")$cases
util <- dosecurv::make_utility(1, 1, 2)
cases <- lapply(presets, function(x) {
  a1_scenario(x$mt, x$me, rho = 0, st = .6, se = .6, util = util)
})
truth <- lapply(cases, a1_population_truth)
policies <- c("greedy_joint", "pb_joint", "trigger_pb")
n <- 150L
outcome_seed <- 319000000L
decision_seed <- 419000000L
definition <- list(cases = cases, policies = policies, trials = n,
                   outcome_seed = outcome_seed, decision_seed = decision_seed)
manifest <- file.path(out, "close_definition.rds")
if (file.exists(manifest)) {
  previous <- readRDS(manifest)
  keys <- c("policies", "trials", "outcome_seed", "decision_seed")
  stopifnot(identical(previous[keys], definition[keys]))
} else {
  saveRDS(definition, manifest)
}
population <- do.call(rbind, lapply(names(cases), function(name) {
  target <- truth[[name]]
  ranking <- sort(target$utility[target$admissible], decreasing = TRUE)
  stopifnot(target$obd == 4L, which.max(ifelse(target$admissible & seq_along(target$utility) != 4L,
                                             target$utility, -Inf)) == 3L,
            abs(ranking[1] - ranking[2] - presets[[name]]$gap) < 1e-8)
  data.frame(case = name, dose = seq_along(target$utility), q = target$tox,
             r = target$inactivity, utility = target$utility, optimum = target$obd)
}))
write.csv(population, file.path(out, "close_scenarios.csv"), row.names = FALSE)

settings <- readRDS("output_A1/diagnostic_revision/study_definition.rds")$settings
model <- readRDS("output_A1/learning_revision/marginal_reference_model.rds")
a3_warm_reference(model)
native <- a3_collapsed_native()
diagnostic <- d6_native()
prior <- a3_prior(5L, "shared_working")

run_case <- function(ci) {
  name <- names(cases)[ci]
  d <- cases[[ci]]
  target <- truth[[ci]]
  case_path <- file.path(out, "close_cases", paste0(name, ".csv"))
  if (file.exists(case_path)) {
    previous <- read.csv(case_path)
    stopifnot(nrow(previous) == n * length(policies), all(previous$case == name))
    return(previous)
  }
  engines <- lapply(policies, function(policy) {
    d6_policy_backend(prior, policy, native, diagnostic, model)
  })
  result <- lapply(seq_len(n), function(i) {
    offset <- 10000L * ci + i
    set.seed(outcome_seed + offset)
    potential <- list(T = outer(.6 * rnorm(54L), d$mu_T, "+"),
                      E = outer(.6 * rnorm(54L), d$mu_E, "+"))
    do.call(rbind, lapply(seq_along(policies), function(j) {
      engine <- t7_inject_clinical(engines[[j]], potential)
      set.seed(decision_seed + offset)
      trial <- do.call(engine$run, c(list(scen = d), settings))
      terminal <- t7_terminal(trial, policies[j], .45, .45)
      stopifnot(identical(as.integer(terminal$selected), as.integer(trial$selected)))
      data.frame(case = name, arm = policies[j], replicate = i, fit_failure = trial$stopped_fit,
                 as.list(t7_metrics(trial, target, terminal)))
    }))
  })
  result <- do.call(rbind, result)
  write.csv(result, case_path, row.names = FALSE)
  message(name, ": ", nrow(result), " completed policy paths")
  result
}

parts <- parallel::mclapply(seq_along(cases), run_case, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(all(vapply(parts, is.data.frame, logical(1))))
paths <- do.call(rbind, parts)
write.csv(paths, file.path(out, "close_paths.csv"), row.names = FALSE)
summary <- do.call(rbind, t7_summarize(paths, c("case", "arm")))
write.csv(summary, file.path(out, "close_summary.csv"), row.names = FALSE)
