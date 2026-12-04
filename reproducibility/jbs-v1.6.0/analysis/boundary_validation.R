args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
out <- args[1]
workers <- if (length(args) >= 2L) as.integer(args[2]) else 6L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "boundary_cases"), showWarnings = FALSE)

source("inst/research/diagnostic_methods.R")
d6_sources_load()
for (file in c("diagnostic_policy.R", "diagnostic_runtime.R",
               "terminal_frontier.R", "terminal_robustness.R")) {
  source(file.path("inst/research", file))
}
d6_prepare_runtime()

training <- read.csv("output_A1/terminal_revision/scenario_summary.csv")
training <- subset(training, arm == "pb_joint")
calibration <- do.call(rbind, lapply(split(training, list(training$cT, training$cE)), function(x) {
  active <- x$family == "active"
  stopifnot(sum(active) == 10L, sum(!active) == 6L, all(x$n == 500L))
  data.frame(cT = x$cT[1], cE = x$cE[1],
             active_loss = mean(x$loss[active]), active_correct = mean(x$correct[active]),
             worst_null_rate = max(x$false_recommendation[!active]),
             worst_null_upper = max(x$false_recommendation_upper95[!active]))
}))
calibration$pass <- calibration$worst_null_upper <= 0.10
stopifnot(any(calibration$pass))
eligible <- calibration[calibration$pass, ]
chosen <- eligible[order(eligible$active_loss, eligible$worst_null_upper,
                          eligible$cT, eligible$cE), ][1, ]
write.csv(calibration, file.path(out, "boundary_calibration.csv"), row.names = FALSE)
print(chosen)

bases <- list(
  clear_active = list(q = c(.028, .066, .105, .217, .389),
                      r = c(.56, .37, .11, .09, .05)),
  boundary_active = list(q = c(.029, .073, .186, .295, .50),
                         r = c(.48, .37, .284, .24, .16)),
  toxicity_null = list(q = c(.207, .275, .34, .45, .55),
                       r = c(.16, .10, .07, .05, .03)),
  inactivity_null = list(q = c(.013, .035, .068, .103, .187),
                         r = c(.54, .43, .37, .331, .309))
)
shapes <- c("gaussian", "heteroscedastic", "skew")
util <- dosecurv::make_utility(1, 1, 2)
cases <- list()
for (base in names(bases)) for (shape in shapes) {
  shape_case <- t7_dgp(bases[[base]]$q, bases[[base]]$r, shape, util)
  if (shape == "heteroscedastic") shape_case$rho <- c(-.45, -.15, .15, .45, .65)
  if (shape == "skew") shape_case$rho <- c(.50, .10, -.40, .45, -.25)
  shape_case$base <- base
  cases[[paste(base, shape, sep = "__")]] <- shape_case
}
trials_per_case <- 120L
definition <- list(cases = cases, cutoff = unname(unlist(chosen[c("cT", "cE")])),
                   screen = .10, n = trials_per_case, outcome_seed = 318000000L,
                   decision_seed = 418000000L)
manifest <- file.path(out, "boundary_definition.rds")
if (file.exists(manifest)) {
  old <- readRDS(manifest)
  settings_keys <- c("cutoff", "screen", "n", "outcome_seed", "decision_seed")
  stopifnot(identical(old[settings_keys], definition[settings_keys]),
            identical(lapply(old$cases, function(x) x[c("q", "r", "rho", "type")]),
                      lapply(cases, function(x) x[c("q", "r", "rho", "type")])))
} else {
  saveRDS(definition, manifest)
}
truth <- lapply(cases, t7_dgp_truth)
stopifnot(all(vapply(seq_along(cases), function(i) {
  max(abs(truth[[i]]$utility - t7_dgp_truth(cases[[i]], n = 180L)$utility)) < 1e-4
}, logical(1))))
write.csv(do.call(rbind, lapply(names(cases), function(name) {
  d <- cases[[name]]
  data.frame(case = name, base = d$base, shape = d$type, dose = seq_along(d$q),
             toxicity = d$q, inactivity = d$r, rho = d$rho,
             utility = truth[[name]]$utility, optimum = truth[[name]]$obd)
})), file.path(out, "boundary_scenarios.csv"), row.names = FALSE)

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
  path <- file.path(out, "boundary_cases", paste0(name, ".csv"))
  if (file.exists(path)) {
    previous <- read.csv(path)
    stopifnot(nrow(previous) == 2L * trials_per_case, all(previous$case == name))
    return(previous)
  }
  engine <- d6_policy_backend(prior, "pb_joint", native, diagnostic, model)
  trials <- lapply(seq_len(trials_per_case), function(i) {
    offset <- 10000L * ci + i
    set.seed(definition$outcome_seed + offset)
    pot <- t7_potential(d, rnorm(54L), rnorm(54L))
    engine <- t7_inject_clinical(engine, pot)
    set.seed(definition$decision_seed + offset)
    trial <- do.call(engine$run, c(list(scen = d$scen), settings))
    baseline <- t7_terminal(trial, "pb_joint", .45, .45)
    stricter <- t7_terminal(trial, "pb_joint", chosen$cT, chosen$cE)
    stopifnot(identical(as.integer(baseline$selected), as.integer(trial$selected)))
    do.call(rbind, lapply(c("original", "calibrated"), function(rule) {
      result <- if (rule == "original") baseline else stricter
      data.frame(case = name, base = d$base, shape = d$type, replicate = i,
                 rule = rule, fit_failure = trial$stopped_fit,
                 as.list(t7_metrics(trial, target, result)))
    }))
  })
  result <- do.call(rbind, trials)
  write.csv(result, path, row.names = FALSE)
  message(name, " completed ", trials_per_case, " paths")
  result
}

results <- parallel::mclapply(seq_along(cases), run_case, mc.cores = workers,
                             mc.preschedule = FALSE)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
z <- do.call(rbind, results)
original <- z[z$rule == "original", ]
calibrated <- z[z$rule == "calibrated", ]
stopifnot(nrow(original) == length(cases) * trials_per_case,
          identical(original$case, calibrated$case),
          identical(original$replicate, calibrated$replicate),
          identical(original$enrolled, calibrated$enrolled),
          identical(original$overdose_patients, calibrated$overdose_patients),
          identical(original$never_optimal, calibrated$never_optimal),
          all(calibrated$no_recommendation >= original$no_recommendation))
write.csv(z, file.path(out, "boundary_paths.csv"), row.names = FALSE)
summary_input <- z
names(summary_input)[match(c("base", "shape", "rule"), names(summary_input))] <-
  c("family", "region", "arm")
summary <- do.call(rbind, t7_summarize(summary_input, c("case", "family", "region", "arm")))
names(summary)[match(c("family", "region", "arm"), names(summary))] <-
  c("base", "shape", "rule")
write.csv(summary, file.path(out, "boundary_summary.csv"), row.names = FALSE)
