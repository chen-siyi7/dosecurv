args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript --vanilla reproduce.R <saved results directory> <new output directory>", call. = FALSE)
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
results <- normalizePath(args[[1L]], mustWork = TRUE)
if (!dir.exists(results) || !file.exists(file.path(results, "matched_start_definition.rds"))) {
  stop("Supply the analysis/results directory from JBS Data Files v1.6.0.", call. = FALSE)
}
destination <- args[[2L]]
if (!dir.exists(destination)) dir.create(destination, recursive = TRUE)
out <- normalizePath(destination, mustWork = TRUE)
if (length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Choose an empty output directory: ", out, call. = FALSE)
}

packages <- c("trialr", "ggplot2", "patchwork", "scales")
missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) stop("Install R packages: ", paste(missing, collapse = ", "), call. = FALSE)
if (as.character(utils::packageVersion("trialr")) != "0.1.6") {
  stop("Install trialr 0.1.6 to reproduce the MATCHPOINT calculation.", call. = FALSE)
}
if (!nzchar(tools::find_gs_cmd())) stop("Install Ghostscript to build the figures.", call. = FALSE)

analysis <- file.path(root, "analysis")
inputs <- list.files(results, full.names = TRUE)
if (!all(file.copy(inputs, out, recursive = TRUE))) {
  stop("Could not copy the saved results.", call. = FALSE)
}
figures <- file.path(out, "figures")
dir.create(figures)
setwd(root)

steps <- list(
  c("matchpoint_case.R", out),
  c("state_refit_all_summary.R", out, file.path(out, "fixed_history_decomposition.pdf")),
  c("interior_start_payoff.R", out),
  c("matched_start_summary.R", out),
  c("eligibility_followup_summary.R", out, out, out),
  c("eligibility_followup_reference_summary.R", out),
  c("eligibility_extension_summary.R", out, out, out),
  c("eligibility_trial_revision_summary.R", out),
  c("acceptability_table.R", out),
  c("detail_tables.R", out),
  c("jbs_comparator_scope_summary.R", out),
  c("jbs_figures.R", out, figures)
)
for (step in steps) {
  message("Running ", step[[1L]])
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", file.path(analysis, step[[1L]]), step[-1L])))
  if (status != 0L) stop(step[[1L]], " exited with status ", status, call. = FALSE)
}
message("Results written to ", out)
