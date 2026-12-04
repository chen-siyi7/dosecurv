suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: jbs_figures.R <results directory> <figure directory>", call. = FALSE)
}
results_dir <- args[1L]
figure_dir <- args[2L]
stopifnot(dir.exists(results_dir), dir.exists(figure_dir))
theme_set(theme_gray())
colours <- c(blue = "#0072B2", orange = "#D55E00", green = "#009E73")

read_result <- function(name) {
  read.csv(file.path(results_dir, name), stringsAsFactors = FALSE)
}

save_figure <- function(plot, name, height) {
  unembedded <- tempfile(fileext = ".pdf")
  on.exit(unlink(unembedded))
  ggsave(unembedded, plot = plot, width = 6.5, height = height,
         units = "in", device = grDevices::pdf, useDingbats = FALSE)
  status <- system2(tools::find_gs_cmd(), c(
    "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite",
    "-dPDFSETTINGS=/prepress", "-dEmbedAllFonts=true", "-dSubsetFonts=true",
    "-dAutoRotatePages=/None", paste0("-sOutputFile=", shQuote(file.path(figure_dir, name))),
    "-c", shQuote("<< /NeverEmbed [] /AlwaysEmbed [/Helvetica /Helvetica-Bold /Symbol] >> setdistillerparams"),
    "-f", shQuote(unembedded)
  ))
  if (status != 0L) stop("Could not embed fonts for ", name, call. = FALSE)
}

start_display <- function(start) {
  factor(paste("Start at dose", start), levels = c("Start at dose 1", "Start at dose 3"))
}

resolved <- read_result("refit_all_resolved.csv")
resolved <- subset(resolved, cutoffs == "original" & score == "ordinary")
runs <- rbind(read_result("refit_all_first/refit_all_gain.csv"),
              read_result("refit_all_second/refit_all_gain.csv"))
greedy <- subset(runs, cutoffs == "original" & score == "ordinary" & action == greedy)
greedy <- aggregate(cbind(ranking, added, removed) ~ state + case, data = greedy, FUN = mean)
stopifnot(nrow(resolved) == 63L, nrow(greedy) == 147L)

case_display <- function(is_null) {
  factor(ifelse(is_null, "No acceptable dose", "Active profile"),
         levels = c("Active profile", "No acceptable dose"))
}
resolved$eligibility <- resolved$entry_difference - resolved$withdrawal_difference
resolved$profile <- case_display(resolved$null_scenario)
greedy$positive <- greedy$ranking + greedy$added
greedy$profile <- case_display(grepl("^Z1[1-6]_", greedy$case))
stopifnot(sum(greedy$removed > greedy$positive) == 76L)

case_scales <- list(
  scale_colour_manual(values = c("Active profile" = colours[["blue"]],
                                  "No acceptable dose" = colours[["orange"]])),
  scale_shape_manual(values = c("Active profile" = 16, "No acceptable dose" = 1))
)
alternative_limits <- range(c(resolved$reranking_difference, resolved$eligibility, 0))
greedy_limits <- c(0, max(greedy$positive, greedy$removed))

alternative_plot <- ggplot(resolved, aes(reranking_difference, eligibility,
                                           colour = profile, shape = profile)) +
  geom_abline(slope = c(-1, 1), intercept = 0, colour = "grey45", linewidth = 0.45) +
  geom_point(size = 2, alpha = 0.85) +
  coord_equal(xlim = alternative_limits, ylim = alternative_limits) +
  case_scales +
  labs(title = "(a) Gains over greedy", x = "Difference in reranking gain",
       y = "Difference in eligibility value", colour = NULL, shape = NULL)
greedy_plot <- ggplot(greedy, aes(positive, removed, colour = profile, shape = profile)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey45", linewidth = 0.45) +
  geom_point(size = 2, alpha = 0.85) +
  coord_equal(xlim = greedy_limits, ylim = greedy_limits) +
  case_scales +
  labs(title = "(b) Greedy assignment", x = "Expected reranking and entry gains",
       y = "Expected withdrawal loss", colour = NULL, shape = NULL)
decomposition <- patchwork::wrap_plots(alternative_plot, greedy_plot, guides = "collect") &
  theme(legend.position = "bottom")
save_figure(decomposition, "jbs_fixed_history_decomposition.pdf", 3.7)

summary <- read_result("eligibility_extension_summary.csv")
access_cases <- c(lower_optimum = "Lower", boundary_active = "Boundary",
                  upper_optimum = "Upper", top_optimum = "Top")
access <- subset(summary, cutoffs == "calibrated" & policy %in% c("fixed3", "updated3") &
                   case %in% names(access_cases))
stopifnot(nrow(access) == 16L, all(access$correct <= access$tried_optimum),
          all(access$n == ifelse(access$case == "top_optimum", 480L, 240L)))
access$profile <- factor(access_cases[access$case], levels = rev(access_cases))
access$start_label <- start_display(access$start)
access$forecast <- factor(access$policy, levels = c("fixed3", "updated3"),
                          labels = c("Fixed", "Updated"))
access_long <- rbind(transform(access, outcome = "Tried the optimum", rate = tried_optimum),
                     transform(access, outcome = "Recommended the optimum", rate = correct))
access_long$outcome <- factor(access_long$outcome,
                              levels = c("Tried the optimum", "Recommended the optimum"))
access_plot <- ggplot(access_long, aes(rate, profile)) +
  geom_line(aes(group = profile), orientation = "y", colour = "grey45", linewidth = 0.55) +
  geom_point(aes(colour = forecast, shape = forecast, size = forecast), stroke = 0.85) +
  facet_grid(start_label ~ outcome) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1),
                     breaks = seq(0, 1, 0.25), limits = c(0, 1),
                     expand = expansion(mult = 0.075)) +
  scale_colour_manual(values = c(Fixed = colours[["blue"]], Updated = colours[["green"]])) +
  scale_shape_manual(values = c(Fixed = 1, Updated = 16)) +
  scale_size_manual(values = c(Fixed = 3.2, Updated = 2.2), guide = "none") +
  labs(x = "Share of trials", y = NULL, colour = "Forecast set", shape = "Forecast set") +
  guides(colour = guide_legend(position = "bottom"), shape = guide_legend(position = "bottom"))
save_figure(access_plot, "jbs_dose_access.pdf", 3.8)

contrasts <- read_result("eligibility_extension_contrasts.csv")
replication_cases <- c(top_optimum = "Top optimum", upper_toxic_top = "Toxic top dose",
                       middle_optimum = "Middle optimum", plateau_second = "Second-dose optimum",
                       new_mean = "Four-profile mean")
exposure <- subset(contrasts, group == "new" & policy == "updated3" &
                     reference == "probability_best" & metric == "overdose_patients" &
                     case %in% names(replication_cases))
stopifnot(nrow(exposure) == 20L, all(exposure$lower <= exposure$estimate),
          all(exposure$estimate <= exposure$upper))
exposure$profile <- factor(replication_cases[exposure$case], levels = rev(replication_cases))
exposure$start_label <- start_display(exposure$start)
exposure$cutoffs <- factor(exposure$cutoffs, levels = c("calibrated", "original"),
                           labels = c("Calibrated", "Original"))
exposure_plot <- ggplot(exposure, aes(estimate, profile, colour = cutoffs, shape = cutoffs)) +
  geom_vline(xintercept = 0, colour = "grey45") +
  geom_pointrange(aes(xmin = lower, xmax = upper), orientation = "y", linewidth = 0.65,
                  position = position_dodge(width = 0.55, orientation = "y")) +
  facet_wrap(vars(start_label), nrow = 1) +
  scale_colour_manual(values = c(Calibrated = colours[["blue"]], Original = colours[["orange"]])) +
  scale_shape_manual(values = c(Calibrated = 16, Original = 17)) +
  labs(x = "Difference in above-limit patients per trial",
       y = NULL, colour = "Cutoffs", shape = "Cutoffs") +
  guides(colour = guide_legend(position = "bottom"), shape = guide_legend(position = "bottom"))
save_figure(exposure_plot, "jbs_exposure_comparison.pdf", 2.9)

frontier <- read_result("interior_trial_frontier.csv")
frontier$rule <- factor(frontier$family, levels = c("ordinary", "adjusted", "payoff"),
                        labels = c("Screen, ordinary score", "Screen, adjusted score", "Cost, no screen"))
frontier$start_label <- factor(frontier$start, levels = c(1, 2),
                               labels = c("Lowest starting dose", "Middle starting dose"))
frontier <- frontier[order(frontier$start, frontier$family, frontier$s0, frontier$kappa), ]
marks <- subset(frontier, (family %in% c("ordinary", "adjusted") & s0 %in% c(0, 0.65)) |
                  (family == "payoff" & kappa %in% c(0, 1)))
marks <- subset(marks, family != "adjusted" | s0 != 0)
marks$label <- ifelse(marks$family == "payoff", paste("kappa ==", marks$kappa),
                      paste("s[0] ==", marks$s0))

frontier_plot <- ggplot(frontier, aes(false, acceptable_utility, colour = rule, linetype = rule)) +
  geom_path(linewidth = 0.75) +
  geom_point(data = marks, size = 2) +
  geom_text(data = marks, aes(label = label), parse = TRUE, colour = "grey20",
            hjust = -0.12, vjust = 1.25, size = 3, show.legend = FALSE) +
  facet_wrap(vars(start_label), nrow = 1) +
  scale_x_continuous(labels = scales::label_percent(), breaks = seq(0, 0.5, 0.1),
                     expand = expansion(mult = c(0.03, 0.12))) +
  scale_colour_manual(values = c("Screen, ordinary score" = colours[["orange"]],
                                  "Screen, adjusted score" = colours[["blue"]],
                                  "Cost, no screen" = colours[["green"]])) +
  scale_linetype_manual(values = c("dotted", "dashed", "solid")) +
  labs(x = "False recommendation", y = "Mean utility of acceptable choices",
       colour = NULL, linetype = NULL) +
  guides(colour = guide_legend(nrow = 1, position = "bottom"),
         linetype = guide_legend(nrow = 1, position = "bottom"))
save_figure(frontier_plot, "jbs_payoff_frontier.pdf", 3.5)

scope_path <- file.path(results_dir, "jbs_scope_rates.csv")
if (file.exists(scope_path)) {
  scope <- read_result("jbs_scope_rates.csv")
  stopifnot(nrow(scope) == 16L, all(scope$n == 480L))
  scope$start <- factor(scope$start, levels = c(1, 3),
                        labels = c("Start at dose 1", "Start at dose 3"))
  scope$policy <- factor(scope$policy, levels = c("fixed3", "updated3"),
                         labels = c("Fixed", "Updated"))
  metrics <- c(Tried = "tried", "Eligible at completion" = "eligible", Recommended = "correct")
  population <- do.call(rbind, lapply(names(metrics), function(outcome) {
    transform(scope, outcome = outcome, rate = scope[[metrics[[outcome]]]])
  }))
  population$outcome <- factor(population$outcome, levels = names(metrics))
  plot <- ggplot(population, aes(toxicity, rate, colour = policy, shape = policy)) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 2.1) +
    facet_grid(outcome ~ start) +
    scale_colour_manual(values = c(Fixed = colours[["blue"]], Updated = colours[["orange"]])) +
    scale_shape_manual(values = c(Fixed = 16, Updated = 17)) +
    scale_x_continuous(breaks = sort(unique(population$toxicity)),
                       labels = scales::label_percent(accuracy = 1)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25),
                       labels = scales::label_percent(accuracy = 1)) +
    labs(x = "Population toxicity risk at dose 5", y = "Share of trials",
         colour = "Forecast set", shape = "Forecast set") +
    theme(legend.position = "bottom")
  save_figure(plot, "jbs_toxicity_gradient.pdf", 4.45)
}
