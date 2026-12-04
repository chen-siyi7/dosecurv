suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
out <- args[1L]
summary <- read.csv(file.path(out, "eligibility_trial_revision_summary.csv"))
profile <- read.csv(file.path(out, "eligibility_trial_profile_summary.csv"))

arms <- c(greedy = "Greedy", probability_best = "Probability-best",
          plain3 = "Ordinary lookahead", joint3 = "Adjusted lookahead")
z <- summary[summary$screen == "original" & summary$family == "active" & summary$arm %in% names(arms), ]
z$score <- factor(ifelse(z$terminal_adjusted, "Adjusted final score", "Ordinary final score"),
                  levels = c("Ordinary final score", "Adjusted final score"))
long <- rbind(data.frame(z[c("arm", "score", "overdose_patients")], endpoint = "Correct selection",
                         rate = 100 * z$correct),
              data.frame(z[c("arm", "score", "overdose_patients")], endpoint = "Near-optimal selection",
                         rate = 100 * z$near02))
long$endpoint <- factor(long$endpoint, levels = c("Correct selection", "Near-optimal selection"))
long$label <- unname(arms[long$arm])
lines <- long[long$arm %in% c("greedy", "probability_best"), ]
lines <- lines[order(lines$endpoint, lines$score, lines$overdose_patients), ]
points <- long[long$arm %in% c("plain3", "joint3"), ]
points <- points[!(points$arm == "plain3" & points$score == "Adjusted final score"), ]
ends <- long[long$arm %in% c("greedy", "probability_best") & long$score == "Ordinary final score", ]

check <- do.call(rbind, lapply(split(lines, list(lines$endpoint, lines$score), drop = TRUE), nrow))
stopifnot(all(check == 2L))

plot <- ggplot() +
  geom_line(data = lines, aes(overdose_patients, rate, linetype = score), linewidth = .45, colour = "grey35") +
  geom_point(data = lines, aes(overdose_patients, rate, shape = score), size = 1.8, colour = "grey35",
             fill = "white", stroke = .5) +
  geom_point(data = points, aes(overdose_patients, rate, shape = score), size = 2.3, colour = "black",
             fill = "white", stroke = .6) +
  geom_text(data = ends, aes(overdose_patients, rate, label = label), size = 2.7, colour = "grey25",
            hjust = ifelse(ends$arm == "greedy", -.12, 1.05), vjust = ifelse(ends$arm == "greedy", 1.6, -.9)) +
  geom_text(data = points[points$score == "Ordinary final score", ],
            aes(overdose_patients, rate, label = sub(" lookahead", "", label)), size = 2.7,
            hjust = .5, vjust = ifelse(points$arm[points$score == "Ordinary final score"] == "plain3", 2, -1.1)) +
  facet_wrap(~endpoint, nrow = 1, scales = "free_y") +
  scale_shape_manual(values = c(`Ordinary final score` = 16, `Adjusted final score` = 21), name = NULL) +
  scale_linetype_manual(values = c(`Ordinary final score` = "solid", `Adjusted final score` = "dashed"), name = NULL) +
  scale_x_continuous("Patients per trial treated above the toxicity limit", limits = c(.25, 1.05),
                     breaks = seq(.3, 1, .1)) +
  scale_y_continuous("Percentage of trials", expand = expansion(mult = c(.06, .12))) +
  theme_bw(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = "grey60"),
        legend.key.width = unit(1.6, "lines"))

save_pdf <- function(plot, path, width, height) {
  raw <- tempfile(fileext = ".pdf")
  pdf(raw, width = width, height = height, family = "Helvetica", useDingbats = FALSE)
  print(plot)
  invisible(dev.off())
  status <- system2(tools::find_gs_cmd(), c("-q", "-dNOPAUSE", "-dBATCH", "-dNOSAFER", "-sDEVICE=pdfwrite",
    "-dPDFSETTINGS=/prepress", "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-dAutoRotatePages=/None",
    paste0("-sOutputFile=", shQuote(path)),
    "-c", shQuote("<< /NeverEmbed [ ] /AlwaysEmbed [/Helvetica /Helvetica-Bold /Symbol] >> setdistillerparams"),
    "-f", shQuote(raw)))
  if (status != 0) stop("Ghostscript could not embed the fonts.")
}
save_pdf(plot, args[2L], 6.5, 3.2)

names_case <- c(Z02_near = "Z02 Near toxicity limit", Z04_seven_high = "Z04 High optimum",
                Z09_broad = "Z09 Broad eligibility", boundary_unequal = "Boundary active",
                Z11_toxic_near = "Z11 Toxicity null", inactive_skew = "Inactivity null")
p <- profile[profile$screen == "original" & !profile$terminal_adjusted, ]
pct <- function(x) sprintf("%.1f", 100 * x)
rows <- unlist(lapply(names(names_case), function(case) {
  x <- p[p$case == case, ]
  x <- x[match(names(arms), x$arm), ]
  stopifnot(nrow(x) == 4L, all(x$trials == 160L))
  active <- x$active[1L]
  vapply(seq_len(4L), function(i) {
    y <- x[i, ]
    paste(arms[[y$arm]],
          if (active) pct(y$acceptable) else pct(y$false_recommendation),
          if (active) pct(y$correct) else "", if (active) pct(y$near02) else "",
          sprintf("%.2f", y$overdose_patients), sprintf("%.1f", y$enrolled), pct(y$stopped_early),
          sep = " & ")
  }, character(1))
}))
rows <- paste0(rows, " \\\\")
blocks <- split(rows, rep(seq_along(names_case), each = 4L))
writeLines(unlist(lapply(seq_along(blocks), function(i)
  c(if (i > 1L) "\\addlinespace", paste0("\\multicolumn{7}{@{}l}{", names_case[[i]], "} \\\\"),
    blocks[[i]]))), args[3L])
cat("wrote", args[2L], "and", args[3L], "\n")
