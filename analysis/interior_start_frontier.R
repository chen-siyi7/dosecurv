suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- args[1L]
profile <- c("lower optimum", "middle optimum", "upper optimum",
             "toxicity boundary", "inactivity boundary", "toxicity null", "inactivity null")
tox <- rbind(c(.08,.18,.33), c(.12,.24,.43), c(.11,.20,.31),
             c(.37,.41,.53), c(.12,.22,.33), c(.42,.54,.68), c(.10,.19,.30))
eff <- rbind(c(.72,.68,.65), c(.36,.71,.72), c(.29,.51,.77),
             c(.62,.68,.73), c(.44,.46,.53), c(.59,.70,.76), c(.30,.39,.43))
prior <- rep(1 / length(profile), length(profile))
utility <- (1 + eff - tox) / 2
acceptable <- tox < .40 & eff > .45
optimum <- apply(ifelse(acceptable, utility, -Inf), 1L, function(u) if (all(u == -Inf)) 0L else which.max(u))
null <- optimum == 0L
patterns <- as.matrix(expand.grid(neither = 0:3, activity = 0:3, dlt = 0:3, both = 0:3))
patterns <- patterns[rowSums(patterns) == 3L, ]
likelihoods <- lapply(1:3, function(j) {
  cells <- cbind((1 - eff[, j]) * (1 - tox[, j]), eff[, j] * (1 - tox[, j]),
                 (1 - eff[, j]) * tox[, j], eff[, j] * tox[, j])
  vapply(seq_len(nrow(patterns)), function(z)
    vapply(seq_along(profile), function(i) dmultinom(patterns[z, ], prob = cells[i, ]), numeric(1)),
    numeric(length(profile)))
})

payoff <- function(rule) switch(rule$family,
  ordinary = utility,
  adjusted = rule$s0 + acceptable * (utility - rule$s0),
  payoff = ifelse(acceptable, utility, -rule$kappa))
outside <- function(rule) if (rule$family == "payoff") 0 else rule$s0

terminal <- function(post, count, rule) {
  possible <- count >= 3L
  if (rule$family != "payoff")
    possible <- possible & drop(crossprod(post, eff > .45)) > .03 & drop(crossprod(post, tox < .40)) > .05
  scores <- drop(crossprod(post, payoff(rule)))
  c(choice = which.max(c(outside(rule), ifelse(possible, scores, -Inf))) - 1L,
    value = max(c(outside(rule), scores[possible])))
}

evaluate <- function(rule, start) {
  rows <- vector("list", nrow(patterns))
  smallest <- Inf
  for (z in seq_len(nrow(patterns))) {
    first <- likelihoods[[start]][, z]
    post <- prior * first / sum(prior * first)
    count <- integer(3L)
    count[start] <- 3L
    allowed <- which(abs(1:3 - start) <= 1L & drop(crossprod(post, tox < .40)) >= .5 &
                       drop(crossprod(post, eff > .45)) > .03)
    now <- terminal(post, count, rule)[["value"]]
    a <- 0L
    choice <- 0L
    if (length(allowed)) {
      ev <- lapply(allowed, function(d) {
        joint <- likelihoods[[d]] * post
        mass <- colSums(joint)
        updated <- count
        updated[d] <- updated[d] + 3L
        v <- vapply(seq_len(ncol(joint)), function(k) terminal(joint[, k] / mass[k], updated, rule), numeric(2))
        list(choice = v["choice", ], value = sum(v["value", ] * mass))
      })
      q <- vapply(ev, function(x) x$value, numeric(1))
      smallest <- min(smallest, q - now)
      a <- allowed[which(q >= max(q) - 1e-12)[1L]]
      choice <- ev[[match(a, allowed)]]$choice
    }
    law <- first * if (a > 0L) likelihoods[[a]] else matrix(1, length(profile), 1L)
    by <- function(f) do.call(rbind, lapply(seq_along(profile), f))
    ok <- by(function(p) c(FALSE, acceptable[p, ])[choice + 1L])
    u <- by(function(p) c(0, utility[p, ])[choice + 1L])
    hit <- by(function(p) choice > 0L & choice == optimum[p])
    made <- by(function(p) choice > 0L)
    rows[[z]] <- cbind(acceptable = rowSums(law * ok), correct = rowSums(law * hit),
                       false = rowSums(law * (made & !ok)), utility = rowSums(law * ok * u),
                       dlt = rowSums(law) * 3 * (tox[, start] + if (a > 0L) tox[, a] else 0))
  }
  by_profile <- Reduce(`+`, rows)
  data.frame(acceptable = mean(by_profile[, "acceptable"]), correct = mean(by_profile[, "correct"]),
             false = mean(by_profile[, "false"]), null_false = mean(by_profile[null, "false"]),
             active_acceptable = mean(by_profile[!null, "acceptable"]),
             active_correct = mean(by_profile[!null, "correct"]),
             acceptable_utility = mean(by_profile[, "utility"]), expected_dlt = mean(by_profile[, "dlt"]),
             smallest_value = smallest)
}

rules <- c(lapply(seq(0, .80, by = .01), function(s) list(family = "ordinary", s0 = s, kappa = NA)),
           lapply(seq(0, .80, by = .01), function(s) list(family = "adjusted", s0 = s, kappa = NA)),
           lapply(seq(0, 3, by = .05), function(k) list(family = "payoff", s0 = NA, kappa = k)))
frontier <- do.call(rbind, lapply(1:2, function(start) do.call(rbind, lapply(rules, function(r)
  data.frame(start = start, family = r$family, s0 = r$s0, kappa = r$kappa, evaluate(r, start))))))

archived <- read.csv(file.path(out, "interior_trial_payoff_summary.csv"))
archived <- archived[archived$outside == 0 & archived$anticipated == 3L & archived$final_minimum == 3L, ]
for (f in c("ordinary", "adjusted")) for (st in 1:2) {
  x <- frontier[frontier$family == f & frontier$start == st & frontier$s0 == 0, ]
  y <- archived[archived$score == f & archived$start == st, ]
  stopifnot(nrow(x) == 1L, nrow(y) == 1L,
            abs(x$acceptable - y$acceptable) < 1e-12, abs(x$correct - y$correct) < 1e-12,
            abs(x$false - y$false) < 1e-12, abs(x$acceptable_utility - y$acceptable_utility) < 1e-12,
            abs(x$expected_dlt - y$expected_dlt) < 1e-12)
}
stopifnot(all(frontier$smallest_value[frontier$family == "payoff"] > -1e-12))
for (st in 1:2) {
  b <- frontier[frontier$start == st & frontier$family == "payoff", ]
  o <- frontier[frontier$start == st, ]
  for (i in seq_len(nrow(b)))
    stopifnot(!any(o$acceptable_utility > b$acceptable_utility[i] + 1e-12 & o$false < b$false[i] - 1e-12))
}
write.csv(frontier, file.path(out, "interior_trial_frontier.csv"), row.names = FALSE)

lab <- c(ordinary = "Screen, ordinary score", adjusted = "Screen, adjusted score",
         payoff = "Payoff with cost, no screen")
frontier$design <- factor(lab[frontier$family], levels = lab)
frontier$panel <- factor(c("Lowest starting dose", "Middle starting dose")[frontier$start])
frontier <- frontier[order(frontier$start, frontier$family, frontier$s0, frontier$kappa), ]
marks <- frontier[(frontier$family != "payoff" & frontier$s0 %in% c(0, .65)) |
                    (frontier$family == "payoff" & frontier$kappa %in% c(0, 1)), ]
marks$text <- ifelse(marks$family == "payoff", paste0("kappa == ", marks$kappa), paste0("s[0] == ", marks$s0))
marks <- marks[!(marks$family == "adjusted" & marks$s0 == 0), ]
plot <- ggplot(frontier, aes(100 * false, acceptable_utility, linetype = design, shape = design)) +
  geom_path(linewidth = .45, colour = "grey30") +
  geom_point(data = marks, size = 1.9, fill = "white", stroke = .55) +
  geom_text(data = marks, aes(label = text), parse = TRUE, size = 2.5, colour = "grey25", hjust = -.18,
            vjust = 1.3, show.legend = FALSE) +
  facet_wrap(~panel, nrow = 1) +
  scale_linetype_manual(values = c("dotted", "dashed", "solid"), name = NULL) +
  scale_shape_manual(values = c(17, 21, 16), name = NULL) +
  scale_x_continuous("False recommendation (%)", expand = expansion(mult = c(.03, .08))) +
  scale_y_continuous("Mean utility of acceptable recommendations") +
  theme_bw(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = "grey60"),
        legend.key.width = unit(2, "lines"))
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
save_pdf(plot, args[2L], 6.5, 3.3)
show <- frontier[(frontier$family != "payoff" & frontier$s0 %in% c(0, .65)) |
                   (frontier$family == "payoff" & frontier$kappa %in% c(0, .5, 1, 2)), ]
print(show[c("start", "family", "s0", "kappa", "acceptable", "correct", "false", "null_false",
             "acceptable_utility", "expected_dlt", "smallest_value")], digits = 3, row.names = FALSE)
