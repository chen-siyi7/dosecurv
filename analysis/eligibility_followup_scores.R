eligibility_forecast_values <- function(utility, toxic, inactive, count, updated_count,
                                        current_toxic, current_inactive, cutoff, toxicity_stop) {
  stop <- toxic[, 1L] > toxicity_stop
  zero <- function(keep) {
    score <- replace(utility, !keep, 0)
    replace(apply(score, 1L, max), stop, 0)
  }
  fixed <- count >= 3L & current_toxic < cutoff[1L] & current_inactive < cutoff[2L]
  passed <- toxic < cutoff[1L] & inactive < cutoff[2L]
  updated <- sweep(passed, 2L, updated_count >= 3L, "&")
  fixed_mask <- matrix(fixed, nrow(utility), ncol(utility), byrow = TRUE)
  kept <- zero(fixed_mask & updated)
  values <- cbind(fixed3 = zero(fixed_mask), updated3 = zero(updated), updated0 = zero(passed))
  list(values = values, entry = values[, "updated3"] - kept,
       loss = values[, "fixed3"] - kept, eligible_now = sum(fixed))
}

eligibility_forecast_choice <- function(values, allowed, greedy, margin) {
  half <- nrow(values) %/% 2L
  pair <- (values[seq_len(half), , drop = FALSE] + values[half + seq_len(half), , drop = FALSE]) / 2
  alternative <- allowed != greedy
  difference <- pair - pair[, match(greedy, allowed)]
  critical <- qt(1 - .05 / (2 * sum(alternative)), df = half - 1L)
  gain <- colMeans(difference)
  lower <- gain - critical * apply(difference, 2L, sd) / sqrt(half)
  passed <- lower > margin
  dose <- if (any(passed)) allowed[which.max(ifelse(passed, gain, -Inf))] else greedy
  list(dose = dose, distance = min(abs(lower[alternative] - margin)), lower = lower)
}
