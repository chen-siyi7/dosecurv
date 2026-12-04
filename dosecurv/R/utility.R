make_utility <- function(alpha = 1, beta = 1, lam = 2) {
  stopifnot(alpha >= 1, beta >= 1, lam > 0)
  force(alpha); force(beta); force(lam)
  function(x_T, x_E) {
    x_E^alpha * exp(-lam * x_T^beta)
  }
}

utility_substitution <- function(x_T, x_E, alpha = 1, beta = 1, lam = 2) {
  x_E^alpha * exp(-lam * x_T^beta)
}
