jbs_source_cpp <- function(file, ...) {
  name <- basename(file)
  exports <- switch(name,
    "decision_numerics.cpp" = c("decision_spectrum", "decision_reweight"),
    "a1_nll.cpp" = c("a1_nll", "a1_conditional_utility"),
    "model_revision.cpp" = c("a1_nll", "a1_conditional_utility", "a3_nll", "a3_log_targets"),
    "diagnostic_numerics.cpp" = c("d6_values", "d6_lookahead"),
    "collapsed_posterior.cpp" = "a3_collapsed_eval",
    stop("Unregistered native source: ", name, call. = FALSE)
  )
  code <- readLines(file, warn = FALSE)
  annotation <- function(attribute) paste0("// [[Rcpp::", attribute, "]]")

  if (name == "model_revision.cpp") {
    header <- grep('^#include "a1_reference[.]h"$', code)
    stopifnot(length(header) == 1L)
    header_code <- readLines(file.path(dirname(file), "a1_reference.h"), warn = FALSE)
    code <- append(code[-header], header_code, after = header - 1L)
  }

  for (symbol in exports) {
    declaration <- grep(paste0("^[[:alnum:]_:]+[[:space:]]+", symbol, "\\("), code)
    if (length(declaration) != 1L) {
      stop("Expected one declaration for ", symbol, " in ", name, call. = FALSE)
    }
    code <- append(code, annotation("export"), after = declaration - 1L)
  }

  if (name %in% c("diagnostic_numerics.cpp", "collapsed_posterior.cpp")) {
    code <- c(annotation("depends(RcppEigen)"), code)
  }
  Rcpp::sourceCpp(code = paste(code, collapse = "\n"), ...)
}
