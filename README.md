# dosecurv: Curvature-Aware Bayesian Dose Optimization

`dosecurv` is an R package for Bayesian phase I/II dose optimization with
continuous toxicity and efficacy endpoints. It implements joint,
marginal-independence, and plug-in utility criteria under a Gaussian working
model, together with posterior predictive admissibility gates and simulation
tools.

## What the package provides

- Joint (`eu_joint`), marginal-independence (`eu_marginal`), and plug-in
  (`eu_plugin`) expected-utility criteria.
- A monotone toxicity model and a second-order random-walk efficacy model.
- Posterior predictive admissibility gates (`admissibility`).
- Adaptive-trial simulation (`simulate_trial`) and operating-characteristic
  summaries (`run_replicates`, `operating_characteristics`).
- A simplified binary-endpoint BOIN12 comparator (`boin12_trial`).
- Illustrative dose-response scenarios (`dosecurv_scenarios`).

## Installation

From GitHub:

```r
remotes::install_github("chen-siyi7/dosecurv")
```

From a local clone:

```sh
R CMD INSTALL .
```

The manuscript reproducibility archive remains the authoritative source for
the exact simulations and retrospective analyses reported in the paper.

## Quick start

```r
library(dosecurv)

scen <- dosecurv_scenarios$S4b

set.seed(20260515)
result <- simulate_trial(scen, criterion = "joint")
result$selected
table(result$dose_history)

designs <- c("joint", "marginal", "plugin")
cells <- lapply(designs, function(d) {
  run_replicates(scen, design = d, n_reps = 20L, seed_base = 1000L)
})
names(cells) <- designs
sapply(cells, function(x) operating_characteristics(x, scen)$p_correct)
```

## Decision criteria

For accumulated data \(\mathcal{D}_n\), the package implements:

| Criterion | Description | Uncertainty represented |
|---|---|---|
| `eu_joint` | Expected utility under the fitted joint outcome model | parameter, residual, and fitted dependence |
| `eu_marginal` | The same integral with within-dose correlation set to zero at utility evaluation | parameter and residual, but not fitted residual dependence |
| `eu_plugin` | Utility at fitted dose-response values | no posterior-predictive outcome integration |

The joint-versus-marginal comparison changes the dependence assumption at the
utility-integration step. The joint-versus-plug-in comparison changes both
posterior-predictive integration and the reference fitted values, so it should
not be interpreted as a pure one-factor experiment without additional care.

## Inference and reproducibility notes

The exported trial engine uses a Laplace approximation (`fit_laplace`,
`sample_posterior`). Package-level scripts in `inst/scripts/` are retained as
examples of the core API and historical simulation workflows. They are not the
current SMMR manuscript build pipeline and do not, on their own, regenerate the
revised submission.

For the manuscript's exact analyses, use the package copy and the
project-level instructions in the archived submission bundle. If the
`revision/` directory is absent, the checkout is not the complete manuscript
reproducibility artifact.

## Development checks

From the package directory:

```r
devtools::document()
devtools::test()
devtools::check()
```

## License

MIT; see `LICENSE.md`.
