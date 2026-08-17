# canonDiscrim

`canonDiscrim` is an R package under active development for canonical discriminant
analysis, post-MANOVA interpretation, Fisher discrimination, modern regularized
alternatives, stability analysis, and scientific visualization.

## Design goals

1. Reproduce the statistical entities expected from classical canonical discriminant
   analysis and SAS `PROC CANDISC`.
2. Keep descriptive canonical geometry separate from predictive classification.
3. Add diagnostics, resampling inference, uncertainty, and stability.
4. Support high-dimensional, sparse, resistant, and model-based alternatives through
   explicit capability-aware routes.
5. Provide publication-quality static plots and optional interactive visualizations.
6. Provide a teaching mode that exposes the matrices and geometric construction.
7. Support treatment-centroid chi-square confidence circles and visual overlap groups.

## Quick start

```r
library(canonDiscrim)
fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
           data = iris)
summary(fit)
plot(fit, type = "scores", confidence = "chi-square")
cda_confidence_groups(fit)
```

The chi-square circles are classical conditional regions in the retained canonical
space. They do not account for uncertainty in the estimated canonical axes. Use
`cda_stability()` or `cda_confidence_circles(method = "bootstrap-radius")` for
sensitivity analysis. Shared letters in canonical figures are based on direct circle
overlap and are deliberately kept separate from `cda_pairwise_centroid_tests()`.

Long bootstrap, permutation, and resampling workloads can use optional
`future.apply` parallel execution. The numerical core remains pure R and relies on
R's BLAS/LAPACK-backed matrix algebra.

## Development status

This archive is a **source snapshot**, not a CRAN-ready release. R was not available
in the construction environment, so runtime checks must be executed locally. See
`LOCAL_VALIDATION.md`.

## Bundled agronomic example

```r
agro <- cda_example_data("agro")
agro_fit <- cda(treatment ~ ., data = agro)
plot(agro_fit, confidence = "chi-square", show_groups = TRUE)
```
