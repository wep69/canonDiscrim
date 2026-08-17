# canonDiscrim 0.1.0.9000 Implementation Summary

## Implemented scope

- Native one-way canonical discriminant analysis with E/H/T matrices and within-standardized coordinates.
- Classical, ridge, covariance-shrinkage, resistant, and sparse-direction geometry routes.
- Generalized post-MANOVA adapter through `candisc::candisc()`.
- MANOVA, root summaries, raw/pooled/total coefficients, total/pooled/between structures, scores, centroids, Mahalanobis distances, and univariate follow-up.
- Diagnostics for sample structure, matrix rank/conditioning, optional Box's M/MVN, and multivariate outliers.
- Bartlett and permutation root inference, including exchangeability strata and optional parallel permutation replicates.
- Bootstrap canonical stability with Procrustes alignment and principal angles, with optional `future.apply` parallel refits.
- Classical chi-square treatment/group confidence circles and direct-overlap treatment grouping; connected components and maximal-clique letters are both reported.
- Bootstrap-radius confidence-circle sensitivity that includes re-estimation of canonical axes.
- Separate formal pairwise centroid-test helper.
- Classification adapters for LDA, QDA, RDA, shrinkage DA, sparse DA, high-dimensional RDA, and Gaussian-mixture DA.
- Stratified out-of-sample validation with accuracy, balanced accuracy, macro-F1, log loss, and Brier score when posterior probabilities are available; folds can be evaluated in parallel.
- Variable ranking/selection by canonical structure, CAT score, legacy Wilks stepwise, and bootstrap stability.
- Method comparison and capability registry.
- ggplot2 static plots including score/centroid maps, chi-square circles, data ellipses, structure vectors, structure heatmaps, coefficient-versus-structure plots, diagnostic/stability displays, and a canonical HE-plot adapter; Plotly interactive 2D/3D plots with confidence circles, optional 3D data ellipsoids/structure vectors, a linked Shiny observation-profile view; and tourr integration.
- Teaching derivations, simulation generator, reproducible R Markdown reporting, CANDISC-oriented `summary(..., style="sas")`, SAS score parity helper, audit trail, and optional Shiny teaching interface.
- Nineteen English vignettes, frozen simulation metadata, tests, CI configuration, offline-dependency tooling, performance benchmarks, a software-paper simulation plan, local validation instructions, and release documentation.

## Runtime status

R is not installed in the construction environment. Source/static validation is performed here; `R CMD build`, `R CMD check --as-cran`, roxygen regeneration, vignette rendering, and backend numerical execution remain explicit local release gates.
