# Public API Reference

## Core canonical workflow

- `cda()` — one-way canonical discriminant workflow with classical and alternative geometry routes.
- `cda_term()` — generalized term-wise post-MANOVA canonical analysis through `candisc`.
- `cda_manova()` — classical or resampling-based omnibus multivariate inference.
- `cda_dimensions()`, `cda_eigen()` — canonical roots, correlations, and explained discrimination.
- `cda_structure()`, `coef()` — structure correlations and canonical coefficients.
- `cda_scores()`, `cda_centroids()`, `cda_distances()`, `cda_matrices()` — core extractors.
- `cda_univariate()` — multiplicity-adjusted univariate follow-up summaries.

## Diagnostics and inference

- `cda_diagnose()` — sample structure, rank/conditioning, covariance diagnostics, optional MVN/Box M, and multivariate outlier evidence.
- `cda_test_dimensions()` — Bartlett or permutation inference for canonical roots.
- `cda_stability()`, `cda_subspace_stability()` — bootstrap stability with Procrustes alignment and principal angles.
- `cda_pairwise_centroid_tests()` — pairwise pooled-covariance centroid separation as a formal complement to visual grouping.

## Treatment confidence-circle graphics

- `cda_confidence_circles()` — conditional chi-square circles or bootstrap-radius sensitivity regions.
- `cda_confidence_groups()` — direct-overlap graph, connected components, and compact overlap letters.
- `plot()` / `autoplot.cda_fit()` — static canonical maps with circles, treatment-group labels, data ellipses, structure vectors, heatmaps, and coefficient-versus-structure displays.
- `cda_heplot()` — canonical hypothesis-error plot through the established `candisc`/`heplots` backend.
- `plot(cda_stability(...))` and `plot(cda_diagnose(...))` — uncertainty and diagnostic graphics.
- `plot_interactive()` — interactive 2D/3D canonical score maps; 2D supports the same circles and labels, while 3D can add group data-ellipsoid wireframes and canonical structure vectors.

## Modern discrimination and validation

- `cda_classify()` — LDA, QDA, RDA, shrinkage, sparse, high-dimensional, and mixture discriminant adapters.
- `cda_validate()` — stratified out-of-sample validation; optional parallel folds.
- `cda_select()` — structure, CAT, legacy Wilks, or stability-based variable ranking/selection.
- `cda_compare()` — multi-method comparison without selecting a winner solely by accuracy.
- `cda_capabilities()` — explicit capability and validation-tier registry.

## Teaching, reporting, interoperability, and audit

- `explain_cda()` — staged explanation of means, H/E, whitening, eigenstructure, and canonical scores.
- `simulate_cda()` — frozen pedagogical and validation scenarios.
- `cda_example_data()` — load bundled balanced, heterocovariance, outlier, high-dimensional, or agronomic examples.
- `cda_tour()` — grand and LDA-guided multivariate tours.
- `cda_report()` — reproducible English R Markdown report generation.
- `summary(fit, style = "sas")` — CANDISC-oriented table layout using the package statistics.
- `compare_sas_candisc()` — sign-aware comparison with SAS canonical-score exports.
- `cda_audit()` — methods, decisions, warnings, session, and capability audit trail.
- `launch_cda_app()` — optional Shiny interface accepting a `cda_fit`; canonical-point selection is linked to a standardized original-variable profile.
- `augment_cda()` — row-level canonical scores appended to the analysis data.
