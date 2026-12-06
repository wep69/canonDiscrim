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

## Phase 02A

`cda_sscp(fit)` and `cda_matrix_diagnostics(fit, tol=1e-10)` separate empirical and fitted scatter and provide matrix diagnostics; one-way fits only.

## 03B–03D point importance

`cda_structure_table(fit, metric)`, `cda_potency(fit, metric, weighting)` and `cda_drc(fit, weighting)` return descriptive long tables. The historical total DRC definition is confirmed. The emitted method_id is now total_drc (formerly total_drc_candidate). Observed total scatter is the primary one-way metric; fitted regularized magnitudes and selected-term H+E are separately identified. Weighted parallel DRC is a separate descriptive summary. The transport schema is still a target for 03G, not a claim of compatibility with these intermediate tables.

## 04ABC: coalition attribution

- `cda_shapley()`: exact or Monte Carlo attribution for fixed H/E submatrices.
- `cda_dominance()`: complete, conditional and general dominance with declared tolerance.
- `cda_importance()`: optional `shapley` and `dominance` families, `coalition_criterion` and `max_exact` arguments. General dominance equals exact Shapley for identical criteria. MC intervals are computational, not sampling confidence intervals. See individual help pages.

## Phase 04D–04F (0.4.0, R validation pending)

- `cda_commonality()`: signed subset commonality partition and per-variable summaries.
- `cda_subspace_importance()`: standardized coefficient-space projector participation.
- `cda_drc_subset()`: observed parallel and joint total DRC of a subset.
- `cda_suppression()`: exploratory suppression and conditioning flags.
- `cda_importance_agreement()`: descriptive rank correlations and pairwise counts.
- `cda_importance(methods = c("commonality", "subspace"))`: integrated opt-in point results.

Phase 05A: `cda_bootstrap()` produces reusable plans and unaligned refits; no inferential intervals yet.

## Phase 05B–05D (0.4.0.9004, R runtime pending)

- `cda_bootstrap_align()`: fixed-reference residual metric, isolated-axis matching, near-tie blocks, truncation flags and principal angles; Procrustes diagnostic only.
- `cda_bootstrap_importance()`: shared refit attribution for all supported point families; retains estimates, native ranks, alignment and failure logs. Exact coalition attribution only.
- `cda_bootstrap_intervals()`: conditional pointwise percentile, basic and normal intervals; counts, minimum valid fraction and expected tail-draw checks. No BCa or simultaneous coverage.
- `cda_importance(fit, bootstrap=b)`: default pointwise percentile summary from a matching reference fit. Use the separate functions for settings and raw replicates.
- `cda_stability()`: legacy classical-only wrapper now uses the shared engine and matching. Its quantiles and centroid radii are exploratory; selection and region contracts remain pending 05E–05G.

### Phase 05E–05G: ranking, selection and centroid regions

- `cda_rank_stability()`: complete-block rank summaries and inclusive Top-k frequencies; use its column dictionary.
- `cda_rank_agreement_bootstrap()`: paired Spearman/Kendall rank agreement; no independent corroboration claim.
- `cda_stable_selection()`: Top-k, explicit threshold or eligible nonnegative cumulative allocation; descriptive selection, no FDR guarantee.
- `cda_bootstrap_centroids()`: fixed original coordinate projection or jointly matched refitted axes, with distinct estimands.
- `cda_centroid_regions()`: approximate empirical radial/covariance displacement regions, 2D/3D coordinates, validity and singularity diagnostics. No certified coverage or simultaneous inference.

Legacy `cda_select(method="stability")` now standardizes coefficient RMS using fixed reference residual standard deviations. R execution and coverage simulation pending.

### Phase 06A–06C: publication graphics

- `cda_graphics_catalog()`: List graphics estimands.
- `cda_plot_importance()`: Plot point attribution.
- `cda_plot_bootstrap_importance()`: Plot bootstrap variable attribution.
- `cda_plot_rank_stability()`: Plot rank and selection stability.
- `cda_matrix_plot()`: Visualize hypothesis, error and total matrices.

All plots use explicit estimands and metadata. R rendering pending.


## Phase 09E editorial checkpoint

See `inst/metadata/phase09/09E/` for bibliography, documentation audit, cheatsheet source and editorial gates. All 104 exports and 313 documented cases are preserved; R execution is pending.
