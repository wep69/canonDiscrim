# canonDiscrim

`canonDiscrim` is an R package under active development for canonical discriminant
analysis, post-MANOVA interpretation, Fisher discrimination, modern regularized
alternatives, stability analysis, and scientific visualization.

## Validation candidate 0.9.0

The consolidated Windows 11 validation procedure is in `inst/metadata/phase09/09F/VALIDACAO_LOCAL_09F.md`. Run `tools/run_validation_09F.py` in a fresh output directory. Runtime and scientific gates remain open; this is not a certified release.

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

Version 0.1.1 is the phase-01 internal checkpoint. Scientific risks remain open; see `inst/metadata/phase01/` and `LOCAL_VALIDATION.md`. Do not interpret the version number as runtime certification.

This archive is a **source snapshot**, not a CRAN-ready release. R was not available
in the construction environment, so runtime checks must be executed locally. See
`LOCAL_VALIDATION.md`.

## Bundled agronomic example

```r
agro <- cda_example_data("agro")
agro_fit <- cda(treatment ~ ., data = agro)
plot(agro_fit, confidence = "chi-square", show_groups = TRUE)
```

## Development checkpoint 02A (0.1.1.9001)

The new SSCP accessors distinguish empirical H/E/T from the fitted geometry. See `inst/metadata/phase02/REPORT_02A.md`. R validation remains pending.

## Point attribution (0.3.0 development checkpoint)

Use `cda_importance(fit)` for long-form point estimates and
`cda_importance_compare()` for wide tables with a column dictionary.
See `inst/metadata/phase03/REPORT_03G.md`. Historical Total DRC and
bootstrap remain pending; this snapshot has not been validated in R.

### Development checkpoint 0.3.0.9003

Exact and Monte Carlo Shapley and exact dominance are available as candidate implementations. Choose a fixed H/E criterion (Pillai, negative log Wilks, Hotelling-Lawley, Roy). Monte Carlo error is computational, not bootstrap uncertainty. R runtime validation remains pending. See `?cda_shapley` and `?cda_dominance`.

### Bootstrap ranking and centroid geometry (0.5.0 development checkpoint)

```r
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=499,seed=2026)
a <- cda_bootstrap_importance(b,c("drc","loss","shapley"))
r <- cda_rank_stability(a,top_k=2)
r$columns
cda_stable_selection(a,1,top_k=2)$table
cda_centroid_regions(cda_bootstrap_centroids(b))$summary
```

Select the estimand deliberately using `r$columns`. Bootstrap selection and
centroid regions are descriptive/approximate, conditional on usable draws.
R runtime and coverage verification remain pending; 3D geometry requires three
actual axes. Rendering of the new region paths is planned for phase 06.

### Scientific visualization (06A–06C)

Use `cda_graphics_catalog()` to identify panels, `cda_plot_importance()` for estimates or rankings, `cda_plot_bootstrap_importance()` for pointwise intervals/distributions, `cda_plot_rank_stability()` for resampling stability, and `cda_matrix_plot()` for observed/fitted scatter. These are development candidates pending R rendering.

### Interactive attribution and agricultural design (development)

Use `cda_graphics_catalog()` to identify estimand panels and `cda_plot_interactive_importance()` for one-at-a-time interactive inspection. `cda_export_figure()` writes static ggplot files or Plotly HTML, without overwriting. For independent experimental units in a CRD or strict complete RCBD, use `cda_agri_design()` and `cda_agri_term()` for selected fixed treatment hypotheses. These are not mixed-model or split-plot analyses. See the function help for scope and prerequisites. Runtime validation is pending.

## Complex agricultural designs (07D extension)

Use `cda_agri_splitplot()` or `cda_agri_splitsplit()` for complete balanced nested designs, `cda_agri_repeated()` for complete multivariate profiles, `cda_agri_gls()` for a known separable covariance shape, or `cda_agri_mixed()` for a common-ratio random-intercept model. Select an effect explicitly with `cda_agri_stratum_cda()` and use `cda_agri_stratum_test()` for inference. `cda_agri_strata_bootstrap()` resamples whole profiles or entire independent blocks, not individual dependent observations. See the phase07/07D_extension metadata for assumptions, numerical reference cases and the Windows acceptance protocol. R runtime remains pending.

### Complex-design covariance extension (development 0.6.0.9008)

See `cda_agri_covariance`, `cda_agri_temporal`, `cda_agri_covariance_test`, `cda_agri_covariance_cda`, `cda_agri_bootstrap` and `cda_agri_bootstrap_importance`. The nonseparable canonical geometry is descriptive, not a Wald or MANOVA decomposition. Small Gaussian designs, bounded REML, observed complete response rows only. The independent reference and local validation instructions are under `inst/metadata/phase07/07D234`. Runtime R and calibration remain pending.

## Integrated scientific workflow (0.8.0 development checkpoint)

Start with `vignette("v20-foundations-to-advanced-tutorial", package="canonDiscrim")` after building vignettes locally. See also `v21-multimethod-attribution-bootstrap` and `v22-complex-agricultural-designs`. Source examples and independent figures are not a claim of successful R execution.

```r
f <- cda(y=iris[,1:4],group=iris$Species)
a <- cda_importance(f,methods=c("drc","loss","shapley"))
cda_report_bundle(f,tempfile(),methods=c("drc","loss"))
```

The HTML summary report includes CSV tables and failure status, not raw data or serialized fits. The legacy `cda_report()` now retains its `.fit.rds` companion for deferred rendering. Protect this file, which may contain raw data.

The independent benchmark and the direct R comparison script are `tools/reference_09A.py` and `tools/validate_09A.R`. R, browser and coverage validation remain mandatory before release.


## Phase 09E editorial checkpoint

See `inst/metadata/phase09/09E/` for bibliography, documentation audit, cheatsheet source and editorial gates. All 104 exports and 313 documented cases are preserved; R execution is pending.
