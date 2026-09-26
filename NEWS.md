# canonDiscrim 0.1.0.9000

## Fixes

Ten defects found by an execution-first audit of the public API, and fixed
here. Each one has a regression test in
`tests/testthat/test-correcoes-relatorio.R` that fails without the fix.

* `cda_select(method = "stepwise")` no longer fails. The route was backed by
  `klaR::greedy.wilks`, which builds an intermediate model with
  `formula()` on a character vector longer than one and therefore errors as
  soon as the candidate pool holds more than a handful of variables. The
  criterion is now computed from the package's own between/within matrices,
  and its significance test is the same Bartlett form
  `cda_test_dimensions()` already uses, so the two agree by construction.
* `seed` no longer hijacks the caller's random stream. The six exported
  functions that take `seed`, plus `simulate_cda()` and the routes that
  reach backends which sample internally (`MASS::cov.rob`,
  `sparseLDA::sda`, `klaR::rda`), now save and restore `.Random.seed`.
  Before, a fixed `seed` made a Monte Carlo loop return N identical
  replicates with a standard deviation of zero, which reads as a
  suspiciously good result rather than as a defect.
* `cda_test_dimensions()` returns the same columns on both routes, with `NA`
  where a quantity does not apply. Before, the permutation route silently
  lacked `wilks_lambda`, `statistic` and `df`, and code reading them got
  `NULL` with no error.
* `cda_classify(method = "mixture")` works. `mclust::MclustDA()` resolves
  `mclustBIC` through the search path rather than through its own namespace,
  so the package is attached for the call and detached again on exit,
  including on error.
* `cda_validate()` warns, and records `n_failed_folds`, when folds fail. A
  metric whose folds all failed used to come back as `NaN`, which looks
  like a number.
* The `cda_manova()` example now matches the real return value. The function
  returns a `summary.manova` object whose statistics live in `$stats`; the
  previous example asserted `m$wilks_lambda` and a set of columns that do
  not exist, and both accesses returned `NULL` in silence.
* `cda_report()` warns when `output` is not `"rmd"` and `render = FALSE`,
  because the document written is always R Markdown, whatever the extension
  of the file. It also removes the serialised-fit sidecar when no render
  happens.
* `cda_confidence_circles()` no longer emits a row-names warning per group
  on every call.
* `cda_select(method = "cat")` no longer writes the backend's progress to
  stdout. That output bypasses `message` and `warning` conditions, so
  `message = FALSE` did not suppress it.
* `plot_interactive()` gained `seed` and `R`, forwarded to the
  `bootstrap-radius` circles. Without them the same call twice drew
  different circles.

Also qualified the base functions the package calls (`stats::coef`,
`utils::head`, `stats::predict`, `stats::reorder`, `datasets::iris`,
`stats::setNames`) and declared the ggplot2 aesthetics used inside
`aes()`, which removes the "no visible binding" NOTE.

## Initial development implementation

* Initial development implementation.
* Added one-way canonical discriminant analysis with classical, ridge, shrinkage,
  resistant, and sparse-direction routes.
* Added post-MANOVA term adapter through `candisc`.
* Added MANOVA summaries, canonical dimensions, coefficients, structure matrices,
  scores, centroids, Mahalanobis distances, diagnostics, sequential-root inference,
  permutation inference, bootstrap stability, and subspace stability.
* Added chi-square confidence circles for treatment centroids and explicit
  overlap-based treatment grouping, with bootstrap uncertainty as a recommended
  sensitivity analysis.
* Added classification, resampling validation, method comparison, variable
  selection adapters, static ggplot2 graphics, Plotly graphics, tourr support,
  teaching helpers, simulation, reporting, SAS CANDISC comparison, and audit trail.
