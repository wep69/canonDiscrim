# Validation status: 0.1.1.9001 (02A)

Static checks 141/141, design contracts 64/64, static validator tests 5/5, independent Python 02A reference 20/20. R not executed. Prior records below are historical.

# Validation status: 0.1.1 (phase 01E)

Internal checkpoint. Static checks and independent Python references are not R validation. All 14 release gates remain unclosed. See `inst/metadata/phase01/quality_gates_consolidated.csv` and `LOCAL_VALIDATION.md`.

## Historical record

# Validation status: 0.1.0.9001 (phase 01C)

Static heuristics: 135/135. Static validator regression suite: 5/5 (4 negative controls). Existing independent Python oracle: PASS. Phase 01B independent oracle: 20/20, reproduced in 01C. These are not R execution results. Six new ordinary testthat cases and five separate scientific acceptance cases are authored but not run. See tools/run_local_01C.R. Historical results below refer to the preceding snapshot.

# Validation Status

## Environment

Construction environment: Linux container with Python available but **R not installed**.

## Static/source checks

`tools/static_validate.py` was executed after the final source edits.

- **93/93 structural checks passed**.
- All 23 R source files passed the delimiter/source-structure scan.
- Every function exported in the hand-maintained development `NAMESPACE` was found in source.
- Every registered S3 method was found in source.
- All required project files and all 19 English vignettes were found.
- Chi-square confidence-circle computation, confidence-overlap grouping, and static plot integration were detected.

These are static checks, not substitutes for parsing/loading the package with R.

## Independent mathematical reference check

`tools/python_reference_validation.py` was executed on the Fisher iris benchmark using independent NumPy/SciPy/scikit-learn computations. The reference check returned **PASS**.

Reference values recorded in `inst/metadata/python_reference_validation.json` include:

- canonical eigenvalues: 32.1919291983 and 0.2853910426;
- squared canonical correlations: 0.9698721941 and 0.2220266309;
- maximum within-standardization error: 8.88e-16;
- maximum principal angle relative to the scikit-learn LDA subspace: 8.54e-07 degrees;
- 95% chi-square circle radius for `n = 50`, `df = 2`: 0.3461636765;
- the frozen six-treatment agronomic dataset contains three non-trivial direct circle-overlap pairs at the 95% level, confirming that the delivered teaching example exercises the grouping logic rather than producing only isolated circles.

This validates the independent mathematical reference equations used to design the R tests. It does **not** prove that the R implementation executed successfully, because R is unavailable in this environment.

## Runtime R checks

- `devtools::document()`: **NOT RUN**
- `testthat`: **NOT RUN**
- vignette rendering: **NOT RUN**
- `R CMD build`: **NOT RUN**
- `R CMD check --as-cran`: **NOT RUN**
- optional backend execution in R: **NOT RUN**
- SAS numerical parity on frozen `PROC CANDISC` exports: **NOT RUN**

## Numerical validations encoded as R tests

The source tree contains R tests for canonical-root identities, within-standardization, centroid reconstruction, `T = E + H`, Mahalanobis-distance symmetry, confidence-circle radius, overlap-group logic, automatic singular-covariance routing, permutation reproducibility, bootstrap subspace stability, classification validation, and optional backend adapters. They require an R runtime for execution.

## Confidence-circle validation policy

The classical treatment circle is implemented in two retained within-standardized canonical dimensions as

`radius_i = sqrt(qchisq(level, df = 2) / n_i)`.

The package labels it as a **conditional** canonical confidence circle because uncertainty in the estimated canonical axes is not included. `method = "bootstrap-radius"` refits and aligns the axes and is provided as a sensitivity display. Direct circle overlap is used only for visual/descriptive treatment grouping; formal pairwise centroid inference is implemented separately.

## Known release blockers

1. Replace the placeholder maintainer identity/email in `DESCRIPTION` with release metadata.
2. Regenerate Rd documentation and `NAMESPACE` with roxygen2.
3. Execute all runtime tests and CRAN checks in R.
4. Execute all optional-backend smoke tests against the versions installed in the release environment.
5. Execute SAS parity tests using a frozen SAS `PROC CANDISC` export before claiming full SAS numerical equivalence.
6. Render every vignette and inspect every static/interactive figure, including multi-treatment confidence-circle labels.

Until those gates pass, this artifact is correctly labeled a **source snapshot**, not a CRAN-ready release.
