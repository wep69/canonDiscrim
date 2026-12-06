# State of the Art and Gap Analysis

**Original search date:** 2026-08-14. **Selected metadata rechecked:** 2026-12-05 (phase 09E).

## Classical and generalized canonical analysis

The current R ecosystem already contains high-quality canonical discriminant analysis. `candisc` 1.1.1 (2026) supports generalized canonical discriminant analysis for multivariate linear models and term-wise interpretation. `heplots` complements it with hypothesis-error graphics. Therefore `canonDiscrim` does not claim to be the first R CDA package.

## Predictive and modern alternatives

`MASS` supplies classical LDA/QDA. `klaR` supplies regularized discriminant analysis. `sda`, `sparseLDA`, and `sparsediscrim` address shrinkage, sparse directions, and high-dimensional discrimination. `rrcov` supports resistant multivariate methods, `MANOVA.RM` provides resampling-based multivariate inference, and `mclust` provides Gaussian-mixture discriminant analysis. `plotly` and `tourr` provide interactive and dynamic graphics.

## Gap addressed

Within the ecosystem reviewed through the date above, the practical gap is integration rather than absence of individual estimators. `canonDiscrim` combines: CANDISC-oriented statistical entities; generalized post-MANOVA routing; explicit assumptions/diagnostics; classical and resampling root inference; canonical-subspace stability; treatment-centroid confidence circles with visual overlap grouping; high-dimensional, sparse and resistant sensitivity routes; out-of-sample classifier validation; static, interactive and tour graphics; teaching derivations; SAS score comparison; and audit metadata.

## Confidence regions

Krzanowski (1989) demonstrated that traditional confidence circles on canonical variate plots ignore sampling variability of the estimated axes and can have inaccurate probability content. Ringrose (1996) compared alternative theoretical and bootstrap regions by simulation (https://doi.org/10.1093/biomet/83.3.575). `canonDiscrim` therefore implements the conventional within-standardized chi-square circle because it remains useful and was explicitly requested for treatment visualization, but labels it **conditional**. It also provides a bootstrap-radius sensitivity display based on aligned full refits. Circle-overlap letters are descriptive graphical groupings, not formal multiple-comparison decisions.

## Primary software sources reviewed

- CRAN `candisc`: https://cran.r-project.org/package=candisc
- SAS canonical discriminant documentation: https://support.sas.com/
- CRAN `MASS`, `sda`, `sparseLDA`, `sparsediscrim`, `klaR`, `rrcov`, `MANOVA.RM`, `mclust`, `MVN`, `plotly`, `tourr`.

See `inst/metadata/reference_verification.csv` for the evidence ledger.
