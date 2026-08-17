# Software-Paper Evidence and Simulation Plan

## Proposed paper focus

The software paper should evaluate the integrated workflow rather than claim that
canonical discriminant analysis itself is new. The primary contributions to test are
reproducible CANDISC-oriented reporting, canonical-space uncertainty/stability,
capability-aware routing to modern alternatives, validated prediction, and treatment
confidence-region visualization.

## Frozen experiments

### A. Classical numerical agreement
Compare native `canonDiscrim`, `candisc`, `MASS::lda` subspaces, and frozen SAS
`PROC CANDISC` exports. Metrics: canonical roots, squared canonical correlations,
centroids, raw/standardized coefficients after sign/subspace alignment, and score
agreement.

### B. Null calibration of classical root tests
Multivariate-normal equal-covariance data with no group separation. Metrics: type-I
error by root and omnibus test.

### C. Permutation inference under non-normality
Heavy-tailed and skewed scenarios. Metrics: empirical type-I error and power.

### D. Covariance heterogeneity
Vary covariance ratios and orientation. Compare classical interpretation, resampling
MANOVA sensitivity, QDA/RDA prediction, and calibration.

### E. Small-sample performance
Vary group sizes and number of variables. Metrics: fit failure, root bias, confidence
coverage, and subspace angle.

### F. High dimensionality
Vary p/n above and below one. Compare classical blocking/routing, ridge, shrinkage,
sparse directions, and high-dimensional classifiers.

### G. Collinearity
Control condition number. Metrics: root stability, coefficient instability, structure
stability, and predictive metrics.

### H. Outlier contamination
Vary contamination fraction and magnitude. Compare classical and resistant sensitivity
routes using centroid displacement and subspace angles.

### I. Canonical coefficient and structure stability
Bootstrap under well-separated and near-tied roots. Metrics: coefficient interval width,
selection stability, principal angles, and Procrustes-aligned subspace error.

### J. Chi-square treatment confidence circles
Under known multivariate-normal one-way designs, evaluate the classical conditional
circle and the bootstrap-radius sensitivity region. Report conditional centroid
coverage separately from unconditional axis-estimation behavior. Do not interpret
circle overlap as a multiple-comparison test.

### K. Out-of-sample classification
Compare LDA, QDA, RDA, shrinkage, sparse, high-dimensional, and mixture methods using
nested or method-appropriate resampling. Metrics: balanced accuracy, macro-F1, log
loss, Brier score, and calibration.

### L. Computational profile
Record elapsed time and memory by n, p, number of groups, bootstrap/permutation count,
and parallel configuration.

## Frozen-data rules

Scenario IDs, DGP parameters, and seeds are stored under `inst/metadata/`. Publication
runs must not silently change them. Any revision requires a new scenario/version ID.

## Case studies

At least one agronomic treatment experiment should demonstrate the complete
MANOVA → canonical map → conditional chi-square treatment circles → overlap labels →
stability sensitivity workflow. A second higher-dimensional case should demonstrate
regularized/sparse routing and validated prediction.
