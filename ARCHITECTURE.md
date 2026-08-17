# canonDiscrim Architecture

## Core object

`cda_fit` stores the call, data metadata, priors, E/H/T matrices, pooled covariance, group means, canonical roots, coefficients, structure matrices, scores, centroids, diagnostics, regularization metadata, audit decisions, and algorithm version.

## Layers

1. **Native classical geometry**: SSCP construction and generalized eigen decomposition.
2. **Generalized post-MANOVA**: adapter to `candisc`.
3. **Inference and stability**: Bartlett approximation, design-aware permutation, bootstrap/Procrustes subspace stability.
4. **Confidence regions**: conditional chi-square circles plus bootstrap-axis sensitivity and overlap grouping.
5. **Predictive discrimination**: explicit adapters to LDA, QDA, RDA, shrinkage, sparse/high-dimensional, and mixture methods.
6. **Visualization**: ggplot2, Plotly, tours.
7. **Teaching/reporting**: matrix derivations, frozen simulations, reproducible reports.
8. **Audit**: capability registry, routing decisions, reproducibility metadata.

## Statistical separation of concerns

Canonical interpretation is not silently equated with predictive classification. Alternative classifiers can be compared but are not mislabeled as `Can1`, `Can2` unless they genuinely return a comparable discriminant coordinate system.
