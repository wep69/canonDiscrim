# 03E | Singh and Mahalanobis attribution

Implemented `cda_mahalanobis()` and `cda_singh()` for native one-way classical and regularized fits. Pairwise contributions are computed in the original variable basis, using the declared observed or fitted pooled covariance. Positive-definiteness is assessed in equilibrated coordinates. No pseudoinverse or silent covariance substitution is used. Distinct unordered centroid pairs receive equal weight; group means themselves use the weights of the original fit. Individual-observation pairs are not used. Term fits are rejected because their selected H does not generally represent group centroids.

For difference vector d and pooled covariance S, the signed component for variable j is d_j (S^{-1}d)_j. Components sum to the squared distance. The Singh-style signed global sum uses the sum of all pair distances as denominator; negative components are valid. In contrast, the biotools implementation uses the absolute value of each variable's summed component before renormalizing. This is NOT the sum of absolute pairwise contributions. Both forms are retained explicitly. The absolute variant does not conserve the original total squared distance. Neither is a test of significance. For identical centroids the signed fractions are undefined.

## Sources inspected

- Singh (1981), The Relative Importance of Characters Affecting Genetic Divergence. https://indianjournals.com/article/ijgpb-41-2-010 (abstract only).
- biotools overview, section Importance of variables: the Singh's criterion. https://cran.rstudio.org/web/packages/biotools/vignettes/overview.html (formula inspected).
- biotools source R/singh.R, lines 31–40 in the CRAN mirror accessed during this phase. https://raw.githubusercontent.com/cran/biotools/master/R/singh.R (absolute-sum convention verified from source, not executed). Independent implementation, no source code copied. Primary full text of Singh remains unverified.

Iris independent Python results show a signed Sepal.Length contribution of -9.42%, versus 7.92% under absolute-sum normalization. See reference CSV. This is a point result on real Iris data, not a bootstrap result or a result from R. Optional R parity tests compare the absolute variant with biotools and remain pending.
