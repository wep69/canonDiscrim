# 03B | Structural correlations

Version 0.2.0.9004, based on 0.2.0.9001. Implementation: `R/importance_structural.R`. New `cda_structure_table()` returns signed correlations, squared associations and normalized squares for each axis and metric. It calculates correlations from scatter matrices and retained coefficients: corr_M(j,k) = (M a_k)_j / sqrt(M_jj * (a_k' M a_k)). Zero-variance entries are undefined (NA), and incomplete axes are not renormalized. The square is an association, not an additive importance share. Normalized squares are a relative convention only. Ranks for signed correlations use absolute magnitude.

Metrics: global observed T; observed E; selected H; fitted residual E; fitted H+E. For term fits, selected H describes the model hypothesis, not raw group means; global T and selected H+E must not be conflated. The legacy `cda_structure()` accessor accepts native term objects while its one-way behavior remains unchanged. Sparse and resistant routes are rejected by the new attribution routines pending dedicated validation.

Validation: direct Pearson, residual and group-centroid correlation references, weighted-frequency scatter equivalence, normalized sums, zero variance, fitted-vs-observed regularization and adjusted term checks. R test cases authored, not run. No bootstrap inference. See `reference_results.json` for exact test record.
