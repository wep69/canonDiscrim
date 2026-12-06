# canonDiscrim 0.4.0 — Phase 04D–04F development checkpoint

Base: 0.3.0.9004 (DRC consolidation). R was not available; all new R functions and testthat cases remain unexecuted. This checkpoint is not a validated release.

## 04D — Commonality

For a fixed principal-submatrix H/E game v(S), define w(S)=v(P)-v(P\\S) and the commonality coefficients by the inclusion-exclusion (Möbius) transform of w. The components partition v(P); the value for any subset S equals the sum of components whose memberships intersect S. Singleton components equal the deletion loss. Negative shared components remain signed. The sum of components involving a variable equals its singleton game value; these sums overlap and cannot be added across variables. Equal allocation of each component across its members recovers exact Shapley attribution. Supports Pillai, log-Wilks, Hotelling-Lawley and Roy. Exact limit 12 by default, 16 maximum. This is a descriptive extension of commonality analysis, not an established inferential procedure for CDA.

## 04E — Subspace participation

The selected retained coefficient matrix A is standardized rowwise by the square root of the diagonal of the declared scatter matrix. Compute an orthonormal basis Q of the standardized column space by SVD; participation for variable j is sum(Q[j,]^2)/rank. It sums to one and is invariant under nonsingular basis changes in the selected subspace and coherent changes of measurement units. The metric and selected subspace must remain fixed; regularized refits need not be invariant to unit changes. It is a measure of coordinate participation, not a partition of discrimination or causal importance. Positive marginal variance and full selected rank are required. Axis subsets cutting a near-tied root block may themselves be unstable; phase 05B will address this explicitly.

## 04F — DRC subsets, suppression and comparison

`cda_drc_subset()` uses observed total scatter; for a term, selected H + observed E. The parallel ratio sums the individual signed projections; the total ratio is the norm of the joint weighted component relative to the full component, not the sum of total DRCs. Thomas (1992), Appendices B and C, pp. 360–362; Thomas and Zumbo (1996), pp. 119–122. For stabilized directions no identity between observed H/E ratios is presumed. `cda_suppression()` flags possible suppressors with small absolute parallel DRC and large total DRC; defaults 1/(2p) and 0.25 respectively, the latter a package convention, not an inferential threshold. It also reports negative ratios and residual correlation eigenvalue shares, with the 2% heuristic discussed by Thomas (1992) and Thomas and Zumbo (1996). Small roots depend on dimension and are diagnostic only. `cda_importance_agreement()` returns descriptive Spearman or Kendall rank agreement and pair-specific counts, no automatic consensus rank. Equivalent estimands (e.g. exact Shapley and general dominance) are not independent evidence. `cda_importance()` integrates commonality (unique and overlapping shared) and subspace participation as opt-in point estimands.

## Evidence

Independent Python reference: 161/161 checks (Iris observed and ridge H/E, reconstructing all nonempty subsets, Shapley, deletion, suppression example, basis and unit invariance, DRC subset, ranking agreement). Static heuristics 197/197; registry and synthetic schema checks 85/85; validator self-tests 5/5. Five new testthat cases written, not run. The independent code does not execute the R implementation. No statistical inference, sampling confidence intervals, empirical coverage or predictive validation claimed. No new external dependencies. Existing Total DRC historical definition remains source-confirmed, R pending.

## References

- Thomas, D. R. (1992). Interpreting discriminant functions: A data analytic approach. Multivariate Behavioral Research, 27(3), 335–362. https://doi.org/10.1207/s15327906mbr2703_3 (user-supplied full text).
- Thomas, D. R., & Zumbo, B. D. (1996). Using a measure of variable importance to investigate the standardization of discriminant coefficients. Journal of Educational and Behavioral Statistics, 21(2), 110–130. https://doi.org/10.3102/10769986021002110 (user-supplied full text).

## Next phase 05: shared bootstrap

05A resampling engine (preserve fit provenance and sampling design; capture failed refits; no unsupported weighted/model routes). 05B axis matching and near-tied blocks. 05C attribution per replicate, including commonality and subset DRC where eligible. 05D sampling intervals and separate Monte Carlo error. 05E ranking stability. 05F selection stability. 05G centroid confidence regions. These are pending, not implemented in this checkpoint.
