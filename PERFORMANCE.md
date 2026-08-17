# Performance and Computational Strategy

## Numerical core

The classical CDA core uses matrix cross-products, eigendecomposition, QR/SVD,
and linear solves available through R's BLAS/LAPACK-backed numerical stack. No
compiled extension is introduced in version 0.1.0.9000 because the principal
bottlenecks are resampling workloads rather than the small-to-moderate matrix
operations used by a single CDA fit.

## Optional parallel execution

The following workloads expose optional parallel execution through `future.apply`:

- `cda_stability(..., parallel = TRUE)` for bootstrap refits;
- `cda_test_dimensions(..., method = "permutation", parallel = TRUE)`;
- `cda_validate(..., parallel = TRUE)` for resampling folds.

The frozen simulation runner reads `CANONDISCRIM_PARALLEL=1` and can use a
`future::multisession` plan. Parallel random-number generation uses future-aware RNG
streams where applicable.

## Benchmark protocol

`inst/validation/benchmark_core.R` records elapsed times over frozen dimensions and
sample sizes. Benchmarks are evidence only after they are actually executed in an R
environment; no timing values are fabricated in this source snapshot.

## Escalation rule

Compiled code should be introduced only if reproducible profiling shows that a
specific internal operation dominates execution time after BLAS/LAPACK and
parallel-resampling strategies are used. Any future compiled implementation must be
numerically cross-validated against the current R reference implementation.
