# Example data files

These CSV files are small, frozen pedagogical datasets bundled as `inst/extdata` so they can be used without network access. They are simulated and contain no human or confidential observations.

- `cda_balanced.csv`: balanced four-treatment example.
- `cda_heterocov.csv`: treatment-specific covariance scales.
- `cda_outliers.csv`: small proportion of injected multivariate outliers.
- `cda_highdim.csv`: p > n_total? high-dimensional teaching example with many variables relative to each group.
- `cda_agro.csv`: six-treatment agronomic illustration with named traits.

The frozen construction seeds are 510001--510005. Use `simulate_cda()` for new R-native simulations.
