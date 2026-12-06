# Windows 11: local validation

Install R >= 4.2 and matching Rtools; install package dependencies using the previous offline/online protocol. In PowerShell from the downloaded directory:

```powershell
R CMD INSTALL canonDiscrim_0.7.0.9001_07D5E08A_source.tar.gz
Rscript validate_07D5E08A.R 100
R CMD check --no-manual canonDiscrim_0.7.0.9001_07D5E08A_source.tar.gz
```

Ensure R bin is in PATH. Extract source to a fresh directory and run `Rscript tools/run_local_01C.R` inside `canonDiscrim` for the testthat suite; run `Rscript tools/validate_07D234.R` against the 0.6.0.9008 checkpoint (its version assertion is intentional). New regression tests are in `tests/testthat/test-07d5e08a.R`. Run `python reference_07D5E08A.py` with numpy scipy pandas and an output directory if desired (`CDA_OUTPUT`). Use OPENBLAS_NUM_THREADS=1 for timing comparability. Do not treat timing as deterministic. The 100-repetition local R script is smoke calibration, not a certification. Increase outer N and execute the remaining gates described in the report. Record R version, BLAS, OS, dependencies, warnings, failures and elapsed times. Do not use the package for confirmatory inference without runtime and coverage validation.
