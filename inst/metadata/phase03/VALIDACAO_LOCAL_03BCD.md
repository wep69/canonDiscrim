# Windows 11 | Validation 03B–03D

Candidate 0.2.0.9004. Install R >=4.2, compatible Rtools, Python 3 and numpy/scipy/scikit-learn/jsonschema, and DESCRIPTION dependencies. In PowerShell, use the delivered archive in a fresh directory:

```powershell
Get-FileHash .\canonDiscrim_0.2.0.9004_03BCD_source.tar.gz -Algorithm SHA256
tar -xzf canonDiscrim_0.2.0.9004_03BCD_source.tar.gz
cd canonDiscrim
python tools/static_validate.py
python tools/validate_contracts_01D.py
python tools/test_static_validator.py
python tools/reference_02A.py
python tools/reference_02BC.py
python tools/reference_02DE03A.py
python tools/reference_03BCD.py --output local_reference_03BCD.json --table local_iris_reference.csv
Rscript tools/run_local_01C.R
cd ..
R CMD build canonDiscrim
R CMD check canonDiscrim_0.2.0.9004.tar.gz
```

Confirm exits, inspect `00check.log`, sessionInfo, examples and vignette builds. Compare `cda_drc()` (fitted_within, axis and weighted rows) and `cda_potency()` with Iris reference CSV after matching variable and axis labels. Compare only matched estimands; the total candidate is not a certified historical estimator. Ten additional test_that cases are in `test-03bcd-importance.R`. No skip may be called success. Separately execute the pending contracts suite when investigating known HE/other issues; do not expect all known scientific gaps to pass. Preserve exact input archive and logs. The build archive is not byte-identical to this source snapshot.
