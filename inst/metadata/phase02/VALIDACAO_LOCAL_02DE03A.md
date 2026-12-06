# Validação local | Windows 11

Candidato 0.2.0.9001. Use R >= 4.2 e Rtools compatível, dependências do DESCRIPTION, Python 3 com numpy, scipy, scikit-learn e jsonschema. Em PowerShell:

```powershell
Get-FileHash .\canonDiscrim_0.2.0.9001_02DE03A_source.tar.gz -Algorithm SHA256
tar -xzf canonDiscrim_0.2.0.9001_02DE03A_source.tar.gz
cd canonDiscrim
python tools/static_validate.py
python tools/test_static_validator.py
python tools/validate_contracts_01D.py
python tools/reference_02A.py
python tools/reference_02BC.py
python tools/reference_02DE03A.py
Rscript tools/run_local_01C.R
cd ..
R CMD build canonDiscrim
R CMD check canonDiscrim_0.2.0.9001.tar.gz
```

Confira SHA-256, código de saída de cada comando, sessionInfo, 00check.log, exemplos, vinhetas e skips. Instale `car`, `candisc` e `heplots` para validar referências opcionais. Os 13 novos casos estão em `test-02d03a-geometry.R`. Não aceite falhas em testes regulares; registre o erro, dados, ambiente e backtrace. A suíte separada `--contracts` ainda contém o HE regularizado pendente. O build R não é byte a byte igual ao candidato-fonte. A validação é especialmente importante para tipo II/III desbalanceado, codificação de contrastes, frequência, regularização e escalas de coeficientes. Nenhum R CMD check foi executado nesta sessão.
