# Validação local no Windows 11 | candidato 0.3.0

Use R >= 4.2, Rtools compatível, Python 3 com numpy, scipy, scikit-learn e jsonschema. Instale dependências do DESCRIPTION, incluindo testthat, ggplot2 e biotools para o teste diferencial opcional. Execute em diretório novo. Compare SHA-256 com o manifesto entregue.

```powershell
Get-FileHash .\canonDiscrim_0.3.0_03EFG_source.tar.gz -Algorithm SHA256
tar -xzf canonDiscrim_0.3.0_03EFG_source.tar.gz
cd canonDiscrim
python tools/static_validate.py
python tools/validate_contracts_01D.py
python tools/test_static_validator.py
python tools/reference_03EFG.py --output local_03EFG.json --table local_iris.csv --pairs local_pairs.csv
Rscript tools/run_local_01C.R
cd ..
R CMD build canonDiscrim
R CMD check canonDiscrim_0.3.0.tar.gz
```

A suíte 01C instala o snapshot em biblioteca nova, confirma a versão e executa todos os testes. Com biotools instalado, teste também a variante absoluta. Não considere testes pulados como aprovados. A versão de build é distinta do snapshot em bytes; registre hashes e logs de ambos. Verifique `00check.log`, manuais, exemplos e vinhetas. Compare o resultado R com as tabelas de referência: `cda_importance(f, c("singh","loss"), metric="observed")`; faça a junção por variável, method_id e metric_id (na tabela de referência Python, coluna metric). Compare estimativas com tolerância 1e-7. O campo full no CSV de referência Singh é o denominador da fração; para perdas é o valor completo do critério. Compare `cda_mahalanobis(f)` com o CSV de pares pelos nomes dos grupos e variável, não pela ordem. Conserve valores negativos. O Total DRC histórico é uma pendência bibliográfica, não um teste resolvido. Nenhum IC é produzido nesta versão.
