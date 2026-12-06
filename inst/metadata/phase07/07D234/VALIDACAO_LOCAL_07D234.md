# Validação local no Windows 11

## 1. Preparação

Instale R (versão >= 4.2.0) e Rtools compatível, preferencialmente a versão estável atual. No PowerShell, confirme `Rscript --version` ou utilize o caminho completo de Rscript.exe. Use uma biblioteca de teste separada. Extraia este ZIP para uma pasta curta sem caracteres especiais. Confira `Get-FileHash .\canonDiscrim_0.6.0.9008_07D234_source.tar.gz -Algorithm SHA256` com SHA256_DELIVERY.txt. Não substitua a versão de produção antes da validação.

## 2. Instalação e testes

Em uma sessão R, configure `dir.create("C:/R/canon-validation", recursive=TRUE, showWarnings=FALSE); .libPaths(c("C:/R/canon-validation", .libPaths()))`. Instale as dependências `install.packages(c("ggplot2","testthat","knitr","rmarkdown"))`; demais Suggests são necessários conforme os testes e as vinhetas. Execute no PowerShell (ajuste os caminhos e a biblioteca):

```powershell
R CMD INSTALL --library=C:/R/canon-validation canonDiscrim_0.6.0.9008_07D234_source.tar.gz
```

Extraia o tar.gz em uma pasta de trabalho e abra a raiz do pacote. Configure `.libPaths` e rode `library(canonDiscrim); testthat::test_dir("tests/testthat", stop_on_failure=TRUE)`; para isolar a fase, use `filter="07d234"`. O procedimento anterior `tools/run_local_01C.R` permanece disponível para instalação e testes gerais. Execute `validate_07D234.R` na biblioteca de validação. Guarde console, sessionInfo, R_complex_importance.csv, resultados de otimização e ledger. R e Python usam RNGs e otimizadores diferentes; não exija igualdade de sementes ou parâmetros de fronteira. O runner compara objetivo e Wald com tolerâncias diagnósticas explícitas. Caso falhe, registre a divergência, sem alargar automaticamente a tolerância.

## 3. Referenciais e validação científica

Instale NumPy e SciPy em ambiente Python isolado e rode `python reference_07D234.py` em uma cópia da pasta de evidências. As duas tabelas de covariância são simuladas, não dados de campo. Confira o valor da função objetivo, a reconstrução da covariância marginal, a invariância à recodificação do contraste e o número de tentativas válidas. Examine especialmente `min_scaled_component_eigenvalue`, `boundary` e `starts`, incluindo divergências de mínimos locais. Compare modelos adequados com `sommer` ou `nlme` apenas quando a parametrização coincidir; não exigir equivalência para modelos distintos. Para temporal, confirme que o tempo real é usado e as ocasiões não observadas estão ausentes. Registre a sensibilidade ao intervalo de busca, à escala e ao número de inícios. A distribuição nula e a distribuição sob o modelo completo têm finalidades distintas. Não interpretar p-valores com B=9 como inferência final. Se algum reajuste nulo falhar, verificar a ausência de p_value pontual e os limites de completamento.

## 4. Verificação de pacote

Com as dependências completas e Rtools, execute `R CMD check --as-cran canonDiscrim_0.6.0.9008_07D234_source.tar.gz`, examinando erros, avisos e notas (o mantenedor ainda tem campo provisório). Execute manualmente os exemplos em dontrun, os scripts da fase anterior com as respectivas versões congeladas e compare as saídas. Não declare aprovação de R CMD check com base nos testes estáticos. A fase 07D.5 deverá avaliar por simulação tamanho, potência, cobertura, taxa de falhas e viés; registrar cenários, sementes, resultados e incerteza Monte Carlo.
