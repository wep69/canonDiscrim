# Windows 11 | Validação local das fases 08E, 09A e 09B

## 1. Preparação

Instalar R >= 4.2, Rtools correspondente quando necessário, RStudio e Pandoc. Em PowerShell, no diretório do download:

```powershell
Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.8.0.9002_08E09AB_source.tar.gz
tar -xzf .\canonDiscrim_0.8.0.9002_08E09AB_source.tar.gz
```

Comparar o hash com SHA256_DELIVERY.txt. Em R, criar biblioteca nova, instalar dependências e pacote-fonte, sem usar instalação anterior:

```r
lib <- file.path(getwd(), "canonDiscrim_validation_lib")
dir.create(lib, showWarnings=FALSE)
.libPaths(c(lib,.libPaths()))
install.packages(c("ggplot2","testthat","knitr","rmarkdown","MASS","candisc","biotools","car","heplots","emmeans","shiny","plotly","htmlwidgets"),lib=lib)
install.packages("canonDiscrim_0.8.0.9002_08E09AB_source.tar.gz",repos=NULL,type="source",lib=lib)
library(canonDiscrim)
stopifnot(as.character(packageVersion("canonDiscrim"))=="0.8.0.9002")
```

Consultar DESCRIPTION para demais dependências opcionais. Para Rscript via PowerShell, definir `R_LIBS_USER` com o caminho absoluto da biblioteca e verificar `Rscript --version`.

## 2. Testes unitários e benchmark

Entrar na pasta extraída `canonDiscrim`, executar `Rscript tools/run_local_01C.R` (o runner exige este diretório e instala em biblioteca temporária). Repetir com `--contracts` para contratos científicos pendentes; não ocultar falhas. Após instalar a versão correta na biblioteca de validação, executar `Rscript tools/validate_09A.R benchmark_R.csv`. Inspecionar comparações marcadas passed, failed ou not_installed. Optional not_installed não é aprovação. Os cenários R são gerados em R e não idênticos aos Python, exceto Iris; a comparação é interna entre backends em cada cenário. Verificar as estatísticas Iris contra `external_benchmark_reference.csv`. Executar também scripts das fases anteriores, especialmente 07D, 08A e 08BCD, conforme instruções nos relatórios anteriores. Não promover equivalência da geometria descritiva de modelos mistos à inferência Wald.

Opcional: Python com numpy, scipy, pandas, statsmodels e scikit-learn; `python tools/reference_09A.py --out reference_reproduced` no diretório extraído. Comparar valores com tolerância numérica; tempos dependem da máquina.

## 3. Relatórios

```r
f <- cda(y=iris[,1:4],group=iris$Species)
z <- cda_report_bundle(f,tempfile(),methods=c("drc","loss"),max_rows=3)
z$status
browseURL(z$html)
read.csv(file.path(z$directory,"importance.csv"))
```

Confirmar HTML offline, escape de `<`, `>` e `&`, truncamento somente de exibição, ledger de falhas e proteção de diretório existente. Conferir MD5 com `tools::md5sum`. Gerar relatório com métodos inválidos e verificar registro de falha. Testar relatório de objeto agrícola e preditivo. Em separado, `cda_report(f, tempfile(fileext=".Rmd"))` deve manter seu RDS auxiliar; conferir a mensagem, proteger dados e renderizar com rmarkdown. A rotina legada não é a opção indicada para geometria não clássica; utilizar bundle. Repetir testes com bootstrap válido e incompatível. Conferir ausência de dados individuais no bundle, sem supor anonimização de rótulos.

## 4. Vinhetas

No diretório extraído, executar `Rscript tools/validate_09B.R`. Renderiza os chunks normais, verifica sintaxe dos chunks eval=FALSE e grava `local_vignette_render/render_ledger.csv`. Renderização não significa que chunks eval=FALSE rodaram. Executar manualmente em ordem os chunks das novas v20, v21 e v22, inclusive bootstrap e exemplos de covariância; registrar falhas e tempo. Repetir revisão dos exemplos opcionais com dependências instaladas. Conferir SVGs, equações, escalas, cabeçalhos, legendas e ausência de recursos remotos; as imagens de referência continuam identificadas como Python. As 22 prévias de leitura entregues são HTML estático, não saída de knitr. Não usar essas prévias como prova de execução.

## 5. Gate R CMD check

No diretório pai, com R disponível no PATH, executar `R CMD build canonDiscrim` e `R CMD check --as-cran canonDiscrim_0.8.0.9002.tar.gz`. Preservar logs, versão, dependências, hash e evidência de testes. Confirmar autoria/mantenedor, revisar documentação e resolver avisos/notas pertinentes antes de publicar. Repetir testes Shiny em navegador. As pendências científicas (cobertura, componentes de covariância e alternativas preditivas) não se resolvem apenas com check sem erros.
