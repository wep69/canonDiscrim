# Validação local da fase 09D | Windows 11

## 1. Ambiente e integridade

Instale R (>= 4.2.0; preferir versão estável compatível com os demais pacotes), Rtools da versão correspondente caso alguma dependência precise de compilação, e os pacotes declarados em DESCRIPTION. Use uma biblioteca de testes isolada. No PowerShell, com o TAR.GZ e o manifesto localizados na mesma pasta, confira o hash:

```powershell
Get-FileHash .\canonDiscrim_0.8.0.9004_09D_source.tar.gz -Algorithm SHA256
```

Compare com `SHA256_DELIVERY.txt`. Extraia o pacote:

```powershell
tar -xzf .\canonDiscrim_0.8.0.9004_09D_source.tar.gz
Set-Location .\canonDiscrim
Rscript --version
```

Se `Rscript` não estiver no PATH, use o caminho completo da instalação correspondente. Instale as dependências conforme DESCRIPTION (a partir do console R, por exemplo):

```r
install.packages(c("ggplot2", "testthat", "MASS", "candisc", "heplots", "tourr", "plotly", "htmlwidgets", "shiny", "knitr", "rmarkdown"))
```

Dependências opcionais adicionais continuam previstas em DESCRIPTION; não considere a ausência de uma dependência como aprovação de seus exemplos. Não instale versões arbitrárias apenas para silenciar falhas. Registre a versão de cada pacote com `sessionInfo()`.

## 2. Execução dos exemplos instalados

A partir da raiz extraída, execute em PowerShell:

```powershell
Rscript tools/run_examples_09D.R
Rscript tools/run_examples_09D.R --extended
Rscript tools/run_examples_09D.R --extended --slow
```

O executor instala a versão atual em uma biblioteca temporária, confere a versão, analisa fontes R e Rd e executa cada tópico em processo R separado. O modo padrão não executa `dontrun` ou `donttest`. `--extended` habilita exportação gráfica; `--slow` habilita exclusivamente os quatro tópicos de covariância com ajuste intensivo. Nenhum modo abre o Shiny, anima tours ou renderiza relatórios manuais automaticamente. Limites por tópico: 300 segundos no modo ordinário e 1.800 segundos para os quatro tópicos lentos; timeout é falha a investigar. Não é um tempo estimado de execução.

A saída fica em pasta irmã `canonDiscrim_09D_example_logs_<data_hora>`. Confira `topic_results.csv`, arquivos `.log`, PDFs de inspeção e `sessionInfo.txt`. O campo `enabled` registra casos elegíveis conforme as opções, não execução confirmada de cada caso. `topic_completed` significa ausência de erro fatal e conclusão do tópico. Verifique mensagens de diagnóstico, falhas internas retornadas como dados, resultados `NA`, cobertura não certificada e casos condicionais dependentes do dispositivo. A execução `--extended` pode omitir PNG/SVG se o dispositivo correspondente não estiver disponível. Para os tópicos que dependem de pacotes opcionais ausentes, o executor informa `missing_optional_dependency` em vez de registrar aprovação. A classificação por tópico pode omitir também chamadas nativas daquele tópico.

## 3. Casos manuais não bloqueantes para o executor

Consulte `example_inventory.csv` e `example_cookbook.md`. Execute um caso manual de cada vez, diretamente em sessão interativa R após carregar a versão correta de canonDiscrim. Para os aplicativos, encerrar a sessão de cada aplicativo antes de iniciar outro; usar dados simulados, testar importação CSV, filtros, saídas, mensagens de falhas e exportações. Para tours, verificar configuração e animação. Para relatórios HTML, conferir Pandoc (`rmarkdown::pandoc_available()`), arquivo HTML e dependência do RDS com dados locais. Nunca publicar o RDS sem revisar seu conteúdo.

## 4. Auditoria integral

```powershell
Rscript tools/run_local_01C.R
R CMD build .
R CMD check --as-cran canonDiscrim_0.8.0.9004.tar.gz
```

Após `R CMD build`, localize o arquivo efetivamente criado e ajuste seu caminho se necessário. Não execute `roxygen2::roxygenise()` indiscriminadamente: cinco manuais foram mantidos manualmente e outras tags antigas exigem auditoria na fase 09E. Preserve `man/` e `NAMESPACE` até essa reconciliação. Não considere um `R CMD check` sem erro como certificação de cobertura inferencial. Retome testes e comparações científicas de fases anteriores e o registro de riscos.

## 5. Verificação Python opcional

```powershell
python tools/validate_examples_09D.py --source . --inventory inst/metadata/phase09/09D/example_inventory.csv --output example_validation_local.json
```

A verificação é estática, não executa o R. O script `curate_09D.py` fornecido na entrega externa documenta a transformação realizada; para reproduzir a curadoria, coloque o pacote anterior 09C extraído em `work/canonDiscrim` junto ao script, em uma pasta de trabalho separada. Não execute esse script sobre uma versão já curada.
