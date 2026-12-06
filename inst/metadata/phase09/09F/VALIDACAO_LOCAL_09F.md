# canonDiscrim 0.9.0 | Protocolo consolidado de validação no Windows 11

**Status:** candidato de desenvolvimento 0.9.0; não é versão certificada para publicação. O TAR.GZ entregue é um snapshot do código-fonte, não um resultado de `R CMD build`. As verificações estáticas não executam R. As fases 10A–10E deverão ser encerradas com evidência local e revisão científica.

## 1. Preparação

1. Instale R >= 4.2.0; prefira uma versão suportada pelas dependências atuais. Instale o Rtools correspondente à versão do R se houver dependências com código compilado. Instale Python 3.10 ou superior, Pandoc (o instalado pelo RStudio pode ser usado se configurado) e uma distribuição TeX funcional para o manual. Consulte as páginas oficiais de R e Rtools. Não se pressupõe uma versão específica de Rtools.
2. Use um diretório curto e gravável, fora do OneDrive, como `C:\cda090`. Evite espaços no caminho se uma ferramenta externa não os tratar corretamente. Abra PowerShell, não o console R. Os comandos abaixo pressupõem o PATH configurado. Se necessário, forneça caminhos completos por `--r` e `--rscript`.
3. Baixe o TAR.GZ e SHA256_DELIVERY.txt desta entrega. Confira o hash antes de extrair. Não misture versões intermediárias e não use uma instalação antiga de canonDiscrim como evidência.

```powershell
Set-Location C:\cda090
Get-FileHash .\canonDiscrim_0.9.0_09F_source.tar.gz -Algorithm SHA256
tar -xzf .\canonDiscrim_0.9.0_09F_source.tar.gz
Rscript --version
R --version
python --version
python -m pip install jsonschema
```

Compare o hash manualmente com a linha correspondente no manifesto. Use uma extração nova. Nunca execute scripts de uma origem não verificada. O executor não baixa nem instala dependências de terceiros automaticamente; instala somente o candidato local no diretório de validação. `R CMD check --as-cran` pode consultar serviços de rede conforme a configuração local.

## 2. Biblioteca de dependências separada

Em uma sessão R iniciada em `C:/cda090/canonDiscrim`:

```r
depdir <- 'C:/cda090/deps'
dir.create(depdir, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(depdir, .libPaths()))
d <- read.dcf('DESCRIPTION')[1, ]
pkgs <- function(f) trimws(sub(' *\\(.*$', '', strsplit(d[[f]], ',', fixed=TRUE)[[1]]))
base <- rownames(installed.packages(priority='base'))
required <- setdiff(unique(c(pkgs('Imports'), 'testthat')), base)
install.packages(required, lib=depdir, repos='https://cloud.r-project.org', dependencies=NA)
optional <- setdiff(unique(c(pkgs('Suggests'), 'roxygen2', 'emmeans')), base)
install.packages(optional, lib=depdir, repos='https://cloud.r-project.org', dependencies=NA)
```

O segundo comando pode encontrar pacotes indisponíveis ou incompatíveis; registre a mensagem, não substitua silenciosamente versões ou dependências. A biblioteca pode usar pacotes de base/recomendados e bibliotecas de sistema. A lista de dependências e versões efetivas será registrada. Para reprodução integral, preserve arquivos de instalação e/ou um ambiente bloqueado (por exemplo, renv, se instalado e configurado). Não inclua senhas, tokens ou dados privados. O script histórico `tools/download_offline_dependencies.R` é auxiliar, não garantia de repositório offline completo; verifique disponibilidade, ordem de instalação, versão de R e plataforma em um teste sem rede.

## 3. Execução do protocolo

A partir de `C:\cda090`, os comandos a seguir criam diretórios distintos. Cada execução copia o código para uma área descartável, registra hashes do original e usa uma biblioteca de instalação exclusiva. O executor não sobrescreve uma execução anterior. Evite editar a cópia durante os testes. Para resolver falhas, faça nova cópia, documente alterações e execute novamente com novo diretório.

```powershell
python .\canonDiscrim\tools\run_validation_09F.py --profile full --out .\run_plan --plan
python .\canonDiscrim\tools\run_validation_09F.py --profile static --out .\run_static
python .\canonDiscrim\tools\run_validation_09F.py --profile smoke --out .\run_smoke --dependencies .\deps
python .\canonDiscrim\tools\run_validation_09F.py --profile full --out .\run_full --dependencies .\deps --simulation-n 100
```

Se R não estiver no PATH, acrescente `--r "C:/Program Files/R/R-x.y.z/bin/R.exe" --rscript "C:/Program Files/R/R-x.y.z/bin/Rscript.exe"` substituindo x.y.z pela versão real. `--plan` apenas apresenta os comandos, não cria execução nem testa R. Os perfis contêm respectivamente 5, 13 e 21 etapas. Não execute todos simultaneamente se houver restrição de RAM. O perfil completo pode ser demorado e demanda espaço para vinhetas, logs, biblioteca e resultados de check. `--simulation-n 100` é piloto por célula, não certificação. Os timeouts são limites operacionais, não estimativas de duração; após timeout confira processos R filhos e a saída antes de repetir.

## 4. Interpretação dos resultados

`stage_ledger.csv` contém status de cada subprocesso. `completed` significa saída zero e marcador quando exigido, **não aprovação científica**. `failed` é erro ou marcador ausente, `unavailable` é executável indisponível, `timeout` é limite de tempo, `blocked` é pré-requisito não concluído. A saída do executor é diferente de zero se alguma etapa não completar. `summary.json` mantém `release_certified=false` em todos os casos. `plan.json`, `source_hashes.json`, logs individuais, `dependencies.csv` e `session_*.txt` registram contexto. Se R preflight falhar, verificações R dependentes são bloqueadas; não transforme ausência em aprovação. O script de benchmarks pode retornar zero com dependências opcionais ausentes, e os exemplos podem terminar com casos manuais/condicionais não executados. Revise os ledgers internos e o arquivo `release_gates_09F.csv`. O executor não assina os gates.

## 5. Revisão por módulo

| Módulo | Ação | Evidência e decisão |
|---|---|---|
| 01–04 | Núcleo, contratos, matrizes, escalas, DRC, Shapley/dominância/commonality | testthat e comparações 09A; confrontar tabelas históricas em `inst/metadata/phase02` a `phase04` conforme guias originais. Verificar invariâncias, soma de contribuições apenas quando aditivas, casos singulares, sinais e tolerâncias. |
| 05 | Bootstrap, alinhamento, ranking, regiões | Testes e exemplos; examinar logs por réplica e eixos ambíguos. Conferir planos de reamostragem, validade e intervalos; não usar referências Python como evidência R. |
| 06 | Figuras, HE, 3D e exportação | Exemplos, `pending_scientific_contracts.R`, inspeção visual e checklist 09F; comparar geometria com o referencial numérico. |
| 07 | DIC/DBC, contrastes, médias, múltiplos estratos, modelos mistos e temporais | `strata_fixture`, `nonseparable_fixture`, `calibration_pilot`, testes. Inspecionar CSVs e os erros de otimização; comparação com car/emmeans exige análise independente do estimando e das ponderações. |
| 08 | Métodos modernos, predição, Shiny e relatórios | `predictive_fixture`, validação por unidades, prova de ausência de vazamento e checklist manual. Não confundir predição com importância causal ou inferência. |
| 09 | Referências, 22 vinhetas, 40 infográficos, 313 exemplos e manual | `roxygen`, `official_manual`, `help_examples`, `vignettes`, `build`, `check`; verificar exemplos manuais e resultados não executados. |

O arquivo `phase_protocol_index.csv` aponta para os protocolos históricos incluídos no snapshot. Eles descrevem versões intermediárias; não instale versões antigas por cima da candidata. Execute uma etapa histórica em ambiente separado se a intenção for reproduzir aquele checkpoint. Os três scripts de fixtures com versão fixa agora aceitam a variável `CANONDISCRIM_EXPECTED_VERSION`; o executor define 0.9.0 e verifica a instalação. A adaptação não muda valores de referência nem tolerâncias.

## 6. Inspeção manual obrigatória

Use o checklist CSV para registrar responsável, data, arquivo de evidência e resultado. Execute o Shiny interativamente (`library(canonDiscrim); cda_workbench(run=TRUE)`) com a biblioteca da execução, por exemplo `.libPaths(c('C:/cda090/run_full/library', 'C:/cda090/deps', .libPaths()))`. Teste importação, dados inválidos, filtros, ausência de eixo 3, bootstrap, exportações, validação e isolamento de sessão. Salve capturas e logs sem dados pessoais. Confira visualmente os dispositivos, PDF/SVG/PNG/TIFF/HTML, sem pressupor exportação estática Plotly. Teste HTML offline. Revise 22 vinhetas e o manual `Rd2pdf`; código `eval=FALSE`, `dontrun` e `donttest` exige evidência específica. Use a saída `topic_results.csv` na pasta `canonDiscrim_09D_example_logs_*`; status de tópico não é execução individual de todos os casos. O runner não lança navegador. Leia o `00check.log` no diretório `canonDiscrim.Rcheck`: erros e warnings precisam ser resolvidos; notas e skips exigem justificativa registrada. A aprovação requer revisão de todas as dependências e funcionalidades declaradas. Não desative testes para produzir um check aparentemente limpo.

## 7. Calibração científica ainda pendente

Leia `scientific_validation_09F.md` para o protocolo de estudos adicionais. O piloto 07D.5 mostrou cobertura nominal 95% de 87% e 89% para Parallel DRC em 8 e 20 blocos; 40 reajustes REML tiveram 14 componentes quase singulares. São sinais de risco, não evidência de calibração. Métodos de intervalo com subcobertura não devem ser apresentados como certificados. As extensões fora do escopo, como inclinações aleatórias correlacionadas, covariâncias espaciais estimadas e geometria canônica não linear, devem permanecer documentadas como não implementadas. Estabeleça os critérios definitivos antes da simulação e não os ajuste após observar os resultados. Registre estimando, unidade experimental, sementes, número de réplicas válidas, falhas e incerteza Monte Carlo. O protocolo não executa o estudo abrangente automaticamente.

## 8. Encerramento e envio de evidências

Compacte os logs, CSVs, JSONs, relatório de revisão, `00check.log`, `sessionInfo`, resultados de simulação, manual e capturas necessárias. Não inclua a biblioteca inteira, dados pessoais nem fontes proprietárias. Guarde o hash do TAR.GZ de entrada e do TAR.GZ efetivamente construído pelo R. Preencha a matriz de gates: `not_run`, `passed`, `failed`, `blocked` ou `not_applicable` justificado. Só prossiga para uma versão de publicação após todos os gates obrigatórios aprovados ou correção explícita de escopo e revalidação. A autoria, mantenedor, contato, licença, direitos de distribuição e metadados do repositório exigem confirmação humana. A versão 0.9.0 não é release CRAN.
