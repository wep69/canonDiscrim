# Validação editorial local 09E | Windows 11

## 1. Preparação e integridade

Use uma biblioteca R isolada, versão R compatível com DESCRIPTION (>=4.2.0), Rtools correspondente quando necessário, Pandoc e uma distribuição TeX funcional (por exemplo, TinyTeX) para o manual oficial. No PowerShell, compare o hash do TAR.GZ com SHA256_DELIVERY.txt:

```powershell
Get-FileHash .\canonDiscrim_0.8.0.9005_09E_source.tar.gz -Algorithm SHA256
tar -xzf .\canonDiscrim_0.8.0.9005_09E_source.tar.gz
Set-Location .\canonDiscrim
Rscript --version
```

Se os executáveis não estiverem no PATH, use os caminhos completos. Instale dependências do DESCRIPTION e roxygen2 para auditoria; registre as versões efetivamente usadas. Não preencha a autoria com dados fictícios.

## 2. Auditoria roxygen sem alterar o original

```powershell
Rscript tools/validate_editorial_09E.R .
```

O script analisa Rd, cria cópia temporária, remove apenas os tópicos públicos nessa cópia e executa o roclet `rd`. Compara aliases e os 313 identificadores de casos. Examine a pasta descartável indicada e compare conteúdo, assinaturas, argumentos, retorno, referências, `dontrun`/`donttest` e exemplos; igualdade dos IDs não garante equivalência total. O script não substitui os manuais originais nem regenera NAMESPACE. Se a regeneração falhar, corrija a fonte e documente a divergência, preservando os manuais anteriores. Não execute `roxygenise()` indiscriminadamente sobre a versão principal.

## 3. Manual oficial e exemplos

```powershell
R CMD Rd2pdf --force --no-preview --output=canonDiscrim-manual-local.pdf .
Rscript tools/run_examples_09D.R
Rscript tools/run_examples_09D.R --extended
Rscript tools/run_examples_09D.R --extended --slow
```

O PDF desta entrega é um manual de consulta derivado de Rd, não o produto de Rd2pdf. Compare todos os tópicos do manual oficial local. Consulte a fase 09D para critérios de execução dos casos manuais, condicionais e estendidos. Falhas, dependências ausentes e exemplos não executados não contam como sucesso. Para copiar trechos de código, use o HTML ou Rd; o PDF pode quebrar linhas longas visualmente.

## 4. Vinhetas e referências

Instale esta versão em biblioteca de teste antes de executar a validação das vinhetas:

```powershell
R CMD INSTALL .
Rscript tools/validate_09B.R
```

Confirme 22 vinhetas, bibliografias sem chaves ausentes, vínculo das 40 figuras da fase 09C, links e fontes. Os chunks `eval=FALSE` continuam não executados; teste os exemplos separadamente. Para reproduzir as prévias de leitura (sem R), use Python e Pandoc:

```powershell
python tools/render_vignette_previews_09B.py --out ../html_previews_local
```

As 23 referências estão no arquivo `vignettes/references.bib`. Confira as 20 DOI e as três fontes sem DOI no ledger. Revise o escopo das citações antes da submissão; a antiga referência de 1991 está no histórico, não no BibTeX ativo. Não confundir o artigo de Ringrose (1996) com o registro anterior não confirmado.

## 5. Testes e construção

```powershell
Rscript tools/run_local_01C.R
R CMD build .
```

Execute `R CMD check --as-cran` sobre o TAR.GZ efetivamente gerado pelo R CMD build. Guarde `00check.log`, logs de exemplo e renderização, manual e `sessionInfo()`. Complete a validação científica das fases 07D e 08 e os demais gates registrados. O próximo passo 09F consolidará os protocolos de validação.

## 6. Verificação estática opcional

```powershell
python tools/static_validate.py --output static_local.json
python tools/validate_contracts_01D.py --output contracts_local.json
python tools/validate_examples_09D.py --source . --inventory inst/metadata/phase09/09D/example_inventory.csv --output example_validation_local.json
```

A validação editorial específica também pode ser repetida com `tools/validate_editorial_09E.py`, recebendo `--delivery` (pasta externa da entrega 09E), `--previous` (TAR.GZ 09D) e `--output`. Exige PyMuPDF. Para gerar os PDF/HTML de consulta, `tools/build_editorial_09E.py --out ../editorial_local --font-dir "C:/caminho/para/DejaVu"` exige ReportLab e as fontes DejaVu Sans e Mono já instaladas localmente. Não distribuem-se arquivos de fontes nesta entrega. A geração das prévias HTML e PDF não executa R.
