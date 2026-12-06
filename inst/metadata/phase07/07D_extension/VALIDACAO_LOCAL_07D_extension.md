# Validação local no Windows 11 | canonDiscrim 0.6.0.9005

## Objetivo e pré-requisitos

Validar o código R real a partir de uma instalação limpa. Os testes Python desta entrega não substituem a instalação, os exemplos e o `R CMD check`. Instalar R >= 4.2.0 (preferencialmente a versão estável disponível), Rtools compatível com a versão instalada, `ggplot2` e `testthat` >= 3.0.0. Para a validação de todas as funções anteriores, instalar as dependências opcionais relevantes registradas no DESCRIPTION; para vinhetas, knitr/rmarkdown e Pandoc. Rtools só é exigido quando compilação de dependências/fontes o requer. Os novos métodos 07D não adicionam dependências de R. Não reutilizar uma instalação anterior sem verificar a versão.

## 1. Integridade e extração

Baixar o TAR.GZ e o `SHA256_DELIVERY.txt`. Em PowerShell, na pasta de download:

```powershell
Get-FileHash .\canonDiscrim_0.6.0.9005_07D_extension_source.tar.gz -Algorithm SHA256
# comparar o hash ao manifesto fornecido
mkdir C:\cda07D
# extração preserva a pasta canonDiscrim
 tar -xzf .\canonDiscrim_0.6.0.9005_07D_extension_source.tar.gz -C C:\cda07D
cd C:\cda07D\canonDiscrim
```

Se R não estiver no PATH, usar o executável completo `Rscript.exe` ou `R.exe` da instalação real, não um caminho presumido. Exemplo de comandos abaixo pressupõe PATH configurado. Executar em uma sessão sem objetos antigos.

## 2. Testes de regressão e instalação limpa

```powershell
Rscript -e 'install.packages(c("ggplot2","testthat"),repos="https://cloud.r-project.org")'
Rscript tools/run_local_01C.R
```

Guardar saída e `sessionInfo()`. O runner instala em biblioteca temporária e verifica a versão. Inclui `test-07d-strata.R` com testes de `aov` univariado, número de GL, equivalência GLS, hipótese de identificabilidade, rejeição de entradas inválidas, efeitos de perfis, bootstrap por blocos e randomização.

## 3. Comparação direta R versus Python

Instalar a fonte em uma biblioteca específica, persistente nesta sessão PowerShell:

```powershell
mkdir C:\cda07D\Rlib
$env:R_LIBS_USER = 'C:\cda07D\Rlib'
R CMD INSTALL --library=C:\cda07D\Rlib .
Rscript tools/validate_07D_extension.R
```

O script consulta as tabelas de referência incorporadas ao pacote instalado, confere as 16 hipóteses de split-plot, split-split e repetidas, todos os critérios discriminantes, GL e p-valores Pillai. Também compara a razão REML em um caso simulado com grupos desiguais e compara GLS com a covariância conhecida. Aceitação: nenhuma discrepância acima das tolerâncias predefinidas. O resultado deverá ser registrado antes de liberar a versão. Rodar os exemplos de cada uma das oito funções novas. Testar graficamente `cda_matrix_plot()` e `cda_plot_he(cda_he_geometry(..., space="response"))` sobre um ajuste de estrato e conferir a legenda. A geometria é descritiva, não teste de significância.

## 4. Checagem completa de pacote

Executar na pasta pai, em um ambiente de teste separado, sem substituir a biblioteca de produção:

```powershell
cd C:\cda07D
R CMD build canonDiscrim
R CMD check --no-manual canonDiscrim_0.6.0.9005.tar.gz
```

Guardar `00check.log`. Para certificação de CRAN, executar posteriormente também a checagem completa com manual/LaTeX, todas as dependências sugeridas, exemplos e vinhetas; nenhum erro ou aviso pode ser encoberto. Não usar `_R_CHECK_FORCE_SUGGESTS_=false` para declarar certificação completa. As pendências anteriores de CRAN e mantenedor continuam aplicáveis.

## 5. Referencial independente

Na pasta do pacote, se Python com NumPy e SciPy estiver disponível:

```powershell
python tools/reference_07D_extension.py --output-dir C:\cda07D\python_reference
```

Esperado: 203 verificações independentes, tabelas de 16 hipóteses, refits mistos e dois cenários de tamanho do teste. Os sorteios R não precisam reproduzir os sorteios Python, pois os geradores são distintos; os estimandos determinísticos, GL e estatísticas das mesmas tabelas devem coincidir. Avaliar em estudos adicionais tamanho/potência com mais blocos, efeitos nulos/parciais, razões na fronteira, heterogeneidade, distribuição não normal e variáveis altamente correlacionadas. Não usar uma simulação como garantia de validade geral.

## 6. Critérios de aceite e bloqueios

1. Testes R e exemplos de todas as novas funções aprovados, sem falhas novas na suíte histórica.
2. Comparação dos SSCP/estatísticas com aov e referências independentes aprovada; confirmar ausência de pseudorrepetição. Verificar perfil incompleto, blocos incompletos na rota balanceada, covariância singular, razão não identificável e tentativa de permutar tempo/interação.
3. Verificar estimativa REML de fronteira, aumentar o teto quando necessário e documentar a sensibilidade; revisar a calibração do bootstrap em diferentes cenários antes de inferência científica de rotina.
4. Testar as permutações somente com protocolo real conhecido. Na reamostragem de blocos, verificar se a unidade de amostragem e a população-alvo correspondem ao experimento.
5. Verificar que os objetos de estrato não chegam aos testes one-way antigos; o estimando das contribuições é específico do efeito.
6. Não liberar para modelos não separáveis, covariância plug-in conhecida apenas por estimação, perfis incompletos ou desenhos complexos não suportados. A validação R é requisito para declarar a 07D certificada.
