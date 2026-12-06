# Validação local no Windows 11

1. Instale R >= 4.2 e Rtools compatível, caso necessário. Use uma biblioteca de testes isolada.
2. Extraia o TAR.GZ em um diretório temporário, de forma a obter a pasta `canonDiscrim`.
3. No R, instale dependências `install.packages(c("ggplot2", "testthat", "knitr", "rmarkdown"))`. Instale os pacotes sugeridos relevantes para a bateria completa.
4. No R, execute `testthat::test_local("C:/caminho/canonDiscrim", filter="importance-advanced")`, depois `testthat::test_local("C:/caminho/canonDiscrim")`. Não ignore falhas dos testes anteriores.
5. Em PowerShell, execute `R CMD build canonDiscrim` e `R CMD check canonDiscrim_0.4.0.tar.gz` com o executável R no PATH. Preserve logs e registre versões de dependências, erros e warnings.
6. Teste as cinco novas funções usando os três exemplos de cada manual. Compare os valores de referência Iris em `inst/metadata/phase04/final` usando tolerâncias numéricas explicitadas no script Python. Os casos ridge do script independente usam E + 20 I, não implicam igualdade com qualquer lambda da API R. Verifique o caso clássico primeiro e depois use a matriz regularizada efetivamente obtida no ajuste R.
7. Confirme que a partição commonality, a alocação Shapley e a participação no subespaço satisfazem as identidades; verifique flags exploratórias sem interpretá-las como testes. As fases bootstrap e visualização ainda não estão implementadas.
