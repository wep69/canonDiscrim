# Validação local no Windows 11 (07B–07D)

1. Use R >= 4.2, preferencialmente versão estável atual, e Rtools correspondente quando necessário. Baixe o TAR.GZ e o manifesto; compare em PowerShell `Get-FileHash .\canonDiscrim_0.6.0.9004_07BCD_source.tar.gz -Algorithm SHA256`.
2. Extraia em diretório curto, por exemplo `C:\cda07\canonDiscrim`. Instale dependências `ggplot2`, `testthat`, e para comparação `car`, `emmeans`; consulte `DESCRIPTION` para todas as sugestões.
3. No R, a partir do diretório pai: `install.packages("canonDiscrim_0.6.0.9004_07BCD_source.tar.gz", repos=NULL, type="source")`. Em seguida, `library(canonDiscrim)` e `packageVersion("canonDiscrim")`.
4. Execute os testes focais: `testthat::test_file("canonDiscrim/tests/testthat/test-07bcd-agri.R")`. Depois, no diretório do fonte, `Rscript tools/run_local_01C.R` (consulte as opções no próprio script). Execute `R CMD build canonDiscrim` e `R CMD check --as-cran canonDiscrim_0.6.0.9004.tar.gz` em terminal com R no PATH. Registre erros, avisos, notas e `sessionInfo()`; não considere a fase certificada até resolver falhas.
5. Comparação de referência:

```r
library(canonDiscrim)
a <- cda_agri_design(iris, names(iris)[1:4], "Species")
m <- cda_agri_means(a)
m$grid
m$means
w <- setNames(c(1,-1,0), m$grid$cell_id)
cda_agri_contrast(a,w)$matrices$H
cda_agri_trend(a,"Species",c(setosa=0,versicolor=2,virginica=5),1:2)$matrices$H
cda_agri_test(a)
summary(manova(as.matrix(iris[,1:4]) ~ Species, data=iris),test="Pillai")
cda_agri_test(cda_agri_term(a,1),"gaussian",B=499,seed=7)
```

O resultado esperado de Pillai no Iris é 1.191898825, F 53.46648878, df1 8, df2 290. O exemplo de doses do Iris é apenas ilustração matemática, não agronômica. Compare médias com `emmeans` em cada modelo univariado ajustado pela mesma fórmula, ponderação igual; em fatoriais desbalanceados compare margens iguais e proporcionais separadamente. Compare a H de contrastes com `car::linearHypothesis()` em modelo multivariado equivalente.

6. Dados simulados: leia `synthetic_RCBD_07BCD.csv` e ajuste `a <- cda_agri_design(d,c("y1_sim","y2_sim","y3_sim"),c("A","B"),"RCBD",block="block",unit="unit")`. Compare médias por célula e margens com `agri_means_reference.csv`. A tabela Python utiliza ordem A crescente e B variando mais rapidamente; em R a grade pode ter outra ordem. Compare pelos níveis dos fatores, não apenas pelo ID. Verifique `cda_agri_means(a,by="A")`. Faça um exemplo de projeção com `cda_agri_means(a,cda_agri_term(a,"A"))`.
7. Teste a rejeição da randomização sem confirmação e sobre um termo isolado. Para demonstrar o algoritmo em dados simulados, use `cda_agri_test(a,"randomization",B=499,seed=7,randomized=TRUE)` sob a hipótese de protocolo DBC. Os sorteios R e Python usam geradores diferentes; não exija igualdade dos resultados Monte Carlo. Para a simulação gaussiana, teste os quatro critérios e confirme repetibilidade dentro de R. Não use a confirmação para dados observacionais reais.
8. A fase 07D não certifica delineamentos com estratos de erro múltiplos. Não use DIC/DBC como substituto de parcelas subdivididas. Estudos de tamanho do teste, potência, cobertura, bootstrap e multiplicidade devem ser feitos separadamente.
