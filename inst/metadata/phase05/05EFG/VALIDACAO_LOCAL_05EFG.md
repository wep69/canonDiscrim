# Validação local Windows 11 | 05EFG

1. Verifique a soma SHA-256 do TAR.GZ (`Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.5.0_05EFG_source.tar.gz`). Extraia em diretório limpo com `tar -xzf canonDiscrim_0.5.0_05EFG_source.tar.gz`. Confirme R >= 4.2, Rtools compatível e dependências em DESCRIPTION. Use biblioteca de testes isolada.
2. No R, execute `testthat::test_local("canonDiscrim",filter="05efg-bootstrap-decisions")`, depois os filtros `05a-bootstrap` e `05bcd-bootstrap-importance`, e finalmente `testthat::test_local("canonDiscrim")`. Guarde os logs, `sessionInfo()` e as versões das dependências. Execute também os exemplos Rd novos.
3. Fluxo reprodutível:

```r
pkgload::load_all("canonDiscrim")
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=499,seed=2026)
a <- cda_bootstrap_importance(b,c("drc","loss","shapley","subspace"))
r <- cda_rank_stability(a,top_k=2)
print(r$columns)
print(r$table)
# Escolher estimandos por metadados, não por interpretação de índices arbitrários
j <- with(r$columns,which(method_id=="shapley"))
stopifnot(length(j)==1L)
s <- cda_stable_selection(a,j,"cumulative",target=.8)
print(s$table)
q <- cda_rank_agreement_bootstrap(a,1,j,method="kendall")
print(q$summary)
for (coordinate in c("fixed","refitted")) {
  z <- cda_bootstrap_centroids(b,coordinates=coordinate)
  region <- cda_centroid_regions(z)
  print(region$summary)
  write.csv(region$path,paste0("centroid_path_",coordinate,".csv"),row.names=FALSE)
}
write.csv(r$table,"rank_stability.csv",row.names=FALSE)
write.csv(r$columns,"rank_dictionary.csv",row.names=FALSE)
write.csv(s$table,"stable_selection.csv",row.names=FALSE)
```

4. Repita com três e quatro grupos, ridge, shrinkage, frequências e conglomerados de acordo com os contratos 05A. Simule empates, raízes próximas, replicações inválidas, covariância singular e a ausência de uma variável em uma replicação. Confirme a exclusão de blocos incompletos, empates inclusivos, e que a seleção cumulativa rejeita Total DRC e alocações negativas. Verifique o denominador de todas as frequências. Não compare pontos de eixos reajustados com fixos como se fossem o mesmo estimando. Para 3D use quatro ou mais grupos e posto canônico >=3; confira a matriz de forma e coordenadas do contorno.
5. Referencial independente: `python tools/reference_05EFG.py reference_05EFG` (NumPy, SciPy e scikit-learn). Execute da raiz. Compare propriedades e estimativas pontuais; planos R/Python de mesma semente não são idênticos. Os CSV Iris são referências independentes, não saídas R. Verifique cobertura por simulação antes de uso inferencial final; inclusão de replicações não equivale a cobertura.
6. No PowerShell, com R no PATH: `R CMD build canonDiscrim`, depois `R CMD check canonDiscrim_0.5.0.tar.gz`. Preserve os logs. O TAR.GZ entregue é snapshot de código, não produto de R CMD build. Execute os protocolos anteriores 05A/05BCD também; a validação de dependências e paralelismo continua pendente.
