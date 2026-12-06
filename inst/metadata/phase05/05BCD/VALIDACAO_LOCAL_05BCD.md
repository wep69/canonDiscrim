# Validação local Windows 11 | 05BCD

1. Abra PowerShell com R >= 4.2 no PATH, Rtools compatível e biblioteca isolada. Confirme a soma SHA-256 do arquivo TAR.GZ via `Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.4.0.9004_05BCD_source.tar.gz`. Extraia com `tar -xzf canonDiscrim_0.4.0.9004_05BCD_source.tar.gz`.
2. Instale as dependências de DESCRIPTION necessárias, incluindo ggplot2, testthat, knitr, rmarkdown, future e future.apply. No R, execute `testthat::test_local("canonDiscrim", filter="05bcd-bootstrap-importance")` e `testthat::test_local("canonDiscrim", filter="05a-bootstrap")`. Execute depois `testthat::test_local("canonDiscrim")`, registre falhas e `sessionInfo()`.
3. Valide os novos exemplos e o fluxo:

```r
pkgload::load_all("canonDiscrim")
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=499,seed=2026)
a <- cda_bootstrap_align(b)
print(table(a$alignment$axes$status))
print(a$alignment$reference_blocks)
z <- cda_bootstrap_importance(a,methods=c("coefficients","structure","potency","drc","singh","mahalanobis","loss","shapley","dominance","commonality","subspace"))
s <- cda_bootstrap_intervals(z)
print(table(s$interval_status))
print(z$method_log)
write.csv(s,"iris_importance_bootstrap_R.csv",row.names=FALSE)
# Same fit, short integrated API
s2 <- cda_importance(f, methods="drc", bootstrap=a)
# Other pointwise interval types
basic <- cda_bootstrap_intervals(z,method="basic")
normal <- cda_bootstrap_intervals(z,method="normal")
# Legacy stability output, descriptive only
st <- cda_stability(f,R=499,seed=2026)
print(st)
```

4. Repita com ridge, shrinkage, frequências comprimidas e blocos independentes. Compare a conservação do Parallel DRC e Shapley, e a invariância sob mudança de unidades da CDA clássica. Teste raízes próximas, truncamento e perdas de posto. Confira as chaves e a preservação de pesos. Verifique que o número de valores finitos coincide com R_valid, que ICs são NA quando a fração válida é insuficiente e que falhas estão no registro. Os intervalos não são simultâneos nem BCa. Compare resultados de sensibilidade às opções de alinhamento. Não interprete a aceitação de uma correspondência como um teste de significância.
5. Execute os scripts Python a partir da raiz: `python tools/reference_05BCD.py validacao_python` (NumPy, SciPy, scikit-learn). `python tools/reference_05A.py recheck_05A.json`. Os planos aleatórios R/Python não coincidem automaticamente; compare identidades, pontos originais (considerando sinal) e dados/planos fixos, não igualdade de quantis de diferentes reamostragens.
6. Verifique determinismo do motor compartilhado com `future::plan(future::multisession,workers=2)` e `parallel=TRUE`; compare os planos e reajustes para mesma semente. Restaure `future::plan(future::sequential)`.
7. Execute `R CMD build canonDiscrim` e `R CMD check canonDiscrim_0.4.0.9004.tar.gz` no PowerShell. Salve os logs e o relatório de validação. O TAR.GZ entregue é um snapshot fonte, não a saída de R CMD build; não declarar aprovação antes desses testes.
