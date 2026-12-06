# Validação local Windows 11 | 06A–06C

1. Confira o SHA-256 com `Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.5.0.9003_06ABC_source.tar.gz`. Extraia em pasta limpa com `tar -xzf canonDiscrim_0.5.0.9003_06ABC_source.tar.gz`. Use R >= 4.2, Rtools compatível, ggplot2 atualizado e biblioteca de teste isolada. Instale dependências descritas em DESCRIPTION.
2. Execute `testthat::test_local("canonDiscrim", filter="06abc-scientific-graphics")`, depois `testthat::test_local("canonDiscrim")`. Registre os resultados e `sessionInfo()`. Renderize os exemplos dos cinco arquivos Rd e confronte os dados do gráfico com a tabela original.
3. Fluxo reprodutível para renderização local (executar a partir da pasta que contém o código-fonte extraído):

```r
pkgload::load_all("canonDiscrim")
fit <- cda(y=iris[,1:4], group=iris$Species)
x <- cda_importance(fit, c("drc","loss","shapley"))
d <- cda_graphics_catalog(x)
print(d)
ids <- with(d, which((method_id %in% c("parallel_drc","total_drc") &
                      metric_id=="total" & dimension==1) |
                     method_id %in% c("pillai_loss","shapley")))
ids <- ids[!is.na(ids)]
p1 <- cda_plot_importance(x, columns=ids)
p2 <- cda_plot_importance(x, "rank_heatmap", columns=ids)
b <- cda_bootstrap(fit, R=499, seed=2026)
a <- cda_bootstrap_importance(b, c("drc","loss","shapley"))
print(cda_graphics_catalog(a))
p3 <- cda_plot_bootstrap_importance(a, columns=ids)
p4 <- cda_plot_bootstrap_importance(a, "distribution", columns=ids)
r <- cda_rank_stability(a, top_k=2)
p5 <- cda_plot_rank_stability(r, columns=ids)
p6 <- cda_matrix_plot(fit, annotate=TRUE)
plots <- list(points=p1,ranks=p2,forest=p3,distribution=p4,top2=p5,HE_T=p6)
for (nm in names(plots)) {
  ggplot2::ggsave(paste0(nm,".png"), plots[[nm]],width=12,height=8,dpi=300)
  ggplot2::ggsave(paste0(nm,".pdf"), plots[[nm]],width=12,height=8)
  print(ggplot2::ggplot_build(plots[[nm]]))
}
write.csv(p3$data,"forest_data.csv",row.names=FALSE)
write.csv(p6$data,"matrix_data.csv",row.names=FALSE)
```

4. Repita com ridge, shrinkage, uma dimensão retida, termo MANOVA/MANCOVA e variáveis constantes onde admitidas. Confira as etiquetas, sinais, limites de cor comuns, casos NA, títulos dos painéis e ausência de truncamento de rótulos. Para estimandos diferentes compare ranks, não valores brutos em escala comum. Verifique figura com apenas 30 draws (ICs devem ficar indisponíveis sob defaults), além de dados com falhas simuladas. Conferir que a escala de cor de H, E e T é única; em termos compare H_model+E com T, não H selecionada+E. Confira fontes e contraste na exportação para PNG e PDF. A exportação padronizada do pacote será fase 06H.
5. Referencial independente: `python tools/reference_06ABC.py reference_06ABC` (NumPy, SciPy, scikit-learn, Matplotlib). Compare estimativas pontuais, identidades e convenções; diferenças entre planos de reamostragem são esperadas. As figuras entregues são referências Python, não execução R.
6. `R CMD build canonDiscrim`; `R CMD check canonDiscrim_0.5.0.9003.tar.gz`. Preserve logs e arquivos. O TAR.GZ fornecido é snapshot de código, não artefato gerado por R CMD build.
