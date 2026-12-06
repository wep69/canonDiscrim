# Validação local no Windows 11 | 06D–06F

1. Compare o SHA-256 (`Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.5.0.9006_06DEF_source.tar.gz`) com SHA256_DELIVERY.txt. Extraia com `tar -xzf canonDiscrim_0.5.0.9006_06DEF_source.tar.gz`. R >= 4.2, Rtools correspondente e dependências de DESCRIPTION. Instale ggplot2, testthat, plotly e htmlwidgets para os testes e exportação HTML. candisc/heplots apenas para comparação clássica opcional.
2. Na pasta do pacote: `Rscript tools/run_local_01C.R` e `Rscript tools/run_local_01C.R --contracts`. Preserve os logs. O primeiro comando analisa o código com parse, instala em biblioteca nova e executa todos os testes; o segundo verifica R01 na API nativa.
3. Em uma sessão nova, na pasta de extração, use `pkgload::load_all("canonDiscrim")` (instale pkgload se necessário) ou instale o pacote em biblioteca isolada. Execute:

```r
f <- cda(y=iris[,1:4],group=iris$Species,method="classical")
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
a <- cda_he_geometry(r,geometry="observed")
b <- cda_he_geometry(r,geometry="fitted")
print(a$shape); print(b$shape)
stopifnot(isTRUE(all.equal(unname(b$shape$E),diag(2),tolerance=1e-8)))
print(cda_plot_he(a)); print(cda_plot_he(b))
ggplot2::ggsave("HE_2D.png",cda_plot_he(b),width=8,height=5,dpi=300)
print(cda_plot_he(cda_he_geometry(r,whiten=TRUE)))
print(cda_plot_he3d(cda_he_geometry(f,1:3,space="response")))
# Genuinely three canonical dimensions (synthetic data included in delivery).
d <- read.csv("synthetic_data.csv") # copy from delivery ZIP to working directory
s <- cda(y=d[,2:5],group=factor(d$group),method="classical")
h <- cda_plot_he3d(cda_he_geometry(s,1:3))
z <- cda_bootstrap(s,R=499,seed=2026)
u <- cda_centroid_regions(cda_bootstrap_centroids(z,1:3))
t <- cda_plot_triplot(cda_score_geometry(s,1:3,regions=u))
print(plotly::plotly_build(h)); print(plotly::plotly_build(t))
htmlwidgets::saveWidget(h,"HE_3D.html",selfcontained=FALSE)
htmlwidgets::saveWidget(t,"triplot_3D.html",selfcontained=FALSE)
m <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Length)~Species+Petal.Width,data=iris)
term <- cda_term(m,"Petal.Width",reference=FALSE)
print(cda_plot_he(cda_he_geometry(term,space="response")))
```

4. Inspecione visualmente a relação de aspecto, rótulos, sinais, linhas sem conexão entre anéis, degeneração de H e comportamento de singularidade. Confira ausência de uma terceira dimensão canônica artificial em Iris; compare a hipótese ajustada com o H do termo, não com H do modelo completo. Confira os avisos das regiões e que uma região de outro ajuste é recusada. A equivalência de estimandos não exige igualdade de sinais de autovetores. Teste o legado `cda_heplot(f)` com candisc e heplots, mantendo a escala de evidência separada. A comparação com a versão nativa deve considerar raio e centro.
5. Referência independente: `python tools/reference_06DEF.py reference_06DEF` (numpy, scipy, scikit-learn, matplotlib). Não confundir resultados Python com execução R. `R CMD build canonDiscrim` e `R CMD check canonDiscrim_0.5.0.9006.tar.gz`. Se os comandos forem executados na pasta pai, ajustar o caminho para os scripts e dados. Guarde `sessionInfo()` e logs. Este TAR.GZ é snapshot e não foi construído pelo R.
