# Validação local Windows 11 | 06G, 06H, 07A

1. Em PowerShell confira `Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.6.0.9001_06GH07A_source.tar.gz` com SHA256_DELIVERY.txt. Extraia o TAR.GZ com `tar -xzf canonDiscrim_0.6.0.9001_06GH07A_source.tar.gz`.
2. Instale R >= 4.2, Rtools correspondente e as dependências de DESCRIPTION. Para estas etapas, instale `ggplot2`, `testthat`, `plotly`, `htmlwidgets`, `rmarkdown`; instale Pandoc (ou RStudio com Pandoc disponível). Em R, verifique `rmarkdown::pandoc_available()` e `capabilities()`.
3. Na pasta canonDiscrim extraída, execute `Rscript tools/run_local_01C.R` para parse, instalação isolada e toda a suíte. Execute também `Rscript tools/run_local_01C.R --contracts`. Guarde os logs; uma falha deve ser investigada antes de avançar para release. Não suponha que a aprovação estática garante execução.
4. Instale o snapshot numa biblioteca local e rode em sessão nova; exemplo de teste manual (diretório de saída novo):

```r
library(canonDiscrim)
stopifnot(as.character(packageVersion("canonDiscrim")) == "0.6.0.9001")
f <- cda(y=iris[,1:4],group=iris$Species)
a <- cda_importance(f,"drc")
print(cda_graphics_catalog(a))
w <- cda_plot_interactive_importance(a,columns=1:2)
print(plotly::plotly_build(w)); print(w)
w2 <- cda_plot_interactive_importance(a,columns=1,variables="Petal.Length")
print(w2)
p <- cda_plot_importance(a,columns=1)
out <- tempfile("graphics-"); dir.create(out)
for (ext in c("pdf","svg","png","tiff")) {
  if(ext=="svg" && !capabilities("cairo")) next
  if(ext %in% c("png","tiff") && !capabilities(ext)) next
  print(cda_export_figure(p,file.path(out,paste0("DRC.",ext)),width=7,height=5,dpi=300))
}
print(cda_export_figure(w,file.path(out,"DRC.html")))
# Data supplied separately in the delivery; set an absolute path.
d <- read.csv("synthetic_RCBD.csv")
a <- cda_agri_design(d,c("yield_sim","height_sim","biomass_sim"),c("A","B"),"DBC",block="block",unit="unit")
print(a$cell_counts); print(a$audit); print(a$terms)
for(j in a$terms$term_id) {
  x <- cda_agri_term(a,j,type="III")
  print(x$canonical$eigenvalues)
  print(cda_importance(x,"drc"))
}
stopifnot(a$audit$residual_df==35)
```

5. Compare os autovalores positivos com `agri_design_reference.csv` (a referência contém também raízes numericamente nulas). O arquivo foi gerado por Python e o ensaio é simulado. Inspecione o dropdown, tooltips, escala de cada estimando, preservação de ranks após filtros e marcadores de valores indefinidos. Abra o HTML sem rede para conferir recursos; verifique PDF/SVG, fontes, dimensões reais de PNG/TIFF e ausência de cortes. Teste recusa de sobrescrita, de unidades repetidas, dados ausentes e blocos incompletos. Os intervalos são exibidos apenas nos tooltips.
6. Opcional: `python tools/reference_06GH07A.py --output reference_local` com numpy, scipy e scikit-learn. Isso não executa o R. Na pasta pai, `R CMD build canonDiscrim` e `R CMD check canonDiscrim_0.6.0.9001.tar.gz`. Registre sessionInfo e logs. Nenhuma validação inferencial de cobertura ou delineamentos complexos é reivindicada.
