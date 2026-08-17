# Local Validation on Windows / PowerShell

This source snapshot was created in an environment without R. Run the following commands on a Windows machine with R and Rtools installed.

## 1. Open PowerShell and define the package path

```powershell
$Pkg = "D:\\temp\\canonDiscrim_0.1.0.9000"
Test-Path $Pkg
```

## 2. Install development tooling

```powershell
Rscript -e "install.packages(c('devtools','roxygen2','testthat','rcmdcheck','knitr','rmarkdown','pkgdown'))"
```

## 3. Install core and optional scientific backends

```powershell
Rscript -e "install.packages(c('ggplot2','MASS','candisc','heplots','car','MVN','biotools','MANOVA.RM','corpcor','rrcov','sda','sparsediscrim','sparseLDA','klaR','mclust','plotly','tourr','shiny','future','future.apply'))"
```

If one optional package is temporarily unavailable for your R version, keep it in `Suggests`, document the failure, and continue validating the independent modules.

## 4. Regenerate documentation and namespace

```powershell
Rscript -e "devtools::document('$Pkg')"
```

Review the generated `NAMESPACE` and all files in `man/`.

## 5. Run unit and integration tests

```powershell
Rscript -e "devtools::test('$Pkg')"
```

## 6. Render vignettes

```powershell
Rscript -e "devtools::build_vignettes('$Pkg')"
```

## 7. Numerical smoke test

```powershell
Rscript -e "devtools::load_all('$Pkg'); fit <- cda(Species~Sepal.Length+Sepal.Width+Petal.Length+Petal.Width,data=iris); print(fit); print(cda_confidence_groups(fit)); print(cda_test_dimensions(fit)); print(plot(fit,confidence='chi-square',show_groups=TRUE))"
```

## 8. Optional-backend checks

```powershell
Rscript -e "devtools::load_all('$Pkg'); fit <- cda(Species~Sepal.Length+Sepal.Width+Petal.Length+Petal.Width,data=iris); print(cda_validate(fit,'lda',v=5,seed=1)$summary); if(requireNamespace('candisc',quietly=TRUE)){m<-lm(cbind(Sepal.Length,Sepal.Width,Petal.Length,Petal.Width)~Species,data=iris); print(cda_term(m,'Species'))}"
```

## 9. Run frozen simulation and benchmark development scripts

Start with small/development runs and inspect the output before publication-scale replication.

```powershell
Rscript -e "devtools::load_all('$Pkg'); source(file.path('$Pkg','inst','validation','run_simulation_battery.R'))"
Rscript -e "devtools::load_all('$Pkg'); source(file.path('$Pkg','inst','validation','benchmark_core.R'))"
```

For parallel bootstrap execution, configure a `future` plan or set the development runner environment variable as documented in `PERFORMANCE.md`.

## 10. Build source tarball

```powershell
Set-Location (Split-Path $Pkg -Parent)
R CMD build $Pkg
```

## 11. CRAN-style check

```powershell
R CMD check --as-cran .\canonDiscrim_0.1.0.9000.tar.gz
```

## 12. Check the built tarball in a clean library if possible

```powershell
New-Item -ItemType Directory -Force .\r-lib-clean | Out-Null
$env:R_LIBS_USER = (Resolve-Path .\r-lib-clean)
Rscript -e "install.packages('remotes'); remotes::install_local('canonDiscrim_0.1.0.9000.tar.gz', dependencies=TRUE)"
Rscript -e "library(canonDiscrim); fit <- cda(Species~Sepal.Length+Sepal.Width+Petal.Length+Petal.Width,data=iris); stopifnot(inherits(fit,'cda_fit'))"
```

## 13. Offline validation option

See `OFFLINE_INSTALL.md` to construct a dependency bundle on an internet-connected computer before validating on an offline workstation.

## Release rule

Do not label the package CRAN-ready until the actual build/check output is reviewed and all ERRORs, WARNINGs, and scientifically relevant NOTEs are resolved or justified.
