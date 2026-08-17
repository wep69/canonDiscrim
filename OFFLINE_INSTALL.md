# Offline Installation and Dependency Bundle

`canonDiscrim` is implemented in pure R. The core runtime requires only R plus
`ggplot2`; modern backends and interactive tools are optional `Suggests`.

## 1. On an internet-connected Windows computer

Open PowerShell in the package source directory and run:

```powershell
Rscript .\tools\download_offline_dependencies.R .\offline_bundle TRUE
```

The second argument controls whether optional `Suggests` are included. Use `FALSE`
for the minimal core bundle.

The script creates:

```text
offline_bundle/
  packages/
  manifest.csv
  repositories.txt
  install_offline.R
```

Copy the entire `offline_bundle` directory and the `canonDiscrim` source snapshot to
the offline computer.

## 2. On the offline computer

Install dependency archives from the bundle:

```powershell
Rscript .\offline_bundle\install_offline.R
```

Then generate documentation, test, build, and install `canonDiscrim` locally:

```powershell
Rscript -e "devtools::document('.')"
Rscript -e "devtools::test('.')"
R CMD build .
R CMD INSTALL canonDiscrim_0.1.0.9000.tar.gz
```

Use the actual filename created by `R CMD build`.

## Binary versus source packages on Windows

Prefer CRAN Windows binaries for dependencies when the R version and repository
provide them. Rtools is needed when a dependency must be compiled from source.
`canonDiscrim` itself currently contains no C, C++, Fortran, or Rust code.

Some optional backends can introduce compiled dependencies. The bundle manifest
records each resolved package and version so an offline installation can be audited.

## Reproducibility note

Create the dependency bundle with the same major/minor R version that will be used
offline. Recreate the bundle before a release because CRAN dependency versions can
change.
