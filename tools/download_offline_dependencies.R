# Build an offline CRAN dependency bundle for canonDiscrim.
# Usage:
#   Rscript tools/download_offline_dependencies.R offline_bundle TRUE
args <- commandArgs(trailingOnly = TRUE)
dest <- if (length(args) >= 1L) args[[1L]] else "offline_bundle"
include_suggests <- if (length(args) >= 2L) identical(toupper(args[[2L]]), "TRUE") else TRUE

dir.create(dest, recursive = TRUE, showWarnings = FALSE)
pkgdir <- file.path(dest, "packages")
dir.create(pkgdir, recursive = TRUE, showWarnings = FALSE)

repos <- getOption("repos")
if (is.null(repos) || identical(unname(repos["CRAN"]), "@CRAN@")) {
  repos <- c(CRAN = "https://cloud.r-project.org")
}
ap <- available.packages(repos = repos)

dcf <- read.dcf("DESCRIPTION")
fields <- c("Depends", "Imports", "LinkingTo")
if (include_suggests) fields <- c(fields, "Suggests")
parse_field <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character())
  z <- trimws(unlist(strsplit(x, ",")))
  z <- sub("\\s*\\(.*$", "", z)
  z[nzchar(z)]
}
direct <- unique(unlist(lapply(fields, function(z) parse_field(dcf[1L, z]))))
direct <- setdiff(direct, c("R", rownames(installed.packages(priority = c("base", "recommended")))))

recursive <- tools::package_dependencies(direct, db = ap,
                                         which = c("Depends", "Imports", "LinkingTo"),
                                         recursive = TRUE)
resolved <- sort(unique(c(direct, unlist(recursive, use.names = FALSE))))
resolved <- intersect(resolved, rownames(ap))

if (!length(resolved)) stop("No downloadable CRAN dependencies were resolved.")

kind <- if (.Platform$OS.type == "windows") "win.binary" else "source"
dl <- download.packages(resolved, destdir = pkgdir, available = ap,
                        repos = repos, type = kind)

manifest <- data.frame(
  package = resolved,
  version = ap[resolved, "Version"],
  repository = ap[resolved, "Repository"],
  direct_dependency = resolved %in% direct,
  requested_suggests = include_suggests,
  stringsAsFactors = FALSE
)
utils::write.csv(manifest, file.path(dest, "manifest.csv"), row.names = FALSE)
writeLines(paste(names(repos), repos, sep = "="), file.path(dest, "repositories.txt"))

installer <- c(
  'bundle <- normalizePath(dirname(sys.frame(1)$ofile %||% "offline_bundle"), mustWork = FALSE)',
  '# If sourced interactively, use the current working directory/offline_bundle instead.',
  'if (!dir.exists(file.path(bundle, "packages"))) bundle <- normalizePath("offline_bundle", mustWork = TRUE)',
  'files <- list.files(file.path(bundle, "packages"), full.names = TRUE)',
  'if (!length(files)) stop("No package archives found in offline bundle.")',
  'install.packages(files, repos = NULL, type = if (.Platform$OS.type == "windows") "win.binary" else "source")'
)
# Avoid a helper operator in the generated standalone installer.
installer[1] <- 'bundle <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error=function(e) normalizePath("offline_bundle", mustWork=TRUE))'
writeLines(installer, file.path(dest, "install_offline.R"))
cat("Offline bundle created at:", normalizePath(dest), "\n")
cat("Resolved packages:", length(resolved), "\n")
