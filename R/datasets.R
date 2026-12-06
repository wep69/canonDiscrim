#' Load a bundled canonDiscrim example dataset
#'
#' @description
#' Loads one of the small frozen CSV datasets bundled under `inst/extdata`. All
#' bundled development datasets are simulated and their generation scripts are
#' stored in `data-raw/generate_datasets.R`.
#'
#' @param name One of `"balanced"`, `"heterocov"`, `"outliers"`, `"highdim"`, or `"agro"`.
#' @return A data frame.
#' @export
#' @examples
#' # Case cda_example_data-01: Frozen balanced simulated groups
#' head(cda_example_data("balanced"))
#'
#' # Case cda_example_data-02: Heterogeneous covariance scenario
#' head(cda_example_data("heterocov"))
#'
#' # Case cda_example_data-03: Simulated agronomic responses
#' head(cda_example_data("agro"))
cda_example_data <- function(name=c("balanced","heterocov","outliers","highdim","agro")) {
  name <- match.arg(name)
  file <- paste0("cda_",name,".csv")
  path <- system.file("extdata",file,package="canonDiscrim")
  if (!nzchar(path)) {
    # Development fallback when the package has been load_all()'d from source.
    path <- file.path("inst","extdata",file)
  }
  if (!file.exists(path)) stop("Bundled example dataset was not found: ",file,call.=FALSE)
  utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
}
