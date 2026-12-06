#' Capability registry for canonical and discriminant methods
#'
#' @description
#' Returns the package's explicit capability registry. The registry distinguishes
#' classical canonical geometry from predictive-only or alternative discriminant
#' spaces so that methods are not silently treated as mathematically identical.
#'
#' @return A data frame.
#' @export
#' @examples
#' # Case cda_capabilities-01: Inspect the registry
#' cda_capabilities()
#'
#' # Case cda_capabilities-02: Find declared high-dimensional backends
#' subset(cda_capabilities(),high_dimensional)
#'
#' # Case cda_capabilities-03: Find covariance-heterogeneous backends
#' subset(cda_capabilities(),heterogeneous_covariance)
cda_capabilities <- function() {
  data.frame(
    method = c("classical", "ridge", "shrinkage_geometry", "resistant_geometry",
               "sparse_geometry", "lda", "qda", "rda", "sda_shrinkage",
               "sparse_classifier", "highdim_rda", "mixture"),
    engine = c("native (+ optional candisc reference)", "native", "native diagonal shrinkage", "MASS::cov.rob",
               "sparseLDA::sda", "MASS::lda", "MASS::qda", "klaR::rda",
               "sda::sda", "sparseLDA::sda", "sparsediscrim::rda_high_dim", "mclust::MclustDA"),
    high_dimensional = c(FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
    sparse = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
    heterogeneous_covariance = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE),
    canonical_coordinates = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
    predictive = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
    classical_root_inference = c(TRUE, FALSE, FALSE, FALSE, FALSE, NA, NA, NA, NA, NA, NA, NA),
    validation_tier = c("validated-core", "R-runtime-pending", "R-runtime-pending", "sensitivity",
                        "adapter", "adapter", "adapter", "adapter", "adapter", "adapter", "adapter", "adapter"),
    inference_route = c("Bartlett/permutation; optional MANOVA.RM sensitivity", "pending phase 05 calibration",
                        "pending phase 05 calibration", "resampling sensitivity", "method-specific resampling",
                        "out-of-sample validation", "out-of-sample validation", "out-of-sample validation",
                        "out-of-sample validation", "out-of-sample validation", "out-of-sample validation",
                        "model-based/out-of-sample validation"),
    stringsAsFactors = FALSE
  )
}
