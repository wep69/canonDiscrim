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
#'#' caps <- cda_capabilities()
#'#' print(caps)
#'#'
#'#' # Available classification methods
#'#' caps$classification
#'#'
#'#' # Number of supported backends
#'#' nrow(caps)
cda_capabilities <- function() {
  data.frame(
    method = c("classical", "ridge", "shrinkage_geometry", "resistant_geometry",
               "sparse_geometry", "lda", "qda", "rda", "sda_shrinkage",
               "sparse_classifier", "highdim_rda", "mixture"),
    engine = c("native (+ optional candisc reference)", "native", "corpcor/native", "MASS::cov.rob",
               "sparseLDA::sda", "MASS::lda", "MASS::qda", "klaR::rda",
               "sda::sda", "sparseLDA::sda", "sparsediscrim::rda_high_dim", "mclust::MclustDA"),
    high_dimensional = c(FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
    sparse = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
    heterogeneous_covariance = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE),
    canonical_coordinates = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
    predictive = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
    classical_root_inference = c(TRUE, FALSE, FALSE, FALSE, FALSE, NA, NA, NA, NA, NA, NA, NA),
    validation_tier = c("validated-core", "validated-core", "adapter", "sensitivity",
                        "adapter", "adapter", "adapter", "adapter", "adapter", "adapter", "adapter", "adapter"),
    inference_route = c("Bartlett/permutation; optional MANOVA.RM sensitivity", "resampling",
                        "resampling", "resampling sensitivity", "method-specific resampling",
                        "out-of-sample validation", "out-of-sample validation", "out-of-sample validation",
                        "out-of-sample validation", "out-of-sample validation", "out-of-sample validation",
                        "model-based/out-of-sample validation"),
    stringsAsFactors = FALSE
  )
}
