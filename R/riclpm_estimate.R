#' Estimate a Random-Intercept Cross-Lagged Panel Model (RI-CLPM)
#'
#' Wrapper around \code{\link[lavaan]{sem}} that fits a RI-CLPM using the
#' ELSOC dataset with robust maximum likelihood estimation (MLR) and
#' full-information maximum likelihood (FIML) for missing data.
#'
#' @param text_object A lavaan model syntax string defining the RI-CLPM
#'   structure.
#' @param g Character string specifying a grouping variable in \code{elsoc}
#'   for multi-group estimation. Defaults to \code{NULL} (single-group model).
#'
#' @return A \code{lavaan} object containing the fitted model.
#'
#' @details
#' The function always uses the \code{elsoc} dataset and fixes the following
#' \code{lavaan} options:
#' \itemize{
#'   \item \code{estimator = "MLR"} — robust maximum likelihood.
#'   \item \code{missing = "FIML"} — full-information maximum likelihood for
#'     missing data.
#'   \item \code{meanstructure = TRUE} — mean structure is included.
#'   \item \code{int.ov.free = TRUE} — observed variable intercepts are freely
#'     estimated.
#' }
#'
#' @importFrom lavaan sem
#'
#' @examples
#' \dontrun{
#' model <- "
#'   # Random intercepts
#'   RI_x =~ 1*x1 + 1*x2 + 1*x3
#'   RI_y =~ 1*y1 + 1*y2 + 1*y3
#'   # Within-person components
#'   wx1 =~ 1*x1; wx2 =~ 1*x2; wx3 =~ 1*x3
#'   wy1 =~ 1*y1; wy2 =~ 1*y2; wy3 =~ 1*y3
#'   # Cross-lagged and autoregressive paths
#'   wx2 ~ wx1 + wy1
#'   wy2 ~ wx1 + wy1
#' "
#' fit <- riclpm_estimate(model)
#' fit_mg <- riclpm_estimate(model, g = "gender")
#' }
#'
#' @export

riclpm_estimate <- function(text_object, g = NULL) {
  sem(
    text_object,
    data = elsoc,
    estimator = "MLR",
    missing = "FIML",
    meanstructure = T,
    int.ov.free = T,
    group = g
  )
}
