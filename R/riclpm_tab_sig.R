#' Extract significant regressions from a lavaan model
#'
#' Filters significant regression parameters (p < 0.05) from a lavaan fitted
#' model and appends model fit indices (CFI and RMSEA).
#'
#' @param fit A \code{lavaan} fitted model object.
#' @param x Name of the independent variable (predictor) as a character string.
#'   Stored in the \code{varx} column.
#' @param y Name of the dependent variable (outcome) as a character string.
#'   Stored in the \code{vary} column.
#' @param fit.measures Character vector of fit indices to extract via
#'   \code{\link[lavaan]{fitMeasures}}. Defaults to \code{c("cfi", "rmsea")}.
#' @param rsquare Logical. Whether to compute R-squared for observed variables.
#'   Passed to \code{\link[lavaan]{parameterEstimates}}. Defaults to
#'   \code{FALSE}.
#'
#' @return A \code{data.frame} of significant regression paths (p < 0.05),
#'   sorted in ascending order by p-value, with the following columns:
#'   \describe{
#'     \item{vary}{Dependent variable name (argument \code{y}).}
#'     \item{varx}{Independent variable name (argument \code{x}).}
#'     \item{lhs}{Left-hand side variable of the parameter.}
#'     \item{op}{Parameter operator (\code{"~"}).}
#'     \item{rhs}{Right-hand side variable of the parameter.}
#'     \item{est}{Unstandardized estimate.}
#'     \item{se}{Standard error.}
#'     \item{z}{Z statistic.}
#'     \item{pvalue}{P-value.}
#'     \item{std.all}{Standardized estimate.}
#'     \item{CFI}{Comparative Fit Index of the model.}
#'     \item{RMSEA}{Root Mean Square Error of Approximation of the model.}
#'   }
#'
#' @importFrom lavaan parameterEstimates fitMeasures
#' @importFrom dplyr filter select arrange mutate relocate
#'
#' @examples
#' \dontrun{
#' library(lavaan)
#' model <- "y ~ x1 + x2"
#' fit <- sem(model, data = mydata)
#' riclpm_tab_sig(fit, x = "x1", y = "y")
#' }
#'
#' @export

riclpm_tab_sig <- function(fit, x, y, fit.measures = c("cfi", "rmsea"), rsquare = FALSE) {
  parameters <- parameterEstimates(fit, standardized = TRUE, rsquare = rsquare) |>
    filter(op == "~", pvalue < 0.05) |>
    select(lhs, op, rhs, est, se, z, pvalue, std.all) |>
    arrange(pvalue)

  fitmeasures <- fitMeasures(fit, fit.measures = fit.measures)

  parameters <- parameters |>
    mutate(
      CFI = fitmeasures[["cfi"]],
      RMSEA = fitmeasures[["rmsea"]],
      varx := x,
      vary := y
    ) |>
    relocate(vary, varx, everything())

  return(parameters)
}
