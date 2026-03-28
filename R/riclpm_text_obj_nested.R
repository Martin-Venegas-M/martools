#' Build lavaan model syntax for a nested RI-CLPM
#'
#' Generates the lavaan model syntax strings required to fit a series of nested
#' Random-Intercept Cross-Lagged Panel Models (RI-CLPM). The function covers
#' the between- and within-person components as well as eight cross-lagged
#' specifications (models `a1`–`d2`) that differ in which cross-lagged paths
#' are included and whether autoregressive/cross-lagged parameters are
#' constrained to equality across waves.
#'
#' @details
#' The nested model hierarchy is:
#' \describe{
#'   \item{`a1` / `a2`}{Autoregressive-only models (no cross-lagged paths).
#'     `a1` estimates free autoregressions; `a2` constrains them to equality
#'     across waves (`a`, `d`).}
#'   \item{`b1` / `b2`}{`x → y` cross-lagged path only. `b2` adds equality
#'     constraints (`a`, `b`, `d`).}
#'   \item{`c1` / `c2`}{`y → x` cross-lagged path only. `c2` adds equality
#'     constraints (`a`, `c`, `d`).}
#'   \item{`d1` / `d2`}{Full cross-lagged model (both directions). `d2` adds
#'     equality constraints (`a`, `b`, `c`, `d`).}
#' }
#'
#' Wave labels are zero-padded to two digits (e.g., wave 1 → `"01"`), so
#' observed variable names must follow the pattern `<var>_w01`, `<var>_w02`,
#' etc.
#'
#' Within-person factors are named `dep<wave>` (for `vary`) and
#' `indep<wave>` (for `varx`). Random intercepts are named `RI_y` and `RI_x`.
#'
#' @note This function only supports basic RI-CLPM specifications without
#'   time-varying covariates or control variables.
#'
#' @param varx Character. Name of the predictor (independent) variable stem
#'   (e.g., `"x"`). Observed indicators must be named `<varx>_w01`,
#'   `<varx>_w02`, etc.
#' @param vary Character. Name of the outcome (dependent) variable stem
#'   (e.g., `"y"`). Observed indicators must follow the same naming convention.
#' @param waves Integer vector of wave numbers in chronological order
#'   (e.g., `1:4`).
#'
#' @return A named list of character strings, each containing a block of
#'   lavaan model syntax:
#'   \describe{
#'     \item{`bwcomp`}{Between- and within-person measurement structure,
#'       including fixed factor loadings and zero measurement-error variances.}
#'     \item{`varcov`}{Variance–covariance constraints: initial-wave
#'       (co)variances, residual (co)variances, random-intercept
#'       (co)variances, and zero correlations between random intercepts and
#'       first-wave within-person components.}
#'     \item{`a1`, `a2`}{Autoregressive-only regression syntax (free /
#'       constrained).}
#'     \item{`b1`, `b2`}{`x → y` cross-lagged syntax (free / constrained).}
#'     \item{`c1`, `c2`}{`y → x` cross-lagged syntax (free / constrained).}
#'     \item{`d1`, `d2`}{Full cross-lagged syntax (free / constrained).}
#'   }
#'   Each element can be passed directly to [lavaan::lavaan()] or combined
#'   with other blocks using `paste()`.
#'
#' @seealso [riclpm_estimate()] which uses this function internally to fit all
#'   nested models in a single call.
#'
#' @keywords internal
riclpm_text_obj_nested <- function(varx, vary, waves) {
  wave_labels <- sprintf("%02d", waves)
  wmf <- waves[-1] # waves minus first
  wml <- waves[-length(waves)] # waves minus last

  bwcomp <- paste(
    # Between components
    paste0("RI_y =~ ", paste0("1*", vary, "_w", wave_labels, collapse = " + ")),
    paste0("RI_x =~ ", paste0("1*", varx, "_w", wave_labels, collapse = " + ")),
    # Within components
    paste0("dep", waves, " =~ 1*", vary, "_w", wave_labels, collapse = "\n"),
    paste0("indep", waves, " =~ 1*", varx, "_w", wave_labels, collapse = "\n"),
    # Construct the measurement error variances to zeros
    paste0(
      vary,
      "_w",
      wave_labels,
      " ~~ 0*",
      vary,
      "_w",
      wave_labels,
      collapse = "\n"
    ),
    paste0(
      varx,
      "_w",
      wave_labels,
      " ~~ 0*",
      varx,
      "_w",
      wave_labels,
      collapse = "\n"
    ),
    sep = "\n"
  )

  varcov <- paste(
    # Estimate the covariance between the components within t=1
    paste0("dep", waves[1], " ~~ indep", waves[1]),
    # Estimate the covariances between the residuals of the within component.
    paste0("dep", wmf, " ~~ indep", wmf, collapse = "\n"),
    # Estimate the residual variances of the within component
    paste0("dep", wmf, " ~~ dep", wmf, collapse = "\n"),
    paste0("indep", wmf, " ~~ indep", wmf, collapse = "\n"),
    # Estimate the variance and covariance between RIs.
    "RI_x ~~ RI_x\nRI_y ~~ RI_y\nRI_x ~~ RI_y",
    # Set the correlation between the RI and components within t=1 to zero
    paste0(
      "RI_x ~~ 0*dep",
      waves[1],
      "\nRI_x ~~ 0*indep",
      waves[1],
      "\nRI_y ~~ 0*dep",
      waves[1],
      "\nRI_y ~~ 0*indep",
      waves[1]
    ),
    sep = "\n"
  )

  # Regression models

  a1 <- paste(
    paste0("dep", wmf, " ~ dep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ indep", wml, collapse = "\n"),
    sep = "\n"
  )

  a2 <- paste(
    paste0("dep", wmf, " ~ a*dep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ d*indep", wml, collapse = "\n"),
    sep = "\n"
  )

  b1 <- paste(
    paste0("dep", wmf, " ~ dep", wml, " + indep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ indep", wml, collapse = "\n"),
    sep = "\n"
  )

  b2 <- paste(
    paste0("dep", wmf, " ~ a*dep", wml, " + b*indep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ d*indep", wml, collapse = "\n"),
    sep = "\n"
  )

  c1 <- paste(
    paste0("dep", wmf, " ~ dep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ dep", wml, " + indep", wml, collapse = "\n"),
    sep = "\n"
  )

  c2 <- paste(
    paste0("dep", wmf, " ~ a*dep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ c*dep", wml, " + d*indep", wml, collapse = "\n"),
    sep = "\n"
  )

  d1 <- paste(
    paste0("dep", wmf, " ~ dep", wml, " + indep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ dep", wml, " + indep", wml, collapse = "\n"),
    sep = "\n"
  )

  d2 <- paste(
    paste0("dep", wmf, " ~ a*dep", wml, " + b*indep", wml, collapse = "\n"),
    paste0("indep", wmf, " ~ c*dep", wml, " + d*indep", wml, collapse = "\n"),
    sep = "\n"
  )

  return(list(
    bwcomp = bwcomp,
    varcov = varcov,
    a1 = a1,
    a2 = a2,
    b1 = b1,
    b2 = b2,
    c1 = c1,
    c2 = c2,
    d1 = d1,
    d2 = d2
  ))
}
