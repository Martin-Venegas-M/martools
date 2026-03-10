#' Create lavaan syntax for a Random Intercept Cross-Lagged Panel Model (RI-CLPM)
#'
#' Generates a character string containing the model syntax required to estimate
#' a Random Intercept Cross-Lagged Panel Model (RI-CLPM) in \code{lavaan}. The
#' function automatically constructs the between-person random intercept factors,
#' within-person latent variables, autoregressive and cross-lagged paths across
#' waves, and residual covariances.
#'
#' Optionally, time-invariant predictors can be added to the within-person
#' equations, and regression coefficients can be constrained to be equal across
#' waves.
#'
#' @param var_x Character string. Base name of the first longitudinal variable.
#'   Observed variables are assumed to follow the pattern
#'   \code{var_x_w01}, \code{var_x_w02}, etc.
#' @param var_y Character string. Base name of the second longitudinal variable.
#'   Observed variables are assumed to follow the pattern
#'   \code{var_y_w01}, \code{var_y_w02}, etc.
#' @param waves Numeric vector indicating the measurement waves included in the
#'   model (e.g., \code{1:4}). Waves are automatically formatted with leading
#'   zeros (e.g., \code{01}, \code{02}).
#' @param inv_preds Optional character vector of time-invariant predictors to be
#'   included as predictors of the within-person latent variables at each wave.
#'   Default is \code{NULL}.
#' @param constrain Logical. If \code{TRUE}, autoregressive and cross-lagged
#'   coefficients are constrained to be equal across waves using parameter
#'   labels. If \code{FALSE} (default), coefficients are freely estimated.
#'
#' @details
#' The generated syntax includes:
#'
#' \itemize{
#'   \item Random intercept factors for each variable (\code{RI_x}, \code{RI_y}).
#'   \item Within-person latent variables (\code{cx_t}, \code{cy_t}) for each wave.
#'   \item Measurement error variances of observed variables constrained to zero.
#'   \item Autoregressive and cross-lagged regressions between consecutive waves.
#'   \item Optional time-invariant predictors added to the within-person equations.
#'   \item Residual covariances between within-person factors at each wave.
#'   \item Covariances between random intercepts and orthogonality constraints
#'   with the first-wave within-person factors.
#' }
#'
#' The resulting character string can be passed directly to
#' \code{\link[lavaan]{lavaan}} or \code{\link[lavaan]{sem}}.
#'
#' @return A single character string containing the full lavaan model syntax.
#'
#' @examples
#' model_syntax <- text_riclpm_v2(
#'   var_x = "stress",
#'   var_y = "sleep",
#'   waves = 1:4
#' )
#'
#' cat(model_syntax)
#'
#' # With time-invariant predictors and constrained parameters
#' model_syntax <- text_riclpm_v2(
#'   var_x = "stress",
#'   var_y = "sleep",
#'   waves = 1:4,
#'   inv_preds = c("sex", "age"),
#'   constrain = TRUE
#' )
#'
#' @export

#(UPGRADE) Function for creating text object for lavaan ------------------------------------
#* DOCUMENTATION: This is my last function to the date. It doesn't follows the nested strategy, but it allows time invariant controls
#* and the posibility for time constrains.

text_riclpm_v2 <- function(var_x, var_y, waves, inv_preds = NULL, constrain = FALSE) {
  # Transform waves to character and format "01"
  waves_chr <- sprintf("%02d", waves)

  # Create vector with variable names
  vx <- paste0(var_x, "_w", waves_chr) # ? Here paste0() create the string by every element of the vector "waves_chr"
  vy <- paste0(var_y, "_w", waves_chr)

  # Create string with between effects
  ri_x <- paste("RI_x =~", paste0("1*", vx, collapse = " + ")) # ? paste0() pastes "*1" to every element in the vector "waves_chr, separating by " + "...
  ri_y <- paste("RI_y =~", paste0("1*", vy, collapse = " + ")) # ? then, it pastes the corresponding RI at the beginning with paste()

  # Create vector with within effects
  cx <- paste0("cx", waves, " =~ 1*", vx)
  cy <- paste0("cy", waves, " =~ 1*", vy)

  # Constrain measurement error variances to zero
  vx0 <- paste0(vx, " ~~ 0*", vx)
  vy0 <- paste0(vy, " ~~ 0*", vy)

  # Relaciones autoregresivas
  waves_lag <- waves[-1] # ? Remove firts wave
  waves_ant <- waves[-length(waves)] # ? Return wave - 1 of the "waves_lag" vector

  # Create regression
  if (constrain) { # ? If constrianing is requiered...
    coef_cx <- paste0(
      "cx", waves_lag, " ~ ",
      letters[1], "*cx", waves_ant, " + ",
      letters[2], "*cy", waves_ant
    )
    coef_cy <- paste0(
      "cy", waves_lag, " ~ ",
      letters[6], "*cx", waves_ant, " + ",
      letters[7], "*cy", waves_ant
    )

    if (!is.null(inv_preds)) {
      for (i in seq_along(inv_preds)) {
        coef_cx <- paste0(coef_cx, " + ", letters[2 + i], "*", inv_preds[i])
        coef_cy <- paste0(coef_cy, " + ", letters[7 + i], "*", inv_preds[i])
      }
    }
  } else { # ? At every other case...
    coef_cx <- paste0(
      "cx", waves_lag, " ~ ",
      "cx", waves_ant, " + ",
      "cy", waves_ant
    )
    coef_cy <- paste0(
      "cy", waves_lag, " ~ ",
      "cx", waves_ant, " + ",
      "cy", waves_ant
    )

    if (!is.null(inv_preds)) {
      inv_line <- paste(inv_preds, collapse = " + ")
      coef_cx <- paste0(coef_cx, " + ", inv_line)
      coef_cy <- paste0(coef_cy, " + ", inv_line)
    }
  }

  # Covariances between residuals
  covs <- paste0("cx", waves, " ~~ cy", waves)

  # Covariances bewteen RI y RI
  first_wave <- waves[1]

  ri_covs <- c(
    "RI_x ~~ RI_x",
    "RI_y ~~ RI_y",
    "RI_x ~~ RI_y",
    paste0("RI_x ~~ 0*cx", first_wave),
    paste0("RI_x ~~ 0*cy", first_wave),
    paste0("RI_y ~~ 0*cx", first_wave),
    paste0("RI_y ~~ 0*cy", first_wave)
  )

  # Resultado
  model_lines <- c(
    ri_x, ri_y,
    cx, cy,
    vx0, vy0,
    coef_cx, coef_cy,
    covs,
    ri_covs
  )

  return(paste(model_lines, collapse = "\n"))
}
