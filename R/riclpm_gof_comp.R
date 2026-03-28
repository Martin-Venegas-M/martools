#' @title Calcular deltas e índices de prueba para un par de modelos
#' @description Helper interno. Calcula las diferencias en índices de ajuste y
#'   el estadístico de diferencia chi-cuadrado escalado (Satorra-Bentler) para
#'   un par anidado-completo.
#' @param pair Vector de longitud 2: `c("modelo_anidado", "modelo_completo")`.
#' @param data Data frame con índices de ajuste (una fila por modelo).
#' @param measures Vector de nombres de columnas a comparar.
#' @return Vector numérico nombrado con deltas y estadísticos TRd.
#' @noRd
.compute_pair <- function(pair, data, measures) {
  nest <- pair[1]
  full <- pair[2]

  # Extraer una fila por modelo de la tabla de índices de ajuste
  row_nest <- data |> filter(m == nest)
  row_full <- data |> filter(m == full)

  # Calcular delta (anidado - completo) para cada índice de ajuste y
  # añadir sufijo "_D" a cada nombre (ej. CFI_D, RMSEA_D, LL_D, ...)
  deltas <- measures |>
    map_dbl(\(x) pull(row_nest, all_of(x)) - pull(row_full, all_of(x))) |>
    set_names(paste0(measures, "_D"))

  # Factor de corrección de escala de Satorra-Bentler (CD):
  # CD = (p_anidado * c_anidado - p_completo * c_completo) / delta_par
  # donde p = nº de parámetros libres y c = factor de corrección de la log-verosimilitud
  par_LLcorf_nest <- row_nest$par * row_nest$LLcorrectf
  par_LLcorf_full <- row_full$par * row_full$LLcorrectf
  cd <- (par_LLcorf_nest - par_LLcorf_full) / deltas[["par_D"]]

  # Estadístico de diferencia chi-cuadrado escalado (TRd, prueba de Satorra-Bentler):
  # TRd = -2 * delta_LL / CD
  trd <- (-2 * deltas[["LL_D"]]) / cd

  # Grados de libertad = diferencia en parámetros libres (completo - anidado)
  trd_df <- row_full$par - row_nest$par

  # Valor p de la distribución chi-cuadrado (cola superior)
  trd_pvalue <- pchisq(trd, df = trd_df, lower.tail = FALSE)

  # Combinar deltas y estadísticos en un único vector nombrado
  c(deltas, CD = cd, TRd = trd, TRd_df = trd_df, TRd_pvalue = trd_pvalue)
}


#' Compare goodness-of-fit indices across nested RI-CLPM models
#'
#' For each nested-vs-full model pair, computes differences in fit indices and
#' the Satorra-Bentler scaled chi-square difference test (TRd), which is
#' appropriate for models estimated with MLR.
#'
#' @param data A data frame with one row per model containing fit indices.
#'   Must include a column \code{m} with model names and columns for every
#'   measure listed in \code{measures}, plus \code{LLcorrectf} (log-likelihood
#'   correction factor used for the Satorra-Bentler CD computation).
#' @param pairs A list of length-2 character vectors, each specifying a
#'   \code{c("nested_model", "full_model")} comparison (model names must match
#'   values in \code{data$m}).
#' @param measures Character vector of fit index column names to compare.
#'   Defaults to \code{c("CFI", "TLI", "RMSEA", "SRMR", "AIC", "BIC", "aBIC",
#'   "par", "LL")}.
#'
#' @return A \code{data.frame} with one row per comparison. Columns include:
#'   \describe{
#'     \item{comp}{Label of the form \code{"nested vs. full"}.}
#'     \item{*_D}{Delta (nested minus full) for each fit index in
#'       \code{measures}.}
#'     \item{CD}{Satorra-Bentler scaling correction factor.}
#'     \item{TRd}{Scaled chi-square difference statistic.}
#'     \item{TRd_df}{Degrees of freedom (difference in free parameters).}
#'     \item{TRd_pvalue}{P-value from the chi-square distribution (upper tail).}
#'   }
#'
#' @importFrom dplyr filter pull bind_rows
#' @importFrom purrr map_dbl map_chr map set_names
#'
#' @examples
#' \dontrun{
#' pairs <- list(
#'   c("model_constrained", "model_free"),
#'   c("model_partial",     "model_free")
#' )
#' riclpm_gof_comp(fit_indices, pairs)
#' }
#'
#' @export

riclpm_gof_comp <- function(
  data,
  pairs,
  measures = c(
    "CFI",
    "TLI",
    "RMSEA",
    "SRMR",
    "AIC",
    "BIC",
    "aBIC",
    "par",
    "LL"
  )
) {
  # Aplicar .compute_pair a cada par, nombrar cada elemento "anidado vs. completo"
  # y apilar los resultados en un data frame ordenado
  pairs |>
    set_names(map_chr(pairs, \(p) paste(p[1], "vs.", p[2]))) |>
    map(\(p) .compute_pair(p, data, measures)) |>
    bind_rows(.id = "comp")
}
