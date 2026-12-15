#' Find the optimal power for transforming a tree ring series to approximate homoscedasticity
#'
#' @description
#' Use a spread versus level method to estimate the optimal power of transformation for a tree
#' ring series
#'
#'
#' @details
#' This function estimates the optimal power of transformation via the local spread versus level
#' relationship of each series, where local spread is defined as the absolute value of the first
#' differences, S, (|rwt - rwt-1|) and the local level is the arithmetic mean of each pair of
#' adjacent values, M, (rwt + rwt-1)/2.
#' The spread versus level relationship is then modeled in a simple linear regression as
#' log10(S) ~ log10(M). The optimal power of transformation is then estimated as p = |1-slope| of
#' this regression model.
#' See \code{\link{cp_detrend}} and Cook & Peters (1997) for more details.
#'
#' Note that this is a very simple function that only implements the spread vs. level estimation
#' of an optimal power for making tree ring series ± homoscedastic. Operationally in the `modendro`
#'  package, the final determination of how to transform series is performed in the
#'  \code{\link{pwr_t_rwl}} function, per Cook & Peters (1997).
#'
#' @param data The collection of raw tree-ring series you wish to disturbance-detrend. Can be
#' rwl-format (e.g., read in by \code{\link[dplR]{read.rwl}}) or long-format (`data.frame` or
#' `data.table`). If long-format, you need at least these 3 columns: `"series"`, `"year"`, & `"rw"`.
#'
#' @return A data.table with the series IDs (colnames) and the estimated optimal power
#' of transformation for each series.
#'
#' @references
#' Cook, E. R., and Peters, K. (1997) Calculating unbiased tree-ring indices for the study of
#' climatic and environmental change.
#' \emph{The Holocene}, \strong{7}(3), 361-370.
#'
#'
#' @seealso \code{\link{pwr_t_rwl}}, \code{\link{cp_detrend}}
#'
#' @export
#'
#' @examples
#' library(dplR)
#' data("ca533")
#' find_opt_pwr(rwl = ca533)
#'
#' # Universal power transformation for all series in the rwl - a sensible choice because
#' # these are all Pinus longaeva series from the same site in the White Mountains, California
#' find_opt_pwr(rwl = ca533, universal = TRUE)


find_opt_pwr <- function(data = NULL) {
  # data.table line
  . <- j_variable <- NULL

  #### Error catching
  # The function cannot do anything if data is NULL
  stopifnot(
    "You must provide tree-ring data to the data argument" =
      !is.null(data)
  )

  #### data format detection and conversion ####
  # Also does some quality checking. Leverages rwl_longer() and longer_rwl()
  data <- rwl_dt_conv(data = data,
                      series.name = "series",
                      dat.name = "rw",
                      new.val.internal.na = 0)


  # Calculate absolute value of 1st differences and cumsum for 2-year means
  data[, `:=`(diffs = abs(c(NA_real_, diff(rw, lag = 1, differences = 1))),
              cs = cumsum(rw)),
       by = "series"]

  # Calculate 2-year means
  data[, lmean := c(NA, cs[2], cs[3:length(cs)] - cs[1:(length(cs) - 2)]) / 2,
       by = "series"]

  # Any zero values in diffs or means should be avoided
  data <- data[!(diffs < 0.001 | lmean < 0.001),]

  data.table::setorder(data, series, year)


  # Get the individual slopes for each series & then
  # determine optimal power of transformation for each series by subtracting slope from 1
  data[, .(opt.pwr = abs(1 - lm(log10(diffs) ~ log10(lmean),
                                na.action = "na.exclude")$coefficients[2][[1]])),
       by = "series"]

} ## End of function
