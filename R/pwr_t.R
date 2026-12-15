#' Find optimal power and apply Cook & Peters (1997) transformation on tree ring series
#' Ambidextrous version that accepts rwl or long-format and returns a long-format
#'
#' @description
#' Function to apply power transformation to a collection of tree ring series.
#'
#' @details
#' This function uses the estimated optimal power of transformation and a simple set of selection
#' criteria to transform a heteroscastic (variance changes with mean) tree ring series into a ±
#' homoscedastic one. The selection criteria are as follows: If the estimated power is ≤ 0.1, then
#' log10 transform. If greater than 1, don't transform the series. The set of estimated optimal
#' powers that is actually used (applied as: ring width ^ opt pwr) lies between 0.1 < opt pwr ≤ 1.
#'
#' See \code{\link{find_opt_pwr}}, \code{\link{cp_detrend}}, and Cook and Peters (1997) for more
#' details.
#'
#' Some cleaning of the rwl data is performed before transformation: because log(0) is undefined,
#' 0 ring width values are replaced with the minimum value possible given the resolution of the
#' data, which for tree ring data is typically 0.01 or 0.001 mm.
#'
#'
#' @param data The collection of raw tree-ring series you wish to disturbance-detrend. Can be
#' rwl-format (e.g., read in by \code{\link[dplR]{read.rwl}}) or long-format (`data.frame` or
#' `data.table`). If long-format, you need at least these 3 columns: `"series"`, `"year"`, & `"rw"`.
#'
#' @return A data.table containing the original ring-widths, the estimated optimal power of
#' transformation, the transformation action taken, and the transformed ring-widths.
#'
#' @references
#' Cook, E. R., and Peters, K. (1997) Calculating unbiased tree-ring indices for the study of
#' climatic and environmental change.
#' \emph{The Holocene}, \strong{7}(3), 361-370.
#'
#' @seealso \code{\link{find_opt_pwr}}, \code{\link{cp_detrend}}
#'
#' @import data.table
#'
#' @export
#'
#' @examples
#' library(dplR)
#' data("ca533")
#' pwr_t(rwl = ca533)

pwr_t <- function(data = NULL) {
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

  # Replace ≤0 values in both rwls with the minimum possible non-zero value given the resolution of
  # the data
  # & make sure they match
  min.value <- data.table::fifelse(max(nchar(sub(".", "", data$rw, fixed=TRUE))) <= 3,
                                   0.01, 0.001)

  # Replace any 0s with the specified min.value
  data[rw == 0, rw := min.value]

  # Get the estimated optimal power. Cook & Peters 1997
  optimal.pwr.t <- find_opt_pwr(data = data)

  # if power is very small, then just log10 transform
  # If greater than 1, power transform with power = 1, same as the untransformed series
  # Pwr transform w/ optimal power. Cook & Peters 1997

  data.merge <- data[optimal.pwr.t, on = "series"]

  # Do the transformations
  data.merge[, pt.rw := data.table::fifelse(opt.pwr <= 0.1, log10(rw), # log transform
                                            data.table::fifelse(opt.pwr > 1, rw, # No transformation
                                                                rw^opt.pwr)), # Power transform
             by = "series"]

  # Record what was done
  data.merge[, action := data.table::fifelse(opt.pwr <= 0.1, "log10 transformed",
                                             data.table::fifelse(opt.pwr > 1, "No transformation",
                                                                 "Power transformed")),
             by = "series"]
  data.merge
} ## End of function
