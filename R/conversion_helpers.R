### Tree-ring data format conversion helpers

## Internal helper function to ID rwl-format data
is_rwl_like <- function(x) {
  if (inherits(x, "rwl")) {
    return(TRUE) # one could give any data.frame "rwl" class, but why would you do this?
  }
  if (is.matrix(x)) { # matrices don't have row names
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x) || .row_names_info(x) <= 0) {
    return(FALSE)  # data.tables always fail here because they don't have row names
  }
  !anyNA(suppressWarnings(as.numeric(rownames(x)))) && # all numeric rownames
    all(vapply(x, is.numeric, logical(1))) # all numeric values in columns
} ## End of function


## Internal helper to check long-format data
.check_long_dt <- function(dt, series.name, dat.name, new.val.internal.na = NULL) {
  . <- year <- dat <- NULL

  stopifnot(
    "'year' cannot contain NAs" = !anyNA(dt$year),
    "'year' must be whole numbers" = is.numeric(dt$year) && all(dt$year %% 1 == 0),
    "series.name column cannot contain NAs" = !anyNA(dt[[series.name]]),
    "dat.name column must be numeric" = is.numeric(dt[[dat.name]])
  )
  dt[, year := as.integer(year)]

  # Duplicates must be caught before the join, or it multiplies rows
  dups <- unique(dt[duplicated(dt, by = c(series.name, "year"))][[series.name]])
  if (length(dups) > 0) {
    stop("These series have duplicated years: ", paste(dups, collapse = ", "), call. = FALSE)
  }

  # Span of each series: first to last non-NA value
  full <- dt[!is.na(dat), .(year = seq(min(year), max(year))), by = series.name,
             env = list(dat = dat.name)]

  all_na <- setdiff(unique(dt[[series.name]]), full[[series.name]])
  if (length(all_na) > 0) {
    stop("These series have no values (all NAs): ", paste(all_na, collapse = ", "), call. = FALSE)
  }

  # Trim + fill gaps in one join
  dt <- dt[full, on = c(series.name, "year")]
  data.table::setorderv(dt, c(series.name, "year"))

  # Every remaining NA is internal (missing rows and NA values alike)
  miss <- dt[is.na(dat), env = list(dat = dat.name)]
  if (nrow(miss) > 0) {
    msum <- miss[, .(years = paste(year, collapse = ",")), by = series.name]
    warning("Some series have internal NAs:\n",
            paste0(msum[[series.name]], ": ", msum$years, collapse = "\n"),
            if (!is.null(new.val.internal.na))
              paste0("\nThese will be replaced with ", new.val.internal.na),
            call. = FALSE)
    if (!is.null(new.val.internal.na)) {
      dt[is.na(dat), dat := new.val.internal.na, env = list(dat = dat.name)]
    }
  }
  dt
}

## Internal helper function to detect format and to convert to long format data.tables
# Leverages rwl_longer() and longer_rwl()
rwl_dt_conv <- function(data,
                        series.name = "series",
                        dat.name = "rw",
                        new.val.internal.na = NULL) {

  stopifnot(
    "series.name must be a character vector of length 1" =
      is.character(series.name) && length(series.name) == 1,
    "dat.name must be a character vector of length 1" =
      is.character(dat.name) && length(dat.name) == 1,
    "series.name and dat.name must differ from each other and from 'year'" =
      !anyDuplicated(c(series.name, dat.name, "year"))
  )

  if (is_rwl_like(data)) { # if data is an rwl
    return(rwl_longer(data, series.name = series.name, dat.name = dat.name,
                      new.val.internal.na = new.val.internal.na, trim = TRUE))
  }

  stopifnot("data must be an rwl, matrix, data.frame, or data.table" =
              is.data.frame(data)
  )

  # Have to copy data if a data.table, otherwise convert to data.table
  data <- if (data.table::is.data.table(data)) {
    data.table::copy(data)
  } else {
    data.table::as.data.table(data)
  }

  if (!"year" %in% names(data) &&
      "Year" %in% names(data)) {
    data.table::setnames(data, "Year", "year")
  }

  # Handle the read_pos convention of rw.mm
  if (dat.name == "rw" &&
      !"rw" %in% names(data) &&
      "rw.mm" %in% names(data)) {
    data.table::setnames(data, "rw.mm", "rw")
  }

  # Check that crucial 3 columns are present
  miss <- setdiff(c(series.name, "year", dat.name), names(data))
  if (length(miss) > 0) {
    stop("data is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  }

  # Do validation on the data, checking for:
  # NAs, duplicate years, gap filling, internal-NA warning
  .check_long_dt(data, series.name = series.name, dat.name = dat.name,
                 new.val.internal.na = new.val.internal.na)

} ## End of function


# Wrapper function for rwl_dt_conv to call out where errors occur in a list. E.g., for when
# we use rwl_dt_conv in lapply, as in xd_check
with_context <- function(expr, label) {
  withCallingHandlers(
    expr,
    error = \(e) stop(label, ": ", conditionMessage(e), call. = FALSE),
    warning = \(w) {
      warning(label, ": ", conditionMessage(w), call. = FALSE)
      invokeRestart("muffleWarning")
    }
  )
} ## End of function

# E.g.:
# ref <- lapply(seq_along(ref), \(i) {
#   with_context(as_long_rw(ref[[i]]), sprintf("ref element %d", i))
# })
