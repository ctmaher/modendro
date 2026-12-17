#' Download from the International Tree Ring Data Bank (ITRDB)
#'
#' @description
#' This function harnesses the US National Oceanic & Atmospheric Administration's (NOAA) National
#' Center for Environmental Information (NCEI) API interface to download existing tree ring datasets
#' from the International Tree Ring Data Bank (ITRDB) based on input from \code{\link{ITRDB_search}}.
#'
#' Finding nearby tree ring datasets of the same (or similar) species as your study is an
#' important step in the cross-dating process for your samples.
#'
#' This function does the search, but the downloads have to be done manually. A URL (& doi) are
#' included in the output data.frame.
#'
#' @param x The output from \code{\link{ITRDB_search}}, or data with a `files` column specifying
#' URLs to download from the ITRDB.
#' @param dest A character vector of length = 1 specifying the destination directory for downloaded
#' files. Default is a "ITRDB" directory within your working directory.
#' @param type A character vector of length 1-3 specifying the type of data to download. Options are
#' `c("rwl", "crn", "stats")`.
#' @param format A character vector of length = 1 specifying the file format to download. Options are
#' `c("tucson", "noaa")`. Default is `"tucson"`.
#' @param max.files A numeric vector of length = 1 specifying the cap on number of files to download.
#' @param overwrite A logical vector that controls whether overwrite pre-existing files that match
#' names of current downloads. Default is FALSE.
#'
#'
#' @details
#' The basic idea for this function derives from: https://www.ncei.noaa.gov/access/paleo-search/api
#'
#' @return Downloaded files in your specified directory.
#'
#' @seealso \code{\link{rwl_longer}}, \code{\link{xd_check}}
#'
#' @importFrom jsonlite fromJSON
#'
#' @export
#'
#' @examples
#'
#' ## Must run ITRDB_search first
#' # Find some spruce collections in northern Alaska
#' ak.picea <- ITRDB_search(species = c("PCGL"), # Picea glauca
#' lon.range = c(-165, -140),
#' lat.range = c(64.5, 70),
#' limit = 10)
#'
#' ITRDB_download(ak.picea, dest = "ITRDB/rwls", type = "rwl") # Actual rwls
#' ITRDB_download(ak.picea, dest = "ITRDB/stats", type = "stats") # Correlation stats
#'
#' ## You can read in the whole bunch of rwls at once like this:
#' rwl.files <- list.files(path = "ITRDB/rwls", pattern = ".rwl", full.names = FALSE)
#' rwl.list <- lapply(paste("ITRDB/rwls", rwl.files, sep = "/"), FUN = \(x) {
#' dplR::read.rwl(x)
#' })
#' # Pass on the collection names, without the ".rwl" appendix
#' names(rwl.list) <- sub("\\.rwl$", "", rwl.files)
#'
#' ## Each rwl in the list can be assessed/cleaned by xd_check()
#' # Note that most ITRDB collections should be excellent already. Never hurts to check though.
#'
#' clean.rwls <- lapply(rwl.list, FUN = \(x) {
#' xd_out <- xd_check(x) # By default, just the leave-one-out method (no external references)
#' xd_out[["Subset RW list"]][["Highest"]] # Just the highest confidence series within each collection
#' })
#'
#' ## A subset of the most applicable collections can then be used as references in xd_check()
#' my.data <- clean.rwls[[2]] # pretend that one of the rwls is our own data
#' my.data.check <- xd_check(my.data, ref = clean.rwls[c(1, 3:5)])
#' # Actually does find a potential error in ak058 (segment flag)

ITRDB_download <- function(x,
                           dest = "ITRDB",
                           type = "rwl",
                           format = c("tucson", "noaa"),
                           max.files = 50,
                           overwrite = FALSE#,
                           #read = FALSE # read-in option - I like keeping this separate for now
) {
  # Claude wrote a lot of this code after being fed ITRDB_search. CTM edited.

  stopifnot("x must be ITRDB_search() output (needs a 'files' column)" =
              is.data.frame(x) && "files" %in% names(x))

  stopifnot("dest must be a character vector (the name of the file directory for downloads)" =
              is.character(dest) &&
              length(dest) == 1)

  stopifnot("type must be a character vector and must be 1-3 of c('rwl','crn','stats')" =
              is.character(type) &&
              any(type %in% c('rwl','crn','stats')))

  stopifnot("format must be a character vector and must be 1-2 of c('tucson', 'noaa')" =
              is.character(format) &&
              any(format %in% c('tucson', 'noaa')))

  stopifnot("max.files must be a numeric integer vector of length 1" =
              is.numeric(max.files) &&
              length(max.files) == 1 &&
              as.integer(max.files) == max.files
  )

  stopifnot("overwrite must be a logical vector of length 1" =
              is.logical(overwrite) &&
              length(overwrite) == 1
  )


  type <- match.arg(type, c("rwl", "crn", "stats"), several.ok = TRUE)
  format <- match.arg(format)

  pattern <- list(tucson = c(rwl = "\\.rwl$", crn = "\\.crn$"),
                  noaa = c(rwl = "-rwl-noaa\\.txt$", crn = "-crn-noaa\\.txt$"))[[format]]
  pattern <- c(pattern, stats = "/correlation-stats/")
  rx <- paste(pattern[type], collapse = "|")

  ## manifest of matching files
  mani <- do.call(rbind, Map(\(code, urls) {
    urls <- urls[grepl(rx, urls)]
    if (length(urls)) data.frame(studyCode = code, url = urls)
  }, x$studyCode, x$files))

  stopifnot("No files match type/format" = !is.null(mani))

  ## guard against runaway downloads
  if (nrow(mani) > max.files) {
    msg <- sprintf("%d files match (max.files = %d).", nrow(mani), max.files)
    go <- interactive() &&
      utils::menu(c("Yes", "No"), title = paste(msg, "Download all?")) == 1
    if (!go) {
      stop(msg, " Subset x or raise max.files.", call. = FALSE)
    }
  }

  dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  mani$destfile <- file.path(dest, basename(mani$url))
  mani$status   <- "exists"

  for (i in seq_len(nrow(mani))) {
    if (file.exists(mani$destfile[i]) && !overwrite) next
    mani$status[i] <- tryCatch({
      utils::download.file(mani$url[i], mani$destfile[i],
                           mode = "wb", quiet = TRUE)
      "ok"
    }, error = \(e) conditionMessage(e),
    warning = \(w) conditionMessage(w))
    Sys.sleep(0.2)  # be polite to NCEI by pausing in between downloads
  }

  # if (!read) return(mani)
  #
  # ## optional: read Tucson files with dplR
  # stopifnot("read = TRUE requires dplR" =
  #             requireNamespace("dplR", quietly = TRUE))
  # ok  <- mani$status %in% c("ok", "exists") &
  #   grepl("\\.(rwl|crn)$", mani$destfile)
  # out <- lapply(mani$destfile[ok], \(f) tryCatch(
  #   if (grepl("\\.rwl$", f)) dplR::read.rwl(f) else dplR::read.crn(f),
  #   error = \(e) NULL))
  # names(out) <- basename(mani$destfile[ok])
  # attr(out, "manifest") <- mani
  # out
} ## End of function
