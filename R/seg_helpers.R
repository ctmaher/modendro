################################################################################
# Segment dating check for xd_check(): optimal offset path per series x reference
# (dynamic programming on cumulative Pearson contributions)

# Help from Claude, 24 Nov 2026

# Pseudocode of a Viterbi function example from Wikipedia
# (https://en.wikipedia.org/wiki/Viterbi_algorithm)

# function Viterbi(states, init, trans, emit, obs) is
# input states: S hidden states
# input init: initial probabilities of each state
# input trans: S × S transition matrix
# input emit: S × M emission matrix
# input obs: sequence of T observations
#
# prob ← T × S matrix of zeroes
# prev ← empty T × S matrix
# for each state s in states do
# prob[0][s] = init[s] * emit[s][obs[0]]
#
# for t = 1 to T - 1 inclusive do // t = 0 has been dealt with already
# for each state s in states do
# for each state r in states do
# new_prob ← prob[t - 1][r] * trans[r][s] * emit[s][obs[t]]
# if new_prob > prob[t][s] then
# prob[t][s] ← new_prob
# prev[t][s] ← r
#
# path ← empty array of length T
# path[T - 1] ← the state s with maximum prob[T - 1][s]
# for t = T - 2 to 0 inclusive do
# path[t] ← prev[t + 1][path[t + 1]]
#
# return path
# end

# Optimal offset path (Viterbi). One offset per series year; maximizes the summed
# cor.contr minus penalty * |jump| at every change of offset.
# S: years x lags matrix of cor.contr (NA -> 0); lags: integer lag of each column.
# Takes the data from one series x one reference for all lags and returns a single path,
# potentially through multiple lags. Current formulation depends heavily on the penalty to keep
# paths realistic.
lag_path <- function(S, lags, penalty = 4) {
  # Create matrices of 0s
  n <- nrow(S)
  K <- ncol(S)
  V <- matrix(0, n, K)
  B <- matrix(0L, n, K)
  colnames(V) <- colnames(B) <- colnames(S)
  V[1, ] <- S[1, ] # 1st row in S is all 0s
  # Create penalty matrix based on seg.penalty * abs(lags) - cols are lags, rows are lags
  sw <- penalty * abs(outer(lags, lags, "-")) # rows = from, cols = to
  if (n > 1) { # if more than 1 row in the cor.contr lag matrix
    for (i in 2:n) { # Loop through the rows (years), starting with the second row
      # The previous row in V - rows are years
      cand <- V[i - 1, ] - sw # applies penalties in all directions of lags for year i-1
      # find max position in matrix
      B[i, ] <- max.col(t(cand), ties.method = "first")
      V[i, ] <- cand[cbind(B[i, ], seq_len(K))] + S[i, ]
    }
  }
  ## Identify the best path through the V matrix, following the max values of penalized cor.contr
  path <- integer(n) # empty integer vector with length = n years
  path[n] <- which.max(V[n, ]) # set last value as max penalized lag value for last year
  if (n > 1) { # if more than 1 row in the cor.contr lag matrix
    for (i in n:2) { # Loop backwards through years (back in time)
      path[i - 1] <- B[i, path[i]]
    }
  }
  lags[path] # translate indices into lag values
}

# Offset segments for ONE series vs ONE reference.
# lag.dfs: the per-series list of lagged data.tables built in xd_check
# (cols: year [= chron year], series, std.series, std.chron, cor.contr, lag).
seg_path <- function(lag.dfs, penalty = 4, min.seg = 20, p.thresh = 0.05) {
  if (!length(lag.dfs)) return(NULL)
  al <- data.table::rbindlist(lag.dfs, fill = TRUE)
  al[, lag := as.integer(lag)]
  if (!0L %in% al$lag) return(NULL)            # need as-dated for comparison
  al[, series.year := year - lag]

  # wide version of the correlation contribution series for each lag
  S <- data.table::dcast(al, series.year ~ lag, value.var = "cor.contr")
  yrs  <- S$series.year # Extract years
  lags <- as.integer(colnames(S)[-1]) # All lags, minus the year column
  S <- as.matrix(S[, -1]); S[is.na(S)] <- 0 # Convert to matrix, with no years & convert NAs to Os

  # Use the Viterbi algorithm
  path <- data.table::data.table(series.year = yrs,
                                 offset = lag_path(S, lags, penalty))
  segs <- path[, .(seg.start = min(series.year), seg.end = max(series.year), seg.len = .N),
               by = .(offset, grp = data.table::rleid(offset))] # run-length encoding
  segs <- segs[offset != 0L & seg.end - seg.start + 1 >= min.seg]
  if (!nrow(segs)) return(NULL)
  segs[, grp := NULL]
  # is the whole rest of the series off?
  segs[, whole.series := seg.start == min(yrs)]

  # Spearman over each segment: offset vs as dated
  l0 <- al[lag == 0L, .(series.year, chron0 = std.chron)]
  segs[, c("as.dated.corr", "as.dated.p", "offset.corr", "offset.p") := {
    k <- offset; a <- seg.start; b <- seg.end
    s <- l0[al[lag == k & data.table::between(series.year, lower = a, upper = b)], on = "series.year"]
    ct <- suppressWarnings(cor.test(s$std.series, s$std.chron, method = "spearman"))
    r0 <- tryCatch(suppressWarnings(cor.test(s$std.series, s$chron0, method = "spearman",
                                             use = "complete.obs")),
                   error = \(e) NA_real_)
    list(round(r0$estimate[[1]], 2), round(r0$p.value, 3),
         round(ct$estimate[[1]], 2), round(ct$p.value, 3))
  }, by = .(offset, seg.start)]

  segs[, series := al$series[1]]
  # Subset to just the segs that have a better (and significant) offse.corr than as.dated.corr
  segs[(offset.corr > as.dated.corr | is.na(as.dated.corr)) & offset.p < p.thresh]
}

# Agreement across references: a segment is supported by another reference if
# that reference flags the same offset over >= min.frac of the segment's years.
seg_agree <- function(seg.res, n.refs, min.frac = 0.5) {
  if (!nrow(seg.res)) return(seg.res)
  seg.res[, seg.id := .I]
  yrs <- seg.res[, .(series.year = seg.start:seg.end),
                 by = .(seg.id, series, ref, offset)]
  m <- yrs[yrs, on = .(series, offset, series.year),
           allow.cartesian = TRUE, nomatch = 0L] # i.* = focal segment
  cov <- m[, .(n.yrs = .N), by = .(seg.id = i.seg.id, other = ref)]
  cov[seg.res, on = "seg.id", len := i.seg.end - i.seg.start + 1]
  agree <- cov[n.yrs / len >= min.frac,
               .(n.agree = data.table::uniqueN(other),
                 agree.refs = paste(sort(unique(other)), collapse = ", ")),
               by = seg.id]
  seg.res[agree, on = "seg.id",
          `:=`(n.agree = i.n.agree, agree.refs = i.agree.refs)]
  seg.res[, ref.agree := paste(n.agree, n.refs, sep = "/")]
  data.table::setorder(seg.res, series, -offset.corr, -n.agree)
  seg.res[, .(series, ref, offset, seg.start, seg.end,
              as.dated.corr, as.dated.p, offset.corr, offset.p, ref.agree)]
}
