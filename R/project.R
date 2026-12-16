#' Project Greenland's global-mean sea-level contribution from GSAT samples
#'
#' Sample i uses climate sample i (recycled if `nsamps` exceeds the climate samples), one
#' emulated ISMIP7 run (ice-sheet model x GCM) and one random posterior draw of the emulator
#' coefficients. Runs are assigned stratified: each of the runs appears equally often (+/- 1)
#' in shuffled order, so ice-sheet models and GCMs get equal weight. The annual rate is cumulated and expressed relative to `baseyear`
#' (rate in year y = change from y-1 to y, as in the training data).
#'
#' @param climate Output of [read_climate()].
#' @param emu Emulator from [load_emulator()].
#' @param nsamps Number of samples.
#' @param seed Random seed for the run and draw selection.
#' @param baseyear Year the projections are zero.
#' @param pyears Output years.
#' @return A list with `slc` (nsamps x length(pyears) matrix, mm), `years`, `unit` and `draw`.
#' @export
project_gris <- function(climate, emu, nsamps, seed, baseyear, pyears) {
  y0 <- min(baseyear, pyears)
  need <- seq.int(y0 + 1L, max(pyears))
  miss <- setdiff(need, climate$years)
  if (length(miss)) {
    stop(sprintf("Climate data are missing years needed for baseyear %d and projection years %d-%d (e.g. %s)",
                 baseyear, min(pyears), max(pyears), paste(utils::head(miss, 5), collapse = ", ")),
         call. = FALSE)
  }
  T <- climate$gsat[, match(need, climate$years), drop = FALSE]
  nclim <- nrow(T)
  if (nsamps > nclim) {
    warning(sprintf("nsamps (%d) > climate samples (%d); climate samples are recycled", nsamps, nclim),
            call. = FALSE)
  }
  T <- T[(seq_len(nsamps) - 1L) %% nclim + 1L, , drop = FALSE]
  if (anyNA(T)) {
    warning("Missing GSAT values filled with the previous year's value", call. = FALSE)
    for (s in seq_len(nrow(T))) {
      ok <- !is.na(T[s, ])
      if (!any(ok)) stop("A climate sample has no finite GSAT values", call. = FALSE)
      T[s, ] <- T[s, ok][pmax(cumsum(ok), 1L)]
      T[s, seq_len(which(ok)[1])] <- T[s, which(ok)[1]]
    }
  }

  set.seed(seed)
  unit <- stratified_units(length(emu$units), nsamps)
  draw <- sample.int(nrow(emu$theta), nsamps, replace = TRUE)

  w <- interp_weights(emu$gsat, as.vector(T))
  i <- matrix(w$i, nrow(T)); wt <- matrix(w$w, nrow(T))
  cum <- matrix(0, nsamps, length(need) + 1L)
  for (s in seq_len(nsamps)) {
    cur <- emulator_curve(emu, unit[s], draw[s])
    cum[s, -1L] <- cumsum((1 - wt[s, ]) * cur[i[s, ]] + wt[s, ] * cur[i[s, ] + 1L])
  }
  yrs <- c(y0, need)
  slc <- cum[, match(pyears, yrs), drop = FALSE] - cum[, match(baseyear, yrs)]
  list(slc = slc, years = as.integer(pyears), unit = unit, draw = draw)
}

# Equal-count run assignment: every run appears floor(n/nu) or floor(n/nu)+1 times, in random order.
stratified_units <- function(nu, n) {
  sample(c(rep(seq_len(nu), n %/% nu), sample.int(nu, n %% nu)))
}
