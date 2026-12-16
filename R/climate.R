#' Read GSAT samples from a FACTS climate-step file
#'
#' Accepts the pooled `climate.nc` written by FACTS climate modules (variable
#' `<scenario>/surface_temperature`, dims `years` x `samples`) or a `gsat.nc`-style file with
#' `surface_temperature` at the root (dims `samples`, `years` and optionally a length-1
#' `locations`).
#'
#' GSAT is re-centred on the `refyear_start`-`refyear_end` mean of each sample, matching the
#' emulator training data (anomaly relative to 1850-1900). If the file does not cover that
#' period the values are used as provided, with a warning.
#'
#' @param path Path to the climate NetCDF file.
#' @param scenario Scenario group to read from a pooled climate file.
#' @param refyear_start,refyear_end Reference period for the GSAT anomaly.
#' @return A list with `years` (integer) and `gsat` (samples x years matrix, K).
#' @export
read_climate <- function(path, scenario, refyear_start = 1850L, refyear_end = 1900L) {
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc))
  cand <- c(paste0(scenario, "/surface_temperature"), "surface_temperature")
  vname <- cand[cand %in% names(nc$var)][1]
  if (is.na(vname)) {
    stop(sprintf("No '%s' or 'surface_temperature' variable in %s", cand[1], path), call. = FALSE)
  }
  v <- nc$var[[vname]]
  x <- ncdf4::ncvar_get(nc, v, collapse_degen = FALSE)
  dn <- sub(".*/", "", vapply(v$dim, function(d) d$name, ""))
  yi <- which(dn %in% c("years", "year"))
  si <- which(dn %in% c("samples", "sample"))
  if (length(yi) != 1 || length(si) != 1) {
    stop(sprintf("Expected 'years' and 'samples' dimensions, found: %s", paste(dn, collapse = ", ")),
         call. = FALSE)
  }
  other <- setdiff(seq_along(dn), c(si, yi))
  if (any(dim(x)[other] != 1)) stop("Only length-1 extra dimensions (e.g. locations) are supported",
                                    call. = FALSE)
  x <- aperm(x, c(si, yi, other))
  dim(x) <- dim(x)[1:2]
  years <- as.integer(round(v$dim[[yi]]$vals))

  ref <- years >= refyear_start & years <= refyear_end
  if (any(ref)) {
    x <- x - rowMeans(x[, ref, drop = FALSE], na.rm = TRUE)
  } else {
    warning(sprintf("Climate file has no years in %d-%d; GSAT used without re-centring",
                    refyear_start, refyear_end), call. = FALSE)
  }
  list(years = years, gsat = x)
}
