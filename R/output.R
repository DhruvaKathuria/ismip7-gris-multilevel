#' Write GMSL projections in the FACTS layout
#'
#' Writes `sea_level_change` (float64, mm, relative to `baseyear`) with dimensions
#' `sample`, `year`, `budget_term` (`"icesheets"`) and `source_region` (`"gis"`), plus the
#' global attributes FACTS expects.
#'
#' @param file Output NetCDF path.
#' @param slc nsamps x nyears matrix of sea-level change (mm).
#' @param years Integer projection years.
#' @param scenario,baseyear Recorded as global attributes.
#' @param pipeline_id Optional FACTS pipeline ID, recorded in the `history` attribute.
#' @param calibration Emulator version (`"uncalibrated"` or `"calibrated"`), recorded as the
#'   `calibration` global attribute and in `history`.
#' @export
write_gmsl_projections <- function(file, slc, years, scenario, baseyear, pipeline_id = "",
                                   calibration = "uncalibrated") {
  check_calibration(calibration)
  stopifnot(is.matrix(slc), ncol(slc) == length(years))
  str_coord <- function(name, value) {
    d <- ncdf4::ncdim_def(name, "", 1L, create_dimvar = FALSE)
    nch <- ncdf4::ncdim_def(paste0("nchar_", name), "", seq_len(nchar(value)), create_dimvar = FALSE)
    list(dim = d, var = ncdf4::ncvar_def(name, "", list(nch, d), prec = "char"), value = value)
  }
  bt <- str_coord("budget_term", "icesheets")
  sr <- str_coord("source_region", "gis")
  d_s <- ncdf4::ncdim_def("sample", "", seq_len(nrow(slc)) - 1L)
  d_y <- ncdf4::ncdim_def("year", "", as.integer(years))
  # ncdf4 lists dimensions fastest-varying first: on disk this is (sample, year, budget_term, source_region)
  v <- ncdf4::ncvar_def("sea_level_change", "mm", list(sr$dim, bt$dim, d_y, d_s), prec = "double")
  if (file.exists(file)) file.remove(file)
  nc <- ncdf4::nc_create(file, list(v, bt$var, sr$var), force_v4 = TRUE)
  on.exit(ncdf4::nc_close(nc))
  ncdf4::ncvar_put(nc, v, array(t(slc), c(1L, 1L, length(years), nrow(slc))))
  for (s in list(bt, sr)) {
    ncdf4::ncvar_put(nc, s$var, s$value)
    ncdf4::ncatt_put(nc, s$var$name, "_Encoding", "utf-8")
  }
  ncdf4::ncatt_put(nc, "sea_level_change", "long_name",
                   paste("Global mean sea-level change from the Greenland ice sheet relative to", baseyear))
  ver <- as.character(utils::packageVersion("ismip7grismultilevel"))
  glob <- list(
    Conventions = "CF-1.11",
    title = "Global mean sea-level contribution from the Greenland ice sheet (ISMIP7 multilevel GSAT emulator)",
    source = paste("FACTS2 ismip7-gris-multilevel", ver),
    history = paste0(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), ": created by ismip7-gris-multilevel ", ver,
                     " (", calibration, " emulator)",
                     if (nzchar(pipeline_id)) paste0(" (pipeline ", pipeline_id, ")") else ""),
    scenario = scenario,
    baseyear = as.integer(baseyear),
    calibration = calibration
  )
  for (k in names(glob)) ncdf4::ncatt_put(nc, 0, k, glob[[k]])
  invisible(file)
}
