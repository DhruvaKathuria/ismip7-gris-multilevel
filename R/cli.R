cli_options <- list(
  list(name = "pipeline-id", default = "", help = "Identifier of the FACTS pipeline/experiment run (recorded in the output history)"),
  list(name = "scenario", default = "ssp585", help = "Emissions scenario; selects the group in a pooled climate file"),
  list(name = "climate-data-file", default = NULL, help = "NetCDF4 climate-step file with surface_temperature (climate.nc or gsat.nc)"),
  list(name = "output-gslr-file", default = NULL, help = "Path to write the global sea-level projections (NetCDF4)"),
  list(name = "nsamps", default = "2000", type = "int", help = "Number of samples"),
  list(name = "seed", default = "1234", type = "int", help = "Seed for the random number generator"),
  list(name = "pyear-start", default = "2020", type = "int", help = "First projection year"),
  list(name = "pyear-end", default = "2300", type = "int", help = "Last projection year"),
  list(name = "pyear-step", default = "10", type = "int", help = "Step in years between projection years"),
  list(name = "baseyear", default = "2005", type = "int", help = "Year to which projections are referenced (zero)"),
  list(name = "refyear-start", default = "1850", type = "int", help = "Start of the GSAT reference period"),
  list(name = "refyear-end", default = "1900", type = "int", help = "End of the GSAT reference period"),
  list(name = "calibration", default = "uncalibrated", help = "Emulator version: 'uncalibrated' or 'calibrated' (not available yet)"),
  list(name = "emulator-dir", default = "", help = "Directory with emulator_*.csv files; overrides the bundled --calibration emulator")
)

cli_usage <- function() {
  lines <- vapply(cli_options, function(o) {
    req <- if (is.null(o$default)) "  [required]" else if (nzchar(o$default)) sprintf("  [default: %s]", o$default) else ""
    sprintf("  --%-22s %s%s", paste0(o$name, if (identical(o$type, "int")) " INTEGER" else " TEXT"), o$help, req)
  }, "")
  paste(c("Usage: ismip7-gris-multilevel [OPTIONS]", "",
          "  Greenland ice-sheet global mean sea-level projections from GSAT, using a multilevel",
          "  spline emulator of the ISMIP7 SSP5-8.5 runs (22 ice-sheet models x 2 GCMs).", "",
          "Options:", lines, sprintf("  --%-22s %s", "help", "Show this message and exit.")), collapse = "\n")
}

parse_cli <- function(args) {
  vals <- list()
  k <- 1L
  while (k <= length(args)) {
    a <- args[k]
    if (!startsWith(a, "--")) stop(sprintf("Unexpected argument '%s'\n\n%s", a, cli_usage()), call. = FALSE)
    key <- sub("^--", "", sub("=.*$", "", a))
    if (grepl("=", a)) {
      val <- sub("^[^=]*=", "", a)
    } else {
      if (k == length(args)) stop(sprintf("Option --%s needs a value", key), call. = FALSE)
      k <- k + 1L
      val <- args[k]
    }
    if (!key %in% vapply(cli_options, `[[`, "", "name")) {
      stop(sprintf("Unknown option --%s\n\n%s", key, cli_usage()), call. = FALSE)
    }
    vals[[key]] <- val
    k <- k + 1L
  }
  out <- list()
  for (o in cli_options) {
    v <- if (!is.null(vals[[o$name]])) vals[[o$name]] else o$default
    if (is.null(v)) stop(sprintf("Missing required option --%s\n\n%s", o$name, cli_usage()), call. = FALSE)
    if (identical(o$type, "int")) {
      v <- suppressWarnings(as.integer(v))
      if (is.na(v)) stop(sprintf("Option --%s must be an integer", o$name), call. = FALSE)
    }
    out[[gsub("-", "_", o$name)]] <- v
  }
  out
}

#' Command-line entry point
#'
#' Reads GSAT samples from a FACTS climate file, projects Greenland's global mean sea-level
#' contribution and writes it in the FACTS GMSL layout. Run with `--help` for the options.
#'
#' @param args Character vector of command-line arguments.
#' @export
main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (any(args %in% c("--help", "-h"))) {
    cat(cli_usage(), "\n")
    return(invisible(NULL))
  }
  o <- parse_cli(args)
  if (o$pyear_end < o$pyear_start || o$pyear_step < 1) stop("Invalid projection years", call. = FALSE)
  if (o$nsamps < 1) stop("--nsamps must be positive", call. = FALSE)
  check_calibration(o$calibration)
  pyears <- seq.int(o$pyear_start, o$pyear_end, by = o$pyear_step)

  emu <- load_emulator(if (nzchar(o$emulator_dir)) o$emulator_dir, o$calibration)
  climate <- read_climate(o$climate_data_file, o$scenario, o$refyear_start, o$refyear_end)
  p <- project_gris(climate, emu, o$nsamps, o$seed, o$baseyear, pyears)
  write_gmsl_projections(o$output_gslr_file, p$slc, p$years, o$scenario, o$baseyear, o$pipeline_id,
                         o$calibration)
  message(sprintf("ismip7-gris-multilevel (%s): %d samples x %d years (%d-%d), %d emulated runs -> %s",
                  o$calibration, o$nsamps, length(pyears), min(pyears), max(pyears), length(emu$units), o$output_gslr_file))
  invisible(p)
}
