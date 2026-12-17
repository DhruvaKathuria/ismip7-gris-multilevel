#' Load the GSAT -> Greenland mass-loss emulator
#'
#' The emulator is three tables written by `data-raw/build_emulator.R` from a brms fit:
#' `emulator_basis.csv` (GSAT grid + basis functions), `emulator_map.csv` (which coefficient
#' multiplies which basis function for each emulated ISMIP7 run) and `emulator_draws.csv[.gz]`
#' (posterior draws of the coefficients, in mm SLE / yr). For run u and draw d,
#' `rate(T) = sum_k theta_d[param_k] * B_\{basis_k\}(T)`.
#'
#' @param dir Directory holding the emulator files. If `NULL` (the default), the copy bundled with
#'   the package for `calibration` is used.
#' @param calibration Bundled emulator version: `"uncalibrated"` or `"calibrated"`. Only
#'   `"uncalibrated"` is bundled at present. Ignored when `dir` is given.
#' @return A list with the GSAT grid, basis matrix `B`, draws matrix `theta`, units, unit
#'   attributes `info` and per-unit basis/parameter indices `idx`.
#' @export
load_emulator <- function(dir = NULL, calibration = "uncalibrated") {
  if (is.null(dir)) dir <- bundled_emulator_dir(calibration)
  find <- function(stem) {
    f <- file.path(dir, paste0(stem, c(".csv", ".csv.gz")))
    f <- f[file.exists(f)]
    if (!length(f)) stop(sprintf("%s.csv[.gz] not found in %s", stem, dir))
    f[1]
  }
  basis <- utils::read.csv(find("emulator_basis"), check.names = FALSE)
  map <- utils::read.csv(find("emulator_map"), check.names = FALSE, stringsAsFactors = FALSE)
  draws <- utils::read.csv(find("emulator_draws"), check.names = FALSE)
  stopifnot(all(map$param %in% names(draws)), all(map$basis %in% names(basis)),
            !is.unsorted(basis$gsat))
  units <- unique(map$unit)
  attr_cols <- setdiff(names(map), c("unit", "param", "basis"))
  B <- as.matrix(basis[, setdiff(names(basis), "gsat")])
  theta <- as.matrix(draws[, setdiff(names(draws), "draw")])
  idx <- lapply(units, function(u) {
    m <- map[map$unit == u, ]
    list(b = match(m$basis, colnames(B)), p = match(m$param, colnames(theta)))
  })
  list(gsat = basis$gsat, B = B, theta = theta, units = units,
       info = map[!duplicated(map$unit), c("unit", attr_cols), drop = FALSE], idx = idx)
}

calibrations <- c("uncalibrated", "calibrated")

check_calibration <- function(calibration) {
  if (!is.character(calibration) || length(calibration) != 1L || !calibration %in% calibrations) {
    stop(sprintf("calibration must be one of %s, not '%s'",
                 paste0("'", calibrations, "'", collapse = ", "), paste(calibration, collapse = ",")),
         call. = FALSE)
  }
  calibration
}

bundled_emulator_dir <- function(calibration) {
  dir <- system.file("extdata", check_calibration(calibration), package = "ismip7grismultilevel")
  if (!nzchar(dir)) {
    stop(sprintf("The %s emulator is not available yet in this version of the module", calibration),
         call. = FALSE)
  }
  dir
}

#' Rate curve (mm SLE / yr) on the emulator GSAT grid for one run and one posterior draw
#' @param emu Emulator from [load_emulator()].
#' @param unit Index of the emulated run.
#' @param draw Index of the posterior draw.
#' @export
emulator_curve <- function(emu, unit, draw) {
  ix <- emu$idx[[unit]]
  drop(emu$B[, ix$b, drop = FALSE] %*% emu$theta[draw, ix$p])
}

# Linear-interpolation indices/weights of x on grid; values outside the grid are clamped
# (silently above the grid, with a warning below it).
interp_weights <- function(grid, x) {
  lo <- min(grid); hi <- max(grid)
  if (any(x < lo)) {
    warning(sprintf("%d GSAT values below the emulator range (%.2f K) were clamped", sum(x < lo), lo),
            call. = FALSE)
  }
  x <- pmin(pmax(x, lo), hi)
  i <- pmin(findInterval(x, grid), length(grid) - 1L)
  list(i = i, w = (x - grid[i]) / (grid[i + 1L] - grid[i]))
}
