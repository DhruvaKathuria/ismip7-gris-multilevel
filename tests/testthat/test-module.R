make_climate <- function(path, years, gsat, scenario = "ssp585", pooled = TRUE) {
  # gsat: samples x years. Pooled climate.nc layout: <scenario>/surface_temperature(years, samples)
  pre <- if (pooled) paste0(scenario, "/") else ""
  dy <- ncdf4::ncdim_def(paste0(pre, "years"), "", as.integer(years))
  ds <- ncdf4::ncdim_def(paste0(pre, "samples"), "", seq_len(nrow(gsat)) - 1L)
  v <- ncdf4::ncvar_def(paste0(pre, "surface_temperature"), "degC", list(ds, dy), prec = "float")
  nc <- ncdf4::nc_create(path, v, force_v4 = TRUE)
  ncdf4::ncvar_put(nc, v, gsat)
  ncdf4::nc_close(nc)
  path
}

emu <- load_emulator()

test_that("stratified assignment gives every run equal counts", {
  set.seed(1)
  u <- stratified_units(44, 2000)
  expect_length(u, 2000)
  expect_true(all(range(tabulate(u, 44)) %in% c(45, 46)))
})

test_that("projections are zero at baseyear and linear under constant GSAT", {
  years <- 1850:2300
  clim <- list(years = years, gsat = matrix(3, 4, length(years)))
  p <- project_gris(clim, emu, nsamps = 4, seed = 2, baseyear = 2005, pyears = c(2000, 2005, 2100, 2300))
  expect_equal(p$slc[, 2], rep(0, 4))
  rate <- vapply(seq_len(4), function(s) {
    cur <- emulator_curve(emu, p$unit[s], p$draw[s])
    stats::approx(emu$gsat, cur, 3)$y
  }, 0)
  expect_equal(p$slc[, 3], 95 * rate, tolerance = 1e-8)
  expect_equal(p$slc[, 1], -5 * rate, tolerance = 1e-8)
})

test_that("missing climate years are an error", {
  clim <- list(years = 2015:2300, gsat = matrix(2, 2, 286))
  expect_error(project_gris(clim, emu, 2, 1, 2005, seq(2020, 2300, 10)), "missing years")
})

test_that("read_climate orients samples x years and re-centres on 1850-1900", {
  years <- 1850:2300
  g <- outer(1:3, years, function(s, y) 10 + s * (y - 1850) / 100)
  f <- make_climate(tempfile(fileext = ".nc"), years, g)
  cl <- read_climate(f, "ssp585")
  expect_equal(dim(cl$gsat), c(3L, length(years)))
  expect_equal(cl$years, years)
  expect_equal(cl$gsat[, years == 1875], rep(0, 3), tolerance = 1e-5)
  expect_equal(cl$gsat[, years == 1975], 1:3, tolerance = 1e-5)
  expect_error(read_climate(f, "ssp126"), "surface_temperature")
})

test_that("CLI writes the FACTS GMSL layout", {
  years <- 1850:2300
  g <- outer(1:5, years, function(s, y) ifelse(y <= 1900, 0, 1 + s * pmax(0, y - 2000) / 200))
  cf <- make_climate(tempfile(fileext = ".nc"), years, g)
  out <- tempfile(fileext = ".nc")
  main(c("--climate-data-file", cf, paste0("--output-gslr-file=", out), "--nsamps=5",
         "--pyear-start=2020", "--pyear-end=2300", "--pyear-step=20", "--pipeline-id=abc"))
  nc <- ncdf4::nc_open(out)
  on.exit(ncdf4::nc_close(nc))
  v <- nc$var$sea_level_change
  expect_equal(rev(vapply(v$dim, function(d) d$name, "")), c("sample", "year", "budget_term", "source_region"))
  expect_equal(v$prec, "double")
  expect_equal(v$units, "mm")
  expect_equal(as.vector(ncdf4::ncvar_get(nc, "budget_term")), "icesheets")
  expect_equal(as.vector(ncdf4::ncvar_get(nc, "source_region")), "gis")
  expect_equal(as.vector(ncdf4::ncvar_get(nc, "year")), seq(2020, 2300, 20))
  expect_equal(ncdf4::ncatt_get(nc, 0, "scenario")$value, "ssp585")
  expect_equal(ncdf4::ncatt_get(nc, 0, "baseyear")$value, 2005)
  expect_equal(ncdf4::ncatt_get(nc, 0, "calibration")$value, "uncalibrated")
  expect_match(ncdf4::ncatt_get(nc, 0, "history")$value, "(uncalibrated emulator) (pipeline abc)", fixed = TRUE)
  x <- ncdf4::ncvar_get(nc, v, collapse_degen = FALSE)
  expect_equal(dim(x), c(1L, 1L, 15L, 5L))
  expect_false(anyNA(x))
})

test_that("--calibration selects the emulator and rejects unavailable or unknown values", {
  years <- 1850:2300
  g <- outer(1:2, years, function(s, y) ifelse(y <= 1900, 0, 1 + s * (y - 1900) / 200))
  cf <- make_climate(tempfile(fileext = ".nc"), years, g)
  args <- c(paste0("--climate-data-file=", cf), "--nsamps=2", "--pyear-step=50")
  out1 <- tempfile(fileext = ".nc"); out2 <- tempfile(fileext = ".nc")
  p1 <- main(c(args, paste0("--output-gslr-file=", out1)))
  p2 <- main(c(args, paste0("--output-gslr-file=", out2), "--calibration=uncalibrated"))
  expect_equal(p1$slc, p2$slc)
  expect_error(main(c(args, paste0("--output-gslr-file=", out1), "--calibration=calibrated")),
               "calibrated emulator is not available yet")
  expect_error(main(c(args, paste0("--output-gslr-file=", out1), "--calibration=foo")),
               "calibration must be one of")
  expect_error(load_emulator(calibration = "calibrated"), "not available yet")
})
