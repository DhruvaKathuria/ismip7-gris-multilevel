# ismip7-gris-multilevel

A [FACTS](https://fact-sealevel.github.io/module_contributor_docs/) sea-level module that projects the
**Greenland ice sheet's contribution to global mean sea-level change** from global mean surface air
temperature (GSAT) samples.

It uses a Bayesian multilevel spline emulator of the annual Greenland mass-loss rate. The emulator is
fitted (brms, `fit_core_gauss_nogy`) to the ISMIP7 SSP5-8.5 Greenland runs: 22 ice-sheet models
forced by 2 GCMs (CESM2-WACCM, MRI-ESM2-0), giving 44 runs. The module produces global mean
sea-level output only; it does not produce relative or local sea-level output.

## Method

The model for the annual mass-loss rate is:

```
y ~ s(temp_s) + s(temp_s, model, bs = "fs", k = 8, m = 1) + (1 + temp_s | model_GCM)
```

`y` is the annual mass-loss rate (mm/yr GMSL equivalent) and `temp_s` is GSAT relative to 1850–1900.
The fitted model has a common GSAT curve, a curve for each ice-sheet model, and a linear offset for
each model × GCM run. The rate in year *y* is the change from *y*−1 to *y*.

Each output sample *i* is built as follows:

1. **Climate:** use FACTS climate sample *i*. This keeps the correlation with other modules. If
   `--nsamps` is larger than the number of climate samples, the climate samples are recycled.
2. **Run:** assign one of the 44 emulated runs (ice-sheet model × GCM). Runs are stratified: every
   run is used equally often (±1), in shuffled order. That gives equal weight to each ice-sheet model
   and a 50/50 split between the two GCMs.
3. **Posterior draw:** pick one of the 2000 posterior draws at random. Each draw gives a
   posterior-mean rate (no residual noise).
4. **Cumulate:** evaluate the run's rate curve at each year's GSAT by linear interpolation on a
   0.05 K grid. Sum the annual rates and express the result relative to `--baseyear`.

The emulator is bundled in `inst/extdata/` (`emulator_basis.csv`, `emulator_map.csv`,
`emulator_draws.csv.gz`). It can be rebuilt from a brms fit with `data-raw/build_emulator.R`.

## Usage

```
Usage: ismip7-gris-multilevel [OPTIONS]

Options:
  --pipeline-id TEXT       Identifier of the FACTS pipeline/experiment run (recorded in the output history)
  --scenario TEXT          Emissions scenario; selects the group in a pooled climate file  [default: ssp585]
  --climate-data-file TEXT NetCDF4 climate-step file with surface_temperature (climate.nc or gsat.nc)  [required]
  --output-gslr-file TEXT  Path to write the global sea-level projections (NetCDF4)  [required]
  --nsamps INTEGER         Number of samples  [default: 2000]
  --seed INTEGER           Seed for the random number generator  [default: 1234]
  --pyear-start INTEGER    First projection year  [default: 2020]
  --pyear-end INTEGER      Last projection year  [default: 2300]
  --pyear-step INTEGER     Step in years between projection years  [default: 10]
  --baseyear INTEGER       Year to which projections are referenced (zero)  [default: 2005]
  --refyear-start INTEGER  Start of the GSAT reference period  [default: 1850]
  --refyear-end INTEGER    End of the GSAT reference period  [default: 1900]
  --emulator-dir TEXT      Directory with emulator_*.csv files [default: bundled emulator]
  --help                   Show this message and exit.
```

**Input:** a FACTS climate-step NetCDF4 file containing `surface_temperature` with `years` and
`samples` dimensions. The variable can be in a scenario group (as in the pooled FaIR `climate.nc`)
or at the file root (as in `gsat.nc`). Each sample is re-centred on its own
`--refyear-start`–`--refyear-end` mean.

**Output:** a NetCDF4 file containing `sea_level_change` (float64, mm, relative to `--baseyear`)
with these dimensions:
- `sample`
- `year`
- `budget_term = "icesheets"`
- `source_region = "gis"`

It also has global attributes `scenario` and `baseyear`.

### Docker

Build the image locally:

```shell
docker build -t ismip7-gris-multilevel .
```

Run it on a climate file:

```shell
docker run --rm \
  -v ./data/input:/input/:ro \
  -v ./data/output:/output \
  ghcr.io/<owner>/ismip7-gris-multilevel:edge \
  --scenario=ssp585 \
  --climate-data-file=/input/climate.nc \
  --output-gslr-file=/output/gris_gslr.nc \
  --nsamps=2000 --seed=1234 --baseyear=2005 \
  --pyear-start=2020 --pyear-end=2300 --pyear-step=10
```

The command-line tool takes full file paths, so it also works with the mount points FEB uses in a
FACTS experiment: `/mnt/module_specific_in`, `/mnt/shared_in` and `/mnt/out`. Climate-step files
are read from `/mnt/out`.

### Without Docker

```shell
R CMD INSTALL .
Rscript "$(Rscript -e "cat(system.file('bin','ismip7-gris-multilevel',package='ismip7grismultilevel'))")" --help
```

## Development

The `just` targets are:
- `just test`: runs testthat.
- `just check`: runs `R CMD check`.
- `just validate`: runs documentation, tests and check.

## Open questions for the FACTS team

1. **Missing GSAT values:** NaN values in the climate input are filled with the previous year's value
   (with a warning). Is this acceptable, or should the module error or propagate NaN?
2. **GSAT above the emulator grid (currently 14.5 K):** values above the top of the grid are clamped
   silently, so the rate stays at its 14.5 K value. Options are:
   - **(a)** rebuild the emulator on a wider grid (e.g. 0.5–25 K). This is cheap and uses the fitted
     spline's own extrapolation. Combine it with an error if GSAT exceeds the new maximum.
   - **(b)** keep clamping.
   - **(c)** extend the rate linearly beyond the grid.

   What does FACTS prefer for out-of-range inputs? Note that the training data only reach about
   9.6 K for MRI-ESM2-0 runs, so everything above that is already extrapolation. GSAT below 0.5 K is
   also clamped, with a warning.
3. **GCM weighting:** only 2 GCMs drive the ISMIP7 runs, and they are weighted 50/50. Is that
   appropriate?
4. **Possible double counting:** the spread between the GCM-forced runs may partly overlap with
   FaIR's climate uncertainty.
5. **Smoothing mismatch:** the emulator was trained on unsmoothed annual GCM GSAT, while fair2-climate
   smooths its `climate.nc` and `gsat.nc` output by default (`--smooth-win=19` years). Should this
   module be run with `--smooth-win=1`, or is the smoothed input acceptable?
6. **facts-total compatibility:** the output uses the new GMSL layout (as the docs ask for new
   modules), which facts-total does not read yet. In an FEB experiment, the automatic totaling step
   (facts-total 0.2.1) fails on this file (`KeyError: No variable named 'years'`). Should the module
   also write a legacy-layout file (`samples`, `years`, `locations`) for facts-total until it is
   updated, or will facts-total support the new layout soon?
7. **Base years before 2015:** projections for years before 2015 are emulated from historical GSAT
   (around 1 K, near the training edge of about 1.05 K).
8. **Input data location:** the emulator (~3 MB) is bundled in the package and image rather than
   published on Zenodo. Is that acceptable?
9. **Model choice:** version 0.1.0 releases the `fit_core_gauss_nogy` fit.
10. **Data policy:** publishing an emulator derived from ISMIP7 output (to check with ISMIP7 / Denis
   Felikson).

## License

MIT. See [LICENSE.md](LICENSE.md).
