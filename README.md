# ismip7-gris-multilevel

A [FACTS](https://fact-sealevel.github.io/module_contributor_docs/) sea-level module that projects the
**Greenland ice sheet's contribution to global mean sea-level change** from global mean surface air
temperature (GSAT) samples.

It uses a Bayesian multilevel spline emulator of the annual Greenland mass-loss rate. The emulator is
fitted (brms, `fit_core_gauss_nogy`) to the ISMIP7 SSP5-8.5 Greenland runs: 22 ice-sheet models
forced by 2 GCMs (CESM2-WACCM, MRI-ESM2-0), giving 44 runs. The module produces global mean
sea-level output only; it does not produce relative or local sea-level output.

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
  --calibration TEXT       Emulator version: 'uncalibrated' or 'calibrated' (not available yet)  [default: uncalibrated]
  --emulator-dir TEXT      Directory with emulator_*.csv files; overrides the bundled --calibration emulator
  --help                   Show this message and exit.
```

**Calibration:** `--calibration` selects which bundled emulator is used:
- `uncalibrated` (default): the emulator fitted directly to the ISMIP7 runs.
- `calibrated`: reserved for a calibrated emulator that will be added in a later version. Selecting
  it now stops with an error.

Any other value is an error. If `--emulator-dir` is given, the emulator files are read from that
directory instead, and `--calibration` only labels the output.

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

It also has global attributes `scenario`, `baseyear` and `calibration`.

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
  --calibration=uncalibrated \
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

The emulators are bundled in `inst/extdata/<calibration>/`, one folder per `--calibration` value.
Each folder holds `emulator_basis.csv`, `emulator_map.csv` and `emulator_draws.csv.gz`. Only
`inst/extdata/uncalibrated/` exists at present. To add the calibrated emulator, put the same three
files in `inst/extdata/calibrated/`. The uncalibrated emulator can be rebuilt from a brms fit with
`data-raw/build_emulator.R`.

## License

MIT. See [LICENSE.md](LICENSE.md).
