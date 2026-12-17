# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.0] - 2026-12-17

### Added

- `--calibration` option (`uncalibrated` | `calibrated`, default `uncalibrated`). Only the
  uncalibrated emulator is bundled for now; `calibrated` stops with a "not available yet" error.
- `calibration` global attribute in the output file (also noted in `history`).
- `calibration` option in the registry entry.

### Changed

- Bundled emulator moved from `inst/extdata/` to `inst/extdata/uncalibrated/`.
- `load_emulator()` now takes `dir = NULL, calibration = "uncalibrated"`.
- Registry entry points at the `0.2.0` image.

## [0.1.0] - 2026-12-16

### Added

- Initial FACTS module: Greenland global mean sea-level projections from FACTS climate-step GSAT
  using the ISMIP7 multilevel spline emulator (`fit_core_gauss_nogy`, 44 runs, 2000 posterior draws).
- Stratified run sampling (equal counts per ice-sheet model x GCM run), random posterior draw per sample.
- FACTS GMSL output layout (`sample`, `year`, `budget_term = "icesheets"`, `source_region = "gis"`).
- Optional `--pipeline-id` (recorded in the output `history` attribute).
- Draft FACTS module registry entry (`registry/ismip7_gris_multilevel_module.yaml`).
- Dockerfile and GitHub Actions for the container image and `R CMD check`.

[Unreleased]: https://github.com/DhruvaKathuria/ismip7-gris-multilevel/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/DhruvaKathuria/ismip7-gris-multilevel/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/DhruvaKathuria/ismip7-gris-multilevel/releases/tag/v0.1.0
