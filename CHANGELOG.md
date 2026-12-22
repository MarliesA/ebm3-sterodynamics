# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased] 

### Added
- Added `ebm3-sterodynamics-train` to fit reusable ocean-dynamics coefficient grids from preprocessed CMIP6 data, with configurable inclusive training years and recorded provenance.
- Added `--oceandynamics-coefficients-file` for supplying pre-trained coefficients to local projections.

### Changed
- Split ocean-dynamics calibration from projection. Training defaults to 2020–2299 with a 2010 reference year; projection no longer fits models on the fly.
- Use the climate file's single scenario group rather than selecting one with `--scenario`; reject files containing multiple groups. Projection outputs are plain NetCDF files with a scenario attribute.
- Default the projection base year to 2010 and warn when another year is used.
- Require both local output paths, a location file and an ocean-dynamics coefficient file when requesting local projections.

### Fixed
- Fixed seeded ocean-dynamics model sampling when the sample count does not exceed the number of models.
- Resample missing ocean-dynamics patterns from models with valid coefficients at each location; warn when no model is valid.
- Removed the incorrect mean subtraction across requested locations, which also mixed metres and millimetres.
- Fixed container installation permissions for the non-root user.

## [0.1.2] - 2026-06-29

### Changed
- Changed minimum value for `pyear-start` CLI argument from 2020 to 2000 ([PR #6](https://github.com/fact-sealevel/ebm3-sterodynamics/pull/6), [@e-marshall](https://github.com/e-marshall))


## [0.1.1] - 2026-06-24

### Fixed
- Fixed coordinates of GMSL projections NetCDF ([PR #5](https://github.com/fact-sealevel/ebm3-sterodynamics/pull/5), [@e-marshall](https://github.com/e-marshall))


## [0.1.0] - 2026-06-16

- Initial release

[Unreleased]: https://github.com/fact-sealevel/ebm3-sterodynamics/compare/v0.1.2...HEAD
[0.1.2]: https://github.com/fact-sealevel/ebm3-sterodynamics/compare/v0.1.0...v0.1.2
[0.1.1]: https://github.com/fact-sealevel/ebm3-sterodynamics/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/fact-sealevel/ebm3-sterodynamics/tag/v0.1.0