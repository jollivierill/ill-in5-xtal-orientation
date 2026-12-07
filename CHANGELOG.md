# Changelog

All notable changes to `ewald` are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[semantic versioning](https://semver.org/).

## [Unreleased]

### Added

- This changelog.
- The `help()` texts of `ewald`, `ewald.Ewald` and the old `libs.ewald`
  location point to the documentation site
  <https://jollivierill.github.io/ill-in5-libs-docs/>.

## [1.0.0] - 2026-12-04

First release as an installable Python package. The calls of the first
version, `Ewald(...)` and `reciprocalBraggs(...).twoTheta(...)`, take the same
arguments as before.

### Added

- Installable package `ewald` (`pip install -e .`), with `pyproject.toml`.
- Mantid is optional and imported only when needed. With Mantid, space-group
  symbols are checked and the full space-group extinction rules are applied.
  Without it, only the lattice-centering rules are applied, with a warning.
  The environment variable `EWALD_MANTID_PATH` can point to a Mantid
  installation that Python cannot find by itself.
- Space groups can be given by number (1–230) or by symbol with or without
  spaces (`"Fd-3m"`). An unknown symbol gives an error that lists close
  matches. `ewald.list_space_groups()` prints all symbols.
- Clear errors for wrong inputs: collinear or non-integer scattering-plane
  vectors, lattice angles mixing degrees and radians or not forming a valid
  cell, negative wavelength, unknown instrument.
- New `Ewald` options: `show`, `blit`, `hwRange`, `use_mantid`,
  `angle_units`, `printTable`.
- `twoTheta()` returns the list of reflections and can save it as CSV
  (`csv_file`).
- User manual (`docs/user_manual.md` and PDF), README, example scripts in
  `tests/`.
- Unit tests (`tests/unit`) and a GitHub Actions workflow running them on
  Python 3.9–3.13, without Mantid and with Mantid.
- MIT license.

### Changed

- Much faster interaction: moving a slider redraws only the parts that move.
  With the Qt backend (Mantid Workbench), the moving parts are drawn over a
  cached image of the reciprocal plane (blitting).
- Bragg labels are drawn once, and only for reflections in view.
- The region reachable by the detectors is drawn as a single band.
- The printed list of reflections has a plain-text header.
- The old modules `src.libs.ewald` and `src.libs.reciprocal_space` now lead
  to the new package. The code of the first version is kept in `legacy/`.

### Fixed

- Scattering planes of non-orthogonal lattices (for example a hexagonal
  (hh0)/(00l) plane) were drawn slightly distorted.
- Leaving out `latticeangles` made the program crash.
- `positiveOnly=True` crashed when no reflection had all indices ≥ 0.
- In a script that did not keep the `Ewald` object in a variable, the sliders
  could stop responding.
- An energy transfer set beyond the slider range gave an invalid kf.
- A value typed in "Set Ω" that is not a number made the program crash; it
  is now ignored, and a decimal comma is accepted.
- The code no longer requires NumPy 2.

## First version (2025)

Scripts `ewald.py` and `reciprocal_space.py`, used through `sys.path` and
`from Ewald import *`. Not tagged; the code is kept in `legacy/`.

[Unreleased]: https://github.com/jollivierill/ill-in5-xtal-orientation/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/jollivierill/ill-in5-xtal-orientation/releases/tag/v1.0.0
