# Changelog

All notable changes to TAP are recorded here.  The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and TAP uses
[semantic versioning](https://semver.org/).

## Unreleased

### Added

- The Zenodo DOI, 10.5281/zenodo.24723396, in `CITATION.cff` and the README.

## 2.0.1 (2026-12-01)

### Added

- `CITATION.cff`, citing the PNAS 2019 paper, and `CONTRIBUTING.md`.
- Releases are published to PyPI, as well as to GitHub, and are archived on
  Zenodo.
- If ANARCI is missing, as it is after installing TAP from PyPI, the error says
  how to install it from Bioconda.

## 2.0.0 (2026-10-30)

The first packaged release (#16).  The `TAP` command keeps its options and
output layout.

### Changed

- TAP is a Python package, `tap-developability`, with a src layout and
  `pyproject.toml`.  The `TAP` command is its entry point.
- CDR assignment, region annotation and sequence liabilities use
  [antibody-utils](https://github.com/oxpig/antibody-utils) instead of
  SAbDab's private ABDB module.  Sequences are numbered with ANARCII, and model
  mode reads the models' own IMGT numbering.
- FreeSASA replaces the vendored `psa` binary, with the same radii and method.
- The thresholds are defined once, in `thresholds.py`, for both the flags and
  the plots.  A metric that can't be calculated is flagged grey.
- Compatible with Biopython 1.80 and later (#9).

### Removed

- The canonical-form and amino-acid profilers, and the vendored `psa` and
  `muscle` binaries.

### Fixed

- SFvCSP is flagged amber between -20 and -5.8; it was never flagged amber
  (#12).
- A residue for which `psa` gave a NaN accessibility no longer truncates the
  rest of the chain from every metric (#13).
- Model mode, and the web plots, work with `--hscale` values other than 0
  (#14).
- The plots' threshold lines match the flags (#15).
- TAP can rerun into an existing output folder.
