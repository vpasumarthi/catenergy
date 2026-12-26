# CatEnergy Roadmap

## Product Goal

A standalone Python package that turns Catalysis-Hub DFT energies into potential-dependent free energies and CatMAP input files, installable with pip and tested in CI.

## Current Status

- **Status:** active
- **Next action:** Add unit tests for the gas, adsorbate and transition-state free-energy corrections.

Details:
- Working: runs without CatHub on Python 3.10 to 3.13 with current pandas, NumPy and ASE. GitHub Actions checks the Cu(100) tutorial's CatMAP files on every push. They match the original CatHub code except for 19 of 48 species: two errors were fixed, and H* now comes from the same bare slab as the other adsorbates.
- Not covered by tests: the individual free-energy corrections, other than through the tutorial run.

### History

- 2026-12-06: Repository made public; runs without CatHub, with the Cu(100) tutorial checked in CI. Still needed: Unit tests for the individual gas, adsorbate and transition-state free-energy corrections. Earlier Next action: Decide when to make the repository public, then add unit tests for the gas, adsorbate and transition-state free energies.

## Milestones

### M0 - Standalone package

Acceptance:
- [x] History kept from CatHub, license kept, credit to CatHub in the README
- [x] Unit tests passing in GitHub Actions
- [x] No imports from `cathub`
- [x] Tutorial runs end to end, checked against the original output in CI

### M1 - Public release

Acceptance:
- [x] Repository public
- [ ] Tests cover free-energy corrections for gases, adsorbates and transition states

## Priority Backlog

| Priority | Task | Size | Compute | Depends On | Notes |
|---|---|---|---|---|---|
| P1 | Add unit tests for gas, adsorbate and transition-state free energies | M | light | | |
| P2 | Publish to PyPI and archive a release on Zenodo for a DOI | S | none | M1 | |

## Later

- More electrolyte and field models, and simpler configuration.
- Add proton, hydroxide and electron species with pH dependence. An unfinished 2023 draft is in the [`proton_hydroxide_species` branch](https://github.com/vpasumarthi/CatHub/tree/proton_hydroxide_species) of the CatHub fork.
