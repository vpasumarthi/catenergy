# CatEnergy Roadmap

## Product Goal

A standalone Python package that turns Catalysis-Hub DFT energies into potential-dependent free energies and CatMAP input files, installable with pip and tested in CI.

## Current Status

- **Status:** active
- **Next action:** Replace `CathubSQL` in `ads_species.py` and `ts_species.py` with a read of the database's `reaction` table using `sqlite3` and pandas, then change the two `cathub.cat_energy` imports to `catenergy`.

Details:
- Working: `pip install -e .`; the unit tests for formula and species conversions pass in GitHub Actions.
- Not working: reading a local Catalysis-Hub `.db` file goes through CatHub's deprecated `CathubSQL`, which fails to import from cathub 0.1.7 on PyPI with current ASE. `post_processing.py` and the tutorial's `write_energies.py` still import from `cathub.cat_energy`.

## Milestones

### M0 - Standalone package

Acceptance:
- [x] History kept from CatHub, license kept, credit to CatHub in the README
- [x] Unit tests passing in GitHub Actions
- [ ] No imports from `cathub`
- [ ] Tutorial runs end to end

### M1 - Public release

Acceptance:
- [ ] CatHub maintainers told about the standalone package
- [ ] Repository public
- [ ] Tests cover free-energy corrections for gases, adsorbates and transition states

## Priority Backlog

| Priority | Task | Size | Compute | Depends On | Notes |
|---|---|---|---|---|---|
| P0 | Read the `reaction` table of the local `.db` file with `sqlite3` and pandas in place of `CathubSQL` | M | light | | The table already holds `surface_composition`, `facet`, `products`, `reaction_energy` and `activation_energy` |
| P0 | Change `post_processing.py` and `tutorials/mkm_input_files_generation/write_energies.py` to import from `catenergy` | S | none | | |
| P1 | Run the Cu(100) tutorial as an end-to-end test in CI | M | light | P0 rows | |
| P1 | Add unit tests for gas, adsorbate and transition-state free energies | M | light | | |
| P2 | Publish to PyPI and archive a release on Zenodo for a DOI | S | none | M1 | |

## Later

- More electrolyte and field models, and simpler configuration.
