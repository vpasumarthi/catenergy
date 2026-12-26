<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/catenergy-wordmark-white.svg">
    <img src="docs/images/catenergy-wordmark.svg" alt="CatEnergy" width="360">
  </picture>
</p>

CatEnergy turns DFT energies for a catalytic reaction network into free energies at a chosen temperature, pH and electrode potential, and writes them as input files for [CatMAP](https://github.com/SUNCAT-Center/catmap) microkinetic models.

![CatEnergy workflow: inputs, the three CatEnergy blocks, CatMAP and outputs](docs/images/catenergy_architecture.png)

## What it does

- **Free-energy analysis.** Gases use the ideal-gas approximation, adsorbates the harmonic approximation at their most stable site (from plain adsorption calculations where there are any, otherwise from an NEB path), and transition states come from nudged elastic band (NEB) paths at each potential.
- **Electrode and electrolyte models.** Potentials on the standard hydrogen electrode (SHE) scale through the computational hydrogen electrode, field and solvation corrections, and charge extrapolation.
- **Writers.** CatMAP input files for each potential, energy tables, and free-energy diagrams.

Inputs are a Catalysis-Hub database of DFT energies, vibrational frequencies (JSON), the reaction mechanism (text) and run settings (YAML).

## Install

```bash
git clone https://github.com/vpasumarthi/catenergy.git
cd catenergy
pip install -e ".[test]"
pytest
```

## Tutorial

`tutorials/mkm_input_files_generation/` runs CatEnergy on Cu(100) for CO reduction and writes CatMAP input files across a range of potentials. Settings are in `Cu_100.yaml`; run `write_energies.py` from that folder.

For steps with a transition state, include `ele_g` and an explicit `beta` for a one-electron reduction. Zero is a valid `beta`. For a chemical step, omit both. CatEnergy uses the NEB barriers directly for chemical steps unless a barrier fit is supplied.

## Status

CatEnergy runs on its own: it reads the local Catalysis-Hub `.db` file with `sqlite3` and pandas, and needs no CatHub install. It works with current Python (3.10 to 3.13), pandas, NumPy and ASE.

GitHub Actions runs the tests on every push. They cover the formula and species conversions, reading the database, and a full run of the Cu(100) tutorial, whose CatMAP input files must match reference files. The reference energies differ from the original CatHub output for 19 of 48 species. Selecting gas-referenced adsorption reactions changed 14 species. Removing the one-electron correction from seven chemical barriers changed another three species and four already affected by adsorption. Taking H* from the bare slab of the other adsorbates, not from the Volmer path, changed H and H-ele. Open work is in [ROADMAP.md](ROADMAP.md).

## History and credit

CatEnergy was written by Viswanath Pasumarthi at the SUNCAT Center for Interface Science and Catalysis (SLAC National Accelerator Laboratory and Stanford University), and developed from 2022 to 2024 as the `cathub.cat_energy` module of [CatHub](https://github.com/SUNCAT-Center/CatHub). It was applied in the facet-dependent CO reduction study on copper (J. Phys. Chem. C, 2025), whose 1,296 reaction energies are public on [Catalysis-Hub](https://www.catalysis-hub.org/publications/PasumarthiFacetDependence2023).

CatHub marked the module deprecated on August 18, 2026. This repository continues it as a standalone package. It was taken from CatHub with its full commit history; the changes since then are in this repository's log.

## License

GNU General Public License v3.0, as in CatHub. See [LICENSE](LICENSE).
