'''
Regression test: run the Cu(100) tutorial and compare its CatMAP input files
with the reference files in tests/data/cu100_reference.

The reference files began as the output of CatHub's original cathub.cat_energy
code (Python 3.11, pandas 1.5.3, ASE 3.23.0), checked on 2026-12-06.
Gas-referenced adsorption changed 14 species. Seven chemical transition
states now use the NEB barriers without a one-electron charge correction.
Four overlap with the first change. H now comes from the bare slab of the other
adsorbates, which also moves H-ele, so 19 of 48 energies differ per file.
'''

import runpy
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TUTORIAL = ROOT / 'tutorials' / 'mkm_input_files_generation'
REFERENCE = Path(__file__).resolve().parent / 'data' / 'cu100_reference'
ENERGY_TOLERANCE = 1.5e-4  # files print energies to 4 decimal places


def read_rows(path):
    '''Return the header and the tab-separated rows of a CatMAP input file.'''
    lines = path.read_text(encoding='utf-8').splitlines()
    return lines[0], [line.split('\t') for line in lines[1:]]


def test_cu100_tutorial_matches_reference(tmp_path, monkeypatch):
    run_dir = tmp_path / 'tutorial'
    shutil.copytree(TUTORIAL, run_dir)
    monkeypatch.chdir(run_dir)
    runpy.run_path(str(run_dir / 'write_energies.py'), run_name='__main__')

    reference_files = sorted(REFERENCE.glob('energies_she_*.txt'))
    output_files = sorted((run_dir / 'Cu_100').glob('energies_she_*.txt'))
    assert [p.name for p in output_files] == [p.name for p in reference_files]

    for reference_file in reference_files:
        ref_header, ref_rows = read_rows(reference_file)
        out_header, out_rows = read_rows(run_dir / 'Cu_100' / reference_file.name)
        assert out_header == ref_header
        assert len(out_rows) == len(ref_rows), reference_file.name
        for ref_row, out_row in zip(ref_rows, out_rows):
            # surface, site, species, formation energy, frequencies, reference
            assert out_row[:3] == ref_row[:3], reference_file.name
            assert float(out_row[3]) == pytest.approx(
                float(ref_row[3]), abs=ENERGY_TOLERANCE), (reference_file.name, ref_row[:3])
            assert out_row[4:] == ref_row[4:], (reference_file.name, ref_row[:3])
