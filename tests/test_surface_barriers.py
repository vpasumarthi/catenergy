"""Charge corrections for chemical and electrochemical NEB paths."""

import runpy
import sqlite3
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
import yaml

from catenergy.ts_species import TSAnalysis

TUTORIAL = Path(__file__).resolve().parents[1] / 'tutorials/mkm_input_files_generation'
CONFIG = yaml.safe_load((TUTORIAL / 'Cu_100.yaml').read_text())
DB = TUTORIAL / CONFIG['db_filename']
REACTIONS = runpy.run_path(str(TUTORIAL / 'rxn_expressions.txt'))['rxn_expressions']
VOLMER = 'H_g + ele_g + *_t -> H-ele*_t -> H*_t'


def barriers(expressions):
    analysis = TSAnalysis(SimpleNamespace(
        db_filepath=DB, ts_jsondata_filepath=TUTORIAL / CONFIG['ts_jsondata_filename'],
        system_parameters=dict(desired_surface='Cu', desired_facet='100',
                               temp=300, u_she=-1.14, u_rhe=-0.72),
        reference_gases=CONFIG['reference_gases'], ts_data=CONFIG['ts_data'],
        external_effects={}, verbose=False))
    states = pd.DataFrame(columns=['site_name', 'species_name', 'energy_vector'])
    return analysis.write_ts_energies(states, expressions).set_index('species_name')


def path_energies(first, last):
    # For these paths the saddle coincides with a stored image.
    with sqlite3.connect(DB) as db:
        return [r[0] for r in db.execute(
            'SELECT energy FROM systems WHERE id BETWEEN ? AND ? ORDER BY id',
            (first, last))]


@pytest.fixture(scope='module')
def tutorial_barriers():
    return barriers(REACTIONS)


@pytest.mark.parametrize('name, first, last', [
    ('H-CO', 35, 55), ('COH-H', 56, 76), ('C-H', 208, 228),
    ('CH-H', 145, 155), ('OC-C', 112, 124), ('C-CO', 78, 98), ('OC-CH', 180, 188),
])
def test_chemical_barriers(tutorial_barriers, name, first, last):
    e = path_energies(first, last)
    forward, backward = tutorial_barriers.loc[name, 'elec_energy']
    assert forward == pytest.approx(max(e) - e[0])
    assert backward == pytest.approx(max(e) - e[-1])
    assert forward - backward == pytest.approx(e[-1] - e[0])


@pytest.mark.parametrize('beta', [0.65, 0.0])
def test_volmer_barriers(beta):
    row = barriers([f'{VOLMER}; beta={beta}']).loc['H-ele']
    e = path_energies(156, 167)
    # Integrate each charge slope from the midpoint to 0 V SHE.
    initial, saddle, final = CONFIG['ts_data']['ts_states']['H-ele']['wf_data']
    target = 4.44 + 0.8  # on the unshifted work-function scale
    forward = max(e) - e[0] + beta * (target - (initial + saddle) / 2) + 0.23
    backward = max(e) - e[-1] - (1 - beta) * (target - (final + saddle) / 2) + 0.23
    assert row.elec_energy == pytest.approx((forward, backward))
    assert row.rhe_corr == pytest.approx(-(1 - beta) * -0.72)


@pytest.mark.parametrize('expression', [
    VOLMER, 'COH*_t + H*_t -> COH-H*_t -> CHOH*_t + *_t; beta=0',
    'COH*_t + H*_t -> COH-H*_t -> CHOH*_t + *_t; beta=0.5',
])
def test_inconsistent_electron_transfer(expression):
    with pytest.raises(ValueError, match='beta'):
        barriers([expression])
