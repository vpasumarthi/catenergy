'''
Adsorption energies must be measured from gas molecules and a bare surface.

A reaction that starts from another adsorbate, such as COH* -> C*, gives a
reaction energy, not an adsorption energy. It must never set the energy of
its product. Expected values come straight from the tutorial database.
'''

import json
import shutil
import sqlite3
from pathlib import Path

import pytest
import yaml

from catenergy.core import EnergeticAnalysis, write_energies

TUTORIAL = (Path(__file__).resolve().parents[1] / 'tutorials'
            / 'mkm_input_files_generation')
H2_CORRECTION = 0.09  # eV per H2, from Cu_100.yaml

# species: (reaction from gases only, reaction from another adsorbate)
REACTION_IDS = {'C': (14, 21), 'CH': (2, 15), 'CH2': (6, 22),
                'COH': (7, 27), 'CCO': (3, 18)}


def adsorbate_energies(db_path, u_she=-1.14, fake_ads=None):
    '''Return the uncorrected adsorption energy of each species.'''
    config = yaml.safe_load((TUTORIAL / 'Cu_100.yaml').read_text(encoding='utf-8'))
    config['fake_ads'].update(fake_ads or {})
    parameters = {'desired_surface': 'Cu', 'desired_facet': '100',
                  'temp': config['temp'], 'pH': config['pH'], 'u_she': u_she}
    analysis = EnergeticAnalysis(
        db_path, parameters, config['reference_gases'], config['dummy_gases'],
        config['dft_corrections_gases'], config['fake_ads'],
        config['beef_dft_helmholtz_offset'], config['external_effects'],
        config['facet_conditional'], TUTORIAL / config['gas_jsondata_filename'],
        TUTORIAL / config['ads_jsondata_filename'],
        TUTORIAL / config['ts_jsondata_filename'],
        TUTORIAL / config['rxn_expressions_filename'], config['ts_data'],
        False, False, False)
    df_out = write_energies(
        analysis, {'gases': 1, 'adsorbates': 1, 'transition_states': 0})
    df_ads = df_out[df_out['site_name'] != 'gas']
    return dict(zip(df_ads['species_name'], df_ads['elec_energy']))


@pytest.fixture(name='tutorial_db')
def fixture_tutorial_db(tmp_path):
    '''A private copy of the tutorial database.'''
    return Path(shutil.copy(TUTORIAL / 'PasumarthiCOR2022.db', tmp_path))


def expected_energy(db_path, reaction_id):
    '''Reaction energy with the H2 correction removed from the reactants.'''
    with sqlite3.connect(db_path) as connection:
        energy, reactants = connection.execute(
            'select reaction_energy, reactants from reaction where id = ?',
            (reaction_id,)).fetchone()
    return energy - H2_CORRECTION * json.loads(reactants).get('H2gas', 0)


@pytest.mark.parametrize('species', REACTION_IDS)
def test_energy_comes_from_the_gas_referenced_reaction(tutorial_db, species):
    gas_id, chained_id = REACTION_IDS[species]
    gas_energy = expected_energy(tutorial_db, gas_id)
    # The trap is real: the wrong reaction has the lower energy.
    assert expected_energy(tutorial_db, chained_id) < gas_energy
    assert adsorbate_energies(tutorial_db)[species] == pytest.approx(gas_energy)


def test_lowest_site_still_wins(tutorial_db):
    '''Among gas-referenced reactions, the most stable site is still chosen.'''
    with sqlite3.connect(tutorial_db) as connection:
        connection.execute('update reaction set reactants = '
                           '(select reactants from reaction where id = 14), '
                           'reaction_energy = 0.2, activation_energy = null '
                           'where id = 21')
    assert adsorbate_energies(tutorial_db)['C'] == pytest.approx(0.2 - H2_CORRECTION)


def test_species_without_gas_reference_is_an_error(tutorial_db):
    '''A species must not vanish from the output without a message.'''
    with sqlite3.connect(tutorial_db) as connection:
        connection.execute('delete from reaction where id = 14')
    with pytest.raises(ValueError, match=r'\bC\b.*gas'):
        adsorbate_energies(tutorial_db)


def change_database(db_path, *statements):
    '''Run SQL statements on a private copy of the database.'''
    with sqlite3.connect(db_path) as connection:
        for statement in statements:
            connection.execute(statement)


def test_species_formed_only_in_a_surface_step_is_an_error(tutorial_db):
    '''COH* + H* -> CHOH* + * also needs an adsorption energy for CHOH.'''
    change_database(tutorial_db, 'delete from reaction where id = 12')
    with pytest.raises(ValueError, match=r'\bCHOH\b.*gas'):
        adsorbate_energies(tutorial_db)


def test_energy_given_in_the_settings_needs_no_reaction(tutorial_db):
    '''A species listed in fake_ads already has its energy.'''
    change_database(tutorial_db, 'delete from reaction where id = 14')
    assert adsorbate_energies(tutorial_db, fake_ads={'C': 0.5})['C'] == 0.5


def test_order_of_reactants_does_not_matter(tutorial_db):
    change_database(tutorial_db, """update reaction set reactants =
                    '{"H2gas": 0.5, "COHstar": 1}' where id = 21""")
    assert adsorbate_energies(tutorial_db)['C'] == pytest.approx(
        expected_energy(tutorial_db, 14))


@pytest.mark.parametrize('column, value', [
    ('reactants',
     '{"COgas": 1, "H2Ogas": -1.0, "H2gas": 1, "star": 1, "COstar": 0}'),
    ('products', '{"Cstar": 1, "star": 0}')])
def test_species_with_zero_amount_is_ignored(tutorial_db, column, value):
    expected = expected_energy(tutorial_db, 14)
    change_database(tutorial_db,
                    f"update reaction set {column} = '{value}' where id = 14")
    assert adsorbate_energies(tutorial_db)['C'] == pytest.approx(expected)


def test_database_without_adsorbates_gives_no_adsorbates(tutorial_db):
    change_database(tutorial_db, "update reaction set facet = '111'")
    assert set(adsorbate_energies(tutorial_db)) == {'O2'}


def test_adsorption_calculation_is_preferred_over_a_barrier_path(tutorial_db):
    '''
    Reaction 4 adsorbs H on the bare slab that all other adsorbates use.
    Reaction 24 is the Volmer path, on another slab with a water layer.
    '''
    assert expected_energy(tutorial_db, 24) < expected_energy(tutorial_db, 4)
    assert adsorbate_energies(tutorial_db)['H'] == pytest.approx(
        expected_energy(tutorial_db, 4))


def test_barrier_path_is_used_when_nothing_else_forms_the_species(tutorial_db):
    change_database(tutorial_db, 'delete from reaction where id = 4')
    assert adsorbate_energies(tutorial_db)['H'] == pytest.approx(
        expected_energy(tutorial_db, 24))
