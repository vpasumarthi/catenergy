"""Activation barriers and transition-state free energies."""

import json
import sqlite3
from types import SimpleNamespace

import pandas as pd
import pytest
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.db import connect

from catenergy import ts_species as ts

TEMP, SHE, RHE = 311, -0.67, -0.28
BETA = 0.32
START = "CO2*_t + H2_g"
END = "CO*_t + H2O_g"
STEP = f"{START} -> CO-OH2*_t -> {END}"


@pytest.fixture
def path(tmp_path):
    # Zero slopes make each cubic segment monotone between its endpoints.
    db_path = tmp_path / "images.db"
    with connect(db_path) as db:
        for x, energy in [(0, -4.32), (0.4, -3.15), (1.1, -3.64), (1.8, -3.83)]:
            atoms = Atoms("H", positions=[[x, 0, 0]])
            atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=[[0., 0., 0.]])
            db.write(atoms)
    return db_path


def transitions(path, expressions, *, modes=(), first=False):
    with sqlite3.connect(path) as db:
        db.executescript("""
            CREATE TABLE reaction (id INTEGER PRIMARY KEY, pub_id, surface_composition,
                facet, reactants, products, activation_energy REAL);
            CREATE TABLE reaction_system (id, name, ase_id);
            CREATE TABLE publication (pub_id, doi);
        """)
        if not first:
            db.execute("""INSERT INTO reaction VALUES
                (1, 1, 'Cu', '100', '{"COgas":1,"star":1}', '{"COstar":1}', NULL)""")
        db.execute("""INSERT INTO reaction VALUES
            (2, 1, 'Cu', '100', '{"H2gas":0.5,"star":1}', '{"Hstar":1}', 1.17)""")
    data = path.with_suffix(".json")
    data.write_text(json.dumps(modes))
    fits = dict(forward=[0.13, -0.27, 0.89], backward=[0.13, -0.27, 1.53])
    reverse = dict(forward=fits["backward"], backward=fits["forward"])
    analysis = ts.TSAnalysis(SimpleNamespace(
        db_filepath=path, ts_jsondata_filepath=data, verbose=False,
        system_parameters=dict(temp=TEMP, u_she=SHE, u_rhe=RHE,
                               desired_surface="Cu", desired_facet="100"),
        reference_gases=["CO2", "H2_ref", "H2O"],
        external_effects={"CO-OH2": [0.19, -0.12]},
        ts_data=dict(
            barrier_fits={"CO-OH2": fits, "OH2-CO": reverse,
                          "H-CO": {"backward": [0.82]}},
            ts_states={"H-ele": dict(neb_image_id_range=[1, 4],
                                     wf_data=[4.37, 4.74, 5.12])},
            phi_correction=0.21, alk_corr=0.14,
            extrapolation=dict(perform=True, potential_type="potential-dependent"),
        ),
    ))
    states = pd.DataFrame([
        dict(site_name=site, species_name=name,
             energy_vector=[energy, 0, 0, shift, energy + shift, 0])
        for site, name, energy, shift in [
            ("100", "CO2", 0.23, 0.11), ("gas", "H2", 0, -0.03),
            ("100", "CO", -0.41, 0.21), ("gas", "H2O", 0, -0.13),
            ("100", "H", -0.39, 0.07), ("gas", "CO", 0.57, 0.34),
        ]
    ])
    return analysis.write_ts_energies(states, expressions).iloc[len(states):]


@pytest.mark.parametrize("first", [True, False])
def test_database_barrier_with_beta(path, first):
    step = f"H_g + ele_g + *_t -> H-ele*_t -> H*_t; beta={BETA}"
    row = transitions(path, [step], first=first).iloc[0]
    # Subtracting 0.21 eV from the stored values gives 4.16, 4.53 and 4.91.
    target = 4.44 + SHE
    forward = 1.17 + BETA * (target - (4.16 + 4.53) / 2) + 0.14
    backward = 0.68 - (1 - BETA) * (target - (4.91 + 4.53) / 2) + 0.14
    assert row.elec_energy == pytest.approx((forward, backward))
    assert row.frequencies == []
    assert (row.zpe, row.enthalpy, row.entropy) == (0, 0, 0)
    bias = -(1 - BETA) * RHE
    assert row.rhe_corr == pytest.approx(bias)
    total = backward - 0.39 + bias + 0.07
    assert row.energy_vector == pytest.approx([backward - 0.39, 0, bias, 0.07, total, total])


def test_step_without_barrier_before_ts(path):
    rows = transitions(path, ["CO_g + *_t -> CO*_t", STEP])
    assert rows.iloc[0].rhe_corr == pytest.approx(2 * RHE)


def test_repeated_ts_label(path):
    with pytest.raises(ValueError, match="Duplicate transition state CO-OH2"):
        transitions(path, [STEP, f"{END} -> CO-OH2*_t -> {START}"])
