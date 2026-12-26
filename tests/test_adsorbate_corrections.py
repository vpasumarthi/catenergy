"""Adsorption relative to gas reservoirs and a bare surface."""

import json
import sqlite3
from types import SimpleNamespace

import pandas as pd
import pytest
from ase.thermochemistry import HarmonicThermo
from ase.units import invcm

from catenergy.ads_species import AdsAnalysis

REFS = ["CO2", "H2_ref", "H2O"]
SHE, RHE, TEMP = -0.81, -0.36, 319


def adsorption(tmp_path, reactions, modes=(), shifts=None, condition="", refs=REFS):
    path = tmp_path / "surface.db"
    with sqlite3.connect(path) as db:
        db.executescript("""
            CREATE TABLE reaction (id INTEGER PRIMARY KEY, pub_id, surface_composition,
                facet, reactants, products, reaction_energy REAL, activation_energy REAL);
            CREATE TABLE reaction_system (id, name, ase_id);
            CREATE TABLE publication (pub_id, doi);
        """)
        db.execute("""INSERT INTO reaction VALUES
            (NULL, 1, 'Ni', '100-top', '{"CO2gas":1,"star":1}', '{"CO2star":1}', -5.9, NULL)""")
        for facet, left, right, energy in reactions:
            db.execute("INSERT INTO reaction VALUES (NULL, 1, 'Cu', ?, ?, ?, ?, NULL)",
                       (facet, json.dumps(left), json.dumps(right), energy))
    data = tmp_path / "ads.json"
    data.write_text(json.dumps(modes))
    analysis = AdsAnalysis(SimpleNamespace(
        db_filepath=path, ads_jsondata_filepath=data, verbose=False,
        system_parameters=dict(desired_surface="Cu", desired_facet="100",
                               u_she=SHE, u_rhe=RHE, temp=TEMP),
        reference_gases=refs, dft_corrections_gases=shifts or {}, fake_ads={},
        facet_conditional=condition, external_effects={"CH4": [0.37, -0.16, 0.05]},
    ))
    gases = pd.DataFrame([
        dict(species_name=name, formation_energy=0,
             energy_vector=[0, thermal, 0, 0, thermal, 0])
        for name, thermal in zip(refs, [-0.43, -0.12, -0.28])
    ])
    rows = analysis.write_adsorbate_energies(gases)
    return rows.iloc[len(gases):].set_index("species_name")


def test_site_selection_and_harmonic_free_energy(tmp_path):
    # CO2 + 4 H2 + * -> CH4* + 2 H2O
    sites = [("111-top", -3.8), ("100-bridge", -2.5), ("100-top-a", -0.23),
             ("100-top-b", -0.91), ("100-top-c", -0.54)]
    reactions = [(facet, dict(CO2gas=1, H2gas=4, star=1),
                  dict(CH4star=1, H2Ogas=2), energy) for facet, energy in sites]
    modes = [153, 489, 1027, 2943]
    rows = adsorption(tmp_path, reactions,
                      [dict(species="CH4", frequencies=modes, reference="synthetic")],
                      dict(CO2=0.13, H2=-0.07, H2O=0.19), "top")
    assert list(rows.index) == ["CH4"]
    row = rows.loc["CH4"]
    electronic = -0.91 + 2 * 0.19 - 0.13 - 4 * (-0.07)
    assert row.elec_energy == pytest.approx(electronic)
    thermo = HarmonicThermo(vib_energies=[v * invcm for v in modes])
    u = thermo.get_internal_energy(TEMP, verbose=False)
    minus_ts = -TEMP * thermo.get_entropy(TEMP, verbose=False)
    assert row.zpe == pytest.approx(sum(modes) * invcm / 2)
    assert row.enthalpy == pytest.approx(u)
    assert row.entropy == pytest.approx(minus_ts)
    assert row.rhe_corr == pytest.approx(8 * RHE)
    effects = 0.37 * SHE**2 - 0.16 * SHE + 0.05
    assert row.formation_energy == pytest.approx(electronic + effects)
    mu = electronic + u + minus_ts + 8 * RHE + effects
    delta_g = mu + 2 * (-0.28) - (-0.43) - 4 * (-0.12)
    assert row.energy_vector == pytest.approx(
        [electronic, u + minus_ts, 8 * RHE, effects, mu, delta_g])


def test_co_reference_with_fractional_hydrogen(tmp_path):
    # CO + 0.5 H2 + * -> CHO*
    row = adsorption(tmp_path, [
        ("100", dict(COgas=1, H2gas=0.5, star=1), dict(CHOstar=1), 0.62),
    ], shifts=dict(CO=0.17, H2=-0.09), refs=["CO", "H2_ref", "H2O"]).loc["CHO"]
    electronic = 0.62 - 0.17 + 0.5 * 0.09
    mu = electronic + RHE
    assert row.energy_vector == pytest.approx(
        [electronic, 0, RHE, 0, mu, mu + 0.43 + 0.5 * 0.12])


def test_no_adsorbate_modes(tmp_path):
    row = adsorption(tmp_path, [
        ("100", dict(CO2gas=1, star=1), dict(CO2star=1), -0.53),
    ]).loc["CO2"]
    assert row.frequencies == []
    assert (row.zpe, row.enthalpy, row.entropy) == (0, 0, 0)
    assert row.energy_vector == pytest.approx([-0.53, 0, 0, 0, -0.53, -0.53 + 0.43])


@pytest.mark.parametrize("shift", [0, 0.19])
def test_gas_reactant(shift):
    gases = pd.DataFrame([dict(species_name="CO", elec_energy=0.64,
                               formation_energy=0.64 + shift + 0.12)])
    value = AdsAnalysis(SimpleNamespace()).get_adsorption_energy(
        gases, dict(COgas=2, star=1), dict(C2O2star=1), 0.27, REFS, dict(CO=shift))
    assert value == pytest.approx(0.27 + 2 * 0.64)


@pytest.mark.parametrize("shift", [0, -0.16])
def test_gas_product(shift):
    gases = pd.DataFrame([dict(species_name="CO", elec_energy=0.64,
                               formation_energy=0.64 + shift - 0.08)])
    value = AdsAnalysis(SimpleNamespace()).get_adsorption_energy(
        gases, dict(CO2gas=2, H2gas=2, star=1), dict(COstar=1, COgas=1, H2Ogas=2),
        0.27, REFS, dict(CO=shift, H2=0.09))
    assert value == pytest.approx(0.27 - 2 * 0.09 - 0.64)


def test_two_adsorbates():
    value = AdsAnalysis(SimpleNamespace()).get_adsorption_energy(
        pd.DataFrame(), dict(CO2gas=2, star=2), dict(CO2star=2),
        0.27, REFS, dict(CO2=0.07))
    assert value == pytest.approx((0.27 - 2 * 0.07) / 2)


def test_facet_labels_match_filtered_sites():
    sites = pd.DataFrame(dict(facet=["100-bridge", "100-top"],
                              reactants=['{"CO2gas":1,"star":1}'] * 2,
                              reaction_energy=[-0.86, -0.24]))
    values, facets = AdsAnalysis(SimpleNamespace()).get_adsorption_energies(
        sites, pd.DataFrame(), ["CO2", "CO2"], "CO2", [{"CO2star": 1}] * 2,
        REFS, {}, "top", {}, -0.36, -0.81)
    assert values[0] == pytest.approx([-0.24, 0, 0])
    assert facets == ["100-top"]


def test_all_facets_excluded():
    sites = pd.DataFrame(dict(facet=["100-bridge"]))
    with pytest.raises(ValueError, match="CO2.*top"):
        AdsAnalysis(SimpleNamespace()).get_adsorption_energies(
            sites, pd.DataFrame(), ["CO2"], "CO2", [{"CO2star": 1}],
            REFS, {}, "top", {}, -0.36, -0.81)
