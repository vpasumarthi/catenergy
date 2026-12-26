"""Ideal gas corrections relative to CO or CO2, water and hydrogen."""

import json
from types import SimpleNamespace

import pandas as pd
import pytest
from ase.build import molecule
from ase.calculators.singlepoint import SinglePointCalculator
from ase.db import connect
from ase.thermochemistry import IdealGasThermo
from ase.units import invcm

from catenergy.gas_species import GasAnalysis

TEMP, SHE, RHE = 327, -0.64, -0.23
MODES = [821, 938, 954, 1021, 1234, 1341, 1449, 1620, 2998, 3064, 3112, 3149]


def ideal_gas(name, frequencies, symmetry, geometry):
    return IdealGasThermo(vib_energies=[v * invcm for v in frequencies],
                          atoms=molecule(name), geometry=geometry,
                          symmetrynumber=symmetry, spin=0)


@pytest.fixture(params=["CO2", "CO"])
def gases(tmp_path, request):
    carbon = request.param
    path = tmp_path / "gas.db"
    with connect(path) as db:
        for name, energy in [("CO2", -21.7), ("CO", -14.3), ("H2O", -11.8),
                             ("H2", -6.7), ("C2H4", -32.4)]:
            atoms = molecule(name)
            atoms.cell = [12, 12, 12]
            atoms.pbc = True
            atoms.calc = SinglePointCalculator(atoms, energy=energy)
            db.write(atoms, state="gas")
    data = tmp_path / "gas.json"
    data.write_text(json.dumps([
        dict(species="C2H4", frequencies=MODES, geometry="nonlinear",
             symmetry=4, spin=0, fugacity=37000, reference="synthetic"),
        dict(species="H2_ref", frequencies=[4219], geometry="linear",
             symmetry=2, spin=0, fugacity=100000, reference="synthetic"),
    ]))
    analysis = GasAnalysis(SimpleNamespace(
        db_filepath=path, gas_jsondata_filepath=data, verbose=False,
        system_parameters=dict(temp=TEMP, u_she=SHE, u_rhe=RHE),
        dummy_gases=[], reference_gases=[carbon, "H2_ref", "H2O"],
        dft_corrections_gases=dict(CO2=0.17, CO=-0.21, H2O=-0.04,
                                   H2=0.09, H2_ref=0.09, C2H4=0.31),
        beef_dft_helmholtz_offset={carbon: -0.08, "H2O": 0.06, "C2H4": -0.13},
        external_effects={"C2H4_g": [0.29, -0.11, 0.07]},
    ))
    rows = analysis.write_gas_energies(pd.DataFrame()).set_index("species_name")
    return carbon, rows


def test_ethylene_formation(gases):
    carbon, rows = gases
    row = rows.loc["C2H4"]
    # 2 CO2 + 6 H2 -> C2H4 + 4 H2O, or 2 CO + 4 H2 -> C2H4 + 2 H2O.
    if carbon == "CO2":
        water, hydrogen, feed = 4, 6, -21.7 + 0.17
    else:
        water, hydrogen, feed = 2, 4, -14.3 - 0.21
    electronic = -32.4 + water * (-11.8 - 0.04) - 2 * feed - hydrogen * (-6.7 + 0.09)
    assert row.raw_energy == -32.4
    assert row.elec_energy == pytest.approx(electronic)
    assert row.dft_corr == pytest.approx(0.31)
    gas = ideal_gas("C2H4", MODES, 4, "nonlinear")
    h = gas.get_enthalpy(TEMP, verbose=False)
    minus_ts = -TEMP * gas.get_entropy(TEMP, 37000, verbose=False)
    assert row.zpe == pytest.approx(sum(MODES) * invcm / 2)
    assert row.enthalpy == pytest.approx(h)
    assert row.entropy == pytest.approx(minus_ts)
    bias = 2 * hydrogen * RHE
    assert row.rhe_corr == pytest.approx(bias)
    effects = 0.29 * SHE**2 - 0.11 * SHE + 0.07 - 0.13
    assert rows.loc[carbon].energy_vector[3] == pytest.approx(-0.08)
    formation = electronic + 0.31 + effects
    assert row.formation_energy == pytest.approx(formation)
    mu = formation + h + minus_ts + bias
    h2 = ideal_gas("H2", [4219], 2, "linear")
    h2_mu = h2.get_gibbs_energy(TEMP, 100000, verbose=False)
    delta_g = mu + water * 0.06 - 2 * (-0.08) - hydrogen * h2_mu
    assert row.energy_vector == pytest.approx(
        [electronic + 0.31, h + minus_ts, bias, effects, mu, delta_g])


def test_reservoirs_and_missing_modes(gases):
    carbon, rows = gases
    for name in (carbon, "H2_ref", "H2O"):
        assert rows.loc[name].energy_vector[-1] == pytest.approx(0)
    water = rows.loc["H2O"]
    assert water.frequencies == []
    assert (water.zpe, water.enthalpy, water.entropy) == (0, 0, 0)
    assert water.energy_vector[4] == pytest.approx(0.06)
