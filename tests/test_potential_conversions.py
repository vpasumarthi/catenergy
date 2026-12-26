"""Electrode scales and computational hydrogen electrode stoichiometry."""

from math import log

import pytest

from catenergy import conversion

CO2 = ["CO2", "H2_ref", "H2O"]
CO = ["CO", "H2_ref", "H2O"]


@pytest.mark.parametrize("temperature, ph", [(287, 0), (331, 9.4)])
def test_voltage_and_field_scales(temperature, ph):
    she, pzc, distance = -0.73, -0.25, 1.6
    field = -0.30  # V/angstrom
    rhe = she + 8.617333262145e-5 * temperature * log(10) * ph
    args = ph, pzc, distance, temperature
    assert conversion.u_she_to_u_rhe(she, temperature, ph) == pytest.approx(rhe)
    assert conversion.u_she_to_field(she, pzc, distance) == pytest.approx(field)
    assert conversion.u_rhe_to_field(rhe, *args) == pytest.approx((she, field))
    assert conversion.field_to_voltage(field, *args) == pytest.approx((she, rhe))


@pytest.mark.parametrize("refs, species, electrons", [
    (CO2, "C2H4O", 10), (CO, "C2H4O", 6), (CO, "CO2", -2),
    (CO2, "H2", 0), (CO, "H2_ref", 0), (CO, "OH", -1),
])
def test_electron_balance(refs, species, electrons):
    actual = conversion.get_rhe_contribution(-0.37, species, refs)
    assert actual == pytest.approx(-0.37 * electrons)


def test_gas_dipole_and_polarizability():
    effects = dict(she_voltage=-0.73, pzc_voltage=-0.25, d=1.6, U_RHE=-0.19,
                   mu={"CO_g": 0.41}, alpha={"CO_g": 0.83})
    bias, field = conversion.get_electric_field_contribution(effects, "CO", CO2)
    assert bias == pytest.approx(2 * -0.19)
    assert field == pytest.approx(-0.30 * 0.41 - 0.83 * 0.30**2 / 2)


@pytest.mark.parametrize("quantity", [0.5, 1.5, -0.5])
def test_explicit_hydrogen_count(quantity):
    actual = conversion.get_rhe_contribution(
        -0.32, "H-H", CO, reactants={"H2gas": quantity})
    assert actual == pytest.approx(2 * quantity * -0.32)
