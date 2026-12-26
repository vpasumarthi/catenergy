"""Adsorption relative to gas reservoirs and a bare surface."""

from types import SimpleNamespace

import pandas as pd
import pytest

from catenergy.ads_species import AdsAnalysis

REFS = ["CO2", "H2_ref", "H2O"]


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
