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
