'''
Tests for reading the tutorial's Catalysis-Hub database without CatHub.
'''

from pathlib import Path

from catenergy.database import get_equation, read_reactions

DB = (Path(__file__).resolve().parents[1] / 'tutorials'
      / 'mkm_input_files_generation' / 'PasumarthiCOR2022.db')


def test_read_reactions_has_the_columns_catenergy_uses():
    reactions = read_reactions(DB)
    assert len(reactions) > 0
    assert reactions['reaction_id'].is_unique
    for column in ['surface_composition', 'facet', 'products',
                   'reaction_energy', 'activation_energy', 'equation']:
        assert column in reactions.columns


def test_get_equation():
    assert get_equation('{"COgas": 1, "star": 1}', '{"COstar": 1}') == 'CO(g) + * -> CO*'
