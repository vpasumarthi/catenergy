"""
Read reactions from a local Catalysis-Hub SQLite database (.db file).

This reproduces what CatHub's CathubSQL(filename=...).get_dataframe() returned
for a local file with no filters, using only sqlite3 and pandas. The query, the
column handling and get_equation follow CatHub's cathub/cathubsql.py
(SUNCAT-Center/CatHub, GPL-3.0).
"""

import json
import sqlite3

import pandas as pd

REACTION_QUERY = """SELECT r.*, rs.name, rs.ase_id, p.doi FROM reaction AS r
LEFT JOIN reaction_system AS rs ON r.id = rs.id
LEFT JOIN publication AS p ON r.pub_id = p.pub_id"""


def read_reactions(db_filepath):
    """
    Return one row per reaction from a local Catalysis-Hub database.

    Parameters:
    -----------
    db_filepath : str or pathlib.Path
        Path to the .db file.

    Returns:
    --------
    pandas.DataFrame
        The columns of the `reaction` table (with `id` renamed `reaction_id`),
        `atoms_name` and `atoms_id` as lists of the reaction's structures,
        `doi`, and `equation`. `reactants` and `products` stay JSON strings.
    """
    connection = sqlite3.connect(db_filepath)
    try:
        dataframe = pd.read_sql_query(REACTION_QUERY, connection)
    finally:
        connection.close()
    if len(dataframe) == 0:
        return dataframe

    if 'textsearch' in dataframe.columns:
        dataframe = dataframe.drop(columns=['textsearch'])
    dataframe = dataframe.rename(columns={'id': 'reaction_id',
                                          'name': 'atoms_name',
                                          'ase_id': 'atoms_id'})
    columns_group = {column: 'first' for column in dataframe.columns
                     if column != 'reaction_id'}
    columns_group['atoms_name'] = list
    columns_group['atoms_id'] = list
    dataframe = (dataframe.groupby('reaction_id', as_index=False)
                 .agg(columns_group).reset_index(drop=True))
    dataframe['equation'] = [get_equation(reactants, products)
                             for reactants, products
                             in dataframe[['reactants', 'products']].values]
    return dataframe


def get_equation(reactants, products):
    """Write a reaction equation, such as 'CO(g) + * -> CO*', from JSON sides."""
    r_str = ''
    for j, side in enumerate([reactants, products]):
        if isinstance(side, str):
            side = json.loads(side)
        i = 0
        for name in sorted(side.keys()):
            pf = side[name]
            name = name.replace('gas', '(g)').replace('star', '*')
            if i > 0 and not pf < 0:
                r_str += ' +'
            if pf == 1:
                r_str += ' {}'.format(name)
            elif pf == -1:
                r_str += ' - {}'.format(name)
            elif pf < 0:
                r_str += ' - {}{}'.format(abs(pf), name)
            else:
                r_str += ' {}{}'.format(pf, name)
            i += 1
        if j == 0:
            r_str += ' ->'
    return r_str.lstrip(' ')
