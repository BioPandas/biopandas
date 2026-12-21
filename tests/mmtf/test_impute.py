# BioPandas
# License: BSD 3 clause
# Project Website: http://rasbt.github.io/biopandas/
# Code Repository: https://github.com/rasbt/biopandas


import sys

if sys.version_info >= (3, 9):
    import importlib.resources as pkg_resources
else:
    import importlib_resources as pkg_resources

import tests.mmtf.data
from biopandas.mmtf import PandasMmtf

TEST_DATA = pkg_resources.files(tests.mmtf.data)
TESTDATA_FILENAME = str(TEST_DATA.joinpath("3eiy.mmtf"))


def _read_without_elements():
    pm = PandasMmtf().read_mmtf(TESTDATA_FILENAME)
    for record in ("ATOM", "HETATM"):
        pm.df[record]["element_symbol"] = ""
    return pm


def test_impute_atom():
    pm = _read_without_elements()
    new = pm.impute_element(records=["ATOM"])
    assert (
        new["ATOM"]["element_symbol"].tolist()
        == pm.df["ATOM"]["atom_name"].str[0].tolist()
    )
    assert (new["HETATM"]["element_symbol"] == "").all()
    # The original DataFrames are not modified.
    assert (pm.df["ATOM"]["element_symbol"] == "").all()


def test_impute_hetatm():
    pm = _read_without_elements()
    new = pm.impute_element(records=["HETATM"])
    assert (
        new["HETATM"]["element_symbol"].tolist()
        == pm.df["HETATM"]["atom_name"].str[0].tolist()
    )
    assert (new["ATOM"]["element_symbol"] == "").all()


def test_impute_inplace():
    pm = _read_without_elements()
    pm.impute_element(inplace=True)
    for record in ("ATOM", "HETATM"):
        assert (
            pm.df[record]["element_symbol"].tolist()
            == pm.df[record]["atom_name"].str[0].tolist()
        )
