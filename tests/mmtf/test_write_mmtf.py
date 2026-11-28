import os
import sys
import unittest
from collections import Counter

if sys.version_info >= (3, 9):
    import importlib.resources as pkg_resources
else:
    import importlib_resources as pkg_resources

import pandas as pd
import pytest
from mmtf import parse, parse_gzip
from pandas.testing import assert_frame_equal

import tests.mmtf.data
from biopandas.mmtf.pandas_mmtf import PandasMmtf, write_mmtf

TEST_DATA = pkg_resources.files(tests.mmtf.data)

LOCAL_MMTF_FILES = [
    "1ehz.mmtf",
    "1t48.mmtf",
    "1t49.mmtf",
    "2d7t.mmtf",
    "2jyf.mmtf",
    "3eiy.mmtf",
    "3eiy.mmtf.gz",
    "4CUP.mmtf",
    "4eiy.mmtf",
    "5mtn.mmtf",
]

# Protein structures; the writer does not assign codes to nucleotides.
PROTEIN_MMTF_FILES = [
    "1t48.mmtf",
    "1t49.mmtf",
    "2d7t.mmtf",
    "3eiy.mmtf",
    "4CUP.mmtf",
    "4eiy.mmtf",
    "5mtn.mmtf",
]


def _group_codes(mmtf_obj):
    """Return the (group name, single letter code) of every group."""
    return [
        (
            mmtf_obj.group_list[i]["groupName"],
            mmtf_obj.group_list[i]["singleLetterCode"],
        )
        for i in mmtf_obj.group_type_list
    ]


@unittest.skip(reason="PDB No longer serves MMTF files.")
def test_write_mmtf_bp():
    PDB_CODES = [
        "4hhb",
        "3eiy",
        "1t48",
        "1ehz",
        "4ggb",
        "1bxa",
        "1cbn",
        "1rcf",
    ]
    for pdb in PDB_CODES:
        pm1 = PandasMmtf().fetch_mmtf(pdb)
        pm1.to_mmtf("test.mmtf")
        assert os.path.exists("test.mmtf")

        pm2 = PandasMmtf().read_mmtf("test.mmtf")
        assert_frame_equal(
            pm1.df["ATOM"].reset_index(drop=True),
            pm2.df["ATOM"].reset_index(drop=True),
        )
        assert_frame_equal(
            pm1.df["HETATM"].reset_index(drop=True),
            pm2.df["HETATM"].reset_index(drop=True),
        )

    os.remove("test.mmtf")


@unittest.skip(reason="PDB No longer serves MMTF files.")
def test_write_mmtf():
    PDB_CODES = [
        "4hhb",
        "3eiy",
        "1t48",
        "1ehz",
        "4ggb",
        "1bxa",
        "1cbn",
        "1rcf",
    ]
    for pdb in PDB_CODES:
        pm1 = PandasMmtf().fetch_mmtf(pdb)
        write_mmtf(pd.concat([pm1.df["ATOM"], pm1.df["HETATM"]]), "test.mmtf")
        assert os.path.exists("test.mmtf")

        pm2 = PandasMmtf().read_mmtf("test.mmtf")
        assert_frame_equal(
            pm1.df["ATOM"].reset_index(drop=True),
            pm2.df["ATOM"].reset_index(drop=True),
        )
        assert_frame_equal(
            pm1.df["HETATM"].reset_index(drop=True),
            pm2.df["HETATM"].reset_index(drop=True),
        )

    os.remove("test.mmtf")


@pytest.mark.parametrize("filename", LOCAL_MMTF_FILES)
def test_write_mmtf_roundtrip_local(filename, tmp_path):
    pm1 = PandasMmtf().read_mmtf(str(TEST_DATA.joinpath(filename)))
    out = str(tmp_path / "out.mmtf")
    pm1.to_mmtf(out)

    pm2 = PandasMmtf().read_mmtf(out)
    for record in ("ATOM", "HETATM"):
        assert_frame_equal(
            pm1.df[record].reset_index(drop=True),
            pm2.df[record].reset_index(drop=True),
        )


@pytest.mark.parametrize("filename", PROTEIN_MMTF_FILES)
def test_write_mmtf_single_letter_codes(filename, tmp_path):
    path = str(TEST_DATA.joinpath(filename))
    original = (parse_gzip if path.endswith(".gz") else parse)(path)
    out = str(tmp_path / "out.mmtf")
    PandasMmtf().read_mmtf(path).to_mmtf(out)

    written = _group_codes(parse(out))
    # The writer may order groups differently, so compare as multisets.
    assert Counter(written) == Counter(_group_codes(original))


def test_write_mmtf_single_letter_codes_3eiy(tmp_path):
    out = str(tmp_path / "out.mmtf")
    PandasMmtf().read_mmtf(str(TEST_DATA.joinpath("3eiy.mmtf"))).to_mmtf(out)

    codes = dict(_group_codes(parse(out)))
    assert codes["SER"] == "S"
    assert codes["VAL"] == "V"
    assert codes["LYS"] == "K"
    assert codes["HOH"] == "?"
    assert codes["POP"] == "?"
