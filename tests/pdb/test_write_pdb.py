# BioPandas
# Author: Sebastian Raschka <mail@sebastianraschka.com>
# License: BSD 3 clause
# Project Website: http://rasbt.github.io/biopandas/
# Code Repository: https://github.com/rasbt/biopandas

import sys

if sys.version_info >= (3, 9):
    import importlib.resources as pkg_resources
else:
    import importlib_resources as pkg_resources

import os
import warnings

import pandas as pd
import pytest

import tests.pdb.data
from biopandas.pdb import PandasPdb

TEST_DATA = pkg_resources.files(tests.pdb.data)

TESTDATA_FILENAME = str(TEST_DATA.joinpath("3eiy.pdb"))
TESTDATA_FILENAME2 = str(TEST_DATA.joinpath("4eiy_anisouchunk.pdb"))
TESTDATA_FILENAME3 = str(TEST_DATA.joinpath("5mtn_multichain.pdb"))
OUTFILE = str(TEST_DATA.joinpath("tmp.pdb"))
OUTFILE_GZ = str(TEST_DATA.joinpath("tmp.pdb.gz"))

hetatm = ""
with open(TESTDATA_FILENAME, "r") as f:
    for line in f:
        if line.startswith("HETATM"):
            hetatm += line

with open(TESTDATA_FILENAME2, "r") as f:
    four_eiy = f.read()


def test_defaults():
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME)
    ppdb.to_pdb(path=OUTFILE, records=None)
    with open(TESTDATA_FILENAME, "r") as f:
        f1 = f.read()
    with open(OUTFILE, "r") as f:
        f2 = f.read()
    assert f1 == f2
    os.remove(OUTFILE)


def test_nonexpected_column():
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME)
    ppdb.df["HETATM"]["test"] = pd.Series("test", index=ppdb.df["HETATM"].index)
    with warnings.catch_warnings(record=True) as w:
        ppdb.to_pdb(path=OUTFILE, records=["HETATM"])
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    os.remove(OUTFILE)
    assert f1 == hetatm


def test_records():
    """Test private _read_pdb."""
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME)
    ppdb.to_pdb(path=OUTFILE, records=["HETATM"])
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    os.remove(OUTFILE)
    assert f1 == hetatm


def test_anisou():
    """Test writing ANISOU entries."""
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME2)
    ppdb.to_pdb(path=OUTFILE, records=None)
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    os.remove(OUTFILE)
    assert f1 == four_eiy


def test_anisou_with_model_id():
    """Test writing ANISOU entries after labelling models."""
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME2)
    ppdb.label_models()
    assert "model_id" in ppdb.df["ANISOU"].columns
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        ppdb.to_pdb(path=OUTFILE, records=None)
    assert not any("model_id" in str(x.message) for x in w)
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    os.remove(OUTFILE)
    assert f1 == four_eiy


def test_anisou_nonexpected_column():
    """Test that unexpected ANISOU columns are skipped with a warning."""
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME2)
    ppdb.df["ANISOU"]["test"] = 1
    with pytest.warns(UserWarning, match="Column test is not an expected"):
        ppdb.to_pdb(path=OUTFILE, records=None)
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    os.remove(OUTFILE)
    assert f1 == four_eiy


def test_add_remark():
    """Test adding a REMARK entry."""
    # Add remark
    code = 3
    remark1 = "THIS IS A HIGHLY IMPORTANT FREE-TEXT REMARK WHICH IS EXACTLY 80 CHARACTERS LONG."
    remark2 = ""
    remark3 = "THIS IS A NEXT MULTI-LINE INDENTED REMARK\n FOLLOWING THE BLANK REMARK."
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME)
    n_atoms = len(ppdb.df["ATOM"])
    ppdb.add_remark(code, remark1)
    ppdb.add_remark(code, remark2)
    ppdb.add_remark(code, remark3, 5)
    ppdb.to_pdb(path=OUTFILE)

    # Test modified file contains remarks
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    expected_substr = (
        "REMARK   3  OTHER REFINEMENT REMARKS: HYDROGENS HAVE BEEN ADDED IN THE RIDING   \n"
        "REMARK   3  POSITIONS                                                           \n"
        "REMARK   3 THIS IS A HIGHLY IMPORTANT FREE-TEXT REMARK WHICH IS EXACTLY 80      \n"
        "REMARK   3 CHARACTERS LONG.                                                     \n"
        "REMARK   3                                                                      \n"
        "REMARK   3      THIS IS A NEXT MULTI-LINE INDENTED REMARK                       \n"
        "REMARK   3      FOLLOWING THE BLANK REMARK.                                     \n"
        "REMARK   4                                                                      \n"
    )
    assert expected_substr in f1

    # Test number of atoms remained the same
    ppdb = PandasPdb()
    ppdb.read_pdb(OUTFILE)
    os.remove(OUTFILE)
    assert len(ppdb.df["ATOM"]) == n_atoms


def test_introduce_remark():
    """Test introducing a REMARK entry to the file with no remarks."""
    # Add remark
    code = 3
    remark = "THIS IS A HIGHLY IMPORTANT FREE-TEXT REMARK WHICH IS EXACTLY 80 CHARACTERS LONG."
    indent = 1
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME3)
    n_atoms = len(ppdb.df["ATOM"])
    ppdb.add_remark(code, remark, indent)
    ppdb.to_pdb(path=OUTFILE)

    # Test modified file starts with new remark
    with open(OUTFILE, "r") as f:
        f1 = f.read()
    expected_prefix = (
        "REMARK   3  THIS IS A HIGHLY IMPORTANT FREE-TEXT REMARK WHICH IS EXACTLY 80     \n"
        "REMARK   3  CHARACTERS LONG.                                                    \n"
    )
    assert f1.startswith(expected_prefix)

    # Test number of atoms remained the same
    ppdb = PandasPdb()
    ppdb.read_pdb(OUTFILE)
    os.remove(OUTFILE)
    assert len(ppdb.df["ATOM"]) == n_atoms


def test_add_remark_after_last_remark(tmp_path):
    """A remark with the highest code goes after the last REMARK, not at EOF."""
    atom = (
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000"
        "  1.00 10.00           C  \n"
    )
    lines = ["HEADER    TEST\n", "REMARK   2 RESOLUTION.\n", atom, "END\n"]
    ppdb = PandasPdb().read_pdb_from_list(lines)
    ppdb.add_remark(3, "FIRST")
    ppdb.add_remark(950, "SECOND")
    ppdb.to_pdb(tmp_path / "remarks.pdb")
    written = (tmp_path / "remarks.pdb").read_text().splitlines()
    assert [line.rstrip() for line in written] == [
        "HEADER    TEST",
        "REMARK   2 RESOLUTION.",
        "REMARK   3 FIRST",
        "REMARK 950 SECOND",
        atom.rstrip(),
        "END",
    ]


@pytest.mark.skipif(
    sys.platform == "win32",
    reason="Windows CI cert store triggers ssl.SSLError: [ASN1: NOT_ENOUGH_DATA]",
)
def test_b_factor_shift():
    """Test b_factor shifting one white space when saving the fetched pdb."""
    ppdb = PandasPdb()
    ppdb.fetch_pdb("2e28")
    ppdb.to_pdb(path=OUTFILE, records=None)
    tmp_df = ppdb.read_pdb(path=OUTFILE).df["ATOM"]
    os.remove(OUTFILE)
    assert tmp_df[
        tmp_df["element_symbol"].isnull() | (tmp_df["element_symbol"] == "")
    ].empty
    assert not tmp_df[tmp_df["blank_4"].isnull() | (tmp_df["blank_4"] == "")].empty


def test_to_pdb_stream():
    """Test public write_pdb_stream"""
    ppdb = PandasPdb()
    ppdb.read_pdb(TESTDATA_FILENAME)
    stream = ppdb.to_pdb_stream()

    lines_to_check = open(TESTDATA_FILENAME).read().split("\n")
    lines_to_check = [
        line for line in lines_to_check if line.startswith(("ATOM", "HETATM"))
    ]
    lines_to_check.append("")

    source_pdb = "\n".join(lines_to_check)
    assert stream.read() == source_pdb


def test_wide_coordinates():
    """Test that coordinates with four digits do not shift other columns."""
    ppdb = PandasPdb().read_pdb(TESTDATA_FILENAME)
    ppdb.df["ATOM"].loc[0, ["x_coord", "y_coord"]] = [1234.567, -1234.567]
    ppdb.df["HETATM"].loc[0, "z_coord"] = 1000.0
    ppdb.to_pdb(path=OUTFILE, records=["ATOM", "HETATM"])
    with open(OUTFILE, "r") as f:
        written = f.read()
    os.remove(OUTFILE)
    assert written == ppdb.to_pdb_stream().read()

    lines = written.split("\n")
    atom = next(line for line in lines if line.startswith("ATOM"))
    # the 9 characters of the negative number leave no room for a separator
    assert atom[30:47] == "1234.567-1234.567"
    hetatm = next(line for line in lines if line.startswith("HETATM"))
    assert hetatm[46:54] == "1000.000"
    assert len(hetatm) == 80


def test_charge_roundtrip():
    """Test writing and reading back charge notation."""
    import sys
    if sys.version_info >= (3, 9):
        import importlib.resources as pkg_resources
    else:
        import importlib_resources as pkg_resources
    import tests.pdb.data
    from biopandas.pdb import PandasPdb
    import os
    
    TEST_DATA = pkg_resources.files(tests.pdb.data)
    charged_file = str(TEST_DATA.joinpath("charged_atoms.pdb"))
    outfile = str(TEST_DATA.joinpath("tmp_charged.pdb"))
    
    ppdb = PandasPdb()
    ppdb.read_pdb(charged_file)
    ppdb.to_pdb(outfile)
    
    # Verify written notation
    with open(outfile, "r") as f:
        lines = [l for l in f if l.startswith(("ATOM", "ANISOU"))]
    
    # ATOM line 3 (index 2): OE2 GLU should have '1-'
    assert lines[2][78:80] == "1-", f"Expected '1-', got '{lines[2][78:80]}'"
    # ATOM line 4 (index 3): NZ LYS should have '1+'
    assert lines[3][78:80] == "1+", f"Expected '1+', got '{lines[3][78:80]}'"
    # ATOM line 5 (index 4): FE HEM should have '2+'
    assert lines[4][78:80] == "2+", f"Expected '2+', got '{lines[4][78:80]}'"
    # ANISOU line 1: should have '1-'
    assert lines[5][78:80] == "1-"
    # ANISOU line 2: should have '1+'
    assert lines[6][78:80] == "1+"
    
    # Round-trip: read back
    ppdb2 = PandasPdb()
    ppdb2.read_pdb(outfile)
    assert ppdb2.df["ATOM"].loc[2, "charge"] == -1.0
    assert ppdb2.df["ATOM"].loc[3, "charge"] == 1.0
    assert ppdb2.df["ATOM"].loc[4, "charge"] == 2.0
    
    os.remove(outfile)


@pytest.mark.parametrize("segment_id", ["", "A", "PRO", "PROA"])
def test_segment_id_columns(segment_id, tmp_path):
    line = (
        "ATOM      1  N   MET A   1      26.000  13.000   4.000"
        "  1.00 20.00      %-4s N  " % segment_id
    )
    ppdb = PandasPdb().read_pdb_from_list([line + "\n"])
    outfile = str(tmp_path / "segid.pdb")
    ppdb.to_pdb(path=outfile, records=["ATOM"])
    with open(outfile, "r") as f:
        assert f.read().splitlines() == [line]
    assert ppdb.to_pdb_stream(records=["ATOM"]).read().splitlines() == [line]
