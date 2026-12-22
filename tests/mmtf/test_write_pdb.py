# BioPandas
# License: BSD 3 clause
# Project Website: http://rasbt.github.io/biopandas/
# Code Repository: https://github.com/rasbt/biopandas

import gzip
import sys

if sys.version_info >= (3, 9):
    import importlib.resources as pkg_resources
else:
    import importlib_resources as pkg_resources

import pytest

import tests.mmtf.data
import tests.pdb.data
from biopandas.mmtf import PandasMmtf
from biopandas.pdb import PandasPdb

MMTF_DATA = pkg_resources.files(tests.mmtf.data)
PDB_DATA = pkg_resources.files(tests.pdb.data)
TESTDATA_FILENAME = str(MMTF_DATA.joinpath("3eiy.mmtf"))


def _read_lines(path):
    records = ("ATOM", "HETATM", "MODEL", "ENDMDL")
    with open(path, "r") as f:
        return [
            line.rstrip("\n") for line in f if line.startswith(records)
        ]


def _without_serial_and_charge(line):
    """Remove the fields in which the MMTF and PDB test files differ.

    PDB files also count TER records in the atom serial numbers, and the
    formal charges are missing in the PDB test files.
    """
    if line.startswith(("ATOM", "HETATM")):
        return line[:6] + line[11:78]
    return line


@pytest.mark.parametrize(
    "mmtf_file, pdb_file",
    [
        ("3eiy.mmtf", "3eiy.pdb"),
        ("5mtn.mmtf", "5mtn_multichain.pdb"),
        ("2jyf.mmtf", "2jyf.pdb"),  # 10 models
    ],
)
def test_same_lines_as_pdb_file(mmtf_file, pdb_file, tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = PandasMmtf().read_mmtf(str(MMTF_DATA.joinpath(mmtf_file)))
    pmmtf.to_pdb(outfile)

    written = _read_lines(outfile)
    expected = _read_lines(str(PDB_DATA.joinpath(pdb_file)))
    assert {len(line) for line in written} == {80}
    assert [_without_serial_and_charge(line) for line in written] == [
        _without_serial_and_charge(line) for line in expected
    ]


def test_read_written_file(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = PandasMmtf().read_mmtf(TESTDATA_FILENAME)
    before = {r: pmmtf.df[r].copy() for r in pmmtf.df}
    pmmtf.to_pdb(outfile)

    ppdb = PandasPdb().read_pdb(outfile)
    for r in ("ATOM", "HETATM"):
        # the DataFrames are not modified by writing them
        assert pmmtf.df[r].equals(before[r])
        for c in ("atom_number", "residue_number", "chain_id", "x_coord"):
            assert ppdb.df[r][c].tolist() == pmmtf.df[r][c].tolist()
        charges = ppdb.df[r]["charge"].fillna(0)
        assert charges.tolist() == pmmtf.df[r]["charge"].tolist()


def test_records_and_gz(tmp_path):
    outfile = str(tmp_path / "out.pdb.gz")
    pmmtf = PandasMmtf().read_mmtf(TESTDATA_FILENAME)
    pmmtf.to_pdb(outfile, records=["HETATM"], gz=True, append_newline=False)
    with gzip.open(outfile, "rt") as f:
        lines = f.read().split("\n")
    assert len(lines) == len(pmmtf.df["HETATM"])
    assert all(line.startswith("HETATM") for line in lines)


def test_single_model_of_ensemble(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = PandasMmtf().read_mmtf(str(MMTF_DATA.joinpath("2jyf.mmtf")))
    model = pmmtf.get_model(2)
    model.to_pdb(outfile)
    lines = _read_lines(outfile)
    assert len(lines) == len(model.df["ATOM"]) + len(model.df["HETATM"])
    assert all(line.startswith(("ATOM", "HETATM")) for line in lines)


def test_wide_coordinates(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = PandasMmtf().read_mmtf(TESTDATA_FILENAME)
    atom = pmmtf.df["ATOM"].copy()
    atom["x_coord"] = 1234.567
    atom["y_coord"] = -123.456
    pmmtf.df["ATOM"] = atom
    pmmtf.to_pdb(outfile, records=["ATOM"])
    for line in _read_lines(outfile):
        assert line[30:46] == "1234.567-123.456"
        assert len(line) == 80


def test_unexpected_column(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = PandasMmtf().read_mmtf(TESTDATA_FILENAME)
    pmmtf.to_pdb(outfile)
    expected = _read_lines(outfile)

    pmmtf.df["ATOM"] = pmmtf.df["ATOM"].assign(test="test")
    with pytest.warns(UserWarning, match="Column test is not an expected"):
        pmmtf.to_pdb(outfile)
    assert _read_lines(outfile) == expected
