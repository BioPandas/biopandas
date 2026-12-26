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

import pandas as pd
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

    PDB files also count TER records in the atom serial numbers (see
    test_serial_numbers), and the formal charges are missing in the PDB test
    files.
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


def _read_3eiy():
    pmmtf = PandasMmtf().read_mmtf(TESTDATA_FILENAME)
    pmmtf._df = {r: pmmtf.df[r].copy() for r in pmmtf.df}
    return pmmtf


@pytest.mark.parametrize(
    "mmtf_file, pdb_file",
    [("3eiy.mmtf", "3eiy.pdb"), ("2jyf.mmtf", "2jyf.pdb")],
)
def test_serial_numbers(mmtf_file, pdb_file, tmp_path):
    outfile = str(tmp_path / "out.pdb")
    PandasMmtf().read_mmtf(str(MMTF_DATA.joinpath(mmtf_file))).to_pdb(outfile)

    # number the atoms of the PDB file again, without the TER records
    expected, serial = [], 0
    for line in _read_lines(str(PDB_DATA.joinpath(pdb_file))):
        if line.startswith("MODEL"):
            serial = 0
        elif line.startswith(("ATOM", "HETATM")):
            serial += 1
            expected.append(serial)
    written = [
        int(line[6:11])
        for line in _read_lines(outfile)
        if line.startswith(("ATOM", "HETATM"))
    ]
    assert written == expected


@pytest.mark.parametrize(
    "column, value",
    [
        ("chain_id", "AA"),
        ("atom_number", 100000),
        ("residue_number", 10000),
        ("residue_name", "A1BCD"),
        ("x_coord", -1234.567),
        ("b_factor", 1000.0),
    ],
)
def test_too_wide_value(column, value, tmp_path):
    outfile = tmp_path / "out.pdb"
    outfile.write_text("existing file")
    pmmtf = _read_3eiy()
    pmmtf.df["ATOM"][column] = value
    with pytest.raises(ValueError, match="%s .* does not fit" % column):
        pmmtf.to_pdb(str(outfile))
    assert outfile.read_text() == "existing file"


def test_widest_values(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    values = {
        "atom_number": 99999,
        "residue_number": -999,
        "x_coord": 9999.999,
        "y_coord": -999.999,
        "occupancy": 100.0,
        "b_factor": 999.99,
    }
    pmmtf = _read_3eiy()
    for column in values:
        pmmtf.df["ATOM"][column] = values[column]
    pmmtf.to_pdb(outfile, records=["ATOM"])
    atom = PandasPdb().read_pdb(outfile).df["ATOM"]
    for column in values:
        assert (atom[column] == values[column]).all()


def test_no_model_id_column(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = _read_3eiy()
    pmmtf.to_pdb(outfile)
    expected = _read_lines(outfile)

    for r in pmmtf.df:
        del pmmtf.df[r]["model_id"]
    pmmtf.to_pdb(outfile)
    assert _read_lines(outfile) == expected


def test_missing_model_id_values(tmp_path):
    outfile = tmp_path / "out.pdb"
    outfile.write_text("existing file")
    pmmtf = PandasMmtf().read_mmtf(str(MMTF_DATA.joinpath("2jyf.mmtf")))
    atom = pmmtf.df["ATOM"]
    new = atom.iloc[:3].assign(model_id=float("nan"))
    pmmtf.df["ATOM"] = pd.concat([atom, new])
    with pytest.raises(ValueError, match="3 atoms have no model_id"):
        pmmtf.to_pdb(str(outfile))
    assert outfile.read_text() == "existing file"


def test_repeated_atom_numbers(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = _read_3eiy()
    pmmtf.to_pdb(outfile)
    chain_a = _read_lines(outfile)

    for r in pmmtf.df:
        copy = pmmtf.df[r].assign(chain_id="B")
        pmmtf.df[r] = pd.concat([pmmtf.df[r], copy])
    pmmtf.to_pdb(outfile)
    chain_b = [line[:21] + "B" + line[22:] for line in chain_a]
    assert _read_lines(outfile) == chain_a + chain_b


def test_segment_id_in_one_record(tmp_path):
    outfile = str(tmp_path / "out.pdb")
    pmmtf = _read_3eiy()
    pmmtf.df["ATOM"]["segment_id"] = "SEGA"
    pmmtf.to_pdb(outfile)
    ppdb = PandasPdb().read_pdb(outfile)
    assert set(ppdb.df["ATOM"]["segment_id"]) == {"SEGA"}
    assert set(ppdb.df["HETATM"]["segment_id"]) == {""}


@pytest.mark.parametrize("records", [None, ["ATOM", "HETATM"]])
def test_dataframes_from_pandas_pdb(records, tmp_path):
    outfile = str(tmp_path / "out.pdb")
    expected = str(tmp_path / "expected.pdb")
    ppdb = PandasPdb().read_pdb(str(PDB_DATA.joinpath("3eiy.pdb")))
    ppdb.to_pdb(expected, records=records)

    pmmtf = PandasMmtf()
    pmmtf._df = ppdb.df
    pmmtf.to_pdb(outfile, records=records)
    with open(outfile) as f, open(expected) as g:
        assert f.read() == g.read()
