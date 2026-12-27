# propy3, formerly protpy, is a Python package to compute protein descriptors
# Copyright (C) 2012 Dongsheng Cao and Yizeng Liang, oriental-cds@163.com
# Copyright (C) 2020-2022 Martin Thoma

# This program is free software; you can redistribute it and/or
# modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation; in version 2
# of the License.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program; if not, write to the Free Software
# Foundation, Inc., 51 Franklin Street, Fifth Floor,
# Boston, MA  02110-1301, USA.

from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

from propy import AAIndex, AALetter
from propy.AAIndex import GetAAIndex1, GetAAIndex23
from propy.PyPro import GetProDes

HEADER = (
    "I    A/L     R/K     N/M     D/F     C/P     Q/S     E/T     G/W     H/Y     I/V"
)

PROPERTY_ENTRY = f"""H TEST000001
D Size of the side chain
R PMID:1
A Doe, J.
T A study of volume
J Journal 1, 1-2 (2000)
* A comment
C OTHER00001    0.900
{HEADER}
    1.      2.      3.      4.      5.      6.      7.      8.      9.     10.
   11.     12.     13.     14.     15.     16.     17.     18.     19.     20.
//
"""

TRIANGULAR_MATRIX_ENTRY = """H TEST000002
D Distances
T Pairs
M rows = AR, cols = AR
    1.
    2.      4.
//
"""

FULL_MATRIX_ENTRY = """H TEST000003
D Contacts
T Pairs
M rows = AR, cols = AR
    1.      2.
    3.      8.
//
"""


@pytest.fixture(autouse=True)
def _empty_index(monkeypatch: pytest.MonkeyPatch) -> None:
    """Isolate the tests from entries that other tests have loaded."""
    monkeypatch.setattr(AAIndex, "_aaindex", {})


def load_entry(
    directory: Path, content: str, record_type: type[AAIndex.Record] = AAIndex.Record
) -> AAIndex.Record:
    """Load an index file with a single entry and return its record."""
    path = directory / "entries"
    path.write_text(content, encoding="utf-8")
    AAIndex.init_from_file(str(path), record_type)
    (record,) = AAIndex._aaindex.values()
    return record


def test_bundled_property_covers_all_amino_acids() -> None:
    """A bundled aaindex1 entry has a value for each amino acid."""
    values = GetAAIndex1("KRIW790103", path=None)
    assert list(values) == AALetter
    assert values["A"] == 27.5
    assert values["W"] == 145.5


@pytest.mark.parametrize("name", ["TANS760101", "GRAR740104"])
def test_bundled_matrix_covers_all_pairs(name: str) -> None:
    """A bundled matrix has a value for each pair of amino acids in any order."""
    values = GetAAIndex23(name, path=None)
    assert len(values) == 400
    assert None not in values.values()
    assert values["AR"] == values["RA"]


def test_get_loads_bundled_entries_on_first_use() -> None:
    """An entry can be requested without initializing the index first."""
    assert AAIndex.get("KRIW790103").key == "KRIW790103"


@pytest.mark.parametrize(
    ("index", "loaded"),
    [
        pytest.param("1", {"KRIW790103"}, id="properties"),
        pytest.param("2", {"GRAR740104"}, id="mutation-matrices"),
        pytest.param("3", {"TANS760101"}, id="contact-potentials"),
        pytest.param("", set(), id="nothing"),
    ],
)
def test_init_loads_selected_files_only(index: str, loaded: set[str]) -> None:
    """Only the selected aaindex files are loaded."""
    AAIndex.init(index=index)
    names = {"KRIW790103", "GRAR740104", "TANS760101"}
    assert names & set(AAIndex._aaindex) == loaded


def test_missing_file_is_downloaded(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A missing aaindex file is downloaded into the given directory."""
    urls = []

    def write_entry(url: str, filename: str) -> tuple[str, None]:
        urls.append(url)
        Path(filename).write_text(PROPERTY_ENTRY, encoding="utf-8")
        return filename, None

    monkeypatch.setattr(AAIndex, "urlretrieve", write_entry)

    AAIndex.init(path=str(tmp_path), index="1")
    AAIndex.init(path=str(tmp_path), index="1")

    assert urls == ["https://www.genome.jp/ftp/db/community/aaindex/aaindex1"]
    assert (tmp_path / "aaindex1").exists()
    assert AAIndex.get("TEST000001")["R"] == 2.0


@pytest.mark.parametrize(
    ("get_values", "name", "key"),
    [
        pytest.param(GetAAIndex1, "TEST000001", "R", id="property"),
        pytest.param(GetAAIndex23, "TEST000002", "AR", id="matrix"),
        pytest.param(GetProDes("A").GetAAindex1, "TEST000001", "R", id="GetAAindex1"),
        pytest.param(
            GetProDes("A").GetAAindex23, "TEST000002", "AR", id="GetAAindex23"
        ),
    ],
)
def test_entries_are_read_from_the_given_directory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    get_values: Callable[..., Any],
    name: str,
    key: str,
) -> None:
    """The aaindex files are read from the given path, by default the current one."""
    (tmp_path / "aaindex1").write_text(PROPERTY_ENTRY, encoding="utf-8")
    (tmp_path / "aaindex2").write_text(TRIANGULAR_MATRIX_ENTRY, encoding="utf-8")
    (tmp_path / "aaindex3").write_text(FULL_MATRIX_ENTRY, encoding="utf-8")
    assert get_values(name, path=str(tmp_path))[key] == 2.0

    AAIndex._aaindex.clear()
    monkeypatch.chdir(tmp_path)
    assert get_values(name)[key] == 2.0


def test_all_fields_of_an_entry_are_parsed(tmp_path: Path) -> None:
    """The description, publication, correlations and values of an entry are read."""
    record = load_entry(tmp_path, PROPERTY_ENTRY)
    assert record.key == "TEST000001"
    assert record.desc == "Size of the side chain\n"
    assert record.ref == "PMID:1\n"
    assert record.authors == "Doe, J.\n"
    assert record.title == "A study of volume\n"
    assert record.journal == "Journal 1, 1-2 (2000)\n"
    assert record.comment == "A comment\n"
    assert record.correlated == {"OTHER00001": 0.9}
    assert record["A"] == 1.0
    assert record["V"] == 20.0
    assert str(record) == "Record(TEST000001: Size of the side chain)"


@pytest.mark.parametrize(
    ("last_values", "median"),
    [
        pytest.param("18.     19.     20.", 10.5, id="even-number-of-values"),
        pytest.param("18.     19.     NA ", 10.0, id="one-missing-value"),
        pytest.param("NA      NA      NA ", 9.0, id="three-missing-values"),
        pytest.param("18.     19.      0.", 9.5, id="zero-is-a-value"),
    ],
)
def test_median_of_property(tmp_path: Path, last_values: str, median: float) -> None:
    """The median of a property ignores missing values, but not zeros."""
    entry = PROPERTY_ENTRY.replace("18.     19.     20.", last_values)
    record = load_entry(tmp_path, entry)
    assert record.median() == median


@pytest.mark.parametrize(
    ("entry", "median"),
    [
        pytest.param(TRIANGULAR_MATRIX_ENTRY, 2.0, id="odd-number-of-values"),
        pytest.param(FULL_MATRIX_ENTRY, 2.5, id="even-number-of-values"),
        pytest.param(FULL_MATRIX_ENTRY.replace("8.", "0."), 1.5, id="zero-is-a-value"),
        pytest.param(
            FULL_MATRIX_ENTRY.replace("8.", "NA"), 2.0, id="missing-value-is-ignored"
        ),
        pytest.param(
            FULL_MATRIX_ENTRY.replace("AR", "ARN").replace(
                "    3.      8.", "    3.      4.\n    5."
            ),
            3.0,
            id="five-values",
        ),
    ],
)
def test_median_of_matrix(tmp_path: Path, entry: str, median: float) -> None:
    """The median of a matrix considers the values of all rows, including zeros."""
    record = load_entry(tmp_path, entry, AAIndex.MatrixRecord)
    assert record.median() == median


def test_triangular_matrix_is_symmetric(tmp_path: Path) -> None:
    """A pair that a triangular matrix does not contain is looked up in reverse."""
    record = load_entry(tmp_path, TRIANGULAR_MATRIX_ENTRY, AAIndex.MatrixRecord)
    assert record["RA"] == 2.0
    assert record["AR"] == 2.0


def test_default_is_returned_for_unknown_amino_acid(tmp_path: Path) -> None:
    """A letter that is not part of a property gives the default value."""
    record = load_entry(tmp_path, PROPERTY_ENTRY)
    assert record.get("X") is None
    assert record.get("X", d=0.5) == 0.5


def test_fields_with_several_lines_are_complete(tmp_path: Path) -> None:
    """All lines of a field are kept, no matter if they repeat the field letter."""
    entry = """H TEST000004
D Size of
  the side chain
R PMID:1
R PMID:2
A Doe, J. and
  Roe, R.
T A study
  of volume
J Journal 1,
  1-2 (2000)
* A comment
* Another comment
C OTHER00001    0.900  OTHER00002   -0.800
  OTHER00003    0.700
//
"""
    record = load_entry(tmp_path, entry)
    assert record.desc == "Size of\nthe side chain\n"
    assert record.ref == "PMID:1\nPMID:2\n"
    assert record.authors == "Doe, J. and\nRoe, R.\n"
    assert record.title == "A study\nof volume\n"
    assert record.journal == "Journal 1,\n1-2 (2000)\n"
    assert record.comment == "A comment\nAnother comment\n"
    assert record.correlated == {
        "OTHER00001": 0.9,
        "OTHER00002": -0.8,
        "OTHER00003": 0.7,
    }


def test_default_is_returned_for_unknown_pair(tmp_path: Path) -> None:
    """A pair that is not part of a matrix gives the default value."""
    record = load_entry(tmp_path, TRIANGULAR_MATRIX_ENTRY, AAIndex.MatrixRecord)
    assert record.get("A", "W") is None
    assert record.get("A", "W", d=0.0) == 0.0


@pytest.mark.parametrize(
    ("pattern", "options", "found"),
    [
        pytest.param("SIDE CHAIN", {}, True, id="description-any-case"),
        pytest.param("Volume", {}, True, id="title-any-case"),
        pytest.param("volume", {"searchtitle": False}, False, id="title-excluded"),
        pytest.param("SIDE CHAIN", {"casesensitive": True}, False, id="case-differs"),
        pytest.param("side chain", {"casesensitive": True}, True, id="case-matches"),
        pytest.param("charge", {}, False, id="no-match"),
    ],
)
def test_search_finds_entries(
    tmp_path: Path, pattern: str, options: dict[str, Any], found: bool
) -> None:
    """Entries can be searched by description and title."""
    record = load_entry(tmp_path, PROPERTY_ENTRY)
    assert AAIndex.search(pattern, **options) == ([record] if found else [])


def test_description_with_several_lines_is_shown_in_one_line(tmp_path: Path) -> None:
    """The text of an entry has no line breaks if its description has several lines."""
    entry = PROPERTY_ENTRY.replace("Size of the", "Size of\nD the")
    record = load_entry(tmp_path, entry)
    assert record.desc == "Size of\nthe side chain\n"
    assert str(record) == "Record(TEST000001: Size of the side chain)"


def test_grep_prints_matching_entries(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """The matching entries are printed with their key and description."""
    load_entry(tmp_path, PROPERTY_ENTRY)
    AAIndex.grep("volume")
    assert capsys.readouterr().out == "Record(TEST000001: Size of the side chain)\n"


@pytest.mark.parametrize(
    "header",
    [
        pytest.param(HEADER.replace("R/K", "K/R"), id="order"),
        pytest.param(HEADER.replace("R/K", "R//K"), id="separator"),
    ],
)
def test_unexpected_amino_acid_order_is_reported(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], header: str
) -> None:
    """A warning names the entry whose columns are not in the expected order."""
    load_entry(tmp_path, PROPERTY_ENTRY.replace(HEADER, header))
    assert (
        capsys.readouterr().out == "Warning: wrong amino acid sequence for TEST000001\n"
    )


@pytest.mark.parametrize(
    ("quiet", "output"),
    [
        pytest.param(True, "", id="quiet"),
        pytest.param(False, 'Warning: line starts with "X "\n', id="verbose"),
    ],
)
def test_unknown_line_type_is_reported_on_request(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], quiet: bool, output: str
) -> None:
    """A line of an unknown type is skipped, with a warning unless it is quiet."""
    path = tmp_path / "entries"
    path.write_text("X unknown\n" + PROPERTY_ENTRY, encoding="utf-8")
    AAIndex._parse(str(path), AAIndex.Record, quiet=quiet)
    assert capsys.readouterr().out == output
    assert AAIndex.get("TEST000001")["A"] == 1.0
