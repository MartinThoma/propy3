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

from io import BytesIO
from pathlib import Path
from typing import Any

import pytest

from propy import GetProteinFromUniprot
from propy.GetProteinFromUniprot import GetProteinSequence, GetProteinSequenceFromTxt

ENTRIES = {
    "P00001": b">sp|P00001|FIRST First protein\nACDEF\nGHIKL\n",
    "P00002": b">sp|P00002|SECOND Second protein\nMNPQR\n",
}


@pytest.fixture
def _local_uniprot(monkeypatch: pytest.MonkeyPatch) -> None:
    """Answer requests to UniProt with local entries."""

    def open_entry(url: str) -> Any:
        prefix, suffix = "https://rest.uniprot.org/uniprotkb/", ".fasta"
        assert url.startswith(prefix)
        assert url.endswith(suffix)
        return BytesIO(ENTRIES[url[len(prefix) : -len(suffix)]])

    monkeypatch.setattr(GetProteinFromUniprot, "urlopen", open_entry)


@pytest.mark.usefixtures("_local_uniprot")
def test_sequence_lines_are_joined() -> None:
    """The sequence of a UniProt entry is returned without header and line breaks."""
    assert GetProteinSequence("P00001") == "ACDEFGHIKL"


@pytest.mark.usefixtures("_local_uniprot")
def test_sequences_of_id_file_are_saved(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """The sequences for a file with IDs are saved with one sequence per line."""
    (tmp_path / "ids.txt").write_text("P00001\n\n  P00002  \n")

    result = GetProteinSequenceFromTxt(str(tmp_path), "ids.txt", "sequences.txt")

    assert result == 0
    assert (tmp_path / "sequences.txt").read_text() == "ACDEFGHIKL\nMNPQR\n"
    line = "-" * 80
    assert capsys.readouterr().out.splitlines() == [
        line,
        "The 1 protein sequence has been downloaded!",
        "ACDEFGHIKL",
        line,
        line,
        "The 2 protein sequence has been downloaded!",
        "MNPQR",
        line,
    ]
