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
import pytest

from propy.ProCheck import ProteinCheck


def test_main() -> None:
    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDASU"
    print(ProteinCheck(protein))


@pytest.mark.parametrize(
    ("protein", "expected"),
    [
        pytest.param("ACDEF", 5, id="valid"),
        pytest.param("XACDEF", 0, id="unknown-letter-first"),
        pytest.param("ACXDEF", 0, id="unknown-letter-inside"),
        pytest.param("ACDEFX", 0, id="unknown-letter-last"),
    ],
)
def test_check_returns_length_of_valid_protein(protein: str, expected: int) -> None:
    """The sequence check returns the length, or 0 if a letter is no amino acid."""
    assert ProteinCheck(protein) == expected
