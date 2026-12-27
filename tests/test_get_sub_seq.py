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

from propy.GetSubSeq import GetSubSequence


def test_main() -> None:
    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
    subseq = GetSubSequence(protein, ToAA="D", window=10)
    print(subseq)
    print(len(subseq))
    # print(len(subseq[0]))


def test_unknown_central_amino_acid_falls_back_to_second_residue() -> None:
    """The second residue of the protein is used if ToAA is not an amino acid."""
    protein = "ACDEFCGHI"
    result = GetSubSequence(protein, ToAA="X", window=1)
    assert result == ["ACD", "FCG"]
    assert result == GetSubSequence(protein, ToAA="C", window=1)


@pytest.mark.parametrize(
    ("window", "expected"),
    [
        pytest.param(0, ["S", "S"], id="only-the-residue"),
        pytest.param(1, ["ASA", "CSD"], id="touches-both-ends"),
        pytest.param(2, [], id="exceeds-both-ends"),
    ],
)
def test_only_complete_sub_sequences_are_returned(
    window: int, expected: list[str]
) -> None:
    """A sub-sequence that would exceed the start or end of the protein is left out."""
    assert GetSubSequence("ASACSD", ToAA="S", window=window) == expected
