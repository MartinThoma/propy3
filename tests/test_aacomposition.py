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
from itertools import product

import pytest

from propy import AALetter
from propy.AAComposition import (
    CalculateAAComposition,
    CalculateAADipeptideComposition,
    CalculateDipeptideComposition,
    GetSpectrumDict,
    _count_kmers,
)


def test_main() -> None:
    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"

    AAC = CalculateAAComposition(protein)
    print(AAC)
    DIP = CalculateDipeptideComposition(protein)
    print(DIP)
    spectrum = GetSpectrumDict(protein)
    print(spectrum)
    res = CalculateAADipeptideComposition(protein)
    print(len(res))


def test_composition_is_given_in_percent() -> None:
    """The amino acid composition is the percentage of each amino acid."""
    result = CalculateAAComposition("AAC")
    assert list(result) == AALetter
    assert {k: v for k, v in result.items() if v} == {"A": 66.667, "C": 33.333}


@pytest.mark.parametrize(
    ("protein", "expected"),
    [
        pytest.param("ACAD", {"AC": 33.33, "CA": 33.33, "AD": 33.33}, id="different"),
        pytest.param("AAAA", {"AA": 100.0}, id="overlapping"),
        pytest.param("CAAAC", {"CA": 25.0, "AA": 50.0, "AC": 25.0}, id="mixed"),
    ],
)
def test_dipeptide_composition_counts_each_pair_of_neighbours(
    protein: str, expected: dict[str, float]
) -> None:
    """
    The dipeptide composition is the percentage of each pair of neighbours.

    A protein with N residues has N - 1 pairs, which overlap: AAAA has AA three times.
    """
    result = CalculateDipeptideComposition(protein)
    assert list(result) == [first + second for first in AALetter for second in AALetter]
    assert {k: v for k, v in result.items() if v} == expected


@pytest.mark.parametrize(
    ("protein", "expected"),
    [
        pytest.param("ACDA", {"ACD": 1, "CDA": 1}, id="different"),
        pytest.param("AAAAA", {"AAA": 3}, id="overlapping"),
        pytest.param("ACACA", {"ACA": 2, "CAC": 1}, id="overlap-of-one-residue"),
        pytest.param("AC", {}, id="too-short"),
    ],
)
def test_spectrum_counts_each_tripeptide(
    protein: str, expected: dict[str, int]
) -> None:
    """The spectrum counts each tripeptide of a protein, including overlapping ones."""
    result = GetSpectrumDict(protein)
    assert list(result) == ["".join(kmer) for kmer in product(AALetter, repeat=3)]
    assert {k: v for k, v in result.items() if v} == expected


def test_combined_composition_has_all_descriptors() -> None:
    """The combined composition has the values for one, two and three amino acids."""
    result = CalculateAADipeptideComposition("AAAC")
    assert len(result) == 20 + 400 + 8000
    assert {k: v for k, v in result.items() if v} == {
        "A": 75.0,
        "C": 25.0,
        "AA": 66.67,
        "AC": 33.33,
        "AAA": 1,
        "AAC": 1,
    }


def test_kmers_have_the_requested_length() -> None:
    """Only sub-sequences with k residues are counted, not the shorter rest at the end."""
    assert _count_kmers("AAAC", 2) == {"AA": 2, "AC": 1}
