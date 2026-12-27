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
from typing import Any

import pytest

from propy import AALetter
from propy import QuasiSequenceOrder as QSO
from propy.QuasiSequenceOrder import GetSequenceOrderCouplingNumberTotal


def test_main() -> None:
    # from propy.QuasiSequenceOrder import GetQuasiSequenceOrderp

    protein = "ELRLRYCAPAGFALLKCNDADYDGFKTNCSNVSVVHCTNLMNTTVTTGLLLNGSYSENRT\
QIWQKHRTSNDSALILLNKHYNLTVTCKRPGNKTVLPVTIMAGLVFHSQKYNLRLRQAWC\
HFPSNWKGAWKEVKEEIVNLPKERYRGTNDPKRIFFQRQWGDPETANLWFNCHGEFFYCK\
MDWFLNYLNNLTVDADHNECKNTSGTKSGNKRAPGPCVQRTYVACHIRSVIIWLETISKK\
TYAPPREGHLECTSTVTGMTVELNYIPKNRTNVTLSPQIESIWAAELDRYKLVEITPIGF\
APTEVRRYTGGHERQKRVPFVVQSQHLLAGILQQQKNLLAAVEAQQQMLKLTIWGVK"
    print(len(protein))
    SCN = GetSequenceOrderCouplingNumberTotal(protein, maxlag=30)
    print(len(SCN))
    for i in SCN:
        print(i, SCN[i])
    #
    #     QSO1=GetQuasiSequenceOrder1(protein,maxlag=30,weight=0.1)
    #     print QSO1
    #     for i in QSO1:
    #         print i, QSO1[i]
    #
    #     QSO2=GetQuasiSequenceOrder2(protein,maxlag=30,weight=0.1)
    #     print QSO2
    #     for i in QSO2:
    #         print i, QSO2[i]
    #     QSO=GetQuasiSequenceOrder(protein,maxlag=30,weight=0.1)
    #     print len(QSO)
    #     for i in QSO:
    #         print i, QSO[i]

    #     SCN=GetSequenceOrderCouplingNumberp(protein,maxlag=30,distancematrix=_Distance1)
    #     print len(SCN)
    #     for i in SCN:
    #         print i, SCN[i]

    # QSO = GetQuasiSequenceOrderp(protein, maxlag=30, distancematrix=_Distance1)
    # print(len(QSO))
    # for i in QSO:
    #     print(i, QSO[i])


# With a distance of 2 for each pair, the 5 residues have a coupling number of
# 4 * 2**2 for lag 1 and 3 * 2**2 for lag 2. The denominator is 1 + 0.2 * (16 + 12).
PROTEIN = "ACDEA"
OPTIONS: dict[str, Any] = {
    "maxlag": 2,
    "distancematrix": {a + b: 2.0 for a in AALetter for b in AALetter},
}
VALUES = {"A": 0.0606061, "C": 0.030303, "D": 0.030303, "E": 0.030303}
COMPOSITION_PART = [VALUES.get(letter, 0.0) for letter in AALetter]
LAG_PART = [0.484848, 0.363636]


@pytest.mark.parametrize(
    ("function", "prefix"),
    [
        pytest.param(QSO.GetSequenceOrderCouplingNumberp, "tau", id="user-defined"),
        pytest.param(QSO.GetSequenceOrderCouplingNumberSW, "tausw", id="sw"),
        pytest.param(QSO.GetSequenceOrderCouplingNumberGrant, "taugrant", id="grant"),
    ],
)
def test_coupling_number_is_sum_of_squared_distances(
    function: Callable[..., Any], prefix: str
) -> None:
    """The coupling number for a lag is the sum of the squared distances."""
    assert function(PROTEIN, **OPTIONS) == {f"{prefix}1": 16.0, f"{prefix}2": 12.0}


@pytest.mark.parametrize(
    ("functions", "prefix"),
    [
        pytest.param(
            (QSO.GetQuasiSequenceOrder1, QSO.GetQuasiSequenceOrder2),
            "QSO",
            id="user-defined",
        ),
        pytest.param(
            (QSO.GetQuasiSequenceOrder1SW, QSO.GetQuasiSequenceOrder2SW),
            "QSOSW",
            id="sw",
        ),
        pytest.param(
            (QSO.GetQuasiSequenceOrder1Grant, QSO.GetQuasiSequenceOrder2Grant),
            "QSOgrant",
            id="grant",
        ),
    ],
)
def test_quasi_sequence_order_is_weighted_with_coupling_numbers(
    functions: tuple[Callable[..., Any], Callable[..., Any]], prefix: str
) -> None:
    """
    The composition and the coupling numbers are divided by their weighted sum.

    The first 20 descriptors belong to the amino acids, the others to the lags.
    """
    calculate_composition_part, calculate_lag_part = functions
    assert calculate_composition_part(PROTEIN, weight=0.2, **OPTIONS) == {
        f"{prefix}{number}": value for number, value in enumerate(COMPOSITION_PART, 1)
    }
    assert calculate_lag_part(PROTEIN, weight=0.2, **OPTIONS) == {
        f"{prefix}{number}": value for number, value in enumerate(LAG_PART, 21)
    }


def test_quasi_sequence_order_with_user_defined_distances() -> None:
    """All descriptors for user-defined distances are returned together."""
    result = QSO.GetQuasiSequenceOrderp(PROTEIN, weight=0.2, **OPTIONS)
    assert list(result) == [f"QSO{number}" for number in range(1, 23)]
    assert list(result.values()) == COMPOSITION_PART + LAG_PART


def test_built_in_distances_use_the_given_lag_and_weight() -> None:
    """The descriptors for the built-in distances depend on maxlag and weight."""
    schneider: dict[str, Any] = {"maxlag": 2, "distancematrix": QSO._Distance1}
    grantham: dict[str, Any] = {"maxlag": 2, "distancematrix": QSO._Distance2}
    assert QSO.GetSequenceOrderCouplingNumberTotal(PROTEIN, maxlag=2) == (
        QSO.GetSequenceOrderCouplingNumberSW(PROTEIN, **schneider)
        | QSO.GetSequenceOrderCouplingNumberGrant(PROTEIN, **grantham)
    )
    assert QSO.GetQuasiSequenceOrder(PROTEIN, maxlag=2, weight=0.2) == (
        QSO.GetQuasiSequenceOrder1SW(PROTEIN, weight=0.2, **schneider)
        | QSO.GetQuasiSequenceOrder2SW(PROTEIN, weight=0.2, **schneider)
        | QSO.GetQuasiSequenceOrder1Grant(PROTEIN, weight=0.2, **grantham)
        | QSO.GetQuasiSequenceOrder2Grant(PROTEIN, weight=0.2, **grantham)
    )


def test_composition_part_is_precise_for_large_distances() -> None:
    """
    The composition part does not vanish if the distances between residues are large.

    The Grantham distances are up to 215, so that the denominator is about 10**7 for
    a typical protein.
    """
    distances = {first + second: 1000.0 for first in AALetter for second in AALetter}
    result = QSO.GetQuasiSequenceOrder1("AAC", 2, 1.0, distances)
    assert result["QSO1"] == 2.22222e-07
    assert result["QSO5"] == 1.11111e-07


def test_coupling_number_is_rounded_to_3_decimals() -> None:
    """The coupling number has 3 decimals."""
    assert QSO.GetSequenceOrderCouplingNumber("AC", 1, {"AC": 1.11}) == 1.232


def test_amino_acid_composition_is_given_as_fraction() -> None:
    """The amino acid composition of this module is a fraction, not a percentage."""
    result = QSO.GetAAComposition("AAC")
    assert list(result) == AALetter
    assert {k: v for k, v in result.items() if v} == {"A": 0.667, "C": 0.333}
