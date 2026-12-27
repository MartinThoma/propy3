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

from propy import CTD
from propy.CTD import CalculateCTD, CalculateDistribution

PROTEIN = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"


def test_main() -> None:
    # import scipy,string

    # result=scipy.zeros((268,147))
    # f=file('protein1.txt','r')
    # for i,j in enumerate(f):
    #     temp=CalculateCTD(j.strip())
    #     result[i,:]=temp.values()
    # scipy.savetxt('ResultNCTRER.txt', result, fmt='%15.5f',delimiter='')
    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
    # print StringtoNum(protein,_Hydrophobicity)
    # print CalculateComposition(protein,_Hydrophobicity,'_Hydrophobicity')
    # print CalculateTransition(protein,_Hydrophobicity,'_Hydrophobicity')
    # print CalculateDistribution(protein,_Hydrophobicity,'_Hydrophobicity')
    # print CalculateDistributionSolventAccessibility(protein)
    # print len(CalculateCTD(protein))
    # print len(CalculateC(protein))
    # print len(CalculateT(protein))
    # print len(CalculateD(protein))
    print(CalculateCTD(protein))


def test_distribution_of_absent_class_is_zero() -> None:
    """The distribution is 0 for a class that does not occur in the protein."""
    classes = {"1": "A", "2": "C", "3": "D"}
    result = CalculateDistribution("AAAAC", classes, "p")
    percentiles = ("001", "025", "050", "075", "100")
    assert [result[f"pD1{percentile}"] for percentile in percentiles] == [
        20.0,
        20.0,
        40.0,
        60.0,
        80.0,
    ]
    assert [result[f"pD3{percentile}"] for percentile in percentiles] == [0] * 5


@pytest.mark.parametrize(
    ("protein", "positions"),
    [
        pytest.param("CAC", [2, 2, 2, 2, 2], id="1-residue"),
        pytest.param("CAAC", [2, 2, 2, 2, 3], id="2-residues"),
        pytest.param("CAAAC", [2, 2, 2, 3, 4], id="3-residues"),
        pytest.param("CAAAAC", [2, 2, 3, 4, 5], id="4-residues"),
        pytest.param("CAAAAAAAAC", [2, 3, 5, 7, 9], id="8-residues"),
    ],
)
def test_distribution_positions_of_class(protein: str, positions: list[int]) -> None:
    """
    The distribution gives the positions of the first, 25, 50, 75 and 100 % of a class.

    If 25 % of the residues are less than one residue, the first one counts. protr
    and iFeature use the same rule.
    """
    result = CalculateDistribution(protein, {"1": "A", "2": "C", "3": "D"}, "p")
    percentiles = ("001", "025", "050", "075", "100")
    assert [result[f"pD1{percentile}"] for percentile in percentiles] == [
        round(position / len(protein) * 100, 3) for position in positions
    ]


def test_composition_and_transition_of_classes() -> None:
    """
    The composition and transition are the frequencies of classes and class changes.

    As classes, ACADCDAC is 12131312 with 3 as D: the 7 pairs are 12, 21, 13, 32,
    23, 31 and 12.
    """
    classes = {"1": "A", "2": "C", "3": "D"}
    assert CTD.CalculateComposition("AACDDDC", classes, "p") == {
        "pC1": 0.286,
        "pC2": 0.286,
        "pC3": 0.429,
    }
    assert CTD.CalculateTransition("ACADCDAC", classes, "p") == {
        "pT12": 0.429,
        "pT13": 0.286,
        "pT23": 0.286,
    }


@pytest.mark.parametrize(
    ("name", "classes"),
    [
        pytest.param(name, classes, id=name.lstrip("_"))
        for name, classes in zip(CTD._AATPropertyName, CTD._AATProperty, strict=True)
    ],
)
@pytest.mark.parametrize(
    ("kind", "suffixes"),
    [
        pytest.param("Composition", ["C1", "C2", "C3"], id="composition"),
        pytest.param("Transition", ["T12", "T13", "T23"], id="transition"),
        pytest.param(
            "Distribution",
            [
                f"D{number}{percentile}"
                for number in "123"
                for percentile in ("001", "025", "050", "075", "100")
            ],
            id="distribution",
        ),
    ],
)
def test_ctd_of_single_property(
    kind: str, suffixes: list[str], name: str, classes: dict[str, str]
) -> None:
    """The function for a built-in property uses the classes and name of that property."""
    result = getattr(CTD, f"Calculate{kind}{name.lstrip('_')}")(PROTEIN)
    assert list(result) == [f"{name}{suffix}" for suffix in suffixes]
    assert result == getattr(CTD, f"Calculate{kind}")(PROTEIN, classes, name)


def test_ctd_has_all_descriptors() -> None:
    """The CTD descriptors contain each kind of descriptor for each built-in property."""
    expected = {}
    for kind in ("Composition", "Transition", "Distribution"):
        expected_of_kind = {}
        for name in CTD._AATPropertyName:
            expected_of_kind.update(getattr(CTD, f"Calculate{kind}{name[1:]}")(PROTEIN))
        assert getattr(CTD, f"Calculate{kind[0]}")(PROTEIN) == expected_of_kind
        expected.update(expected_of_kind)
    assert len(expected) == 147
    assert CalculateCTD(PROTEIN) == expected
