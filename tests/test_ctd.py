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

from propy.CTD import CalculateCTD, CalculateDistribution


def test_main():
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


def test_distribution_of_absent_class_is_zero():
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
def test_distribution_positions_of_class(protein, positions):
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
