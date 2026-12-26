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

from propy.Autocorrelation import (
    CalculateAutoTotal,
    CalculateEachGearyAuto,
    CalculateEachMoranAuto,
    CalculateEachNormalizedMoreauBrotoAuto,
    CalculateMoranAutoMutability,
    CalculateNormalizedMoreauBrotoAuto,
    _AAProperty,
    _AAPropertyName,
    _Hydrophobicity,
)

# Tissue-type plasminogen activator (UniProt P00750), the example of protr
P00750 = (
    "MDAMKRGLCCVLLLCGAVFVSPSQEIHARFRRGARSYQVICRDEKTQMIYQQHQSWLRPVLRSNRVEYCW"
    "CNSGRAQCHSVPVKSCSEPRCFNGGTCQQALYFSDFVCQCPEGFAGKCCEIDTRATCYEDQGISYRGTWS"
    "TAESGAECTNWNSSALAQKPYSGRRPDAIRLGLGNHNYCRNPDRDSKPWCYVFKAGKYSSEFCSTPACSE"
    "GNSDCYFGNGSAYRGTHSLTESGASCLPWNSMILIGKVYTAQNPSAQALGLGKHNYCRNPDGDAKPWCHV"
    "LKNRRLTWEYCDVPSCSTCGLRQYSQPQFRIKGGLFADIASHPWQAAIFAKHRRSPGERFLCGGILISSC"
    "WILSAAHCFQERFPPHHLTVILGRTYRVVPGEEEQKFEVEKYIVHKEFDDDTYDNDIALLQLKSDSSRCA"
    "QESSVVRTVCLPPADLQLPDWTECELSGYGKHEALSPFYSERLKEAHVRLYPSSRCTSQHLLNRTVTDNM"
    "LCAGDTRSGGPQANLHDACQGDSGGPLVCLNDGRMTLVGIISWGLGCGQKDVPGVYTKVTNYLDWIRDNM"
    "RP"
)


@pytest.mark.parametrize(
    ("function", "name", "expected"),
    [
        pytest.param(
            CalculateEachNormalizedMoreauBrotoAuto,
            "MoreauBrotoAuto",
            [0.081573213, -0.016064817, -0.015982990, -0.025739038, 0.079058632],
            id="moreau-broto",
        ),
        pytest.param(
            CalculateEachMoranAuto,
            "MoranAuto",
            [0.062895724, -0.044827681, -0.045065117, -0.055955678, 0.060586377],
            id="moran",
        ),
        pytest.param(
            CalculateEachGearyAuto,
            "GearyAuto",
            [0.9361830, 1.0442920, 1.0452843, 1.0563467, 0.9406031],
            id="geary",
        ),
    ],
)
def test_autocorrelation_matches_protr(function, name, expected):
    """
    The autocorrelation descriptors agree with those of the R package protr.

    The expected values are the ones for CIDH920105 with lag 1 to 5 in
    https://cran.r-project.org/web/packages/protr/vignettes/protr.html
    """
    result = function(P00750, _Hydrophobicity, "")
    actual = [result[f"{name}{lag}"] for lag in range(1, 6)]
    assert actual == pytest.approx(expected, abs=0.0005)


def test_moreau_broto_lag_is_distance_between_residues():
    """
    The lag of a Moreau-Broto descriptor is the distance between the residues.

    In an alternating sequence, residues at an even distance are equal, and
    residues at an odd distance have opposite property values.
    """
    alternating = dict.fromkeys("ARNDCQEGHI", 1.0) | dict.fromkeys("LKMFPSTWYV", -1.0)
    result = CalculateEachNormalizedMoreauBrotoAuto("AL" * 20, alternating, "")
    assert list(result.values()) == [-1.0, 1.0] * 15


def test_main():
    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
    temp1 = CalculateNormalizedMoreauBrotoAuto(
        protein, AAProperty=_AAProperty, AAPropertyName=_AAPropertyName
    )
    print(temp1)
    temp2 = CalculateMoranAutoMutability(protein)
    print(temp2)
    print(len(CalculateAutoTotal(protein)))
