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

from propy import Autocorrelation, PseudoAAC, QuasiSequenceOrder
from propy.GetSubSeq import GetSubSequence
from propy.PyPro import GetProDes


def test_main() -> None:
    from propy.Autocorrelation import _Steric
    from propy.PseudoAAC import _hydrophilicity, _Hydrophobicity

    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
    cds = GetProDes(protein)

    # print cds.GetAAComp()
    # print cds.GetDPComp()
    # print cds.GetTPComp()
    # print cds.GetCTD()
    print(cds.GetPAAC(lamda=5))
    # print cds.GetALL()
    print(cds.GetMoreauBrotoAutop(AAP=_Steric, AAPName="Steric"))
    print(cds.GetMoranAutop(AAP=_Steric, AAPName="Steric"))
    print(cds.GetGearyAutop(AAP=_Steric, AAPName="Steric"))
    print(cds.GetPAACp(lamda=5, weight=0.05, AAP=[_Hydrophobicity, _hydrophilicity]))
    print(cds.GetSubSeq(ToAA="D", window=5))

    proper = cds.GetAAindex23("GRAR740104", path=None)
    # print cds.GetAAindex1('KRIW790103',path='/home/orient')

    print(cds.GetQSOp(maxlag=30, weight=0.1, distancematrix=proper))
    print(cds.GetSOCNp(maxlag=30, distancematrix=proper))


PROTEIN = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
STERIC = {"AAP": Autocorrelation._Steric, "AAPName": "Steric"}


@pytest.mark.parametrize(
    ("method", "function", "options"),
    [
        pytest.param(
            "GetPAAC",
            PseudoAAC._GetPseudoAAC,
            {"lamda": 4, "weight": 0.2},
            id="GetPAAC",
        ),
        pytest.param(
            "GetPAACp",
            PseudoAAC.GetPseudoAAC,
            {"lamda": 4, "weight": 0.2, "AAP": [PseudoAAC._pI]},
            id="GetPAACp",
        ),
        pytest.param(
            "GetAPAAC",
            PseudoAAC.GetAPseudoAAC,
            {"lamda": 4, "weight": 0.2},
            id="GetAPAAC",
        ),
        pytest.param(
            "GetSOCN",
            QuasiSequenceOrder.GetSequenceOrderCouplingNumberTotal,
            {"maxlag": 4},
            id="GetSOCN",
        ),
        pytest.param(
            "GetSOCNp",
            QuasiSequenceOrder.GetSequenceOrderCouplingNumberp,
            {"maxlag": 4, "distancematrix": QuasiSequenceOrder._Distance2},
            id="GetSOCNp",
        ),
        pytest.param(
            "GetQSO",
            QuasiSequenceOrder.GetQuasiSequenceOrder,
            {"maxlag": 4, "weight": 0.2},
            id="GetQSO",
        ),
        pytest.param(
            "GetQSOp",
            QuasiSequenceOrder.GetQuasiSequenceOrderp,
            {
                "maxlag": 4,
                "weight": 0.2,
                "distancematrix": QuasiSequenceOrder._Distance1,
            },
            id="GetQSOp",
        ),
        pytest.param(
            "GetMoreauBrotoAutop",
            Autocorrelation.CalculateEachNormalizedMoreauBrotoAuto,
            STERIC,
            id="GetMoreauBrotoAutop",
        ),
        pytest.param(
            "GetMoranAutop",
            Autocorrelation.CalculateEachMoranAuto,
            STERIC,
            id="GetMoranAutop",
        ),
        pytest.param(
            "GetGearyAutop",
            Autocorrelation.CalculateEachGearyAuto,
            STERIC,
            id="GetGearyAutop",
        ),
        pytest.param(
            "GetSubSeq", GetSubSequence, {"ToAA": "C", "window": 2}, id="GetSubSeq"
        ),
    ],
)
def test_options_are_passed_to_the_calculation(
    method: str, function: Callable[..., Any], options: dict[str, Any]
) -> None:
    """The options of a GetProDes method are used for the calculation."""
    result = getattr(GetProDes(PROTEIN), method)(**options)
    assert result
    assert result == function(PROTEIN, **options)


def test_get_all_combines_all_descriptors_with_the_given_options() -> None:
    """GetALL returns the descriptors of the other methods, except the tripeptides."""
    protein = GetProDes(PROTEIN)
    result = protein.GetALL(
        paac_lamda=3,
        paac_weight=0.2,
        apaac_lamda=4,
        apaac_weight=0.3,
        socn_maxlag=5,
        qso_maxlag=6,
        qso_weight=0.4,
    )
    assert result == (
        protein.GetAAComp()
        | protein.GetDPComp()
        | protein.GetMoreauBrotoAuto()
        | protein.GetMoranAuto()
        | protein.GetGearyAuto()
        | protein.GetCTD()
        | protein.GetPAAC(lamda=3, weight=0.2)
        | protein.GetAPAAC(lamda=4, weight=0.3)
        | protein.GetSOCN(maxlag=5)
        | protein.GetQSO(maxlag=6, weight=0.4)
    )
