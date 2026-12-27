"""Tests for the documented default values of optional parameters."""

from collections.abc import Callable
from functools import partial
from typing import Any

import pytest

from propy import AALetter, PseudoAAC
from propy import QuasiSequenceOrder as QSO
from propy.GetSubSeq import GetSubSequence
from propy.PyPro import GetProDes

PROTEIN = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
PROPERTIES = [PseudoAAC._pI]
# The distances are small, because the weight has no visible effect for large ones
DISTANCES = {first + second: 0.1 for first in AALetter for second in AALetter}


@pytest.mark.parametrize(
    ("function", "defaults"),
    [
        pytest.param(
            partial(PseudoAAC.GetPseudoAAC, PROTEIN, AAP=PROPERTIES),
            {"lamda": 30, "weight": 0.05},
            id="GetPseudoAAC",
        ),
        pytest.param(
            partial(PseudoAAC.GetPseudoAAC1, PROTEIN, AAP=PROPERTIES),
            {"lamda": 30, "weight": 0.05},
            id="GetPseudoAAC1",
        ),
        pytest.param(
            partial(PseudoAAC.GetPseudoAAC2, PROTEIN, AAP=PROPERTIES),
            {"lamda": 30, "weight": 0.05},
            id="GetPseudoAAC2",
        ),
        pytest.param(
            partial(PseudoAAC._GetPseudoAAC, PROTEIN),
            {"lamda": 10, "weight": 0.05},
            id="_GetPseudoAAC",
        ),
        pytest.param(
            partial(PseudoAAC._GetPseudoAAC1, PROTEIN),
            {"lamda": 10, "weight": 0.05},
            id="_GetPseudoAAC1",
        ),
        pytest.param(
            partial(PseudoAAC._GetPseudoAAC2, PROTEIN),
            {"lamda": 10, "weight": 0.05},
            id="_GetPseudoAAC2",
        ),
        pytest.param(
            partial(PseudoAAC.GetAPseudoAAC, PROTEIN),
            {"lamda": 30, "weight": 0.5},
            id="GetAPseudoAAC",
        ),
        pytest.param(
            partial(PseudoAAC.GetAPseudoAAC1, PROTEIN),
            {"lamda": 30, "weight": 0.5},
            id="GetAPseudoAAC1",
        ),
        pytest.param(
            partial(PseudoAAC.GetAPseudoAAC2, PROTEIN),
            {"lamda": 30, "weight": 0.5},
            id="GetAPseudoAAC2",
        ),
        pytest.param(
            partial(
                PseudoAAC.GetSequenceOrderCorrelationFactor, PROTEIN, AAP=PROPERTIES
            ),
            {"k": 1},
            id="GetSequenceOrderCorrelationFactor",
        ),
        pytest.param(
            partial(PseudoAAC._GetSequenceOrderCorrelationFactor, PROTEIN),
            {"k": 1},
            id="_GetSequenceOrderCorrelationFactor",
        ),
        pytest.param(
            partial(PseudoAAC.GetSequenceOrderCorrelationFactorForAPAAC, PROTEIN),
            {"k": 1},
            id="GetSequenceOrderCorrelationFactorForAPAAC",
        ),
        pytest.param(
            partial(QSO.GetSequenceOrderCouplingNumber, PROTEIN),
            {"d": 1},
            id="GetSequenceOrderCouplingNumber",
        ),
        pytest.param(
            partial(QSO.GetSequenceOrderCouplingNumberSW, PROTEIN),
            {"maxlag": 30},
            id="GetSequenceOrderCouplingNumberSW",
        ),
        pytest.param(
            partial(QSO.GetSequenceOrderCouplingNumberGrant, PROTEIN),
            {"maxlag": 30},
            id="GetSequenceOrderCouplingNumberGrant",
        ),
        pytest.param(
            partial(QSO.GetSequenceOrderCouplingNumberTotal, PROTEIN),
            {"maxlag": 30},
            id="GetSequenceOrderCouplingNumberTotal",
        ),
        pytest.param(
            partial(
                QSO.GetSequenceOrderCouplingNumberp, PROTEIN, distancematrix=DISTANCES
            ),
            {"maxlag": 30},
            id="GetSequenceOrderCouplingNumberp",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder1SW, PROTEIN),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder1SW",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder2SW, PROTEIN),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder2SW",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder1Grant, PROTEIN, distancematrix=DISTANCES),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder1Grant",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder2Grant, PROTEIN, distancematrix=DISTANCES),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder2Grant",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder, PROTEIN),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder1, PROTEIN, distancematrix=DISTANCES),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder1",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrder2, PROTEIN, distancematrix=DISTANCES),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrder2",
        ),
        pytest.param(
            partial(QSO.GetQuasiSequenceOrderp, PROTEIN, distancematrix=DISTANCES),
            {"maxlag": 30, "weight": 0.1},
            id="GetQuasiSequenceOrderp",
        ),
        pytest.param(
            partial(PseudoAAC.GetCorrelationFunction, AAP=PROPERTIES),
            {"Ri": "S", "Rj": "D"},
            id="GetCorrelationFunction",
        ),
        pytest.param(
            PseudoAAC._GetCorrelationFunction,
            {"Ri": "S", "Rj": "D"},
            id="_GetCorrelationFunction",
        ),
        pytest.param(
            PseudoAAC._GetCorrelationFunctionForAPAAC,
            {"Ri": "S", "Rj": "D"},
            id="_GetCorrelationFunctionForAPAAC",
        ),
        pytest.param(
            partial(GetSubSequence, PROTEIN),
            {"ToAA": "S", "window": 3},
            id="GetSubSequence",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetPAAC,
            {"lamda": 10, "weight": 0.05},
            id="GetProDes.GetPAAC",
        ),
        pytest.param(
            partial(GetProDes(PROTEIN).GetPAACp, AAP=PROPERTIES),
            {"lamda": 10, "weight": 0.05},
            id="GetProDes.GetPAACp",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetAPAAC,
            {"lamda": 10, "weight": 0.5},
            id="GetProDes.GetAPAAC",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetSOCN, {"maxlag": 45}, id="GetProDes.GetSOCN"
        ),
        pytest.param(
            partial(GetProDes(PROTEIN).GetSOCNp, distancematrix=DISTANCES),
            {"maxlag": 45},
            id="GetProDes.GetSOCNp",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetQSO,
            {"maxlag": 30, "weight": 0.1},
            id="GetProDes.GetQSO",
        ),
        pytest.param(
            partial(GetProDes(PROTEIN).GetQSOp, distancematrix=DISTANCES),
            {"maxlag": 30, "weight": 0.1},
            id="GetProDes.GetQSOp",
        ),
        pytest.param(
            partial(GetProDes(PROTEIN).GetMoreauBrotoAutop, AAP=PseudoAAC._pI),
            {"AAPName": "p"},
            id="GetProDes.GetMoreauBrotoAutop",
        ),
        pytest.param(
            partial(GetProDes(PROTEIN).GetMoranAutop, AAP=PseudoAAC._pI),
            {"AAPName": "p"},
            id="GetProDes.GetMoranAutop",
        ),
        pytest.param(
            partial(GetProDes(PROTEIN).GetGearyAutop, AAP=PseudoAAC._pI),
            {"AAPName": "p"},
            id="GetProDes.GetGearyAutop",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetSubSeq,
            {"ToAA": "S", "window": 3},
            id="GetProDes.GetSubSeq",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetALL,
            {
                "paac_lamda": 10,
                "paac_weight": 0.05,
                "apaac_lamda": 10,
                "apaac_weight": 0.5,
                "socn_maxlag": 45,
                "qso_maxlag": 30,
                "qso_weight": 0.1,
            },
            id="GetProDes.GetALL",
        ),
    ],
)
def test_documented_default_values_are_used(
    function: Callable[..., Any], defaults: dict[str, Any]
) -> None:
    """Leaving out optional parameters gives the result for the documented defaults."""
    assert function() == function(**defaults)
