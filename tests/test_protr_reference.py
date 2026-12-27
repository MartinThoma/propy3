"""
Compare the descriptors with those of the R package protr.

The expected values are the ones for CIDH920105 and lag 1 to 5, or the default
arguments of protr, in
https://cran.r-project.org/web/packages/protr/vignettes/protr.html
"""

from collections.abc import Callable
from functools import partial
from typing import Any

import pytest

from propy import CTD, AAComposition, PseudoAAC, QuasiSequenceOrder
from propy.Autocorrelation import (
    CalculateEachGearyAuto,
    CalculateEachMoranAuto,
    CalculateEachNormalizedMoreauBrotoAuto,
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
def test_autocorrelation_matches_protr(
    function: Callable[..., Any], name: str, expected: list[float]
) -> None:
    """The autocorrelation descriptors agree with those of the R package protr."""
    result = function(P00750, _Hydrophobicity, "")
    actual = [result[f"{name}{lag}"] for lag in range(1, 6)]
    assert actual == pytest.approx(expected, abs=0.0005)


@pytest.mark.parametrize(
    ("calculate_descriptors", "scale", "tolerance", "expected"),
    [
        pytest.param(
            AAComposition.CalculateAAComposition,
            100,
            0.0006,
            {"A": 0.06405694, "R": 0.07117438, "M": 0.01245552, "V": 0.04982206},
            id="amino-acid-composition",
        ),
        pytest.param(
            AAComposition.CalculateDipeptideComposition,
            100,
            0.006,
            {"AA": 0.003565062, "DA": 0.007130125, "FA": 0.005347594, "MA": 0.0},
            id="dipeptide-composition",
        ),
        pytest.param(
            CTD.CalculateC,
            1,
            0.0006,
            {
                "_HydrophobicityC1": 0.29715302,
                "_HydrophobicityC2": 0.40569395,
                "_HydrophobicityC3": 0.29715302,
                "_ChargeC1": 0.11032028,
                "_ChargeC2": 0.79003559,
                "_ChargeC3": 0.09964413,
            },
            id="ctd-composition",
        ),
        pytest.param(
            CTD.CalculateT,
            1,
            0.0006,
            {
                "_HydrophobicityT12": 0.27094474,
                "_HydrophobicityT13": 0.16042781,
                "_HydrophobicityT23": 0.23351159,
                "_ChargeT12": 0.18181818,
                "_ChargeT13": 0.02139037,
                "_ChargeT23": 0.15686275,
            },
            id="ctd-transition",
        ),
        pytest.param(
            CTD.CalculateD,
            1,
            0.0006,
            {
                "_HydrophobicityD1001": 0.3558719,
                "_HydrophobicityD1025": 23.1316726,
                "_HydrophobicityD1050": 50.1779359,
                "_HydrophobicityD1075": 73.8434164,
                "_HydrophobicityD1100": 99.8220641,
                "_HydrophobicityD2001": 0.5338078,
                "_HydrophobicityD2025": 27.4021352,
                "_HydrophobicityD2050": 47.3309609,
                "_HydrophobicityD2075": 75.2669039,
                "_HydrophobicityD2100": 100.0,
                "_HydrophobicityD3001": 0.1779359,
                "_HydrophobicityD3025": 19.5729537,
                "_HydrophobicityD3050": 51.7793594,
                "_HydrophobicityD3075": 75.6227758,
                "_HydrophobicityD3100": 99.6441281,
            },
            id="ctd-distribution",
        ),
        pytest.param(
            QuasiSequenceOrder.GetSequenceOrderCouplingNumberTotal,
            1,
            0.0006,
            {
                "tausw1": 204.2036,
                "tausw2": 199.8708,
                "tausw3": 206.8102,
                "taugrant1": 6674686.0,
                "taugrant2": 6761609.0,
                "taugrant3": 7138892.0,
            },
            id="sequence-order-coupling-number",
        ),
        pytest.param(
            QuasiSequenceOrder.GetQuasiSequenceOrder,
            1,
            0.000001,
            {
                "QSOSW21": 0.03457972,
                "QSOSW22": 0.03384600,
                "QSOSW23": 0.03502111,
                "QSOgrant21": 0.03402298,
                "QSOgrant22": 0.03446605,
                "QSOgrant23": 0.03638918,
            },
            id="quasi-sequence-order-lag",
        ),
        pytest.param(
            partial(PseudoAAC._GetPseudoAAC, lamda=30),
            100,
            0.001,
            {"PAAC21": 0.02514092, "PAAC22": 0.02500357, "PAAC50": 0.02451951},
            id="pseudo-aac-lag",
        ),
        pytest.param(
            partial(PseudoAAC._GetPseudoAAC, lamda=30),
            100 / len(P00750),
            0.001,
            {"PAAC1": 9.07025432, "PAAC2": 10.07806035, "PAAC20": 7.05464225},
            id="pseudo-aac-composition",
        ),
        pytest.param(
            partial(PseudoAAC.GetAPseudoAAC, lamda=30, weight=0.05),
            100,
            0.003,
            {
                "APAAC21": 2.196320e-04,
                "APAAC22": 1.025766e-03,
                "APAAC23": -3.088876e-04,
                "APAAC24": -1.834385e-04,
                "APAAC29": 1.766358e-03,
                "APAAC30": 1.471212e-03,
            },
            id="amphiphilic-pseudo-aac-lag",
        ),
        pytest.param(
            partial(PseudoAAC.GetAPseudoAAC, lamda=30, weight=0.05),
            100 / len(P00750),
            0.003,
            {"APAAC1": 35.37412, "APAAC2": 39.30458, "APAAC20": 27.51321},
            id="amphiphilic-pseudo-aac-composition",
        ),
    ],
)
def test_descriptors_match_protr(
    calculate_descriptors: Callable[..., Any],
    scale: float,
    tolerance: float,
    expected: dict[str, float],
) -> None:
    """
    The default descriptors agree with those of the R package protr.

    propy rounds and gives some of the descriptors in percent. For the composition
    part of the (pseudo) sequence order descriptors, protr uses the number of
    residues, propy their frequency.
    """
    result = calculate_descriptors(P00750)
    actual = {name: result[name] for name in expected}
    assert actual == pytest.approx(
        {name: value * scale for name, value in expected.items()}, abs=tolerance
    )


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        pytest.param("QSOSW1", 6.096218e-02, id="schneider-wrede-alanine"),
        pytest.param("QSOSW2", 6.773576e-02, id="schneider-wrede-arginine"),
        pytest.param("QSOSW20", 4.741503e-02, id="schneider-wrede-valine"),
        pytest.param("QSOgrant1", 1.835033e-06, id="grantham-alanine"),
        pytest.param("QSOgrant2", 2.038926e-06, id="grantham-arginine"),
        pytest.param("QSOgrant20", 1.427248e-06, id="grantham-valine"),
    ],
)
def test_quasi_sequence_order_composition_matches_protr(
    name: str, expected: float
) -> None:
    """
    The composition part of the quasi-sequence-order descriptors agrees with protr.

    protr uses the number of residues, propy their frequency. The tolerance is
    relative, because the values are very small.
    """
    result = QuasiSequenceOrder.GetQuasiSequenceOrder(P00750)
    assert result[name] * len(P00750) == pytest.approx(expected, rel=1e-5)
