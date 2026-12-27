"""Tests for descriptors that are based on user-defined properties."""

from collections.abc import Callable
from functools import partial
from typing import Any

import pytest

from propy import Autocorrelation, PseudoAAC, QuasiSequenceOrder
from propy.AAIndex import GetAAIndex23
from propy.PyPro import GetProDes

PROTEIN = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"


@pytest.mark.parametrize(
    ("function", "message"),
    [
        pytest.param(
            GetProDes(PROTEIN).GetPAACp, "at least one property", id="GetPAACp"
        ),
        pytest.param(
            GetProDes(PROTEIN).GetMoreauBrotoAutop,
            "20 amino acids",
            id="GetMoreauBrotoAutop",
        ),
        pytest.param(
            GetProDes(PROTEIN).GetMoranAutop, "20 amino acids", id="GetMoranAutop"
        ),
        pytest.param(
            GetProDes(PROTEIN).GetGearyAutop, "20 amino acids", id="GetGearyAutop"
        ),
        pytest.param(GetProDes(PROTEIN).GetSOCNp, "distancematrix", id="GetSOCNp"),
        pytest.param(GetProDes(PROTEIN).GetQSOp, "distancematrix", id="GetQSOp"),
        pytest.param(
            partial(PseudoAAC.GetPseudoAAC, PROTEIN),
            "at least one property",
            id="GetPseudoAAC",
        ),
        pytest.param(
            partial(PseudoAAC.GetPseudoAAC1, PROTEIN),
            "at least one property",
            id="GetPseudoAAC1",
        ),
        pytest.param(
            partial(PseudoAAC.GetPseudoAAC2, PROTEIN),
            "at least one property",
            id="GetPseudoAAC2",
        ),
        pytest.param(
            partial(QuasiSequenceOrder.GetSequenceOrderCouplingNumberp, PROTEIN),
            "distancematrix",
            id="GetSequenceOrderCouplingNumberp",
        ),
        pytest.param(
            partial(QuasiSequenceOrder.GetQuasiSequenceOrder1, PROTEIN),
            "distancematrix",
            id="GetQuasiSequenceOrder1",
        ),
        pytest.param(
            partial(QuasiSequenceOrder.GetQuasiSequenceOrder2, PROTEIN),
            "distancematrix",
            id="GetQuasiSequenceOrder2",
        ),
        pytest.param(
            partial(QuasiSequenceOrder.GetQuasiSequenceOrderp, PROTEIN),
            "distancematrix",
            id="GetQuasiSequenceOrderp",
        ),
    ],
)
def test_missing_user_defined_property_is_reported(
    function: Callable[..., Any], message: str
) -> None:
    """
    A descriptor for a user-defined property explains that the property is missing.

    There is deliberately no default: the caller has to choose the property.
    """
    with pytest.raises(ValueError, match=message):
        function()


@pytest.mark.parametrize(
    "normalize",
    [
        pytest.param(Autocorrelation.NormalizeEachAAP, id="autocorrelation"),
        pytest.param(PseudoAAC.NormalizeEachAAP, id="pseudo-aac"),
    ],
)
def test_incomplete_property_is_reported(normalize: Callable[..., Any]) -> None:
    """A property that does not cover all 20 amino acids is rejected."""
    with pytest.raises(ValueError, match="AAP") as error:
        normalize({"A": 1.0})
    assert str(error.value) == (
        "The property (AAP) must contain a value for each of the 20 amino acids, but "
        "got 1 values."
    )


def test_error_for_missing_distances_explains_the_solution() -> None:
    """The error for a missing distance matrix says where to get one."""
    with pytest.raises(ValueError, match="distancematrix") as error:
        QuasiSequenceOrder.GetSequenceOrderCouplingNumber("AC", 1, {})
    assert str(error.value) == (
        "distancematrix must contain a distance for each of the 400 pairs of amino "
        "acids. GetAAIndex23 returns such a matrix."
    )


def test_error_for_missing_properties_explains_the_solution() -> None:
    """The error for missing properties shows how to pass them."""
    with pytest.raises(ValueError, match="AAP") as error:
        PseudoAAC.GetPseudoAAC("ACD", lamda=1)
    assert str(error.value) == (
        "AAP must contain at least one property, for example "
        "AAP=[_Hydrophobicity, _hydrophilicity]."
    )


def test_user_defined_properties_match_builtin_descriptors() -> None:
    """Passing the built-in properties explicitly gives the built-in descriptors."""
    protein = GetProDes(PROTEIN)
    properties = [
        PseudoAAC._Hydrophobicity,
        PseudoAAC._hydrophilicity,
        PseudoAAC._residuemass,
    ]
    assert protein.GetPAACp(AAP=properties) == protein.GetPAAC()

    matrix = QuasiSequenceOrder._Distance1
    expected = [v for k, v in protein.GetQSO().items() if k.startswith("QSOSW")]
    assert list(protein.GetQSOp(distancematrix=matrix).values()) == expected


def test_pseudo_aac_without_correlation_needs_no_property() -> None:
    """With lamda=0, the pseudo amino acid composition is the plain composition."""
    protein = GetProDes(PROTEIN)
    assert list(protein.GetPAACp(lamda=0).values()) == list(
        protein.GetAAComp().values()
    )


def test_aaindex1_entry_is_rejected_as_matrix() -> None:
    """Requesting an aaindex1 entry as a pair matrix names the wrong entry."""
    with pytest.raises(ValueError, match="KRIW790103") as error:
        GetAAIndex23("KRIW790103", path=None)
    assert str(error.value) == (
        "KRIW790103 is an aaindex1 entry with one value per amino acid, not a matrix "
        "with one value per pair of amino acids."
    )
