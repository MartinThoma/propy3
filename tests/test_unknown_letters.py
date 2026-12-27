"""Tests for sequences with letters that are not a standard amino acid."""

import itertools
import warnings
from collections.abc import Callable
from typing import Any

import pytest

from propy import AALetter, Autocorrelation, PseudoAAC, QuasiSequenceOrder
from propy.CTD import CalculateComposition
from propy.PyPro import GetProDes

PROTEIN = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"

FAILING_METHODS = [
    "GetMoreauBrotoAuto",
    "GetMoranAuto",
    "GetGearyAuto",
    "GetPAAC",
    "GetAPAAC",
    "GetSOCN",
    "GetQSO",
]
WARNING_METHODS = ["GetAAComp", "GetDPComp", "GetTPComp", "GetCTD"]


@pytest.mark.parametrize("method", FAILING_METHODS)
@pytest.mark.parametrize(
    ("protein", "message"),
    [
        pytest.param(
            PROTEIN[:9] + "X" + PROTEIN[9:], "'X' at position 10", id="unknown-residue"
        ),
        pytest.param("U" + PROTEIN, "'U' at position 1,", id="selenocysteine-first"),
        pytest.param(PROTEIN + "*", "'\\*' at position 68", id="stop-codon-last"),
        pytest.param(PROTEIN + "\n", r"'\\n' at position 68", id="line-break"),
        pytest.param(
            PROTEIN.lower(), r"In total, 67 .*ProteinSequence.upper\(\)", id="lowercase"
        ),
    ],
)
def test_unknown_letter_is_reported_with_position(
    method: str, protein: str, message: str
) -> None:
    """A descriptor that needs a property of each residue names the unknown letter."""
    with pytest.raises(ValueError, match=message):
        getattr(GetProDes(protein), method)()


@pytest.mark.parametrize(
    ("protein", "message"),
    [
        pytest.param(
            "AXC",
            "The protein sequence contains 'X' at position 2, which is not one of the "
            "20 standard amino acids ARNDCEQGHILKMFPSTWYV.",
            id="one-letter",
        ),
        pytest.param(
            "AXX",
            "The protein sequence contains 'X' at position 2, which is not one of the "
            "20 standard amino acids ARNDCEQGHILKMFPSTWYV. In total, 2 positions have "
            "such a letter.",
            id="two-letters",
        ),
        pytest.param(
            "AcC",
            "The protein sequence contains 'c' at position 2, which is not one of the "
            "20 standard amino acids ARNDCEQGHILKMFPSTWYV. Amino acids have to be "
            "uppercase: use ProteinSequence.upper().",
            id="lowercase",
        ),
    ],
)
def test_unknown_letter_is_explained(protein: str, message: str) -> None:
    """The error for an unknown letter says what is wrong and how to fix it."""
    with pytest.raises(ValueError, match="position 2") as error:
        Autocorrelation.CalculateEachMoranAuto(
            protein, Autocorrelation._Steric, "Steric"
        )
    assert str(error.value) == message


@pytest.mark.parametrize("method", WARNING_METHODS)
def test_uncounted_letter_causes_a_warning(method: str) -> None:
    """
    Composition and CTD descriptors warn about letters that they do not count.

    The warning points to the code that called propy, not to propy itself.
    """
    protein = GetProDes(PROTEIN[:9] + "X" + PROTEIN[9:])
    with pytest.warns(UserWarning, match="'X' at position 10") as record:
        getattr(protein, method)()
    assert {warning.filename for warning in record} == {__file__}


def test_caller_without_module_name_gets_the_warning() -> None:
    """Code that runs without a module name, for example with exec, is warned as well."""
    namespace = {"protein": GetProDes("AXC")}
    with pytest.warns(UserWarning, match="'X' at position 2"):
        exec("protein.GetAAComp()", namespace)


@pytest.mark.parametrize("method", [*FAILING_METHODS, *WARNING_METHODS, "GetALL"])
def test_standard_amino_acids_cause_no_warning(method: str) -> None:
    """A sequence of standard amino acids is processed without a warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        getattr(GetProDes(PROTEIN), method)()


def test_user_defined_distances_can_cover_additional_letters() -> None:
    """A user-defined distance matrix may contain more than the 20 amino acids."""
    pairs = itertools.product([*AALetter, "X"], repeat=2)
    distances = {first + second: 2.0 for first, second in pairs}
    result = QuasiSequenceOrder.GetSequenceOrderCouplingNumber(
        "AXC", 1, distancematrix=distances
    )
    assert result == 8.0


def test_user_defined_classes_can_cover_additional_letters() -> None:
    """A user-defined CTD classification may contain more than the 20 amino acids."""
    classes = {"1": "ARNDCEQGHI", "2": "LKMFPSTWYV", "3": "X"}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = CalculateComposition("AXLX", classes, "Custom")
    assert result == {"CustomC1": 0.25, "CustomC2": 0.25, "CustomC3": 0.5}


@pytest.mark.parametrize(
    "calculate_descriptors",
    [
        pytest.param(
            lambda table: QuasiSequenceOrder.GetSequenceOrderCouplingNumber(
                "ACD", 1, {"AC": 1.0}
            ),
            id="distance-matrix",
        ),
        pytest.param(
            lambda table: PseudoAAC.GetPseudoAAC("ACD", 1, AAP=[table]),
            id="pseudo-aac-property",
        ),
        pytest.param(
            lambda table: Autocorrelation.CalculateEachNormalizedMoreauBrotoAuto(
                "ACD", table, "p"
            ),
            id="autocorrelation-property",
        ),
    ],
)
def test_incomplete_table_does_not_blame_the_sequence(
    calculate_descriptors: Callable[..., Any],
) -> None:
    """A table without a standard amino acid still fails with a KeyError."""
    table = dict.fromkeys(AALetter, 0.0) | {"A": 1.0, "X": 1.0}
    del table["C"]
    with pytest.raises(KeyError):
        calculate_descriptors(table)
