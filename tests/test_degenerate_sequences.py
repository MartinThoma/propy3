"""Tests for sequences that are too short or too uniform for a descriptor."""

from collections.abc import Callable
from typing import Any

import pytest

from propy import CTD, AAComposition, AALetter, Autocorrelation, PseudoAAC
from propy import QuasiSequenceOrder as QSO
from propy.ProCheck import ProteinCheck
from propy.PyPro import GetProDes

PEPTIDE = "ACDEFGHIKL"


@pytest.mark.parametrize("method", ["GetPAAC", "GetAPAAC", "GetALL"])
def test_too_large_lamda_is_reported(method: str) -> None:
    """A peptide that is not longer than lamda gives an error that names lamda."""
    with pytest.raises(ValueError, match="lamda is 10 and the length is 10"):
        getattr(GetProDes(PEPTIDE), method)()


def test_short_peptide_works_with_smaller_lamda() -> None:
    """All descriptors of a short peptide can be calculated with a smaller lamda."""
    result = GetProDes(PEPTIDE).GetALL(paac_lamda=9, apaac_lamda=9)
    assert "PAAC29" in result
    assert "PAAC30" not in result


@pytest.mark.parametrize(
    "calculate_descriptors",
    [
        pytest.param(Autocorrelation.CalculateEachMoranAuto, id="moran"),
        pytest.param(Autocorrelation.CalculateEachGearyAuto, id="geary"),
    ],
)
@pytest.mark.parametrize(
    "length",
    [
        pytest.param(2, id="2-residues"),
        pytest.param(3, id="3-residues"),
        pytest.param(7, id="7-residues"),
        pytest.param(60, id="60-residues"),
    ],
)
def test_autocorrelation_of_uniform_protein_is_rejected(
    calculate_descriptors: Callable[..., Any], length: int
) -> None:
    """
    Moran and Geary descriptors are not calculated for a repeated amino acid.

    The variance is 0, but rounding can make it slightly larger, for example for
    three alanines and the polarizability.
    """
    properties = zip(
        Autocorrelation._AAProperty, Autocorrelation._AAPropertyName, strict=True
    )
    for values, name in properties:
        for amino_acid in AALetter:
            with pytest.raises(ValueError, match=f"same value of the property '{name}"):
                calculate_descriptors(amino_acid * length, values, name)


def test_empty_sequence_is_rejected() -> None:
    """An empty sequence is reported when the descriptor object is created."""
    message = "^GetProDes needs a protein sequence, but the given sequence is empty.$"
    with pytest.raises(ValueError, match=message):
        GetProDes("")
    with pytest.raises(ValueError, match=message):
        GetProDes()


def test_empty_sequence_is_not_a_valid_protein() -> None:
    """The sequence check returns 0 for an empty sequence."""
    assert ProteinCheck("") == 0


@pytest.mark.parametrize(
    ("calculate_descriptors", "minimum", "descriptor"),
    [
        pytest.param(
            AAComposition.CalculateAAComposition,
            1,
            "amino acid composition",
            id="composition",
        ),
        pytest.param(
            AAComposition.CalculateDipeptideComposition,
            2,
            "dipeptide composition",
            id="dipeptide",
        ),
        pytest.param(CTD.CalculateC, 1, "CTD composition", id="ctd-composition"),
        pytest.param(CTD.CalculateT, 2, "CTD transition", id="ctd-transition"),
        pytest.param(
            Autocorrelation.CalculateMoranAutoTotal,
            2,
            "Moran autocorrelation",
            id="moran",
        ),
        pytest.param(
            Autocorrelation.CalculateGearyAutoTotal,
            2,
            "Geary autocorrelation",
            id="geary",
        ),
        pytest.param(
            PseudoAAC.GetAAComposition,
            1,
            "amino acid composition",
            id="pseudo-aac-composition",
        ),
        pytest.param(
            QSO.GetAAComposition,
            1,
            "amino acid composition",
            id="quasi-sequence-order-composition",
        ),
        pytest.param(
            QSO.GetQuasiSequenceOrder1SW,
            1,
            "amino acid composition",
            id="quasi-sequence-order",
        ),
    ],
)
def test_minimum_length_is_reported(
    calculate_descriptors: Callable[..., Any], minimum: int, descriptor: str
) -> None:
    """A descriptor names the number of amino acids that it needs at least."""
    amino_acids = "amino acid" if minimum == 1 else "amino acids"
    with pytest.raises(ValueError, match="needs a protein sequence") as error:
        calculate_descriptors("A" * (minimum - 1))
    assert str(error.value) == (
        f"The {descriptor} needs a protein sequence of at least {minimum} "
        f"{amino_acids}, but got {minimum - 1}."
    )
    calculate_descriptors("AC"[:minimum])


@pytest.mark.parametrize(
    ("calculate_descriptors", "descriptor"),
    [
        pytest.param(
            Autocorrelation.CalculateEachMoranAuto, "Moran autocorrelation", id="moran"
        ),
        pytest.param(
            Autocorrelation.CalculateEachGearyAuto, "Geary autocorrelation", id="geary"
        ),
    ],
)
def test_error_for_uniform_protein_explains_the_reason(
    calculate_descriptors: Callable[..., Any], descriptor: str
) -> None:
    """The error for a repeated amino acid names the descriptor and the property."""
    with pytest.raises(ValueError, match="not defined") as error:
        calculate_descriptors("AAA", Autocorrelation._Steric, "Steric")
    assert str(error.value) == (
        f"The {descriptor} is not defined for this protein, because all of its "
        "residues have the same value of the property 'Steric'. This happens, for "
        "example, if the sequence repeats a single amino acid."
    )


def test_error_for_too_large_lamda_explains_the_solution() -> None:
    """The error for a too large lamda names the parameters that have to be changed."""
    with pytest.raises(ValueError, match="lamda") as error:
        PseudoAAC.GetAPseudoAAC("A", lamda=1)
    assert str(error.value) == (
        "lamda must be smaller than the length of the protein sequence, but lamda is 1 "
        "and the length is 1. Pass a smaller lamda (for GetALL: paac_lamda and "
        "apaac_lamda)."
    )


def test_error_for_empty_sequence_does_not_blame_lamda() -> None:
    """An empty sequence is reported as such if lamda is 0."""
    with pytest.raises(ValueError, match="at least 1 amino acid, but got 0"):
        PseudoAAC.GetAPseudoAAC("", lamda=0)
