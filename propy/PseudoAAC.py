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
"""
Instead of using the conventional 20-D amino acid composition to represent the
sample of a protein, Prof. Kuo-Chen Chou proposed the pseudo amino acid (PseAA)
composition in order for inluding the sequence-order information [1]_. Based on
the concept of Chou's pseudo amino acid composition, the server PseAA [2]_ was
designed in a flexible way, allowing users to generate various kinds of pseudo
amino acid composition for a given protein sequence by selecting different
parameters and their combinations. This module aims at computing two types of PseAA
descriptors: Type I [1]_ and Type II [3]_ [4]_.

References
----------
.. [1] Kuo-Chen Chou. Prediction of Protein Cellular Attributes Using
       Pseudo-Amino Acid Composition. PROTEINS: Structure, Function, and
       Genetics, 2001, 43: 246-255.

.. [2] http://www.csbio.sjtu.edu.cn/bioinf/PseAAC/
.. [3] http://www.csbio.sjtu.edu.cn/bioinf/PseAAC/type2.htm
.. [4] Kuo-Chen Chou. Using amphiphilic pseudo amino acid composition to
       predict enzyme subfamily classes. Bioinformatics, 2005, 21, 10-19.


The hydrophobicity values are from JACS, 1962, 84: 4240-4246. (C. Tanford).

The hydrophilicity values are from PNAS, 1981, 78:3824-3828 (T.P.Hopp & K.R.Woods).

The side-chain mass for each of the 20 amino acids.

CRC Handbook of Chemistry and Physics, 66th ed., CRC Press, Boca Raton, Florida (1985).

R.M.C. Dawson, D.C. Elliott, W.H. Elliott, K.M. Jones,
Data for Biochemical Research 3rd ed.,

Clarendon Press Oxford (1986).
"""

import math
from collections.abc import Mapping, Sequence

from propy import AALetter, _load_json
from propy.ProCheck import (
    _check_minimum_length,
    _explain_unknown_letters,
    _warn_about_unknown_letters,
)

_Hydrophobicity: dict[str, float] = _load_json("hydrophobicity.json")

_hydrophilicity: dict[str, float] = _load_json("hydrophilicity.json")

_residuemass: dict[str, float] = _load_json("residuemass.json")


_pK1: dict[str, float] = _load_json("pK1.json")

_pK2: dict[str, float] = _load_json("pK2.json")

_pI: dict[str, float] = _load_json("pI.json")


def _mean(listvalue: Sequence[float]) -> float:
    """
    The mean value of the list data.

    Examples
    --------
    >>> _mean(listvalue=[1, 2, 3])
    2.0
    """
    return sum(listvalue) / len(listvalue)


def _std(listvalue: Sequence[float], ddof: int = 1) -> float:
    """
    The standard deviation of the list data.

    Examples
    --------
    >>> _std(listvalue=[1, 2, 3])
    1.0
    """
    mean = _mean(listvalue)
    temp = [math.pow(i - mean, 2) for i in listvalue]
    res = math.sqrt(sum(temp) / (len(listvalue) - ddof))
    return res


def NormalizeEachAAP(AAP: Mapping[str, float]) -> dict[str, float]:
    """
    All of the amino acid indices are centralized and standardized before the
    calculation.

    Parameters
    ----------
    AAP is a dict form containing the properties of 20 amino acids.

    Returns
    -------
    result is the a dict form containing the normalized properties of 20 amino
    acids.

    Examples
    --------
    >>> result = NormalizeEachAAP(AAP=_Hydrophobicity)
    """
    if len(AAP) != 20:
        raise ValueError(
            "The property (AAP) must contain a value for each of the 20 amino acids, "
            f"but got {len(AAP)} values."
        )
    values = list(AAP.values())
    mean = _mean(values)
    std = _std(values, ddof=0)
    return {amino_acid: (value - mean) / std for amino_acid, value in AAP.items()}


def _normalize_properties(
    AAP: Sequence[Mapping[str, float]] | None,
) -> list[dict[str, float]]:
    """
    Normalize each of the given properties.

    This is slow compared to looking up a pair of residues, so do it once per
    correlation factor instead of once per pair.
    """
    if not AAP:
        raise ValueError(
            "AAP must contain at least one property, for example "
            "AAP=[_Hydrophobicity, _hydrophilicity]."
        )
    return [NormalizeEachAAP(prop) for prop in AAP]


def _calculate_correlation(
    Ri: str, Rj: str, normalized: list[dict[str, float]]
) -> float:
    """Compute the type I correlation of two residues from normalized properties."""
    theta = 0.0
    for prop in normalized:
        theta = theta + math.pow(prop[Ri] - prop[Rj], 2)
    return round(theta / len(normalized), 3)


def _calculate_correlations_for_apaac(
    Ri: str, Rj: str, normalized: list[dict[str, float]]
) -> tuple[float, float]:
    """Compute the type II correlations of two residues from normalized properties."""
    hydrophobicity, hydrophilicity = normalized
    theta1 = round(hydrophobicity[Ri] * hydrophobicity[Rj], 3)
    theta2 = round(hydrophilicity[Ri] * hydrophilicity[Rj], 3)
    return theta1, theta2


def _check_lamda(ProteinSequence: str, lamda: int) -> None:
    """Raise a ValueError if no residues have a distance of lamda."""
    length = len(ProteinSequence)
    if lamda > 0 and lamda >= length:
        raise ValueError(
            f"lamda must be smaller than the length of the protein sequence, but "
            f"lamda is {lamda} and the length is {length}. Pass a smaller lamda "
            "(for GetALL: paac_lamda and apaac_lamda)."
        )


# Type I descriptors###########################################################
# Pseudo-Amino Acid Composition descriptors####################################
def _GetCorrelationFunction(
    Ri: str = "S",
    Rj: str = "D",
    AAP: Sequence[Mapping[str, float]] = (
        _Hydrophobicity,
        _hydrophilicity,
        _residuemass,
    ),
) -> float:
    """
    Computing the correlation between two given amino acids using the above
    three properties.

    Parameters
    ----------
    Ri and Rj are the amino acids, respectively.

    Returns
    -------
    result is the correlation value between two amino acids.

    Examples
    --------
    >>> result = _GetCorrelationFunction(Ri="S", Rj="D")
    """
    return _calculate_correlation(Ri, Rj, _normalize_properties(AAP))


def _GetSequenceOrderCorrelationFactor(ProteinSequence: str, k: int = 1) -> float:
    """
    Computing the Sequence order correlation factor with gap equal to k based
    on [_Hydrophobicity, _hydrophilicity, _residuemass].

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence.
    k : int
        is the gap.

    Returns
    -------
    result : float
        the correlation factor value with the gap equal to k

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = _GetSequenceOrderCorrelationFactor(protein)
    """
    return GetSequenceOrderCorrelationFactor(
        ProteinSequence, k, AAP=(_Hydrophobicity, _hydrophilicity, _residuemass)
    )


def GetAAComposition(ProteinSequence: str) -> dict[str, float]:
    """
    Calculate the composition of Amino acids for a given protein sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence

    Returns
    -------
    result is a dict form containing the composition of 20 amino acids.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetAAComposition(protein)
    """
    _check_minimum_length(ProteinSequence, 1, "amino acid composition")
    _warn_about_unknown_letters(ProteinSequence)
    LengthSequence = len(ProteinSequence)
    Result = {}
    for i in AALetter:
        Result[i] = round(float(ProteinSequence.count(i)) / LengthSequence * 100, 3)
    return Result


def _GetPseudoAAC1(
    ProteinSequence: str, lamda: int = 10, weight: float = 0.05
) -> dict[str, float]:
    """
    Computing the first 20 of type I pseudo-amino acid compostion descriptors based on

    [_Hydrophobicity, _hydrophilicity, _residuemass].
    """
    _check_lamda(ProteinSequence, lamda)
    rightpart = 0.0
    for i in range(lamda):
        rightpart = rightpart + _GetSequenceOrderCorrelationFactor(
            ProteinSequence, k=i + 1
        )
    AAC = GetAAComposition(ProteinSequence)

    result = {}
    temp = 1 + weight * rightpart
    for index, char in enumerate(AALetter):
        result["PAAC" + str(index + 1)] = round(AAC[char] / temp, 3)

    return result


def _GetPseudoAAC2(
    ProteinSequence: str, lamda: int = 10, weight: float = 0.05
) -> dict[str, float]:
    """
    Computing the last lamda of type I pseudo-amino acid compostion descriptors based on

    [_Hydrophobicity, _hydrophilicity, _residuemass].
    """
    _check_lamda(ProteinSequence, lamda)
    rightpart = []
    for i in range(lamda):
        rightpart.append(_GetSequenceOrderCorrelationFactor(ProteinSequence, k=i + 1))

    result = {}
    temp = 1 + weight * sum(rightpart)
    for index in range(20, 20 + lamda):
        result["PAAC" + str(index + 1)] = round(
            weight * rightpart[index - 20] / temp * 100, 3
        )

    return result


def _GetPseudoAAC(
    ProteinSequence: str, lamda: int = 10, weight: float = 0.05
) -> dict[str, float]:
    """
    Computing all of type I pseudo-amino acid compostion descriptors based on
    three given properties. Note that the number of PAAC strongly depends on
    the lamda value. if lamda = 20, we can obtain 20+20=40 PAAC descriptors.
    The size of these values depends on the choice of lamda and weight
    simultaneously.

    AAP=[_Hydrophobicity, _hydrophilicity, _residuemass]

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    lamda : int
        reflects the rank of correlation and is a non-Negative integer, such as
        15. Note that (1) lamda must be smaller than the length of input
        protein sequence; (2) lamda must be non-Negative integer, such as 0, 1,
        2, ...; (3) when lamda =0, the output of PseAA server is the 20-D amino
        acid composition.
    weight factor : float
        is designed for the users to put weight on the additional PseAA
        components with respect to the conventional AA components. The user can
        select any value within the region from 0.05 to 0.7 for the weight
        factor.

    Returns
    -------
    result : Dict[str, float]
        contains calculated 20+lamda PAAC descriptors

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = _GetPseudoAAC(protein)
    """
    res: dict[str, float] = {}
    res.update(_GetPseudoAAC1(ProteinSequence, lamda=lamda, weight=weight))
    res.update(_GetPseudoAAC2(ProteinSequence, lamda=lamda, weight=weight))
    return res


# Type II descriptors##########################################################
# Amphiphilic Pseudo-Amino Acid Composition descriptors########################
def _GetCorrelationFunctionForAPAAC(
    Ri: str = "S",
    Rj: str = "D",
    AAP: Sequence[Mapping[str, float]] = (_Hydrophobicity, _hydrophilicity),
) -> tuple[float, float]:
    """
    Computing the correlation between two given amino acids using the above two
    properties for APAAC (type II PseAAC).

    Parameters
    ----------
    Ri and Rj are the amino acids, respectively.

    Returns
    -------
    result :
        the correlation value between two amino acids

    Examples
    --------
    >>> result = _GetCorrelationFunctionForAPAAC(Ri="S", Rj="D")
    """
    return _calculate_correlations_for_apaac(Ri, Rj, _normalize_properties(AAP))


def GetSequenceOrderCorrelationFactorForAPAAC(
    ProteinSequence: str, k: int = 1
) -> list[float]:
    """
    Computing the Sequence order correlation factor with gap equal to k based on

    [_Hydrophobicity, _hydrophilicity] for APAAC (type II PseAAC) .

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence

    k is the gap.

    Returns
    -------
    result is the correlation factor value with the gap equal to k.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCorrelationFactorForAPAAC(protein)
    """
    normalized = _normalize_properties((_Hydrophobicity, _hydrophilicity))
    LengthSequence = len(ProteinSequence)
    resHydrophobicity = []
    reshydrophilicity = []
    with _explain_unknown_letters(ProteinSequence):
        for i in range(LengthSequence - k):
            AA1 = ProteinSequence[i]
            AA2 = ProteinSequence[i + k]
            temp = _calculate_correlations_for_apaac(AA1, AA2, normalized)
            resHydrophobicity.append(temp[0])
            reshydrophilicity.append(temp[1])
    result = []
    result.append(round(sum(resHydrophobicity) / (LengthSequence - k), 3))
    result.append(round(sum(reshydrophilicity) / (LengthSequence - k), 3))
    return result


def GetAPseudoAAC1(
    ProteinSequence: str, lamda: int = 30, weight: float = 0.5
) -> dict[str, float]:
    """
    Computing the first 20 of type II pseudo-amino acid compostion descriptors based on

    [_Hydrophobicity, _hydrophilicity].
    """
    _check_lamda(ProteinSequence, lamda)
    rightpart = 0.0
    for i in range(lamda):
        rightpart = rightpart + sum(
            GetSequenceOrderCorrelationFactorForAPAAC(ProteinSequence, k=i + 1)
        )
    AAC = GetAAComposition(ProteinSequence)

    result = {}
    temp = 1 + weight * rightpart
    for index, char in enumerate(AALetter):
        result["APAAC" + str(index + 1)] = round(AAC[char] / temp, 3)

    return result


def GetAPseudoAAC2(
    ProteinSequence: str, lamda: int = 30, weight: float = 0.5
) -> dict[str, float]:
    """
    Computing the last lamda of type II pseudo-amino acid compostion descriptors

    based on (_Hydrophobicity, _hydrophilicity).
    """
    _check_lamda(ProteinSequence, lamda)
    rightpart = []
    for i in range(lamda):
        factors = GetSequenceOrderCorrelationFactorForAPAAC(ProteinSequence, k=i + 1)
        rightpart.append(factors[0])
        rightpart.append(factors[1])

    result = {}
    temp = 1 + weight * sum(rightpart)
    for index in range(20, 20 + 2 * lamda):
        result["APAAC" + str(index + 1)] = round(
            weight * rightpart[index - 20] / temp * 100, 3
        )

    return result


def GetAPseudoAAC(
    ProteinSequence: str, lamda: int = 30, weight: float = 0.5
) -> dict[str, float]:
    """
    Computing all of type II pseudo-amino acid compostion descriptors based on
    the given properties. Note that the number of PAAC strongly depends on the
    lamda value. if lamda = 20, we can obtain 20+20=40 PAAC descriptors. The
    size of these values depends on the choice of lamda and weight
    simultaneously.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence

    lamda : int
        reflects the rank of correlation and is a non-Negative integer, such as
        15. Note that (1)lamda must be smaller than the length of input
        protein sequence; (2) lamda must be non-Negative integer, such as 0, 1,
        2, ...; (3) when lamda =0, the output of PseAA server is the 20-D amino
        acid composition.
    weight : float
        is designed for the users to put weight on the additional PseAA
        components with respect to the conventional AA components. The user can
        select any value within the region from 0.05 to 0.7 for the weight
        factor.

    Returns
    -------
    result : Dict[str, float]
        contains calculated 20+lamda PAAC descriptors

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetAPseudoAAC(protein)
    """
    res: dict[str, float] = {}
    res.update(GetAPseudoAAC1(ProteinSequence, lamda=lamda, weight=weight))
    res.update(GetAPseudoAAC2(ProteinSequence, lamda=lamda, weight=weight))
    return res


# Type I descriptors###########################################################
# Pseudo-Amino Acid Composition descriptors####################################
# based on different properties################################################
def GetCorrelationFunction(
    Ri: str = "S", Rj: str = "D", AAP: Sequence[Mapping[str, float]] | None = None
) -> float:
    """
    Computing the correlation between two given amino acids using the given
    properties.

    Parameters
    ----------
    Ri : str
        amino acids
    Rj : str
        amino acids
    AAP : Sequence[Mapping[str, float]]
        contains the properties, each of which is a dict form.

    Returns
    -------
    result is the correlation value between two amino acids.

    Examples
    --------
    >>> GetCorrelationFunction(Ri="S", Rj="D", AAP=[_Hydrophobicity])
    0.546
    """
    return _calculate_correlation(Ri, Rj, _normalize_properties(AAP))


def GetSequenceOrderCorrelationFactor(
    ProteinSequence: str, k: int = 1, AAP: Sequence[Mapping[str, float]] | None = None
) -> float:
    """
    Computing the Sequence order correlation factor with gap equal to k based
    on the given properities.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    k : int
        the gap.
    AAP : Sequence[Mapping[str, float]]
        contains the properties, each of which is a dict form.

    Returns
    -------
    result is the correlation factor value with the gap equal to k.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCorrelationFactor(protein, AAP=[_Hydrophobicity])
    """
    normalized = _normalize_properties(AAP)
    LengthSequence = len(ProteinSequence)
    res = []
    with _explain_unknown_letters(ProteinSequence):
        for i in range(LengthSequence - k):
            AA1 = ProteinSequence[i]
            AA2 = ProteinSequence[i + k]
            res.append(_calculate_correlation(AA1, AA2, normalized))
    result = round(sum(res) / (LengthSequence - k), 3)
    return result


def GetPseudoAAC1(
    ProteinSequence: str,
    lamda: int = 30,
    weight: float = 0.05,
    AAP: Sequence[Mapping[str, float]] | None = None,
) -> dict[str, float]:
    """
    Computing the first 20 of type I pseudo-amino acid compostion descriptors
    based on the given properties.
    """
    _check_lamda(ProteinSequence, lamda)
    rightpart = 0.0
    for i in range(lamda):
        rightpart = rightpart + GetSequenceOrderCorrelationFactor(
            ProteinSequence, i + 1, AAP
        )
    AAC = GetAAComposition(ProteinSequence)

    result = {}
    temp = 1 + weight * rightpart
    for index, char in enumerate(AALetter):
        result["PAAC" + str(index + 1)] = round(AAC[char] / temp, 3)

    return result


def GetPseudoAAC2(
    ProteinSequence: str,
    lamda: int = 30,
    weight: float = 0.05,
    AAP: Sequence[Mapping[str, float]] | None = None,
) -> dict[str, float]:
    """
    Compute the last lamda of type I pseudo-amino acid compostion descriptors
    based on the given properties.
    """
    _check_lamda(ProteinSequence, lamda)
    rightpart = []
    for i in range(lamda):
        rightpart.append(GetSequenceOrderCorrelationFactor(ProteinSequence, i + 1, AAP))

    result = {}
    temp = 1 + weight * sum(rightpart)
    for index in range(20, 20 + lamda):
        result["PAAC" + str(index + 1)] = round(
            weight * rightpart[index - 20] / temp * 100, 3
        )

    return result


def GetPseudoAAC(
    ProteinSequence: str,
    lamda: int = 30,
    weight: float = 0.05,
    AAP: Sequence[Mapping[str, float]] | None = None,
) -> dict[str, float]:
    """
    Computing all of type I pseudo-amino acid compostion descriptors based on
    the given properties. Note that the number of PAAC strongly depends on the
    lamda value. if lamda = 20, we can obtain 20+20=40 PAAC descriptors. The
    size of these values depends on the choice of lamda and weight
    simultaneously. You must specify some properties into AAP.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    lamda : int
        reflects the rank of correlation and is a non-Negative integer, such as
        15. Note that (1)lamda must be smaller than the length of input
        protein sequence; (2) lamda must be non-Negative integer, such as 0, 1,
        2, ...; (3) when lamda =0, the output of PseAA server is the 20-D amino
        acid composition.
    weight : float
        is designed for the users to put weight on the additional PseAA components
        with respect to the conventional AA components. The user can select any
        value within the region from 0.05 to 0.7 for the weight factor.
    AAP : Sequence[Mapping[str, float]]
        contains the properties, each of which is a dict form.

    Returns
    -------
    result is a dict form containing calculated 20+lamda PAAC descriptors.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetPseudoAAC(protein, AAP=[_Hydrophobicity, _hydrophilicity])
    """
    res: dict[str, float] = {}
    res.update(GetPseudoAAC1(ProteinSequence, lamda, weight, AAP))
    res.update(GetPseudoAAC2(ProteinSequence, lamda, weight, AAP))
    return res
