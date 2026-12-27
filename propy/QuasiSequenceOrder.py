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
Compute the quasi sequence order descriptors based on the given protein
sequence. We can obtain two types of descriptors: Sequence-order-coupling
number and quasi-sequence-order descriptors [1]_ [2]_. Two distance matrixes
between 20 amino acids are employed, e.g. the one by Schneider and Wrede [3]_.

References
----------
.. [1] Kuo-Chen Chou. Prediction of Protein Subcellar Locations by Incorporating
       Quasi-Sequence-Order Effect. Biochemical and Biophysical Research
       Communications 2000, 278, 477-483.

.. [2] Kuo-Chen Chou and Yu-Dong Cai. Prediction of Protein sucellular locations by
       GO-FunD-PseAA predictor, Biochemical and Biophysical Research
       Communications, 2004, 320, 1236-1239.

.. [3] Gisbert Schneider and Paul wrede. The Rational Design of Amino Acid
       Sequences by Artifical Neural Networks and Simulated Molecular
       Evolution: Do Novo Design of an Idealized Leader Cleavge Site. Biophys
       Journal, 1994, 66, 335-344.
"""

import math
from collections.abc import Mapping

from propy import AALetter, _load_json
from propy.ProCheck import (
    _check_minimum_length,
    _explain_unknown_letters,
    _warn_about_unknown_letters,
)

# Distance is the Schneider-Wrede physicochemical distance matrix
# used by Chou et. al.
_Distance1: dict[str, float] = _load_json(
    "schneider-wrede-physicochemical-distance-matrix.json"
)

# Distance is the Grantham chemical distance matrix used by Grantham et. al.
_Distance2: dict[str, int] = _load_json("grantham-chemical-distance-matrix.json")


def GetSequenceOrderCouplingNumber(
    ProteinSequence: str,
    d: int = 1,
    distancematrix: Mapping[str, float] | None = _Distance1,
) -> float:
    """
    Compute the dth-rank sequence order coupling number for a protein.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    d : int
        the gap between two amino acids.
    distancematrix : Mapping[str, float]

    Returns
    -------
    tau : float

    Example
    -------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCouplingNumber(protein)
    """
    if not distancematrix:
        raise ValueError(
            "distancematrix must contain a distance for each of the 400 pairs of "
            "amino acids. GetAAIndex23 returns such a matrix."
        )
    NumProtein = len(ProteinSequence)
    tau = 0.0
    with _explain_unknown_letters(ProteinSequence):
        for i in range(NumProtein - d):
            temp1 = ProteinSequence[i]
            temp2 = ProteinSequence[i + d]
            tau = tau + math.pow(distancematrix[temp1 + temp2], 2)
    return round(tau, 3)


def GetSequenceOrderCouplingNumberp(
    ProteinSequence: str,
    maxlag: int = 30,
    distancematrix: Mapping[str, float] | None = None,
) -> dict[str, float]:
    """
    Compute the sequence order coupling numbers from 1 to maxlag
    for a given protein sequence based on the user-defined property.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger
        than maxlag.
    distancematrix : Mapping[str, float]
        contains 400 distance values

    Returns
    -------
    Tau : Dict[str, float]
        contains all sequence order coupling numbers based on the given property

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCouplingNumberp(protein, distancematrix=_Distance1)
    """
    Tau = {}
    for i in range(maxlag):
        Tau["tau" + str(i + 1)] = GetSequenceOrderCouplingNumber(
            ProteinSequence, i + 1, distancematrix
        )
    return Tau


def GetSequenceOrderCouplingNumberSW(
    ProteinSequence: str,
    maxlag: int = 30,
    distancematrix: Mapping[str, float] = _Distance1,
) -> dict[str, float]:
    """
    Compute the sequence order coupling numbers from 1 to maxlag for a given
    protein sequence based on the Schneider-Wrede physicochemical distance
    matrix.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger than
        maxlag
    distancematrix : Mapping[str, float]
        contains Schneider-Wrede physicochemical distance matrix

    Returns
    -------
    Tau : Dict[str, float]
        contains all sequence order coupling numbers based on the
        Schneider-Wrede physicochemical distance matrix

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCouplingNumberSW(protein)
    """
    Tau = {}
    for i in range(maxlag):
        Tau["tausw" + str(i + 1)] = GetSequenceOrderCouplingNumber(
            ProteinSequence, i + 1, distancematrix
        )
    return Tau


def GetSequenceOrderCouplingNumberGrant(
    ProteinSequence: str,
    maxlag: int = 30,
    distancematrix: Mapping[str, float] = _Distance2,
) -> dict[str, float]:
    """
    Compute the sequence order coupling numbers from 1 to maxlag for a given
    protein sequence based on the Grantham chemical distance matrix.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger than
        maxlag
    distancematrix : Mapping[str, float]
        contains Schneider-Wrede physicochemical distance matrix

    Returns
    -------
    Tau : Dict[str, float]
        contains all sequence order coupling numbers based on the Grantham
        chemical distance matrix

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCouplingNumberGrant(protein)
    """
    Tau = {}
    for i in range(maxlag):
        Tau["taugrant" + str(i + 1)] = GetSequenceOrderCouplingNumber(
            ProteinSequence, i + 1, distancematrix
        )
    return Tau


def GetSequenceOrderCouplingNumberTotal(
    ProteinSequence: str, maxlag: int = 30
) -> dict[str, float]:
    """
    Compute the sequence order coupling numbers from 1 to maxlag for a given
    protein sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Returns
    -------
    result : Dict[str, float]
        contains all sequence order coupling numbers

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSequenceOrderCouplingNumberTotal(protein)
    """
    Tau: dict[str, float] = {}
    Tau.update(GetSequenceOrderCouplingNumberSW(ProteinSequence, maxlag=maxlag))
    Tau.update(GetSequenceOrderCouplingNumberGrant(ProteinSequence, maxlag=maxlag))
    return Tau


def GetAAComposition(ProteinSequence: str) -> dict[str, float]:
    """
    Calculate the composition of Amino acids for a given protein sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence

    Returns
    -------
    result : Dict[str, float]
        contains the composition of 20 amino acids.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> from propy.AAComposition import CalculateAAComposition
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = CalculateAAComposition(protein)
    """
    _check_minimum_length(ProteinSequence, 1, "amino acid composition")
    _warn_about_unknown_letters(ProteinSequence)
    LengthSequence = len(ProteinSequence)
    result: dict[str, float] = {}
    for i in AALetter:
        result[i] = round(float(ProteinSequence.count(i)) / LengthSequence, 3)
    return result


def _calculate_composition_part(
    ProteinSequence: str, denominator: float
) -> list[float]:
    """
    Divide the frequency of each amino acid by the given denominator.

    The results have 6 significant digits instead of 6 decimals: the denominator
    is about 10**7 for the Grantham distances, so that all decimals would be 0.
    """
    _check_minimum_length(ProteinSequence, 1, "amino acid composition")
    _warn_about_unknown_letters(ProteinSequence)
    length = len(ProteinSequence)
    return [
        float(f"{ProteinSequence.count(letter) / length / denominator:.6g}")
        for letter in AALetter
    ]


def GetQuasiSequenceOrder1(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] | None = None,
) -> dict[str, float]:
    """
    Compute the first 20 quasi-sequence-order descriptors for a given protein
    sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder1(protein, distancematrix=_Distance1)

    see :py:func:`GetQuasiSequenceOrder` for the choice of parameters.
    """
    rightpart = 0.0
    for i in range(maxlag):
        rightpart = rightpart + GetSequenceOrderCouplingNumber(
            ProteinSequence, i + 1, distancematrix
        )
    result: dict[str, float] = {}
    temp = 1 + weight * rightpart
    for index, value in enumerate(_calculate_composition_part(ProteinSequence, temp)):
        result["QSO" + str(index + 1)] = value

    return result


def GetQuasiSequenceOrder2(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] | None = None,
) -> dict[str, float]:
    """
    Compute the last maxlag quasi-sequence-order descriptors for a given
    protein sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder2(protein, distancematrix=_Distance1)

    see :py:func:`GetQuasiSequenceOrder` for the choice of parameters.
    """
    rightpart = []
    for i in range(maxlag):
        rightpart.append(
            GetSequenceOrderCouplingNumber(ProteinSequence, i + 1, distancematrix)
        )
    result = {}
    temp = 1 + weight * sum(rightpart)
    for index in range(20, 20 + maxlag):
        result["QSO" + str(index + 1)] = round(weight * rightpart[index - 20] / temp, 6)
    return result


def GetQuasiSequenceOrder1SW(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] = _Distance1,
) -> dict[str, float]:
    """
    Compute the first 20 quasi-sequence-order descriptors for a given protein
    sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder1SW(protein)

    see :py:func:`GetQuasiSequenceOrder` for the choice of parameters.
    """
    rightpart = 0.0
    for i in range(maxlag):
        rightpart = rightpart + GetSequenceOrderCouplingNumber(
            ProteinSequence, i + 1, distancematrix
        )
    result = {}
    temp = 1 + weight * rightpart
    for index, value in enumerate(_calculate_composition_part(ProteinSequence, temp)):
        result["QSOSW" + str(index + 1)] = value

    return result


def GetQuasiSequenceOrder2SW(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] = _Distance1,
) -> dict[str, float]:
    """
    Compute the last maxlag quasi-sequence-order descriptors for a given
    protein sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder2SW(protein)

    see :py:func:`GetQuasiSequenceOrder` for the choice of parameters.
    """
    rightpart = []
    for i in range(maxlag):
        rightpart.append(
            GetSequenceOrderCouplingNumber(ProteinSequence, i + 1, distancematrix)
        )
    result = {}
    temp = 1 + weight * sum(rightpart)
    for index in range(20, 20 + maxlag):
        result["QSOSW" + str(index + 1)] = round(
            weight * rightpart[index - 20] / temp, 6
        )

    return result


def GetQuasiSequenceOrder1Grant(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] = _Distance2,
) -> dict[str, float]:
    """
    Compute the first 20 quasi-sequence-order descriptors for a given protein
    sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder1Grant(protein)

    see :py:func:`GetQuasiSequenceOrder` for the choice of parameters.
    """
    rightpart = 0.0
    for i in range(maxlag):
        rightpart = rightpart + GetSequenceOrderCouplingNumber(
            ProteinSequence, i + 1, distancematrix
        )
    result = {}
    temp = 1 + weight * rightpart
    for index, value in enumerate(_calculate_composition_part(ProteinSequence, temp)):
        result["QSOgrant" + str(index + 1)] = value

    return result


def GetQuasiSequenceOrder2Grant(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] = _Distance2,
) -> dict[str, float]:
    """
    Compute the last maxlag quasi-sequence-order descriptors for a given
    protein sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder2Grant(protein)

    see :py:func:`GetQuasiSequenceOrder` for the choice of parameters.
    """
    rightpart = []
    for i in range(maxlag):
        rightpart.append(
            GetSequenceOrderCouplingNumber(ProteinSequence, i + 1, distancematrix)
        )
    result = {}
    temp = 1 + weight * sum(rightpart)
    for index in range(20, 20 + maxlag):
        result["QSOgrant" + str(index + 1)] = round(
            weight * rightpart[index - 20] / temp, 6
        )

    return result


def GetQuasiSequenceOrder(
    ProteinSequence: str, maxlag: int = 30, weight: float = 0.1
) -> dict[str, float]:
    """
    Compute quasi-sequence-order descriptors for a given protein.

    See [1]_ for details.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger than
        maxlag
    weight : float, optional (default: 0.1)
        a weight factor. Please see reference 1 for its choice.

    Returns
    -------
    result : Dict[str, float]
        contains all quasi-sequence-order descriptors

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrder(protein)
    """
    result: dict[str, float] = {}
    result.update(GetQuasiSequenceOrder1SW(ProteinSequence, maxlag, weight, _Distance1))
    result.update(GetQuasiSequenceOrder2SW(ProteinSequence, maxlag, weight, _Distance1))
    result.update(
        GetQuasiSequenceOrder1Grant(ProteinSequence, maxlag, weight, _Distance2)
    )
    result.update(
        GetQuasiSequenceOrder2Grant(ProteinSequence, maxlag, weight, _Distance2)
    )
    return result


def GetQuasiSequenceOrderp(
    ProteinSequence: str,
    maxlag: int = 30,
    weight: float = 0.1,
    distancematrix: Mapping[str, float] | None = None,
) -> dict[str, float]:
    """
    Compute quasi-sequence-order descriptors for a given protein.

    See [1]_ for details.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence
    maxlag : int, optional (default: 30)
        the maximum lag and the length of the protein should be larger than
        maxlag
    weight : float, optional (default: 0.1)
        a weight factor. Please see reference 1 for its choice.
    distancematrix : Mapping[str, float]
        contains 400 distance values

    Returns
    -------
    result : Dict[str, float]
        contains all quasi-sequence-order descriptors

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetQuasiSequenceOrderp(protein, distancematrix=_Distance1)
    """
    result: dict[str, float] = {}
    result.update(
        GetQuasiSequenceOrder1(ProteinSequence, maxlag, weight, distancematrix)
    )
    result.update(
        GetQuasiSequenceOrder2(ProteinSequence, maxlag, weight, distancematrix)
    )
    return result
