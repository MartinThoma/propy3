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
The module is used for computing the composition of amino acids, dipetide and
3-mers (tri-peptide) for a given protein sequence [1]_ [2]_ [3]_.

References
----------
.. [1] Reczko, M. and Bohr, H. (1994) The DEF data base of sequence based protein
   fold class predictions. Nucleic Acids Res, 22, 3616-3619.

.. [2] Hua, S. and Sun, Z. (2001) Support vector machine approach for protein
   subcellular localization prediction. Bioinformatics, 17, 721-728.

.. [3] Grassmann, J., Reczko, M., Suhai, S. and Edler, L. (1999) Protein fold
   class prediction: new methods of statistical classification. Proc Int Conf
   Intell Syst Mol Biol, 106-112.
"""

from collections import Counter
from typing import Any

from propy import AALetter
from propy.ProCheck import _check_minimum_length, _warn_about_unknown_letters


def _count_kmers(ProteinSequence: str, k: int) -> Counter[str]:
    """
    Count the sub-sequences of k residues, including those that overlap.

    str.count and re.findall do not count overlapping ones: they find "AA" only
    once in "AAA".
    """
    return Counter(
        ProteinSequence[i : i + k] for i in range(len(ProteinSequence) - k + 1)
    )


def CalculateAAComposition(ProteinSequence: str) -> dict[str, float]:
    """
    Calculate the composition of Amino acids for a given protein sequence.

    Parameters
    ----------
    ProteinSequence: str
        a pure protein sequence

    Returns
    -------
    result : Dict[str, float]
        contains the composition of 20 amino acids.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = CalculateAAComposition(protein)
    """
    _check_minimum_length(ProteinSequence, 1, "amino acid composition")
    _warn_about_unknown_letters(ProteinSequence)
    sequence_length = len(ProteinSequence)
    result: dict[str, float] = {}
    for i in AALetter:
        result[i] = round(float(ProteinSequence.count(i)) / sequence_length * 100, 3)
    return result


def CalculateDipeptideComposition(ProteinSequence: str) -> dict[str, float]:
    """
    Calculate the composition of dipeptidefor a given protein sequence.

    Parameters
    ----------
    ProteinSequence : a pure protein sequence

    Returns
    -------
    result : Dict[str, float]
        contains the composition of 400 dipeptides

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = CalculateDipeptideComposition(protein)
    """
    _check_minimum_length(ProteinSequence, 2, "dipeptide composition")
    _warn_about_unknown_letters(ProteinSequence)
    sequence_length = len(ProteinSequence)
    counts = _count_kmers(ProteinSequence, 2)
    result = {}
    for i in AALetter:
        for j in AALetter:
            dipeptide = i + j
            result[dipeptide] = round(
                counts[dipeptide] / (sequence_length - 1) * 100, 2
            )
    return result


def Getkmers() -> list[str]:
    """
    Get the amino acid list of 3-mers.

    Returns
    -------
    result : List[str]
        contains 8000 tri-peptides

    Examples
    --------
    >>> result = Getkmers()
    """
    kmers = []
    for i in AALetter:
        for j in AALetter:
            for k in AALetter:
                kmers.append(i + j + k)
    return kmers


def GetSpectrumDict(proteinsequence: str) -> dict[str, int]:
    """
    Calcualte the spectrum descriptors of 3-mers for a given protein.

    Parameters
    ----------
    proteinsequence : a pure protein sequence

    Returns
    -------
    result : Dict[str, int]
        contains the composition values of 8000 3-mers

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = GetSpectrumDict(protein)
    """
    _warn_about_unknown_letters(proteinsequence)
    counts = _count_kmers(proteinsequence, 3)
    return {kmer: counts[kmer] for kmer in Getkmers()}


def CalculateAADipeptideComposition(ProteinSequence: str) -> dict[str, float]:
    """
    Calculate the composition of AADs, dipeptide and 3-mers for a given protein
    sequence.

    Parameters
    ----------
    ProteinSequence : str
        a pure protein sequence

    Returns
    -------
    result : Dict[str, float]
        contains all composition values of AADs, dipeptide and 3-mers (8420).

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = CalculateAADipeptideComposition(protein)
    """
    result: dict[Any, Any] = {}
    result.update(CalculateAAComposition(ProteinSequence))
    result.update(CalculateDipeptideComposition(ProteinSequence))
    result.update(GetSpectrumDict(ProteinSequence))
    return result
