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
Check whether the input protein sequence is a valid amino acid sequence.
"""

import inspect
import warnings
from collections.abc import Iterable, Iterator
from contextlib import contextmanager

from propy import AALetter


def _describe_unknown_letters(
    ProteinSequence: str, known_letters: Iterable[str] = AALetter
) -> str | None:
    """Describe the letters that are no amino acids, or return None without any."""
    known = set(known_letters)
    positions = [
        position
        for position, letter in enumerate(ProteinSequence, start=1)
        if letter not in known
    ]
    if not positions:
        return None
    first = ProteinSequence[positions[0] - 1]
    message = (
        f"The protein sequence contains {first!r} at position {positions[0]}, which "
        f"is not one of the 20 standard amino acids {''.join(AALetter)}."
    )
    if len(positions) > 1:
        message += f" In total, {len(positions)} positions have such a letter."
    if first.upper() in known:
        message += " Amino acids have to be uppercase: use ProteinSequence.upper()."
    return message


def _check_minimum_length(ProteinSequence: str, minimum: int, descriptor: str) -> None:
    """Raise a ValueError if the sequence is too short for a descriptor."""
    length = len(ProteinSequence)
    if length < minimum:
        raise ValueError(
            f"The {descriptor} needs a protein sequence of at least {minimum} "
            f"amino acid{'s' if minimum > 1 else ''}, but got {length}."
        )


def _get_caller_stack_level() -> int:
    """Get the stack level of the code that called propy, for warnings.warn."""
    level = 0
    frame = inspect.currentframe()
    while frame and frame.f_globals.get("__name__", "").split(".")[0] == "propy":
        frame = frame.f_back
        level += 1
    return level


def _warn_about_unknown_letters(
    ProteinSequence: str, known_letters: Iterable[str] = AALetter
) -> None:
    """Warn if the sequence has letters that a descriptor does not count."""
    message = _describe_unknown_letters(ProteinSequence, known_letters)
    if message:
        warnings.warn(
            f"{message} Such letters only count towards the length of the protein.",
            stacklevel=_get_caller_stack_level(),
        )


@contextmanager
def _explain_unknown_letters(ProteinSequence: str) -> Iterator[None]:
    """
    Turn the KeyError of a failed lookup into a ValueError that names the letter.

    The sequence is only checked after a lookup failed, because user-defined tables
    may contain more than the 20 standard amino acids.
    """
    try:
        yield
    except KeyError:
        message = _describe_unknown_letters(ProteinSequence)
        if message is None:  # the table is incomplete, not the sequence wrong
            raise
        raise ValueError(message) from None


def ProteinCheck(ProteinSequence: str) -> int:
    """
    Check whether the protein sequence is a valid amino acid sequence or not.

    Parameters
    ----------
    ProteinSequence : a pure protein sequence

    Returns
    -------
    flag : bool
        if the check is no problem, result will return the length of protein.
        if the check has problems, result will return 0.

    Examples
    --------
    >>> from propy.GetProteinFromUniprot import GetProteinSequence
    >>> protein = GetProteinSequence(ProteinID="Q9NQ39")
    >>> result = ProteinCheck(protein)
    """
    NumPro = len(ProteinSequence)
    flag = 0
    for i in ProteinSequence:
        if i not in AALetter:
            flag = 0
            break
        else:
            flag = NumPro

    return flag
