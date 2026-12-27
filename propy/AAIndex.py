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
This module is used for obtaining the properties of amino acids or their pairs
from the aaindex database.
"""

import logging
import os
from collections.abc import Callable
from importlib.resources import files
from typing import Any, cast
from urllib.request import urlretrieve

from propy import AALetter

logger = logging.getLogger(__name__)


class Record:
    """Amino acid index (AAindex) Record."""

    aakeys = "ARNDCQEGHILKMFPSTWYV"

    def __init__(self) -> None:
        self.key: str | None = None
        self.desc = ""
        self.ref = ""
        self.authors = ""
        self.title = ""
        self.journal = ""
        self.correlated: dict[str, float] = {}
        self.index: dict[str, float | None] = {}
        self.comment = ""

    def extend(self, row: list[float | None]) -> None:
        """Extend self.index by the elements of the list."""
        i = len(self.index)
        for x in row:
            self.index[self.aakeys[i]] = x
            i += 1

    def get(
        self, aai: str, aaj: str | None = None, d: float | None = None
    ) -> float | None:
        if aaj is not None:
            raise ValueError(
                f"{self.key} is an aaindex1 entry with one value per amino acid, not a "
                "matrix with one value per pair of amino acids."
            )
        return self.index.get(aai, d)

    def __getitem__(self, aai: str) -> float | None:
        return self.get(aai)

    def median(self) -> float:
        x = sorted(value for value in self.index.values() if value is not None)
        half = len(x) // 2
        if len(x) % 2 == 1:
            return x[half]
        return (x[half - 1] + x[half]) / 2.0

    def __str__(self) -> str:
        desc = self.desc.replace("\n", " ").strip()
        return f"{self.__class__.__name__}({self.key}: {desc})"


_aaindex: dict[str | None, Record] = {}


class MatrixRecord(Record):
    """Matrix record for mutation matrices or pair-wise contact potentials."""

    def __init__(self) -> None:
        Record.__init__(self)
        self.index: list[list[float | None]] = []  # type: ignore[assignment]
        self.rows: dict[str, int] = {}
        self.cols: dict[str, int] = {}

    def extend(self, row: list[float | None]) -> None:
        self.index.append(row)

    def _get(self, aai: str, aaj: str) -> float | None:
        i = self.rows[aai]
        j = self.cols[aaj]
        return self.index[i][j]

    def get(  # type: ignore[override]
        self, aai: str, aaj: str, d: float | None = None
    ) -> float | None:
        try:
            return self._get(aai, aaj)
        except Exception as e:
            logger.debug(e)
            pass
        try:
            return self._get(aaj, aai)
        except Exception as e:
            logger.debug(e)
            return d

    def __getitem__(self, aaij: str) -> float | None:
        return self.get(aaij[0], aaij[1])

    def median(self) -> float:
        x = []
        for y in self.index:
            x.extend([value for value in y if value is not None])
        x.sort()
        if len(x) % 2 == 1:
            return x[len(x) // 2]
        return sum(x[len(x) // 2 - 1 : len(x) // 2 + 1]) / 2.0


def search(
    pattern: str, searchtitle: bool = True, casesensitive: bool = False
) -> list[Record]:
    """
    Search for pattern in description and title (optional) of all records and
    return matched records as list. By default search case insensitive.
    """
    whatcase: Callable[[str], str] = lambda i: i
    if not casesensitive:
        pattern = pattern.lower()
        whatcase = lambda i: i.lower()
    matches = []
    for record in _aaindex.values():
        if (
            pattern in whatcase(record.desc)
            or searchtitle
            and pattern in whatcase(record.title)
        ):
            matches.append(record)
    return matches


def grep(pattern: str) -> None:
    """
    Search for pattern in title and description of all records (case
    insensitive) and print results on standard output.
    """
    for record in search(pattern):
        print(record)


def get(key: str) -> Record:
    """Get record for key."""
    if len(_aaindex) == 0:
        init()
    return _aaindex[key]


def _float_or_None(x: str) -> float | None:
    if x == "NA" or x == "-":
        return None
    return float(x)


def init(path: str | None = None, index: str = "123") -> None:
    """
    Read in the aaindex files. You need to run this (once) before you can
    access any records. If no path is given, the aaindex files bundled with
    propy are used. If a directory path is given and the files are missing
    there, they are downloaded into it. By default all three aaindex files are
    read in.
    """
    index = str(index)
    if path is None:
        path = str(files("propy").joinpath("aaindex"))
        logger.debug(f'Reading aaindex files from "{path}"')
    if "1" in index:
        _parse(os.path.join(path, "aaindex1"), Record)
    if "2" in index:
        _parse(os.path.join(path, "aaindex2"), MatrixRecord)
    if "3" in index:
        _parse(os.path.join(path, "aaindex3"), MatrixRecord)


def init_from_file(filename: str, type: type[Record] = Record) -> None:
    _parse(filename, type)


def _parse(filename: str, rec: type[Record], quiet: bool = True) -> None:
    """
    Parse aaindex input file. `rec` must be `Record` for aaindex1 and
    `MarixRecord` for aaindex2 and aaindex3.
    """
    if not os.path.exists(filename):
        url = (
            "https://www.genome.jp/ftp/db/community/aaindex/"
            + os.path.split(filename)[1]
        )
        logger.debug(f'Downloading "{url}"')
        filename = urlretrieve(url, filename)[0]
    logger.debug(f'Saved to "{filename}"')
    with open(filename, encoding="utf-8") as f:
        current = rec()
        lastkey = None
        for line in f:
            key = line[0:2]
            if key[0] == " ":
                key = lastkey  # type: ignore
            if key == "//":
                _aaindex[current.key] = current
                current = rec()
            elif key == "H ":
                current.key = line[2:].strip()
            elif key == "R ":
                current.ref += line[2:]
            elif key == "D ":
                current.desc += line[2:]
            elif key == "A ":
                current.authors += line[2:]
            elif key == "T ":
                current.title += line[2:]
            elif key == "J ":
                current.journal += line[2:]
            elif key == "* ":
                current.comment += line[2:]
            elif key == "C ":
                a = line[2:].split()
                for i in range(0, len(a), 2):
                    current.correlated[a[i]] = float(a[i + 1])
            elif key == "I ":
                a = line[1:].split()
                if a[0] != "A/L":
                    current.extend([_float_or_None(el) for el in a])
                elif list(Record.aakeys) != [i[0] for i in a] + [i[-1] for i in a]:
                    print("Warning: wrong amino acid sequence for", current.key)
                else:
                    try:
                        assert list(Record.aakeys[:10]) == [i[0] for i in a]
                        assert list(Record.aakeys[10:]) == [i[2] for i in a]
                    except Exception as e:
                        logger.debug(e)
                        print("Warning: wrong amino acid sequence for", current.key)
            elif key == "M ":
                current = cast(MatrixRecord, current)  # TODO: is this guaranteed?
                a = line[2:].split()
                if a[0] == "rows":
                    if a[4] == "rows":
                        a.pop(4)
                    assert a[3] == "cols"
                    assert len(a) == 6
                    for i, aa in enumerate(a[2]):
                        current.rows[aa] = i
                    for i, aa in enumerate(a[5]):
                        current.cols[aa] = i
                else:
                    current.extend([_float_or_None(el) for el in a])
            elif not quiet:
                print(f'Warning: line starts with "{key}"')
            lastkey = key


def GetAAIndex1(name: str, path: str | None = ".") -> dict[str, float | Any]:
    """
    Get the amino acid property values from aaindex1.

    Parameters
    ----------
    name : str
        name of amino acid property (e.g., KRIW790103)

    Returns
    -------
    result : Dict[str, float]
        contains the properties of 20 amino acids

    Examples
    --------
    >>> result = GetAAIndex1("KRIW790103", path=None)
    """

    init(path=path)
    name = str(name)
    temp = get(name.strip())
    res: dict[str, float | Any] = {}  # Any: a few entries have missing values (None)
    for i in AALetter:
        res[i] = temp.get(i)
    return res


def GetAAIndex23(name: str, path: str | None = ".") -> dict[str, float | Any]:
    """
    Get the amino acid property values from aaindex2 and aaindex3.

    Parameters
    ----------
    name : str
        name of amino acid property (e.g. TANS760101, GRAR740104)

    Returns
    -------
    result : Dict[str, float]
        contains the properties of 400 amino acid pairs

    Examples
    --------
    >>> result = GetAAIndex23("TANS760101", path=None)
    """
    init(path=path)
    name = str(name)
    temp = get(name.strip())
    res: dict[str, float | Any] = {}  # Any: a few entries have missing values (None)
    for i in AALetter:
        for j in AALetter:
            res[i + j] = temp.get(i, j)
    return res
