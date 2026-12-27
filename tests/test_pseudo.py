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
from collections.abc import Callable
from typing import Any

import pytest

from propy import PseudoAAC
from propy.AAIndex import GetAAIndex1
from propy.PseudoAAC import (
    GetAPseudoAAC,
    GetPseudoAAC,
    _GetPseudoAAC,
    _hydrophilicity,
    _Hydrophobicity,
    _pI,
    _pK1,
    _pK2,
)


@pytest.mark.parametrize(
    "residue",
    [
        pytest.param("A", id="alanine"),
        pytest.param("F", id="phenylalanine"),
        pytest.param("G", id="glycine"),
        pytest.param("I", id="isoleucine"),
        pytest.param("L", id="leucine"),
        pytest.param("M", id="methionine"),
        pytest.param("N", id="asparagine"),
        pytest.param("P", id="proline"),
        pytest.param("Q", id="glutamine"),
        pytest.param("S", id="serine"),
        pytest.param("T", id="threonine"),
        pytest.param("V", id="valine"),
        pytest.param("W", id="tryptophan"),
    ],
)
def test_isoelectric_point_of_neutral_residue(residue: str) -> None:
    """
    The pI of a residue without an ionisable side chain is the mean of pK1 and pK2.

    The tables are rounded and come from more than one source, hence the
    tolerance of 0.1.
    """
    assert _pI[residue] == pytest.approx((_pK1[residue] + _pK2[residue]) / 2, abs=0.1)


@pytest.mark.parametrize(
    ("table", "aaindex_id"),
    [
        pytest.param(_pK1, "FASG760105", id="pK1"),
        pytest.param(_pK2, "FASG760104", id="pK2"),
        pytest.param(_pI, "ZIMJ680104", id="pI"),
    ],
)
def test_asparagine_matches_aaindex(table: dict[str, float], aaindex_id: str) -> None:
    """
    The pK1, pK2 and pI values of asparagine agree with AAindex.

    The PseAAC server, from which the tables were taken, lists the values of
    arginine for asparagine (issue #37).
    """
    assert table["N"] == GetAAIndex1(aaindex_id, path=None)["N"]


def test_main() -> None:
    protein = "MTDRARLRLHDTAAGVVRDFVPLRPGHVSIYLCGATVQGLPHIGHVRSGVAFDILRRWLL\
ARGYDVAFIRNVTDIEDKILAKAAAAGRPWWEWAATHERAFTAAYDALDVLPPSAEPRAT\
GHITQMIEMIERLIQAGHAYTGGGDVYFDVLSYPEYGQLSGHKIDDVHQGEGVAAGKRDQ\
RDFTLWKGEKPGEPSWPTPWGRGRPGWHLECSAMARSYLGPEFDIHCGGMDLVFPHHENE\
IAQSRAAGDGFARYWLHNGWVTMGGEKMSKSLGNVLSMPAMLQRVRPAELRYYLGSAHYR\
SMLEFSETAMQDAVKAYVGLEDFLHRVRTRVGAVCPGDPTPRFAEALDDDLSVPIALAEI\
HHVRAEGNRALDAGDHDGALRSASAIRAMMGILGCDPLDQRWESRDETSAALAAVDVLVQ\
AELQNREKAREQRNWALADEIRGRLKRAGIEVTDTADGPQWSLLGGDTK"
    protein = protein.strip()
    #     temp=_GetCorrelationFunction('S','D')
    #     print temp
    #
    #     print _GetSequenceOrderCorrelationFactor(protein,k=4)
    #
    #     PAAC1=_GetPseudoAAC1(protein,lamda=4)
    #     for i in PAAC1:
    #         print i, PAAC1[i]
    #     PAAC2=_GetPseudoAAC2(protein,lamda=4)
    #     for i in PAAC2:
    #         print i, PAAC2[i]
    #     print len(PAAC1)
    #     print _GetSequenceOrderCorrelationFactorForAPAAC(protein,k=1)
    #     APAAC1=_GetAPseudoAAC1(protein,lamda=4)
    #     for i in APAAC1:
    #         print i, APAAC1[i]

    #     APAAC2=GetAPseudoAAC2(protein,lamda=4)
    #     for i in APAAC2:
    #         print i, APAAC2[i]
    #     APAAC=GetAPseudoAAC(protein,lamda=4)
    #
    #     for i in APAAC:
    #         print i, APAAC[i]

    PAAC = GetPseudoAAC(protein, lamda=5, AAP=[_Hydrophobicity, _hydrophilicity])

    for i in PAAC:
        print(i, PAAC[i])


@pytest.mark.parametrize(
    "calculate_descriptors",
    [
        pytest.param(_GetPseudoAAC, id="type-1-default-properties"),
        pytest.param(
            lambda protein, lamda: GetPseudoAAC(protein, lamda, AAP=[_pI]),
            id="type-1-given-properties",
        ),
        pytest.param(GetAPseudoAAC, id="type-2"),
    ],
)
def test_normalization_count_is_independent_of_length(
    calculate_descriptors: Callable[..., Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Longer proteins need no additional normalization of the property tables.

    Normalizing the tables for every pair of residues made up most of the runtime.
    """
    calls = []
    normalize = PseudoAAC.NormalizeEachAAP

    def count_normalization(AAP: dict[str, float]) -> dict[str, float]:
        calls.append(1)
        return normalize(AAP)

    monkeypatch.setattr(PseudoAAC, "NormalizeEachAAP", count_normalization)

    calculate_descriptors("ACDEFGHIKL", lamda=5)
    calls_short = len(calls)
    calls.clear()
    calculate_descriptors("ACDEFGHIKL" * 10, lamda=5)

    assert calls_short > 0
    assert len(calls) == calls_short


def test_amphiphilic_correlation_of_two_residues() -> None:
    """The type II correlations are the products of the normalized properties."""
    hydrophobicity = {"A": 0.5, "C": 1.2345}
    hydrophilicity = {"A": 2.0, "C": -0.3333}
    result = PseudoAAC._calculate_correlations_for_apaac(
        "A", "C", [hydrophobicity, hydrophilicity]
    )
    assert result == (0.617, -0.667)


@pytest.mark.parametrize(
    "lag", [pytest.param(1, id="neighbours"), pytest.param(2, id="lag-2")]
)
def test_amphiphilic_correlation_factor_is_mean_of_products(lag: int) -> None:
    """The type II correlation factors are means over the pairs with a distance of k."""
    protein = "ACDWKR"
    result = PseudoAAC.GetSequenceOrderCorrelationFactorForAPAAC(protein, k=lag)
    expected = []
    for prop in (_Hydrophobicity, _hydrophilicity):
        values = [PseudoAAC.NormalizeEachAAP(prop)[residue] for residue in protein]
        products = [a * b for a, b in zip(values, values[lag:], strict=False)]
        expected.append(sum(products) / len(products))
    assert result == pytest.approx(expected, abs=0.001)
    assert result == [round(value, 3) for value in result]


@pytest.mark.parametrize(
    ("calculate_descriptors", "names"),
    [
        pytest.param(
            _GetPseudoAAC, [f"PAAC{number}" for number in range(1, 26)], id="type-1"
        ),
        pytest.param(
            GetAPseudoAAC, [f"APAAC{number}" for number in range(1, 31)], id="type-2"
        ),
    ],
)
def test_pseudo_aac_descriptors_sum_to_100_percent(
    calculate_descriptors: Callable[..., Any], names: list[str]
) -> None:
    """The composition and the correlation factors together are 100 %."""
    result = calculate_descriptors("ACDEFGHIKLMNPQRSTVWY", lamda=5, weight=0.2)
    assert list(result) == names
    assert sum(result.values()) == pytest.approx(100, abs=0.02)
    assert list(result.values()) == [round(value, 3) for value in result.values()]


def test_correlation_factor_is_mean_of_squared_differences() -> None:
    """
    The type I correlation factor is the mean squared difference over all pairs.

    The property is 1 for A and -1 for L, which is already normalized. The pairs of
    AALA have the squared differences 0, 4 and 4.
    """
    values = dict.fromkeys("ARNDCQEGHI", 1.0) | dict.fromkeys("LKMFPSTWYV", -1.0)
    assert PseudoAAC.GetSequenceOrderCorrelationFactor("AALA", 1, [values]) == 2.667
