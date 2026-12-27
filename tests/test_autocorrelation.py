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
import pytest

from propy import Autocorrelation
from propy.Autocorrelation import (
    CalculateAutoTotal,
    CalculateEachNormalizedMoreauBrotoAuto,
    CalculateMoranAutoMutability,
    CalculateNormalizedMoreauBrotoAuto,
    _AAProperty,
    _AAPropertyName,
)


def test_moreau_broto_lag_is_distance_between_residues() -> None:
    """
    The lag of a Moreau-Broto descriptor is the distance between the residues.

    In an alternating sequence, residues at an even distance are equal, and
    residues at an odd distance have opposite property values.
    """
    alternating = dict.fromkeys("ARNDCQEGHI", 1.0) | dict.fromkeys("LKMFPSTWYV", -1.0)
    result = CalculateEachNormalizedMoreauBrotoAuto("AL" * 20, alternating, "")
    assert list(result.values()) == [-1.0, 1.0] * 15


def test_main() -> None:
    protein = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"
    temp1 = CalculateNormalizedMoreauBrotoAuto(
        protein, AAProperty=_AAProperty, AAPropertyName=_AAPropertyName
    )
    print(temp1)
    temp2 = CalculateMoranAutoMutability(protein)
    print(temp2)
    print(len(CalculateAutoTotal(protein)))


PROTEIN = "ADGCGVGEGTGQGPMCNCMCMKWVYADEDAADLESDSFADEDASLESDSFPWSNQRVFCSFADEDAS"

PROPERTIES = [
    pytest.param(name, values, id=name.lstrip("_"))
    for name, values in zip(_AAPropertyName, _AAProperty, strict=True)
]

KINDS = [
    pytest.param("NormalizedMoreauBrotoAuto", "MoreauBrotoAuto", id="moreau-broto"),
    pytest.param("MoranAuto", "MoranAuto", id="moran"),
    pytest.param("GearyAuto", "GearyAuto", id="geary"),
]


@pytest.mark.parametrize(("name", "values"), PROPERTIES)
@pytest.mark.parametrize(("kind", "prefix"), KINDS)
def test_autocorrelation_of_single_property(
    kind: str, prefix: str, name: str, values: dict[str, float]
) -> None:
    """The function for a built-in property uses the values and name of that property."""
    result = getattr(Autocorrelation, f"Calculate{kind}{name.lstrip('_')}")(PROTEIN)
    assert list(result) == [f"{prefix}{name}{lag}" for lag in range(1, 31)]
    calculate_each = getattr(Autocorrelation, f"CalculateEach{kind}")
    assert result == calculate_each(PROTEIN, values, name)


@pytest.mark.parametrize(("kind", "prefix"), KINDS)
def test_autocorrelation_of_several_properties(kind: str, prefix: str) -> None:
    """The descriptors of several given properties are grouped by property name."""
    calculate_each = getattr(Autocorrelation, f"CalculateEach{kind}")
    names = _AAPropertyName[:2]
    result = getattr(Autocorrelation, f"Calculate{kind}")(
        PROTEIN, _AAProperty[:2], names
    )
    assert result == {
        name: calculate_each(PROTEIN, values, name)
        for name, values in zip(names, _AAProperty[:2], strict=True)
    }


def test_autocorrelation_total_has_all_descriptors() -> None:
    """The total contains each kind of autocorrelation for each built-in property."""
    expected = {}
    for kind in ("NormalizedMoreauBrotoAuto", "MoranAuto", "GearyAuto"):
        expected_of_kind = {}
        for name in _AAPropertyName:
            calculate = getattr(Autocorrelation, f"Calculate{kind}{name[1:]}")
            expected_of_kind.update(calculate(PROTEIN))
        calculate_total = getattr(Autocorrelation, f"Calculate{kind}Total")
        assert calculate_total(PROTEIN) == expected_of_kind
        expected.update(expected_of_kind)
    assert len(expected) == 720
    assert CalculateAutoTotal(PROTEIN) == expected


@pytest.mark.parametrize(
    ("kind", "prefix", "expected"),
    [
        pytest.param(
            "NormalizedMoreauBrotoAuto",
            "MoreauBrotoAuto",
            [-0.5, 0.333, 0.0, -1.0],
            id="moreau-broto",
        ),
        pytest.param(
            "MoranAuto", "MoranAuto", [-0.583, 0.389, -0.167, -1.0], id="moran"
        ),
        pytest.param("GearyAuto", "GearyAuto", [1.25, 0.556, 0.833, 1.667], id="geary"),
    ],
)
def test_autocorrelation_of_short_protein(
    kind: str, prefix: str, expected: list[float]
) -> None:
    """
    The descriptors are 0 for a lag that is not less than the length of the protein.

    The property is 1 for A and -1 for L, which is already normalized. For AALAL, the
    mean is 0.2, the variance is 0.96 and the sample variance is 1.2.
    """
    values = dict.fromkeys("ARNDCQEGHI", 1.0) | dict.fromkeys("LKMFPSTWYV", -1.0)
    result = getattr(Autocorrelation, f"CalculateEach{kind}")("AALAL", values, "p")
    expected_values = expected + [0.0] * 26
    assert result == {
        f"{prefix}p{lag}": value for lag, value in enumerate(expected_values, 1)
    }
