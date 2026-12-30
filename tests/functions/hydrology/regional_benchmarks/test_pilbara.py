"""Flavell Pilbara discharge controls from independent decimal calculations."""

from math import sqrt

import pytest

from ryan_hydrology.functions.hydrology.regional_flow.methods import ARIS, Catchment, Method, calculate


# Eqs 1-13, Tables 3-4. Compute the direct equations and both Q20 candidates
# at 45 decimal digits. At the off-node geometric midpoint use the geometric
# mean of the two source factors. Values are discharges in m³/s.
@pytest.mark.parametrize(
    ("method", "area", "length", "flows"),
    [
        (
            "FLAVELL_PILBARA_2000",
            1000,
            50,
            (
                190.5911074476462,
                316.5820815184681,
                456.7612143563956,
                739.7425565526833,
                1390.7160063190445,
                2241.4199463546303,
            ),
        ),
        (
            "FLAVELL_PILBARA_2000",
            sqrt(100 * 1000),
            35,
            (
                47.9067544429035,
                92.5023989454770,
                151.5349282583336,
                242.6074497826561,
                449.9959469635558,
                715.4287610531823,
            ),
        ),
        (
            "FLAVELL_PILBARA_2006",
            1000,
            50,
            (
                145.3345984669223,
                252.2921773329561,
                385.8705365135699,
                610.0058017923398,
                1061.4100951186712,
                1640.9156068213940,
            ),
        ),
        (
            "FLAVELL_PILBARA_2006",
            sqrt(100 * 1000),
            35,
            (
                59.8920274672253,
                99.2896054262872,
                150.1210588269427,
                234.6032183693207,
                407.0348936423458,
                626.3730195247876,
            ),
        ),
    ],
)
def test_flavell_pilbara(method: Method, area: float, length: float, flows: tuple[float, ...]) -> None:
    site = Catchment(
        {
            "area_km2": str(area),
            "mainstream_length_km": str(length),
            "eas_m_per_km": "2",
            "coordinate_crs": "EPSG:4326",
            "centroid_lat_deg": "-22.5",
            "centroid_lon_deg": "118.5",
            "region": "pilbara_typical",
            "region_evidence": "Synthetic region",
            "geometry_source": "Synthetic geometry",
            "slope_source": "Synthetic slope",
            "slope_method": "equal_area_mainstream",
        }
    )
    result = calculate(site, method)
    assert result.status == "CALCULATED_REVIEW"
    assert result.blocked == {}
    assert tuple(result.flows) == ARIS
    # Float64 powers and log interpolation accumulate more roundoff than
    # the fixed 13-decimal targets; 1e-12 allows for platform libm variation.
    assert tuple(result.flows.values()) == pytest.approx(flows, rel=1e-12, abs=0)
