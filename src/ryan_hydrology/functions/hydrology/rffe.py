"""Build RFFE v6 requests and replay captured result tables."""

from __future__ import annotations

import ast
import json
import re
from collections.abc import Hashable, Mapping
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import Any, Final, Self, cast

import pandas as pd
import requests
from loguru import logger
from pandas import DataFrame

from .event_frequency import aep_from_one_in_x

RFFE_URL: Final[str] = "https://rffe.arr-software.org"
REQUEST_FAILED: Final[str] = "fetch failed"
REQUEST_TIMEOUT: Final[int] = 30  # seconds

Record = Mapping[Hashable, Any]


@dataclass(slots=True, frozen=True)
class Catchment:
    """Describe an RFFE request with area in km² and coordinates in degrees.

    Use signed east-positive longitude and north-positive latitude for the
    outlet and centroid. The constructor checks positive finite area,
    longitude in (0, 180] and latitude in [-90, 0), plus a filename-safe name.
    Verify the coordinate datum and catchment applicability independently.
    """

    name: str
    area_km2: float
    outlet_x: float
    outlet_y: float
    centroid_x: float
    centroid_y: float

    @classmethod
    def from_record(cls, rec: Record, idx: int) -> Self:
        """Build a request from native batch-column names.

        The row supplies `AreaKm2`, `OutletX`, `OutletY`, `CentroidX` and
        `CentroidY`. The optional `Catchment` name defaults to
        `Catchment_{idx}` when missing or blank.
        """
        raw: str | None = rec.get("Catchment", "")
        name: str = raw.strip() if isinstance(raw, str) and raw.strip() else f"Catchment_{idx}"
        return cls(
            name=name,
            area_km2=float(rec["AreaKm2"]),
            outlet_x=float(rec["OutletX"]),
            outlet_y=float(rec["OutletY"]),
            centroid_x=float(rec["CentroidX"]),
            centroid_y=float(rec["CentroidY"]),
        )

    def payload(self) -> dict[str, str]:
        """Return the form fields as strings using the native service keys."""
        return {
            "catchment_name": self.name,
            "lono": str(self.outlet_x),
            "lato": str(self.outlet_y),
            "lonc": str(self.centroid_x),
            "latc": str(self.centroid_y),
            "area": str(self.area_km2),
        }

    def __post_init__(self) -> None:
        """Validate the catchment name and regional estimation inputs."""
        if not self.name.strip() or re.search(r'[<>:"/\\|?*\x00-\x1f]', self.name) or self.name.endswith((" ", ".")):
            msg = "Unsafe catchment name"
            raise ValueError(msg)
        if self.name.split(".")[0].upper() in {
            "CON",
            "PRN",
            "AUX",
            "NUL",
            *(f"{prefix}{n}" for prefix in ("COM", "LPT") for n in range(1, 10)),
        }:
            msg = "Reserved catchment name"
            raise ValueError(msg)
        if (
            not isfinite(self.area_km2)
            or self.area_km2 <= 0
            or not all(0 < x <= 180 for x in (self.outlet_x, self.centroid_x))
            or not all(-90 <= y < 0 for y in (self.outlet_y, self.centroid_y))
        ):
            msg = "Expected positive area and signed Australian longitude/latitude"
            raise ValueError(msg)

    def parse(self, html: str) -> tuple[DataFrame, DataFrame]:
        """Replay a captured response using `parse_response`."""
        return parse_response(html)

    def fetch(self, session: requests.Session) -> requests.Response | None:
        """Submit one catchment to the RFFE service over HTTPS.

        Return the HTTP 200 response when it contains a script marker.
        Return None on request failure or an unexpected response format.
        The request has a 30-second timeout and redirects are disabled.
        """
        try:
            resp: requests.Response = session.post(
                url=RFFE_URL, data=self.payload(), timeout=REQUEST_TIMEOUT, allow_redirects=False
            )
            resp.raise_for_status()
        except requests.RequestException as ex:
            logger.error("[{}] HTTP error: {}", self.name, ex)
            return None

        text: str = resp.text
        if resp.status_code == 200 and "<script" in text:
            return resp

        logger.warning("[{}] Unexpected response format", self.name)
        return None

    def process(self, session: requests.Session, out_dir: Path) -> tuple[DataFrame, DataFrame, str | None]:
        """Submit the request, archive the original bytes and parse the tables.

        The output directory must exist. The raw archive is created
        exclusively as `<name>_rffe.txt` before parsing. The return tuple
        contains results, details and an error string or None on success.
        Fetch and parse failures return empty tables. File errors propagate.
        Each nonempty successful table has a `Catchment` column.
        """
        response = self.fetch(session)
        if response is None:
            return pd.DataFrame(), pd.DataFrame(), REQUEST_FAILED
        with (out_dir / f"{self.name}_rffe.txt").open("xb") as stream:
            stream.write(response.content)
        try:
            results, details = parse_response(response.text)
        except ValueError as exc:
            return pd.DataFrame(), pd.DataFrame(), str(exc)
        for frame in (results, details):
            if not frame.empty:
                frame["Catchment"] = self.name
        return results, details, None


def _table(html: str, name: str, *, optional: bool = False) -> DataFrame:
    markers = list(re.finditer(rf"(?<![\w.]){name}\s*=\s*(?!=)", html))
    if not markers and optional:
        return pd.DataFrame()
    if len(markers) != 1:
        msg = f"Missing or duplicate {name} assignment"
        raise ValueError(msg)
    raw = html[markers[0].end() :]
    if not raw.startswith("["):
        msg = f"Invalid {name} array"
        raise ValueError(msg)
    data = _decode(raw, name)
    if not isinstance(data, list) or any(not isinstance(row, dict) or not row for row in cast(list[object], data)):
        msg = f"Expected {name} records"
        raise ValueError(msg)
    frame = pd.DataFrame(cast(list[Record], data))
    if frame.empty and not optional:
        msg = "Empty results"
        raise ValueError(msg)
    return frame


def rffe_2016_aep_percent(denominator: float) -> float:
    """Interpret an embedded RFFE Model 2016 v1 result label as 1 in X AEP.

    Parameters
    ----------
    denominator : float
        Numeric value of the native results array's `aep` field, one of
        2, 5, 10, 20, 50 or 100. Confirm the model and schema first and
        preserve the original field.

    Returns
    -------
    float
        Annual exceedance probability in percent, for comparison only.

    Raises
    ------
    ValueError
        Label outside the six observed model events.

    Notes
    -----
    The official UI shows percentages. Convert the embedded denominator
    as 100 divided by the label, keeping the flow and both confidence limits
    on the same row. The Four Mile Brook comparison used transcribed data
    and matched six labels and 18 displayed flow and interval values.

    References
    ----------
    RFFE Model 2016 v1. See the Four Mile Brook comparison and interpretation
    limits in https://github.com/Chain-Frost/ryan-tools/blob/main/docs/RFFE.md.

    Examples
    --------
    >>> rffe_2016_aep_percent(2)
    50.0
    """
    if denominator not in (2, 5, 10, 20, 50, 100):
        msg = "Unsupported RFFE Model 2016 v1 event denominator"
        raise ValueError(msg)
    return aep_from_one_in_x(denominator)


def parse_response(html: str) -> tuple[DataFrame, DataFrame]:
    """Extract native RFFE results and optional catchment details offline.

    Parameters
    ----------
    html : str
        Captured RFFE v6 HTML with a `results` array and optional
        `allCatchmentResults` array.

    Returns
    -------
    tuple of pandas.DataFrame
        The results table followed by the catchment-details table, which
        is empty when its array is absent or empty. Each table retains
        native field names, values and row order. For RFFE Model 2016 v1,
        peak flows and confidence limits are in m³/s and `aep` holds
        the native 1 in X AEP denominator.

    Raises
    ------
    ValueError
        Missing or empty required results, duplicate assignments, malformed
        arrays or entries that are empty or are not records.

    Notes
    -----
    The parser checks record structure only. Verify the model version, event
    completeness, duplicate events, interval ordering, applicability and
    request identity independently before accepting the flows.

    Examples
    --------
    >>> results, details = parse_response('<script>results=[{"aep":2}];</script>')
    >>> (results["aep"].tolist(), details.empty)
    ([2], True)
    """
    return _table(html, "results"), _table(html, "allCatchmentResults", optional=True)


# Match complete JSON strings first to preserve punctuation inside quoted labels.
_JSON_TOKEN = re.compile(r'"(?:[^"\\]|\\.)*"|,(?=\s*[}\]])')


def _decode(raw: str, name: str) -> object:
    try:
        data, end = json.JSONDecoder().raw_decode(raw)
    except json.JSONDecodeError:
        # The legacy service also returns single-quoted records with trailing commas.
        literal = raw.partition("</script>")[0]
        for match in re.finditer(r"\]\s*(?=;|$|\n)", literal):
            try:
                candidate = literal[: match.end()]
                cleaned = _JSON_TOKEN.sub(lambda token: "" if token[0] == "," else token[0], candidate)
                try:
                    data = json.loads(cleaned)
                except json.JSONDecodeError:
                    data = ast.literal_eval(candidate)
            except (ValueError, SyntaxError):
                continue
            break
        else:
            msg = f"Malformed {name} array"
            raise ValueError(msg) from None
    else:
        if not re.match(r"[ \t]*(?:;|</script>|[\r\n]|$)", raw[end:]):
            msg = f"Unexpected expression after {name}"
            raise ValueError(msg)
    return data
