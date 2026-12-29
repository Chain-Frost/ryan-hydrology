"""Provider evidence used by the nested storm adapters."""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class BomFileEvidence:
    """Original BoM point and nearest-cell coordinates with no inferred datum."""

    sha256: str
    latitude: str | None
    longitude: str | None
    nearest_latitude: str | None
    nearest_longitude: str | None
    issued: str | None
    probability_kind: str
    probability_value: str
