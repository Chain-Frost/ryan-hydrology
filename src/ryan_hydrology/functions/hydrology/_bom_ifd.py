"""Lazy boundary to the canonical BoM CSV reader in the rainfall extra."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Literal, Protocol, cast

if TYPE_CHECKING:
    from pyrorb.bom_ifd import BoMIFD


class _Reader(Protocol):
    def read_bom_ifd_csv(self, path: Path) -> BoMIFD: ...
    def parse_bom_ifd_csv(self, raw: bytes, *, source_unit: Literal["mm", "mm/h"]) -> object: ...


def bom_reader(load: Callable[[str], object]) -> _Reader:
    """Keep import failures distinct from CSV errors or file access failures."""
    try:
        return cast("_Reader", load("pyrorb.bom_ifd"))
    except ImportError as exc:
        msg = "BoM CSV intake requires an approved PyRORB installation. Install ryan-hydrology[rainfall]."
        raise ImportError(msg) from exc
