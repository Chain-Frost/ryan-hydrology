"""Check the installed base reader without specialist or model dependencies."""

from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

from ryan_hydrology.bom_ifd import ARRFormatError, parse_bom_ifd_csv, read_bom_ifd_csv
from ryan_hydrology.functions.hydrology.event_frequency import aep_from_one_in_x

if aep_from_one_in_x(100) != 1.0:
    message = "Base API check failed"
    raise SystemExit(message)

raw = b"IFD Design Rainfall Intensity (mm/h)\r\nDuration,Duration in min,1% AEP\r\n30 min,30,25\r\n"
with TemporaryDirectory() as directory:
    path = Path(directory) / "design.csv"
    path.write_bytes(raw)
    table = read_bom_ifd_csv(path)
    event = table.probability("1% AEP")
    if table.raw_bytes != raw or table.depth_mm_at(30, event, convert_intensity=True) != Decimal("12.5"):
        message = "Base BoM reader changed the source or intensity conversion"
        raise SystemExit(message)
    try:
        parse_bom_ifd_csv(raw.replace(b"30 min,30,", b"30 min,60,"))
    except ARRFormatError:
        pass
    else:
        message = "Base BoM reader accepted conflicting durations"
        raise SystemExit(message)
