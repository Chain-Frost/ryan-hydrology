"""Check the installed base API and run catalogue recipes for the installed profile."""

import json
from argparse import ArgumentParser
from decimal import Decimal
from importlib import import_module
from importlib.resources import files
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TypedDict, cast

from ryan_hydrology import frequency
from ryan_hydrology.bom_ifd import ARRFormatError, parse_bom_ifd_csv, read_bom_ifd_csv
from ryan_hydrology.functions.hydrology import event_frequency

if any(getattr(frequency, name) is not getattr(event_frequency, name) for name in frequency.__all__):
    message = "Frequency facade must preserve the original function and type objects"
    raise SystemExit(message)

if frequency.aep_from_one_in_x(100) != 1.0:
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


class Recipe(TypedDict):
    id: str
    module: str
    function: str
    example: str
    requires: list[str]


parser = ArgumentParser(description=__doc__)
parser.add_argument("--full", action="store_true", help="Run recipes requiring optional features")
args = parser.parse_args()

if args.full:
    from ryan_hydrology.functions.hydrology import rainfall_inputs
    from ryan_hydrology.functions.hydrology.rainfall_inputs import qualification

    if any(getattr(rainfall_inputs, name) is not getattr(qualification, name) for name in rainfall_inputs.__all__):
        message = "Rainfall inputs facade must preserve the original function and type objects"
        raise SystemExit(message)

catalogue_path = files("ryan_hydrology").joinpath("capabilities.json")
recipes = cast("list[Recipe]", json.loads(catalogue_path.read_text(encoding="utf-8")))
if not recipes or len(recipes) != len({recipe["id"] for recipe in recipes}):
    message = "Expected a nonempty catalogue with unique capability IDs"
    raise SystemExit(message)

for recipe in recipes:
    if recipe["requires"] and not args.full:
        continue
    if not callable(getattr(import_module(recipe["module"]), recipe["function"])):
        message = f"{recipe['id']}: catalogue entry point must be callable"
        raise SystemExit(message)
    # Execute the maintained examples shipped in the wheel under test.
    exec(compile(recipe["example"], recipe["id"], "exec"), {})  # noqa: S102
