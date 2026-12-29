"""Candidate TUFLOW inputs for a single boundary and composite nested event axis."""

from __future__ import annotations

import csv
import hashlib as _hashlib
import json
import re
from collections.abc import Mapping
from dataclasses import asdict
from math import fsum, isfinite
from pathlib import Path
from typing import Literal

from ryan_core.functions.file_publication import staged_new_output
from ryan_core.functions.file_verification import hash_file, is_junction

from .nested_storms import RainfallCurve as _RainfallCurve
from .nested_storms import StormResult, write_tuflow_csv

RainKind = Literal["gross", "excess"]
_TOKEN = re.compile(r"[A-Za-z0-9_]{1,100}")


_CONTROL_FILES = {"bc_dbase.csv", "Event_File.tef", "rainfall_losses.trd"}
_MANIFEST = "manifest.json"


def column_bundle_files(boundaries: Mapping[str, Mapping[str, StormResult]]) -> set[str]:
    """Return the exact relative filenames planned for a column bundle."""
    return _CONTROL_FILES | {_MANIFEST} | {f"{name}.csv" for name in boundaries}


def check_storm_files(folder: Path, expected: set[str]) -> None:
    """Reject missing, empty, linked or unexpected outputs before publishing a storm run."""
    actual: set[str] = set()
    for path in folder.rglob("*"):
        if path.is_symlink() or is_junction(path) or (not path.is_dir() and not path.is_file()):
            msg = f"Unexpected storm output type: {path}"
            raise OSError(msg)
        if path.is_file():
            if not path.stat().st_size:
                msg = f"Empty storm output: {path}"
                raise OSError(msg)
            actual.add(path.relative_to(folder).as_posix())
    if actual != expected:
        msg = f"Incomplete storm inventory: missing {sorted(expected - actual)}, unexpected {sorted(actual - expected)}"
        raise OSError(msg)


def _loss_values(storm: StormResult, kind: RainKind) -> tuple[float, float]:
    if storm.applied_losses is None or storm.loss_selection is None:
        msg = "Bundle requires explicit losses (zero is allowed)"
        raise ValueError(msg)
    if kind == "excess":
        if storm.excess_mm is None:
            msg = "Excess bundle requires calculated rainfall excess"
            raise ValueError(msg)
        return 0.0, 0.0
    cl = storm.applied_losses.continuing_loss_mm_per_hour
    if cl is None or storm.loss_selection.proportional_loss_fraction != 0:
        msg = "Gross IL/CL bundle cannot encode proportional or coefficient loss; use explicit excess instead"
        raise ValueError(msg)
    return storm.applied_losses.initial_loss_mm, cl


def _validate_bundle(storms: Mapping[str, StormResult], boundary_name: str, kind: RainKind) -> None:
    if kind not in ("gross", "excess") or not storms or _TOKEN.fullmatch(boundary_name) is None:
        msg = "Select gross/excess and nonempty events; boundary requires a safe ASCII token"
        raise ValueError(msg)
    if len({name.casefold() for name in storms}) != len(storms):
        msg = "Event tokens must be case-insensitively unique"
        raise ValueError(msg)
    if len({storm.curve.source for storm in storms.values()}) != 1:
        msg = "Bundle represents one site/source and one rainfall boundary"
        raise ValueError(msg)
    for name, storm in storms.items():
        if _TOKEN.fullmatch(name) is None:
            msg = f"Unsafe TUFLOW event token: {name!r}"
            raise ValueError(msg)
        values = storm.gross_mm if kind == "gross" else storm.excess_mm
        if not values or any(not isfinite(value) or value < 0 for value in values):
            msg = f"Missing or invalid rainfall series: {name}"
            raise ValueError(msg)
        _loss_values(storm, kind)


def _write_controls(folder: Path, storms: Mapping[str, StormResult], boundary_name: str, kind: RainKind) -> None:
    with (folder / "bc_dbase.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Name", "Source", "Column 1", "Column 2"])
        writer.writerow([boundary_name, r"rf_inflow\rain_~NSTORM~.csv", "Time", "Rainfall"])
    with (folder / "Event_File.tef").open("x", encoding="utf-8") as stream:
        for name in storms:
            stream.write(f"Define Event == {name}\n    BC Event Source == ~NSTORM~ | {name}\nEnd Define\n\n")
    with (folder / "rainfall_losses.trd").open("x", encoding="utf-8") as stream:
        stream.write("! Candidate loss variables only; explicitly connect to the intended model loss mechanism.\n")
        if kind == "excess":
            stream.write("! Already excess rainfall: disable duplicate rainfall loss and review soil infiltration.\n")
            stream.write("! Excess is spread over each CSV interval, including the interval where IL is exhausted.\n")
        else:
            stream.write("! Global Rainfall can start excess within the interval where IL is exhausted.\n")
            stream.write("! The model determines CL timing; the Python crossing-bin option is not exported.\n")
        for index, (name, storm) in enumerate(storms.items()):
            initial, continuing = _loss_values(storm, kind)
            condition = "If" if index == 0 else "Else If"
            stream.write(f"{condition} Event == {name}\n")
            stream.write(f"    Set Variable IL_{boundary_name} == {initial}\n")
            stream.write(f"    Set Variable CL_{boundary_name} == {continuing}\n")
        stream.write("Else\n    Pause == Nested Storm Event Not Recognised\nEnd If\n")


def _event_manifest(storm: StormResult, kind: RainKind, *, legacy: bool = False) -> dict[str, object]:
    selected = storm.gross_mm if kind == "gross" else storm.excess_mm
    if selected is None:
        msg = "Missing rainfall series"
        raise ValueError(msg)
    initial, continuing = _loss_values(storm, kind)
    loss_selection = asdict(storm.loss_selection) if storm.loss_selection is not None else None
    result: dict[str, object] = {
        "duration_min": storm.duration_min,
        "timestep_min": storm.timestep_min,
        "loading": storm.loading,
        "arf_override": storm.arf_override,
        "gross_burst_mm": storm.burst_total_mm,
        "gross_total_mm": fsum(storm.gross_mm),
        "exported_total_mm": fsum(selected),
        "preburst_mm": storm.preburst_mm,
        "preburst_intervals": storm.preburst_intervals,
        "loss_selection": loss_selection,
        "applied_losses": asdict(storm.applied_losses) if storm.applied_losses is not None else None,
        "model_il_mm": initial,
        "model_cl_mm_per_hour": continuing,
    }
    if legacy:
        result.update(curve=_curve_manifest(storm.curve), depth_checks=[asdict(check) for check in storm.depth_checks])
        return result
    if loss_selection is not None:
        del loss_selection["preburst_increments_mm"]
    anchors = tuple(anchor for anchor in storm.curve.anchors if anchor.duration_min <= storm.duration_min)
    target = anchors[-1]
    arfs = tuple(storm.arf_override if storm.arf_override is not None else anchor.arf for anchor in anchors)
    result.update(
        aep=storm.curve.aep,
        scenario=storm.curve.scenario,
        rainfall_kind=kind,
        temporal_pattern={"method": "nested_frequency", "loading": storm.loading},
        arf={"target_factor": arfs[-1], "applied": any(factor != 1.0 for factor in arfs)},
        climate={
            "input_adjusted": storm.curve.climate_input_adjusted,
            "target_factor": target.rainfall_factor,
            "applied_during_generation": any(anchor.rainfall_factor != 1.0 for anchor in anchors),
        },
        losses_applied=kind == "excess",
    )
    return result


def _curve_manifest(curve: _RainfallCurve) -> dict[str, object]:
    return {key: value for key, value in asdict(curve).items() if value is not None or key != "evidence"}


def _add_record(records: dict[str, dict[str, object]], record: dict[str, object]) -> str:
    encoded = json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    key = _hashlib.sha256(encoded).hexdigest()
    records.setdefault(key, record)
    return key


def _rainfall_provenance(
    files: Mapping[str, Mapping[str, tuple[str, StormResult]]], digests: Mapping[str, str], kind: RainKind
) -> dict[str, object]:
    curves: dict[str, dict[str, object]] = {}
    curve_ids: dict[int, str] = {}
    events: dict[str, dict[str, object]] = {}
    outputs: dict[str, object] = {}
    for path, columns in files.items():
        identities: dict[str, dict[str, str]] = {}
        for heading, (event, storm) in columns.items():
            curve_identity = id(storm.curve)
            if curve_identity not in curve_ids:
                curve = _curve_manifest(storm.curve)
                curve_ids[curve_identity] = _add_record(curves, curve)
            record = _event_manifest(storm, kind)
            record["curve"] = curve_ids[curve_identity]
            identities[heading] = {"event": event, "evidence": _add_record(events, record)}
        outputs[path] = {"sha256": digests[path], "columns": identities}
    return {
        "schema_version": 1,
        "units": {"time": "h", "rainfall": "mm/interval", "anchor_depth": "mm"},
        "files": outputs,
        "events": events,
        "curves": curves,
    }


def _write_manifest(folder: Path, manifest: dict[str, object]) -> None:
    with (folder / _MANIFEST).open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_tuflow_bundle(folder: Path, storms: Mapping[str, StormResult], *, boundary_name: str, kind: RainKind) -> None:
    """Create a new bundle, one CSV per event; never change an existing model.

    TRD sets loss variables only; it does not edit materials or soils.
    Gross mode requires ordinary IL/CL. Excess mode sets both model loss
    variables to zero. Native Global Rainfall with IL/CL can split the
    crossing interval at IL exhaustion; the precomputed excess CSV holds
    its average rate over the whole interval. Gross controls do not encode
    the Python crossing-bin convention.
    """
    _validate_bundle(storms, boundary_name, kind)
    manifest: dict[str, object] = {
        "rainfall_kind": kind,
        "boundary_name": boundary_name,
        "native_qualified": False,
        "events": {name: _event_manifest(storm, kind, legacy=True) for name, storm in storms.items()},
    }
    files = {f"rf_inflow/rain_{name}.csv": {"Rainfall": (name, storm)} for name, storm in storms.items()}
    expected = _CONTROL_FILES | files.keys()
    with staged_new_output(folder) as staged:
        inflow = staged / "rf_inflow"
        inflow.mkdir(parents=True)
        for name, storm in storms.items():
            write_tuflow_csv(inflow / f"rain_{name}.csv", {"Rainfall": storm}, kind=kind)
        _write_controls(staged, storms, boundary_name, kind)
        check_storm_files(staged, expected)
        digests = {name: hash_file(staged / name).hex() for name in expected}
        manifest["sha256"] = digests
        manifest["rainfall_provenance"] = _rainfall_provenance(files, digests, kind)
        _write_manifest(staged, manifest)


def validate_column_bundle(boundaries: Mapping[str, Mapping[str, StormResult]], *, kind: RainKind) -> None:
    """Check common event axis and representability by global event IL/CL."""
    if not boundaries or len({name.casefold() for name in boundaries}) != len(boundaries):
        msg = "Unique nonempty rainfall boundary names required"
        raise ValueError(msg)
    first = next(iter(boundaries.values()))
    for boundary, storms in boundaries.items():
        if boundary.casefold() == "bc_dbase":
            msg = "Rainfall boundary conflicts with reserved bc_dbase.csv"
            raise ValueError(msg)
        _validate_bundle(storms, boundary, kind)
        if tuple(storms) != tuple(first):
            msg = "Combined rainfall boundaries must share an identical ordered event axis"
            raise ValueError(msg)
        for event, storm in storms.items():
            if _loss_values(storm, kind) != _loss_values(first[event], kind):
                msg = f"Combined global rainfall losses differ for {event}; use independent or excess export"
                raise ValueError(msg)


def write_column_bundle(folder: Path, boundaries: Mapping[str, Mapping[str, StormResult]], *, kind: RainKind) -> None:
    """Write one column-oriented CSV per site and shared BC/TEF candidate controls.

    The caller must explicitly connect the TRD variables to global rainfall
    losses; differing gross loss values are rejected, not mapped to materials.
    """
    validate_column_bundle(boundaries, kind=kind)
    with staged_new_output(folder) as staged:
        _write_columns(staged, boundaries, kind)
        expected = column_bundle_files(boundaries)
        check_storm_files(staged, expected - {_MANIFEST})
        files = {
            f"{boundary}.csv": {event: (event, storm) for event, storm in storms.items()}
            for boundary, storms in boundaries.items()
        }
        digests = {name: hash_file(staged / name).hex() for name in files}
        _write_manifest(
            staged,
            {"native_qualified": False, "rainfall_provenance": _rainfall_provenance(files, digests, kind)},
        )


def _write_columns(folder: Path, boundaries: Mapping[str, Mapping[str, StormResult]], kind: RainKind) -> None:
    folder.mkdir(exist_ok=False)
    first = next(iter(boundaries.values()))
    for boundary, storms in boundaries.items():
        write_tuflow_csv(folder / f"{boundary}.csv", storms, kind=kind)
    with (folder / "bc_dbase.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Name", "Source", "Column 1", "Column 2"])
        for boundary in boundaries:
            writer.writerow([boundary, f"{boundary}.csv", "Time", "~NSTORM~"])
    with (folder / "Event_File.tef").open("x", encoding="utf-8") as stream:
        for event in first:
            stream.write(f"Define Event == {event}\n    BC Event Source == ~NSTORM~ | {event}\nEnd Define\n\n")
    with (folder / "rainfall_losses.trd").open("x", encoding="utf-8") as stream:
        stream.write("! Candidate global rainfall loss variables; connect explicitly and review materials/soils.\n")
        if kind == "excess":
            stream.write("! Already binned excess: do not apply rainfall losses again. Review soil infiltration.\n")
        else:
            stream.write("! Native within-interval IL exhaustion differs from Python binned excess.\n")
        for index, (event, storm) in enumerate(first.items()):
            il, cl = _loss_values(storm, kind)
            stream.write(f"{'If' if index == 0 else 'Else If'} Event == {event}\n")
            stream.write(f"    Set Variable IL_RF == {il}\n    Set Variable CL_RF == {cl}\n")
            for boundary in boundaries:
                if boundary.casefold() != "rf":
                    stream.write(f"    Set Variable IL_{boundary} == {il}\n    Set Variable CL_{boundary} == {cl}\n")
        stream.write("Else\n    Pause == Nested Storm Event Not Recognised\nEnd If\n")
