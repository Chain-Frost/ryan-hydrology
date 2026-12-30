"""Native grid, packing and optional exact release replay."""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pytest
from shapely.geometry import Point, box

from ryan_hydrology.functions.hydrology import datapack_ifd
from ryan_hydrology.functions.hydrology.datapack_ifd import (
    native_window,
    read_wa_curves,
    resolve_wa_ifd,
    unpack_weighted_depth,
)
from ryan_hydrology.functions.hydrology.nested_storms import GridEvidence


def test_window() -> None:
    rows, cols, weights = native_window(Point(118.0125, -22.2625))
    assert (rows.start, cols.start) == (350, 210)
    assert weights.item() == 1
    with pytest.raises(ValueError):
        native_window(Point(0, 0))


def test_depth() -> None:
    values = np.array([[0, 20, 65535]], dtype=np.uint16)
    assert unpack_weighted_depth(values, np.array([[1.0, 3.0, 0.0]]), 65535, 0.1) == 1.5
    with pytest.raises(ValueError):
        unpack_weighted_depth(values, np.ones((1, 3)), 65535, 0.1)


def test_refuse_corruption(tmp_path: Path) -> None:
    path = tmp_path / "wrong.nc"
    path.write_bytes(b"bad")
    with pytest.raises(ValueError, match="checksum"):
        read_wa_curves(path, {"A": Point(118, -22)}, ("01000",), (60,))


def test_published() -> None:
    root = os.getenv("WA_IFD_ROOT")
    if not root:
        if os.environ.get("RYAN_REQUIRE_WA_IFD") == "1":
            pytest.fail("Supply WA_IFD_ROOT for the requested published rainfall replay")
        pytest.skip("Supply the extracted complete ZIP or legacy v1.2 directory")
    folder = Path(root)
    project = folder / "project.json"
    path = resolve_wa_ifd(folder, project if project.exists() else folder / "datapack-v1.2.json")
    sites = {"point": Point(118.0125, -22.2625), "polygon": box(118.005, -22.27, 118.02, -22.255)}
    curves = read_wa_curves(path, dict(sites), ("01000",), (60, 1440))
    for site in sites:
        curve = curves[site, "01000"]
        assert [a.point_depth_mm for a in curve.anchors] == pytest.approx([64.1, 286])
        assert all(a.arf == 1 and a.rainfall_factor == 1 for a in curve.anchors)
    with pytest.raises(ValueError, match="Unknown native event"):
        read_wa_curves(path, dict(sites), ("1%",), (60,))


def test_aligned_window_at_cell_limit() -> None:
    rows, cols, weights = native_window(box(118, -25, 120.5, -22.5))
    assert (rows, cols) == (slice(360, 460), slice(210, 310))
    assert weights.shape == (100, 100)
    assert np.all(weights > 0)
    with pytest.raises(ValueError, match="Grid must contain"):
        native_window(box(118, -25, 120.50001, -22.5))


def test_window_edge_ownership() -> None:
    assert native_window(Point(118, -22.5))[:2] == (slice(360, 361), slice(210, 211))
    assert native_window(box(129.025, -35.25, 129.05, -35.225))[:2] == (slice(869, 870), slice(651, 652))
    for point in (Point(129.05, -22), Point(118, -35.25)):
        with pytest.raises(ValueError, match="Outside"):
            native_window(point)


@pytest.fixture
def native_grid(tmp_path: Path) -> Path:
    """Read a real HDF5 file with the production catalogue size and a small populated window."""
    h5py = pytest.importorskip("h5py")
    path = tmp_path / "grid.nc"
    with h5py.File(path, "w") as dataset:
        dataset.create_dataset("crs", data=0).attrs["epsg_code"] = b"EPSG:4283"
        dataset.create_dataset("longitude", data=[118.0125]).attrs["units"] = b"degrees_east"
        dataset.create_dataset("latitude", data=[-22.2625]).attrs["units"] = b"degrees_north"
        status = dataset.create_dataset("acquisition_status", (352, 212), dtype="uint8")
        status[350, 210:212] = 1
        for divisor, count in ((1, 1), (10, 1), (100, 1), (1000, 519)):
            token = f"{divisor:05d}"
            dataset.create_dataset(f"probability_token_divisor_{divisor}", data=[token.encode()] * count)
            durations = dataset.create_dataset(f"duration_minutes_divisor_{divisor}", data=np.arange(60, 60 + count))
            durations.attrs["units"] = b"minutes"
        grid = dataset.create_dataset("rainfall_depth_divisor_1000", (1, 352, 212), dtype="uint16")
        grid.attrs["_FillValue"] = 65535
        grid.attrs["scale_factor"] = 0.001
        grid.attrs["units"] = b"mm"
        grid.attrs["grid_mapping"] = b"crs"
        grid[0, 350, 210:212] = [0, 2000]
    return path


def test_receipts_from_native_grid(native_grid: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = native_grid
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    monkeypatch.setattr(datapack_ifd, "SHA256", digest)
    sites = {"A": Point(118.0125, -22.2625), "B": box(118, -22.275, 118.05, -22.25)}
    curves = read_wa_curves(path, dict(sites), ("01000",), (60,), include_evidence=True)
    first, second = curves["A", "01000"], curves["B", "01000"]
    assert first.anchors[0].point_depth_mm == 0
    assert second.anchors[0].point_depth_mm == pytest.approx(1)
    a, b = first.evidence, second.evidence
    assert isinstance(a, GridEvidence)
    assert isinstance(b, GridEvidence)
    assert a.contributing_cells == 1
    assert a.contributing_area_m2 is None
    assert b.contributing_cells == 2
    assert b.contributing_area_m2 is not None
    assert b.contributing_area_m2 > 0
    assert b.rows == (350, 351)
    assert b.columns == (210, 212)
    assert b.sha256 == digest
    assert b.bands[0].scale == 0.001
    assert b.bands[0].fill == 65535
    assert b.geometry_wkb_sha256 == hashlib.sha256(sites["B"].wkb).hexdigest()
    assert read_wa_curves(path, dict(sites), ("01000",), (60,))["B", "01000"].evidence is None


@pytest.mark.parametrize(
    ("variable", "attribute", "value", "message"),
    [
        ("rainfall_depth_divisor_1000", "units", b"mm/h", "depth unit"),
        ("rainfall_depth_divisor_1000", "units", "cm", "depth unit"),
        ("rainfall_depth_divisor_1000", "grid_mapping", "other_crs", "grid mapping"),
        ("duration_minutes_divisor_1000", "units", "seconds", "duration unit"),
        ("longitude", "units", "degrees_north", "longitude unit"),
        ("latitude", "units", "m", "latitude unit"),
        ("crs", "epsg_code", "EPSG:7844", "CRS"),
    ],
)
def test_wa_grid_rejects_contradictory_metadata(
    native_grid: Path, monkeypatch: pytest.MonkeyPatch, variable: str, attribute: str, value: str | bytes, message: str
) -> None:
    h5py = pytest.importorskip("h5py")
    with h5py.File(native_grid, "r+") as dataset:
        dataset[variable].attrs[attribute] = value
    monkeypatch.setattr(datapack_ifd, "SHA256", hashlib.sha256(native_grid.read_bytes()).hexdigest())
    with pytest.raises(ValueError, match=message):
        read_wa_curves(native_grid, {"point": Point(118.0125, -22.2625)}, ("01000",), (60,))


def test_wa_catalogue_rejects_non_integer_dtype(native_grid: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    h5py = pytest.importorskip("h5py")
    with h5py.File(native_grid, "r+") as dataset:
        del dataset["duration_minutes_divisor_1"]
        dataset.create_dataset("duration_minutes_divisor_1", data=[60.5])
    monkeypatch.setattr(datapack_ifd, "SHA256", hashlib.sha256(native_grid.read_bytes()).hexdigest())
    with pytest.raises(ValueError, match="integer minutes"):
        read_wa_curves(native_grid, {"point": Point(118.0125, -22.2625)}, ("01000",), (60,))


@pytest.mark.parametrize(("field", "value"), [("units", "mm/h"), ("crs", "EPSG:28350")])
def test_legacy_inventory_rejects_contradictory_metadata(tmp_path: Path, field: str, value: str) -> None:
    entry = {
        "path": datapack_ifd.RELATIVE,
        "format": "netcdf",
        "schema": "bom.ifd.wa.2016.netcdf-v1",
        "sha256": datapack_ifd.SHA256,
    }
    inventory = tmp_path / "datapack-v1.2.json"
    inventory.write_text(json.dumps({"tag": "v1.2.0", "datasets": {datapack_ifd.RESOURCE: entry}}), encoding="utf-8")
    assert resolve_wa_ifd(tmp_path, inventory) == tmp_path / datapack_ifd.RELATIVE
    entry[field] = value
    inventory.write_text(json.dumps({"tag": "v1.2.0", "datasets": {datapack_ifd.RESOURCE: entry}}), encoding="utf-8")
    with pytest.raises(ValueError, match="inventory"):
        resolve_wa_ifd(tmp_path, inventory)


def test_complete_project(tmp_path: Path) -> None:
    profile = tmp_path / "registry/1.2.0/complete"
    profile.mkdir(parents=True)
    index = tmp_path / "hydrology-datapack-1.2.0-complete.index.json"
    receipt = {
        "asset": {
            "bytes": 398240015,
            "name": "hydrology-datapack-1.2.0-complete.zip",
            "sha256": "14bf74949ce72c1338f29a429c0608495d0378bded1fbd0d45fac55ef005d8f0",
        },
        "manifest_sha256": "53acfa976a87447a603f170580648f37b17e5665279fcd258a5734a2ae8e6363",
        "pack_version": "1.2.0",
        "profile": "complete",
        "schema_version": 2,
    }
    raw = (json.dumps(receipt, indent=2) + "\n").encode()
    index.write_bytes(raw)
    project = tmp_path / "project.json"
    project.write_bytes(b"{}")
    with pytest.raises(ValueError, match="project"):
        resolve_wa_ifd(tmp_path, project)
    entries = [{"path": index.name, "sha256": hashlib.sha256(raw).hexdigest()}]
    project.write_bytes(json.dumps({"schema_version": 1, "data_root": "registry", "indices": entries}).encode())
    installed = profile / "installed-index.json"
    installed.write_bytes(b"bad")
    with pytest.raises(ValueError, match="index"):
        resolve_wa_ifd(tmp_path, project)
    installed.write_bytes(raw)
    (profile / "manifest.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="manifest"):
        resolve_wa_ifd(tmp_path, project)
