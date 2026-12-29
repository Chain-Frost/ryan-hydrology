# ryan-hydrology

Regional flood estimation, rainfall inputs, design storms, catchment characterisation and closure calculations.

[Install](#install-from-pypi) · [Examples](#convert-an-annual-event-frequency) ·
[Extras](#optional-features) · [Offline install](#install-offline) ·
[Validation and related projects](#validation-and-related-projects)

## Install from PyPI

Use Python 3.11 or later. The CI runtime matrix covers Python 3.11, 3.13 and 3.15.

```console
python -m pip install ryan-hydrology
```

See [ryan-hydrology on PyPI](https://pypi.org/project/ryan-hydrology/) for release files and metadata.

## Convert an annual event frequency

```python
from ryan_hydrology.functions.hydrology.event_frequency import (
    aep_from_one_in_x,
    aep_percent_to_fraction,
)

aep_percent = aep_from_one_in_x(100)
aep_fraction = aep_percent_to_fraction(aep_percent)
print(aep_percent, aep_fraction)  # 1.0 0.01
```

Use this conversion for an annual 1-in-X label. Keep the source label and
frequency basis with the converted value. A partial-series ARI or EY input
has a different conversion.

See [AEP conventions and FFA Toolkit exchange](docs/ffa-comparison.md) for explicit
fraction and percent conversions. Install `ryan-hydrology[analysis]` for the regional comparison example.

## Read a BoM design rainfall CSV

The reader works offline with the Python standard library. Use a wheel
containing `ryan_hydrology.bom_ifd`. The offline install section includes an
import check for this API.

```python
from pathlib import Path

from ryan_hydrology.bom_ifd import read_bom_ifd_csv

table = read_bom_ifd_csv(Path("design.csv"))
event = table.probability("1%")
depth_mm = table.depth_mm_at(30, event, convert_intensity=True)
```

Use an exact probability label and duration in minutes from your file.
`depth_mm_at` converts mm/h to interval depth only on explicit request.
`parse_bom_ifd_csv(raw)` accepts bytes and preserves the original source,
metadata, units and SHA-256. The parser treats EY, AEP and ARI as distinct
labels and leaves interpolation and modelling decisions to callers.

## Optional features

| Extra | Adds |
| --- | --- |
| `dataframe` | Pandas-backed ensemble analysis |
| `rffe` | Regional Flood Frequency Estimation requests and tabular handling |
| `spatial` | Spatial inputs, raster sampling and coordinate transforms |
| `datapack` | Spatial Hydrology Datapack reads with HDF5 support |
| `rainfall` | Ryan Core unit conversion, qualified point rainfall, nested storms and sensitivity review |
| `analysis` | Ryan Core statistics and unit conversion, NumPy, regional methods and road profiles |
| `full` | All package-managed extras |

For example, install all package-managed features with
`python -m pip install "ryan-hydrology[full]"`. Choose an individual extra for a
smaller environment. Ryan Tools installs the `full` profiles.

For workflows that previously relied on NumPy and Ryan Core being installed
by default, install `ryan-hydrology[analysis]`. Reading a BoM CSV does not
require any extra. Features that use Ryan Core install Pint for unit conversion.
The nested storm, rainfall loss and point qualification
workflows use the same parser. Model-specific result review and export
adapters belong in downstream applications.

### Nested storm export provenance

Individual event bundles and combined column bundles write a sibling
`manifest.json` with a `rainfall_provenance` object (schema version 1). The
individual bundle also retains its original event records and file inventory.

- `files` links each manifest-relative POSIX CSV path and SHA-256 to its exact
  rainfall headings. Each heading identifies the exact event token and an
  evidence record. Several event files can have the same `Rainfall` heading,
  and each heading in a combined file has its own link.
- `events` records the original frequency label, duration, scenario, synthetic
  nesting order, timestep, gross or excess kind, preburst and loss evidence.
  The `curve` reference leads to the normalized mm anchors, source metadata
  and original units where known. The target anchor has the event duration.
  `depth_basis` distinguishes a point depth from a polygon mean of point
  depths before any ARF.
- `arf.applied` and `climate.applied_during_generation` record whether any
  contributing anchor used a non-unity factor while generating the burst.
  `climate.input_adjusted` independently records whether the source depth was
  already climate adjusted, with `null` for unknown. `losses_applied`
  identifies the exported excess series. The loss selection also retains
  the adopted preburst method, source and loss factors.
- ARR source curves preserve any explicit provider labels in
  `region_labels`, as pairs of provider field path and original label.
  These labels describe the source response. A nested loading order uses no
  ARR ensemble temporal pattern. The location is present when the caller
  provides coordinates with an explicit CRS. Saved provider coordinate
  echoes without a CRS remain source evidence.

Event and curve IDs are SHA-256 of their UTF-8 JSON records with sorted keys,
ASCII escaping and compact separators. Multiple exports can reuse the same
record. The provenance contains no timestep arrays. Within a preburst prefix,
the manifest records its total, interval count and source. Consumers select
the manifest explicitly and verify the exact path, digest, column and event
before using the evidence. Broader datum, grid registration and provider
conventions are tracked in [Hydrology #6](https://github.com/Chain-Frost/ryan-hydrology/issues/6).

## Windows GIS and HDF5

For the [v1.4.0 complete ZIP](https://github.com/Chain-Frost/hydrology-datapack/releases/tag/v1.4.0),
extract once and pass the extraction directory and its `project.json` to
`resolve_wa_ifd(root, root / "project.json")`. This selects the embedded 1.2.0
baseline. `read_wa_curves` verifies the NetCDF bytes before using them.
Set `WA_IFD_ROOT` to that directory to replay the point and polygon controls.
The legacy v1.2 inventory remains supported.

Spatial and Datapack features use GIS dependencies. Datapack reads also require
HDF5 support through `h5py`. For a Windows setup matching CI, run
`python repo-scripts/ci_gis_bootstrap.py` from the pinned Ryan Tools checkout
referenced by the [Hydrology CI workflow](.github/workflows/ryan-hydrology-ci.yml),
using the same Python environment. The [bootstrap script](https://github.com/Chain-Frost/ryan-tools/blob/28ea377ac759845e9d0ec039b5754648ad40224e/repo-scripts/ci_gis_bootstrap.py)
provisions compatible binary dependencies before installing the full wheel.

## Approved PyTUFLOW integration

ARR integrations that use PyTUFLOW require the approved wheel from the pinned
Ryan Tools checkout.
[Approved requirement](https://github.com/Chain-Frost/ryan-tools/blob/28ea377ac759845e9d0ec039b5754648ad40224e/repo-scripts/pytuflow-requirement.txt)

Run these commands from that Ryan Tools checkout in the same Python environment
used for this package. Check the installed provider again after resolving other
dependencies.

```console
python repo-scripts/vendor_pytuflow_wheel.py
python -m pip install -r repo-scripts/pytuflow-requirement.txt
python repo-scripts/vendor_pytuflow_wheel.py --installed
```

PyTUFLOW PR 17 merged into upstream `dev`. Qualify an upstream release with the
capability, nested-storm and preflight checks before changing the approved wheel.

## Install offline

Put the selected wheel and its Python dependencies for your platform and
Python version in `wheelhouse`. Provision any native or separately managed
requirements for the features you use. For BoM CSV reading, include a
wheel containing `ryan_hydrology.bom_ifd` and run the import check below.

```console
python -m pip install --no-index --find-links ./wheelhouse ryan-hydrology
python -I -c "from ryan_hydrology.bom_ifd import read_bom_ifd_csv"
```

Use `"ryan-hydrology[full]"` in the install command to include all extras.

## Validation and related projects

Review each method's region, input units and applicability before using an
estimate. For the WA point and polygon controls, run the
[Datapack acceptance profile](AGENTS.md#published-wa-rainfall-acceptance-profile)
with the selected grid and retain its checksum.

[Hydrology Datapack](https://github.com/Chain-Frost/hydrology-datapack) provides
versioned rainfall datasets. [PMP Toolkit](https://github.com/Chain-Frost/pmp-toolkit)
handles probable maximum precipitation assessment. [FFA Toolkit](https://github.com/Chain-Frost/ffa-toolkit)
fits at-site flood-frequency models. Use the [exchange guide](docs/ffa-comparison.md)
to compare at-site estimates with regional results.

[Ryan Tools](https://github.com/Chain-Frost/ryan-tools) owns full workflows, scripts, MCP integration and
legacy import compatibility. See the [compatibility map](https://github.com/Chain-Frost/ryan-tools/blob/main/repo-scripts/migration/compatibility-map.tsv)
for existing imports and their owners.

See [AGENTS.md](AGENTS.md) for installed-wheel validation and the
[CI workflow](.github/workflows/ryan-hydrology-ci.yml) for exact job setup.
See [LICENSE](LICENSE) and [NOTICES.md](NOTICES.md) before redistribution.
