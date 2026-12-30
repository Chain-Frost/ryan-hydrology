# Ryan Hydrology

Use Ryan Hydrology to read Australian design rainfall, build nested storms, estimate regional
flood flows and calculate road closure durations. Start with the data you have.

| Input | What you can do | Install |
| --- | --- | --- |
| BoM design rainfall CSV | [Extract depth for a duration and probability](#read-a-bom-design-rainfall-csv) | Base |
| Annual 1-in-X label | [Convert to AEP percent and fraction](#convert-an-annual-event-frequency) | Base |
| Rainfall depth curves | [Generate experimental nested storms](src/ryan_hydrology/functions/hydrology/nested_storms.py) and [trace adjustments](#nested-storm-export-provenance) | `rainfall` |
| WA rainfall grids | [Read the Hydrology Datapack](#windows-gis-and-hdf5) | `datapack` |
| Regional and at-site estimates | [Compare flows at the same AEP](docs/ffa-comparison.md) | `analysis` |

## Install from PyPI

Use Python 3.11 or later. The first example uses the base package.

```console
python -m pip install ryan-hydrology
```

[Optional features](#optional-features) · [Offline installation](#install-offline) ·
[PyPI releases](https://pypi.org/project/ryan-hydrology/) · [Validation](#validation-and-related-projects)

## Read a BoM design rainfall CSV

Save a Bureau of Meteorology design rainfall export as `design.csv` in your working
directory. This example looks up the **30-minute, 1% AEP** rainfall depth.

```python
from pathlib import Path

from ryan_hydrology.bom_ifd import read_bom_ifd_csv

table = read_bom_ifd_csv(Path("design.csv"))
event = table.probability("1%")
depth_mm = table.depth_mm_at(30, event, convert_intensity=True)
print(f"{depth_mm} mm")
```

For example, an intensity of 37 mm/h over 30 minutes gives **18.5 mm**.
Use an exact probability label and duration in minutes from your file.
`depth_mm_at` converts mm/h to interval depth only on explicit request.
`parse_bom_ifd_csv(raw)` accepts bytes and preserves the original source,
metadata, units and SHA-256. The parser treats EY, AEP and ARI as distinct
labels and leaves interpolation and modelling decisions to callers.

## Convert an annual event frequency

```python
from ryan_hydrology.frequency import aep_from_one_in_x, aep_percent_to_fraction

aep_percent = aep_from_one_in_x(100)
aep_fraction = aep_percent_to_fraction(aep_percent)
print(aep_percent, aep_fraction)  # 1.0 0.01
```

Use this conversion for an annual 1-in-X label. Keep the source label and
frequency basis with the converted value. A partial-series ARI or EY input
has a different conversion.

See [AEP conventions and FFA Toolkit exchange](docs/ffa-comparison.md) for explicit
fraction and percent conversions. Install `ryan-hydrology[analysis]` for the regional comparison example.

## Discover offline recipes

The base wheel ships a [capability catalogue](src/ryan_hydrology/capabilities.json) for
BoM design rainfall, annual event-frequency conversions, rainfall loss screening,
threshold closure intervals, annualisation, and nested storm provenance. Read the
catalogue without installing any extras.

```python
import json
from importlib.resources import files

catalogue = json.loads(files("ryan_hydrology").joinpath("capabilities.json").read_text(encoding="utf-8"))
```

Each entry gives the import path, input and output units, applicability limits,
a runnable recipe with its expected result, and any extra needed to run it.
Installed-wheel smoke checks run base recipes in a clean environment and all recipes
with the `full` extra. They use synthetic inputs and run without network access.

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

## Nested storm export provenance

Open the `manifest.json` beside the exported CSVs. Match the file path, checksum and rainfall
column to the event before checking source units, areal reduction factors, climate adjustments,
preburst and losses. The [manifest guide](docs/nested-storm-provenance.md) explains how to
distinguish adjustments already present in the input from those applied during generation.

## Windows GIS and HDF5

For the [v1.4.0 complete ZIP](https://github.com/Chain-Frost/hydrology-datapack/releases/tag/v1.4.0),
extract once and pass the extraction directory and its `project.json` to
`resolve_wa_ifd(root, root / "project.json")`. This selects the embedded 1.2.0
baseline. `read_wa_curves` verifies the NetCDF bytes before using them.
It checks supplied labels against the native EPSG:4283 coordinate axes, integer
minutes and millimetre depth declared by that resource. A conflicting label
is rejected before rainfall values are decoded.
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
estimate. The [regional method evidence guide](docs/regional-method-evidence.md)
shows how to inspect the source hierarchy, frequency basis, defaults and
verification for an installed method. The [rainfall, loss and closure evidence](docs/rainfall-closure-evidence.md)
links the non-regional controls to their sources and tests. For the WA point and polygon controls, run the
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
