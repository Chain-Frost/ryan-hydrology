# ryan-hydrology

Regional flood estimation, rainfall inputs, design storms, catchment characterisation and closure calculations.

## Install from PyPI

Use Python 3.11 or later. The CI runtime matrix covers Python 3.11, 3.13 and 3.15.

```console
python -m pip install ryan-hydrology
```

See [release 26.12.28.1 on PyPI](https://pypi.org/project/ryan-hydrology/26.12.28.1/) for release files and metadata.

```python
from ryan_hydrology.functions.hydrology.event_frequency import aep_from_one_in_x

assert aep_from_one_in_x(100) == 1.0
```

See [AEP conventions and FFA Toolkit exchange](docs/ffa-comparison.md) for explicit
fraction/percent conversions and a regional comparison example.

## Optional features

| Extra | Adds |
| --- | --- |
| `dataframe` | Pandas-backed ensemble analysis |
| `rffe` | Regional Flood Frequency Estimation requests and tabular handling |
| `spatial` | Spatial inputs, raster sampling and coordinate transforms |
| `datapack` | Spatial Hydrology Datapack reads with HDF5 support |
| `rainfall` | PyRORB BoM point rainfall inputs |
| `full` | All package-managed extras |

For example, install all package-managed features with
`python -m pip install "ryan-hydrology[full]"`. Choose an individual extra for a
smaller environment. Ryan Tools installs the `full` profiles.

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
requirements for the features you use.

```console
python -m pip install --no-index --find-links ./wheelhouse "ryan-hydrology"
```

Add an extra inside the package requirement when needed, for example
`ryan-hydrology[full]`.

## API and development

This repository owns reusable hydrology calculations. Keep external datasets in Hydrology Datapack. The [source API](src/ryan_hydrology/functions/hydrology/event_frequency.py) uses the `ryan_hydrology` namespace.
[Ryan Tools](https://github.com/Chain-Frost/ryan-tools) owns full workflows, scripts, MCP integration and
legacy import compatibility. See the [compatibility map](https://github.com/Chain-Frost/ryan-tools/blob/main/repo-scripts/migration/compatibility-map.tsv)
for existing imports and their owners.

See [AGENTS.md](AGENTS.md) for installed-wheel validation and the
[CI workflow](.github/workflows/ryan-hydrology-ci.yml) for exact job setup.
See [LICENSE](LICENSE) and [NOTICES.md](NOTICES.md) before redistribution.
