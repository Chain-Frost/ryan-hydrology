# ryan-hydrology

Regional flood estimation, rainfall inputs, design storms, catchment characterisation and closure calculations.

This package is staged with the Ryan Tools migration.
[Architecture and rollout status](https://github.com/Chain-Frost/ryan-tools/issues/449)

## Install from a local wheelhouse

Use Python 3.11 through 3.15. Put the reviewed wheel and its dependencies for
your platform and Python version in `wheelhouse`. The five Ryan specialist
packages in this migration use version `26.12.28.1`.

```console
python -m pip install --no-index --find-links ./wheelhouse "ryan-hydrology==26.12.28.1"
```

```python
from ryan_hydrology.functions.hydrology.event_frequency import aep_from_one_in_x

assert aep_from_one_in_x(100) == 1.0
```

## Optional features

| Extra | Adds |
| --- | --- |
| `dataframe` | Pandas-backed ensemble analysis |
| `rffe` | Regional Flood Frequency Estimation requests and tabular handling |
| `spatial` | Spatial inputs, raster sampling and coordinate transforms |
| `datapack` | Spatial Hydrology Datapack reads with HDF5 support |
| `rainfall` | PyRORB BoM point rainfall inputs |
| `full` | All package-managed extras |

To select an extra, use `ryan-hydrology[full]==26.12.28.1` or replace `full` with the
extra you need. Ryan Tools installs `[full]` for the specialist packages.

## Approved PyTUFLOW integration

Use the approved PyTUFLOW wheel for ARR workflows that use its API. The Ryan Tools requirement records
the exact wheel selected for the migration.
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

## Validate the installed wheel

Run these commands from the repository root in a clean environment with the base
wheel installed.

```console
python -m pip check
python -I ci/smoke.py
```

Install `pytest` alongside the wheel with `[full]` and provision the approved
PyTUFLOW wheel for the ARR integration tests. Run `python -m pytest -q tests` from
the repository root. Use the checked-in fixtures for regression tests and obtain
external datasets from Hydrology Datapack.

See [LICENSE](LICENSE) and [NOTICES.md](NOTICES.md) before redistribution.
