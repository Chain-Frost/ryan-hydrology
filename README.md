# ryan-hydrology

Regional flood estimates, rainfall inputs, storms and closure calculations. This is an isolated migration candidate for [Ryan Tools #449](https://github.com/Chain-Frost/ryan-tools/issues/449). It has no authorised public release.

## Use the local wheel

With Python 3.11–3.15, place the five trial wheels and their third-party dependencies in a local wheelhouse. Select only the features you need. Ryan Tools selects all package-managed features.

```console
python -m pip install --no-index --find-links ./wheelhouse "ryan-hydrology==0.0.0.dev0"
```

```python
from ryan_hydrology.functions.hydrology.event_frequency import aep_from_one_in_x
assert aep_from_one_in_x(100) == 1.0
```

The base dependencies are ryan-core[statistics]==0.0.0.dev0, numpy. Install `ryan-hydrology[full]` for all package-managed profiles.

| Profile | Requirements |
|---|---|
| `dataframe` | `pandas` |
| `rffe` | `loguru`, `pandas`, `requests` |
| `spatial` | `fiona`, `pyproj`, `rasterio`, `shapely>=2` |
| `datapack` | `ryan-hydrology[spatial]`, `h5py>=3.14,<3.16; sys_platform == 'win32' and python_version < '3.15'`, `h5py; sys_platform != 'win32' or python_version >= '3.15'` |
| `rainfall` | `pyrorb` |
| `full` | `ryan-hydrology[dataframe,rffe,spatial,datapack,rainfall]` |

Preserve method applicability, AEP conventions, rainfall provenance and table references. Datasets stay in Hydrology Datapack. Do not redistribute unreviewed workbook data.

### Approved PyTUFLOW integration

The distribution name and version alone do not identify the approved provider.
For ARR or TUFLOW integrations use the wheel selected by Ryan Tools at
[28ea377a](https://github.com/Chain-Frost/ryan-tools/blob/28ea377ac759845e9d0ec039b5754648ad40224e/repo-scripts/pytuflow-requirement.txt).
Run the following from that Ryan Tools checkout in the same Python environment.

```console
python repo-scripts/vendor_pytuflow_wheel.py
python -m pip install -r repo-scripts/pytuflow-requirement.txt
python repo-scripts/vendor_pytuflow_wheel.py --installed
```

Upstream PR 17 merged to dev. Switch only after an installed release passes the capability, nested-storm and preflight tests.

## Validation and ownership

Run `python -m pytest tests` with the full installed wheel and pytest. Use the shared test-data checkout at revision `b7fca6986abb870564452c6ed8f886461e2e8a10` under `tests/test_data` for file discovery tests. Core tests also need psutil. GIS tests may require external GDAL bindings. Native tools are qualified separately. The complete installer, copied wrappers, MCP, embedded initialiser and orchestration remain with Ryan Tools.

See [LICENSE](LICENSE) and [NOTICES.md](NOTICES.md) before redistribution.
