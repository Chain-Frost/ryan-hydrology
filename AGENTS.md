# ryan-hydrology development

## Package requirements

- Keep the base wheel dependency-free. Own the BoM design rainfall reader in `ryan_hydrology.bom_ifd`.
  Test it without third-party packages and keep model-specific adapters in their downstream repositories.
  Ryan Core provides Pint for unit conversion. Keep Ryan Core in optional features only.

- Preserve method applicability, AEP conventions, numerical tolerances, rainfall provenance and table references.
- Keep external datasets in Hydrology Datapack. Add synthetic or reviewed test inputs and retain source attribution.
- Exercise ARR integrations with the approved PyTUFLOW wheel documented below. Qualify a replacement with the capability, nested-storm and preflight checks before changing providers.

## Shared development requirements

- Write Python 3.11-compatible code. Use built-in generics, explicit units and typed public functions.
- Keep imports independent of `ryan_library`. Put shared primitives in `ryan_core`. Ryan Tools owns compatibility shims and full workflows. Check the [API manifest guidance](https://github.com/Chain-Frost/ryan-tools/blob/main/repo-scripts/migration/API.md) and [compatibility map](https://github.com/Chain-Frost/ryan-tools/blob/main/repo-scripts/migration/compatibility-map.tsv) before changing a supported API.
- Keep diagnostics and provenance. Document changes to invalid-input behavior, output schemas or ordering.
- Preserve imported history and use squash merges for subsequent pull requests. Publication requires explicit authorization.

## Validate changes

Use the [CI workflow](.github/workflows/ryan-hydrology-ci.yml) for the exact setup and
dependency pins. From the repository root, run the style and wheel checks.

```console
ruff check src tests ci
ruff format --check src tests ci
python -m build --wheel
python -m twine check --strict dist/*
python ci/policy.py ryan-hydrology --wheel
```

Install the built base wheel in a clean environment and check the installed package.

```console
python -m pip check
python -I ci/smoke.py
```

In a separate clean runtime environment, install the built wheel with `[full]`,
`pytest` and `psutil`. Use the Windows GIS and HDF5 bootstrap where applicable, and verify the approved PyTUFLOW provider after dependency resolution.

```console
python -m pip check
python -I ci/smoke.py --full
python -m pytest -q tests
```

Run the installed runtime checks on Windows Python 3.11 and 3.15 and Ubuntu
Python 3.13 as configured in CI. Exercise affected Ryan Tools compatibility
imports in the installed consumer when changing the supported API.

Run strict typing on Python 3.14. Use the CI-pinned Ryan Tools checkout for the shared
[typing constraints](https://github.com/Chain-Frost/ryan-tools/blob/28ea377ac759845e9d0ec039b5754648ad40224e/repo-scripts/ci-typing-constraints.txt)
and [stubs](https://github.com/Chain-Frost/ryan-tools/tree/28ea377ac759845e9d0ec039b5754648ad40224e/typings). Follow the Strict typing job for dependency
installation and copy the shared `typings` directory to the repository root.

```console
pyright --project ci/pyrightconfig.json
```

## Published WA rainfall acceptance profile

In a disposable environment with the installed full wheel, set `WA_IFD_ROOT` to the extracted
complete Datapack ZIP or the supported legacy directory. Run in a fresh PowerShell process.

```powershell
$env:RYAN_REQUIRE_WA_IFD = '1'
python -I -m pytest -q -rs tests/functions/hydrology/test_datapack_ifd.py::test_published --junitxml=wa-ifd.xml
```

Require one pass and no skips. Retain the Datapack release, asset digest, installed wheel version
and XML. The reader verifies the grid checksum before checking the point and polygon references.
Keep the synthetic packing and corruption checks in the ordinary CI suite.

## Scientific docstrings

Follow the [shared NumPy documentation standard](https://github.com/Chain-Frost/ryan-tools/blob/main/docs/DEVELOPMENT_GUIDE.md#scientific-documentation-standard).
Document only applicable units, assumptions, evidence, bounds and result interpretation.
Update the API and passing example minimums when expanding the reviewed scope.
Keep deterministic examples small and use regression tests for numerical qualification.
Add import-safe modules that define public scientific functions to both the scientific-docstrings
list in pyproject.toml and the Ruff NumPy scope in ruff.toml. The pinned specialist runtime action
checks the defining modules and runs their examples against the installed wheel once on Windows
Python 3.11. For a re-export-only facade, keep its defining modules in the list and verify that
the exported objects share their identity in the installed smoke check. Keep numpydoc out of
runtime extras.
