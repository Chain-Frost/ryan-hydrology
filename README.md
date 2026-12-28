# ryan-hydrology

Regional flood estimates, rainfall inputs, storms and closure calculations. This is a local migration rehearsal derived from Chain-Frost/ryan-tools at 28ea377a. It has no supported public release.

Import `ryan_hydrology` from Python 3.11 or later. Install the local wheel with its declared dependencies in a clean environment. Run `python -m pytest --import-mode=importlib tests` against the installed package. GDAL features require the corresponding native runtime and Python bindings. Ryan Tools owns the end-user scripts, orchestration and complete installation.

## Included modules

- `ryan_hydrology.functions.hydrology.aatoc`
- `ryan_hydrology.functions.hydrology.aatoc_selection`
- `ryan_hydrology.functions.hydrology.arr1987.batch`
- `ryan_hydrology.functions.hydrology.arr1987.catalogue`
- `ryan_hydrology.functions.hydrology.arr1987.equations`
- `ryan_hydrology.functions.hydrology.arr1987.rainfall`
- `ryan_hydrology.functions.hydrology.arr1987.screening`
- `ryan_hydrology.functions.hydrology.arr_user_climate_losses`
- `ryan_hydrology.functions.hydrology.catchment_characterisation.comparison`
- `ryan_hydrology.functions.hydrology.closure_adapters`
- `ryan_hydrology.functions.hydrology.closure_intervals`
- `ryan_hydrology.functions.hydrology.closure_review`
- `ryan_hydrology.functions.hydrology.datapack_ifd`
- `ryan_hydrology.functions.hydrology.ensemble_review`
- `ryan_hydrology.functions.hydrology.event_frequency`
- `ryan_hydrology.functions.hydrology.flavell`
- `ryan_hydrology.functions.hydrology.kimberley_screening`
- `ryan_hydrology.functions.hydrology.leinster_screening`
- `ryan_hydrology.functions.hydrology.method_reference`
- `ryan_hydrology.functions.hydrology.nested_storm_cache`
- `ryan_hydrology.functions.hydrology.nested_storm_catchments`
- `ryan_hydrology.functions.hydrology.nested_storm_sources`
- `ryan_hydrology.functions.hydrology.nested_storm_tuflow`
- `ryan_hydrology.functions.hydrology.nested_storms`
- `ryan_hydrology.functions.hydrology.rainfall_inputs.ancillary`
- `ryan_hydrology.functions.hydrology.rainfall_inputs.bom_grid`
- `ryan_hydrology.functions.hydrology.rainfall_inputs.bom_point`
- `ryan_hydrology.functions.hydrology.rainfall_inputs.climatology`
- `ryan_hydrology.functions.hydrology.rainfall_inputs.legacy_arr87`
- `ryan_hydrology.functions.hydrology.rainfall_inputs.qualification`
- `ryan_hydrology.functions.hydrology.rainfall_loss_screening`
- `ryan_hydrology.functions.hydrology.regional_comparison`
- `ryan_hydrology.functions.hydrology.regional_flow.methods`
- `ryan_hydrology.functions.hydrology.regional_methods`
- `ryan_hydrology.functions.hydrology.regional_schema`
- `ryan_hydrology.functions.hydrology.rffe`
- `ryan_hydrology.functions.hydrology.road_profile`
- `ryan_hydrology.functions.hydrology.roadway_closure`
- `ryan_hydrology.functions.hydrology.spatial_ifd`
- `ryan_hydrology.functions.hydrology.spatial_ifd_catchments`
- `ryan_hydrology.functions.hydrology.spatial_ifd_rasters`
- `ryan_hydrology.functions.hydrology.storm_robustness`
- `ryan_hydrology.functions.hydrology.units`
- `ryan_hydrology.functions.hydrology.wheatbelt_screening`

## Reproducing the trial

Use the accepted PyTUFLOW build from Ryan Tools at revision 14b4bc08fe016c1f5af28be49954008a56d23e64 for integration tests that exercise the batch validation API. Some tests require the shared Ryan Tools test data at commit b7fca6986abb870564452c6ed8f886461e2e8a10 under tests/test_data. Keep that data outside distributions. Native ASC_to_ASC and Windows-only checks remain separate.
