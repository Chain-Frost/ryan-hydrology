# Nested storm export provenance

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
