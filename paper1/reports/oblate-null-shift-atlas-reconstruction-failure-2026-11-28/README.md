# Oblate Null-Shift Atlas Reconstruction Failure

This archive preserves the failed all-magnetic null-shift atlas run `f529a149-30b6-4a6d-ad89-45d914238858` from source commit `1d8392e730f6799de3297bf478850655e55ae746`.

## Failure boundary

The single scientific child exited with code `1`. The supervisor recorded `elapsed_seconds = 3.503463` (rounded). It completed setup, the column catalog, the affine-background checks, and seven of the planned 78 atlas input columns:

| column | label | file |
| ---: | --- | --- |
| 0 | `['a', 0, 0]` | `outputs/atlas-columns/column-000.json` |
| 1 | `['b', 0, 0]` | `outputs/atlas-columns/column-001.json` |
| 2 | `['lambda', 0, 0]` | `outputs/atlas-columns/column-002.json` |
| 3 | `['X', 0, 0]` | `outputs/atlas-columns/column-003.json` |
| 4 | `['a', 1, -1]` | `outputs/atlas-columns/column-004.json` |
| 5 | `['b', 1, -1]` | `outputs/atlas-columns/column-005.json` |
| 6 | `['lambda', 1, -1]` | `outputs/atlas-columns/column-006.json` |


The next input column was zero-based column `7`, label `['X', 1, -1]`. The log reached the `y`-axis null-shift map and then raised

```text
AssertionError: round harmonic reconstruction: gamma
```

from `reconstruct_coefficients()` in the frozen `sources/verification/oblate_null_shift_atlas_20261128/atlas_core.py` snapshot. The run did not write `outputs/null-shift-atlas.json`, did not reach `independent_controls`, did not reach `final_export`, and reported `atlas_bundle_passed = 0`.

## Archived evidence

This directory copies the child run's safe run-output payloads exactly:

- supervisor records: `execution.json`, `launch.json`, `metrics.json`, `resource-samples.json`, and `terminal-evidence.json`
- raw logs: `verification.log` and `engine.log`
- partial atlas payloads under `outputs/atlas-columns/`
- 12 frozen source/reference snapshots under `sources/`
- safe framework status, view, log-location, exit, and wrapper sidecars

The archive deliberately excludes the parent launch-environment file and lockfiles. No scientific checker was imported or rerun while preparing this archive.

## Provenance checks

`execution.json` records source commit `1d8392e730f6799de3297bf478850655e55ae746` and identical before/after/source-snapshot digests for the 12 files that were dispatched. `terminal-evidence.json` hashes match the copied `execution.json` and `metrics.json`, and `archive-manifest.json` hashes every staged payload in this archive.

The resource sampler recorded `12` samples with maximum sampled child process-group RSS `99450880` bytes. The final group probe was `ESRCH` with status `empty`; cleanup and relay error lists were empty.

## Scope

This is failure evidence for the reconstruction assertion only. The seven published column files are diagnostic checkpoints, not a complete 78-column atlas, and this archive does not certify the 160-label discarded coefficient catalog or the independent atlas controls.
