# Spatial Canonical Control Driver Preparation Package

**Status:** Prepared and reviewed for one tracked local CPU source/Gram control invocation. Scientific execution and acceptance are pending. The coordinator authorization and its fresh launch deadline are recorded in `activation.json`; removing only `launch_authorization` recovers the original reviewed config bytes. `readiness-review.json` records the independent lifecycle review and 13 reproduced synthetic driver tests. The author preparation provenance and repair summary remain historical records of the null-authorization package.

## Package Contents
- `canonical_control_config.json` — Activated config (authorization-only delta, local CPU 300 s / 2 GiB sampled RSS, explicit `WorkBudget`/compiler/control caps, pinned commit `1148410aaef98ea527e32dec16d90b32e5d32529` hashes; scientific content unchanged).
- `canonical_control_driver.py` — Thin driver constructing the 10 raw basis tensors (`five_polarizations` + `tensor_from_labels`) and both declared physical directions (`pure_momentum_axis`, `monopole_mixed`) via `local_geometry(q, s, local_R_order=0, density_order=0, york_order=1)`, independently of the held-out fixture, then invoking `run_spatial_canonical_controls` once. Writes an initial explicitly incomplete `canonical-control-results.json`, flushes incremental detail/compiler/group/failure events plus shared-budget work checkpoints to append-only `canonical-control-progress.jsonl` (bounded by `control_caps.max_evidence_bytes`), and emits only provisional child completion (never terminal `canonical_controls_passed`).
- `run_canonical_controls_bounded.py` / `run.sh` — Bounded local CPU supervisor adapted from frozen `paper1/verification/oblate_stationary_reduction_20261128/run_bounded.py` (`start_new_session=True`, wall & sampled process-group RSS stops, `SIGTERM`→`SIGKILL`/reap, nonblocking stdout relay preserving raw `verification.log` bytes while sanitizing any child attempt to emit `canonical_controls_passed`, source hashing before/after, derived-evidence hashing including `canonical-control-progress.jsonl`, and supervisor-only publication of terminal `canonical_controls_passed=1/0` strictly after durable `execution.json` persistence).
- `plan.json` / `view.xml` — Four-phase plan (`setup`, `input_construction`, `controls`, `export`) and view headlining supervisor-emitted `canonical_controls_passed` with `canonical_control_groups_completed` as interim context.
- `provenance.json` — Complete 10-module top-level import closure and SHA256 pins at `1148410aaef98ea527e32dec16d90b32e5d32529`.
- `test_canonical_control_driver.py` / `test-transcript.txt` — Stdlib-only synthetic driver and supervisor lifecycle tests (`<= 5 s` inert child processes, zero real scientific imports).

## Contract Verification Against `1148410aaef98ea527e32dec16d90b32e5d32529`
Static read-only inspection confirmed:
1. `five_polarizations()` places axial $\mathrm{diag}(-1/2,-1/2,1)$ at slot `1` (`E1`) and `xz` at slot `3` (`B3` = slot `8`), matching `spatial_canonical_reference.json` and `sixth_energy_check._basis`.
2. `local_geometry(q, s, local_R_order=0, density_order=0, york_order=1)` sets `maximum = 1`, builds `metric[0:2]`, `inverse[0:2]`, `gamma[1]`, `E[0:2]`, `b[1]`, and `gaussian_rates`, returns `R` and `L` as empty dictionaries (`{}`) with no scalar-curvature coefficients evaluated, and emits only `dict`/`list`/`tuple` containers with `str`/`int`/`bool`/`None`/`Fraction` leaves compatible with `h.fingerprint()`.
3. Top-level imports of the 10-module closure construct only small import-time polynomial constants in `common_regulator_identities.py` (`ZERO`, `ONE`, `X`) and `run.py:30-33` (`WEIGHT`, `K_COMPONENTS`, plus `sys.path.insert` for `paper2/verification`); no solver, field constructor, or quadrature runs at import.

## Explicit Resource & Scientific Boundaries
- **Cap adequacy unmeasured:** `shared_budget`, `compiler_caps`, and `control_caps` lie within existing hard ceilings (`HARD_LIMITS`, `HARD_CONTROL_LIMITS`), but runtime/memory adequacy on real polynomials has not been measured yet.
- **Unmetered helpers:** `five_polarizations`, `tensor_from_labels`, and `local_geometry` do not take `WorkBudget`; their work is bounded only by fixed order/dimension and the external 300 s / 2 GiB envelope.
- **Sampled RSS limitation:** Process-group RSS is polled via `ps` every 0.25 s; it is not a hard OS memory cap and cannot catch sub-interval transient spikes.
- **Scientific scope:** Passing establishes exact source/Gram controls only. `g_York`, `g_total`, `kappa`, `Ec`, `gram_square_energy`, `u4`, independent `H6`, and four-graviton amplitudes remain unavailable.

## Agreed Staging Layout & Activation Requirements
1. Complete independent review of this repaired driver package (repaired `spatial_canonical_controls.py` is already GO, static-only).
2. Stage driver-package siblings under `paper2/verification/spatial_canonical_controls_20261128/` (`canonical_control_driver.py`, `run_canonical_controls_bounded.py`, `canonical_control_config.json`, `plan.json`, `view.xml`, `README.md`, `provenance.json`).
3. Stage the compiler (`spatial_canonical_sources.py`), repaired controls (`spatial_canonical_controls.py`), and held-out fixture (`spatial_canonical_reference.json`) under `paper2/verification/quantum_bridge/` without overwriting historical launchers or baseline dependencies (clean checkout without stale bytecode caches).
4. Coordinator supplies explicit non-null `launch_authorization` (`approved: true`, `authorized_by`, `authorization_ref`, fresh timezone-aware `authorized_utc` and future `expires_utc`; no historical deadlines) while preserving all scientific pins, caps, and the 300 s / 2 GiB envelope.
5. Launch from `paper2/` with the explicitly selected isolated Python 3.12 interpreter and explicit `--config`, `--module-dir`, `--fixture`, and fresh `--output-dir` arguments (do not rely on bare `run.sh`, which omits required path arguments and invokes PATH's `python3`).

## Frozen launch recipe

Run through the project experiment engine from a committed clean snapshot using:

```sh
cd paper2 && uv run --isolated --no-project --python 3.12.11 python -B verification/spatial_canonical_controls_20261128/run_canonical_controls_bounded.py --config verification/spatial_canonical_controls_20261128/canonical_control_config.json --module-dir verification/quantum_bridge --fixture verification/quantum_bridge/spatial_canonical_reference.json --output-dir reports/spatial-canonical-controls-runtime
```

The explicit isolated Python 3.12.11 interpreter is required. The historical bridge launcher is unchanged. Do not invoke this command as an untracked scientific test or reuse a directory containing terminal evidence.
