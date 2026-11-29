# CANON-DRIVER2: Lifecycle Repair Summary

**Status:** Narrow lifecycle repairs applied in a new owned package and verified with **synthetic-only** stdlib tests under **Python 3.12.11**. No real `prepare_spatial_canonical` call, scientific module import, repository edit, or tracked launch occurred. `launch_authorization` remains `null`.

## Exact File Hashes (Changed vs Unchanged)

### Changed Files in `canonical-control-driver-repair/`

| File | Previous SHA256 (`canonical-control-driver/`) | New SHA256 (`canonical-control-driver-repair/`) |
|---|---|---|
| `canonical_control_driver.py` | `c418ede37f901da857b25171bb6fc8695d9fc6d15a509c89541886c802825b6c` | `d1795dd615332ec2782fe33b81cc3c23f80e9c9923a33f4ad264da468ca37375` |
| `run_canonical_controls_bounded.py` | `399b80b3dadaa27e881090de545e72bacc50d29dbb465a89fc5c3a53f2937f37` | `90776572c551e9db5798ed05c048f45ece6b44e81d5004343289c3ee89328700` |
| `README.md` | `1af2bf79b02797a12c22695f4059f5c53d76e91587f3fba95192255826bd69d4` | `ace4ad1644bfb733a61f4f1795ba784ff1b913d09fca30954b265741caeee29c` |
| `provenance.json` | `8ba4a054187c8cadc8f939fef9af4ab907a05c99db5f178f91592d23e88dbc47` | `9d5c8b2b8ed78df9678774325b2d9c64ca25eb65153771c8d19e1956da8cd6ec` |
| `test_canonical_control_driver.py` | `b4845f3e82a80e3b6115b69475c730d82206370b775e4833fc05a2cbfcff6ac3` | `1a8a340a7f817c3a3fe977b63e9e7744103442fd844d798727e54ea574e22541` |
| `test-transcript.txt` | `d1000b44f7e614fa6c50a22becf1f137b91062fcbea3fbd517772cbd8aad5d46` | `ee2241f944507c9e0a3963ad06b860f50cb47cbf3ef85cdedb5bf9fc5b259779` |
| `driver-repair.diff` (new) | — | `66478f5043ce5cac872a8104dec99e0d31b866761b9bdda0a7be030c8056c6f6` |

### Byte-Identical Package & Frozen Handoff Files
- `canonical_control_config.json`: `d8f8780da4bc208f06b20c31a1342f2c7858b91dae85bce44412dd0965ce2779` (`launch_authorization: null`, all scientific pins, geometry orders, caps, and 300 s / 2 GiB envelope untouched).
- `run.sh`: `7767c500775cfe4afd37e504e95cbdaabfc45cd223bd808d83598139e9d84409`.
- `plan.json`: `88abfa81ce42409d43152b32bda7cdba5b2a86cd8f6b11bfaee82d2ddf1f80bf`.
- `view.xml`: `39f2bb739a68f19bc7e59e2ea173a3190a44554caa9b8c10f45e923304f78283`.
- Frozen repaired controls `spatial_canonical_controls.py` (`9943fb034ad5e4e27fc30256e827ff12a24fc73a61d097d11555eeed2f21bcd0`), compiler `spatial_canonical_sources.py` (`30de9d2cd3fb4ae6ec71d923f98bc03db62ab84184a4b354fdb8f50556594e3b`), and all 10 files in original `canonical-control-driver/` remain untouched.

## Implemented Repairs

1. **Fix 1 — Supervisor-only terminal pass publication (`canonical_control_driver.py`, `run_canonical_controls_bounded.py`):**
   - Driver no longer emits `canonical_controls_passed`; it emits provisional `canonical_control_child_completed` (`1` or `0`) only.
   - Supervisor's `sanitize_console_line()` preserves exact raw bytes in `verification.log` while renaming/suppressing any child `::orx::` attempt to emit `canonical_controls_passed` on the live console relay (counting sanitized events in `execution.json`).
   - Supervisor emits the single authoritative `canonical_controls_passed = 1` or `0` strictly **after** completing cleanup, source-integrity, result, and ledger-hash checks and durably writing `execution.json`.

2. **Fix 2 — Bounded incremental JSONL progress ledger (`canonical_control_driver.py`, `run_canonical_controls_bounded.py`):**
   - Driver atomically writes an explicitly incomplete initial `canonical-control-results.json` (`passed: false`, `incomplete: true`) before input construction and opens an exclusive-create, flushed append-only `canonical-control-progress.jsonl` bounded by existing `control_caps.max_evidence_bytes` (no config schema change).
   - Consumes existing control callbacks (`spatial_canonical_control_level_completed`, `spatial_canonical_control_compiler_event`, `spatial_canonical_control_group_completed`, `spatial_canonical_control_exception`) without editing controls, appending each detail row, compiler/attempt event + `budget.snapshot()`, and compact group/exception checkpoints without duplicating already-written row history.
   - Sticky error latch (`_ProgressLedger.error`) prevents transient I/O or byte-cap failures—even inside swallowed failure callbacks—from ever becoming success.
   - Supervisor requires a fresh directory without pre-existing ledger/results, hashes `canonical-control-progress.jsonl` into `derived_evidence_sha256["progress_ledger"]` on both normal exit and kill, summarizes line/group counts in `execution.json`, and requires ledger-hash agreement and zero parse/ledger errors for `passed = true`.

3. **Reporting & documentation corrections (`canonical_control_driver.py`, `README.md`, `provenance.json`):**
   - Failure progress uses `PLAN_PHASES` phase-specific totals/units (`1 checks`, `2 directions`, `4 groups`, `1 bundle`).
   - `README.md` and `provenance.json` describe `R`/`L` as empty maps (`{}`), acknowledge small import-time polynomial constants in `common_regulator_identities.py` and `run.py:30-33` (no solver runs), and document the agreed staging layout (`paper2/verification/spatial_canonical_controls_20261128/` + `paper2/verification/quantum_bridge/`, invoked from `paper2/` with explicit Python 3.12 and path arguments).

## Synthetic Verification and Limits

- Executed under **Python 3.12.11** (`/Users/ricfulop/.local/bin/python3.12 -B`): compile/AST/JSON/XML checks OK; **13 stdlib unittest methods** (21 scenarios including subtests) passed in **4.672s** (`test-transcript.txt`).
- Covered regressions: auth refusal before import/spawn (`null`, `approved=false`, expired across driver, supervisor, `run.sh`); child pass + source mutation and child pass + cleanup failure (public stream never emits `canonical_controls_passed=1`, ends `0`, raw log preserved); terminal `1` emitted strictly after `execution.json` persistence; inert control stub emitting identifiable rows/compiler/attempt/group/work provenance then stalling until wall stop and sampled RSS stop (ledger survives and is hashed, acceptance false); ledger byte-cap overflow and transient swallowed `OSError` both force failure; phase-specific failure units; nonzero exit, descendant reap, relay failure, missing bundle, and nonblocking console pipe.
- **Explicit limits:** Synthetic-only (fake modules, inert children). Real polynomial runtime/memory/cap adequacy, sampled `ps` RSS sub-interval spikes, unmetered helper work (`five_polarizations`, `tensor_from_labels`, `local_geometry`), and unavailable York/`Ec`/`u4`/`H6`/amplitude outputs remain unmeasured and outside scope.
