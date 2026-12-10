# Wave 55 Track 4 - Schema v5 v4 Hardening and Reconciled Waves 1-55 Master Rollup

**Schema v5 v4 verdict `SCHEMA_V5_V4_VERIFIED`. Master Rollup verdict `MASTER_ROLLUP_VERIFIED`.** All four Level-7 wrong acceptances (`L7-14`, `L7-16`, `L7-17`, `L7-29`) and both decimal-to-binary64 edge gaps (`L7-05`, `L7-18`) identified in PR #122 are closed inside the frozen Task-0 Schema v5 v4 verifier. All 20 merged pull requests from PR #103 through PR #122 reconcile programmatically from Git blobs, with exact Boundary 4 full-precision bounds, exact first-parent Lean source census (`8,792 -> 9,301 -> 9,325 -> 9,361`), 36 new zero-axiom Pure-Init Lean 4.36.0 theorems, and 12/12 live read-only GigaLean pins verified.

This closure ran strictly on local CPU with \$0 paid spend, zero Spark launches, and zero GigaLean VBM writes. Key artifacts include [verdict.json](results/verdict.json), [schema_v5_v4_audit.json](results/schema_v5_v4_audit.json), [level7_v4.json](results/level7_v4.json), [toe_master_card_waves1_55_v4.json](results/toe_master_card_waves1_55_v4.json), [artifact_pins.json](results/artifact_pins.json), [gigalean_pins_v5.json](results/gigalean_pins_v5.json), [lean_audit.json](results/lean_audit.json), and [design_gate.json](design_gate.json).

## 1. Custody and Immutable Task-0 Freeze

The work branched locally as `research/wave55-schema-v5-v4-closure-2026-12-10` directly off PR #122 (`26d29d13d580c2a014bf83c50076253320c75c74`, which descends from PR #120 `394f6a2742ebc0e2dd08cf0f27d214cb95a1a30c`). Commit `08eb6addc8909d938316e71f06376bf38397060e` froze exactly three gate files in the exploratory lane and its byte-identical artifact mirror (six paths total) before any verifier, rollup, or Lean build executed. Those six files remained byte-unchanged through final `HEAD`.

| Frozen file | SHA-256 |
|---|---|
| `design_gate.json` | `ec2e02895e0dcee50abbe5578c0a157d334a9e9562e81b9c3291444f7e417002` |
| `verdict.py` | `89783649c519918b4d8a7abd1687656bb7689bd21b0cd05b3b788ff449f0ae5f` |
| `tests/test_gate.py` | `64c0ddf778952dbb485821b458df74f3c8fdf826460f5bf18caaeca4469d63db` |

All four forbidden historical commits (`c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8`, `417c8bef2b3726c30a2850eb7ae417347029945`, `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`) plus the 40-hex variant (`417c8bef2b3726c30a28f50eb7ae417347029945`) are verified unreachable via portable `git cat-file -e` and `git rev-list` checks that never fail in single-branch clones.

## 2. Part A - Schema v5 v4 Verifier Hardening

Four binding holes and two numeric representation gaps refuted Schema v5 v3 in PR #122. Schema v5 v4 closes all six inside [design_gate.json](design_gate.json) and [verdict.py](verdict.py).

- **L7-14 (Authoritative canonical Lean certificate pinning).** `design_gate.json` pins the exact SHA-256 source digest, theorem count, theorem expressions, and Git commit/path bindings of all five canonical Lean certificates (`pr103`, `pr107`, `pr113`, `pr120`, `wave55_v4`). Both `evaluate_schema_v5_v4` and `reduce_wave55_v4` verify supplied source bytes against the pinned digest, Git blob (for merged certificates), and exact theorem signatures. Substituting an unrelated valid theorem such as `true = true` and rebinding both ledgers fails closed as `INVALID_FAIL_CLOSED`.
- **L7-16 and L7-17 (Mandatory GigaLean pin ledger and card cross-binding).** Both the full-bundle API and the single-record CLI strictly require raw `gigalean_pins_v5.json` bytes, parsed pin JSON, and the parameter card (`--gigalean-pins` and `--card`). `verdict.py` cross-binds `sha256(gigalean_bytes)` against both `card.gigalean_v5_summary.pins_file_sha256` and `record.pillar_H.gigalean_pins_file_sha256`, and checks that all pin counts match the verified ledger. Omitting the ledger or altering the card digest fails closed as `INVALID_FAIL_CLOSED`.
- **L7-29 (Explicit PR-family custody binding across bundle API and record CLI).** `b4_custody` explicitly declares `pr_family` (`pr107` or `pr109`), `spark_run_id`, and pinned `b4a`/`b4b`/`b4c` semantic SHA-256 digests. Both the full-bundle API and single-record CLI enforce exact numerical anchors for the declared family (and reject cross-family contamination even under `--threshold-gate`). Mixing PR #109 B4 physics under PR #107 custody (`F1`, `F2`, `F3`, `F123`, `L7-29`) fails closed as `INVALID_FAIL_CLOSED` across every surface.
- **L7-05 and L7-18 (Exact Decimal JSON parsing before comparisons).** `verdict.py` scans raw JSON tokens and loads floating-point literals with `decimal.Decimal` (`parse_float=Decimal`) while still rejecting binary64 overflow (`1e10000`, `1e9999`) and non-standard constants (`NaN`, `Infinity`). Negative decimal underflow (`-1e-10000 < 0` on a nonnegative Ward norm) fails closed as `INVALID_FAIL_CLOSED`, while `1.9999999999999999 < 2` passes the exact decimal Regge ceiling and `2.0` / `2.0000000000000001` return `OBSTRUCTED`. All three permitted spellings (`-0.0` real, `-0` int, `0E+09` real) continue to pass cleanly.

Isolated `python3 -B` subprocess execution verified the complete **137-vector** fail-closed fortress plus controls:

- **108/108 legacy hostile vectors rejected:** 36/36 Level-6 hostile + 18/18 Level-5 + 10/10 Level-4 + 5/5 GigaLean G02 + 1/1 G02f + 38/38 PR #103 tampers.
- **3/3 Level-6 permitted numeric spellings verified:** `L6-01` (`-0.0` real), `L6-03` (`-0` integer), `L6-05` (`0E+09` real).
- **29/29 Level-7 fixtures hold under v4:** 0 wrong acceptances, 0 wrong rejections, 0 binding gaps.
- **2/2 clean Boundary 4 controls verified:** PR #107 primary and PR #109 independent bundles both return `SCHEMA_V5_V4_VERIFIED` on the full-bundle API and single-record CLI.

| ID | Fixture | v3 (PR #122) | v4 expected | v4 observed | v4 status |
|---|---|---|---|---|---|
| L7-01 | escaped duplicate revision key | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-02 | raw Ward residual `NaN` | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-03 | raw Ward residual `Infinity` | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-04 | raw Ward residual `1e10000` | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-05 | raw Ward residual `-1e-10000` | binding gap | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-06 | raw Ward residual `5e-324` | holds | `SCHEMA_V5_V4_VERIFIED` | `SCHEMA_V5_V4_VERIFIED` | holds |
| L7-07 | Cyrillic lookalike in a sector identifier | holds | `PARTIAL_V4` | `PARTIAL_V4` | holds |
| L7-08 | upper-case Lean digest | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-09 | prefixed Lean digest | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-10 | explicit decomposed Unicode symlink alias | holds | `SCHEMA_V5_V4_VERIFIED` | `SCHEMA_V5_V4_VERIFIED` | holds |
| L7-11 | explicit parent path with unchanged bytes | holds | `SCHEMA_V5_V4_VERIFIED` | `SCHEMA_V5_V4_VERIFIED` | holds |
| L7-12 | parent segment inside Git blob selector | holds | `rejected` | `rejected` | holds |
| L7-13 | same-length Lean edit with stale digest | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-14 | substitute `true = true` and rebind both ledgers | wrong acceptance | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-15 | record schema revision drift | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-16 | missing pin ledger with role head claims present | wrong acceptance | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-17 | unbound card pin digest with omitted ledger | wrong acceptance | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-18 | strict decimal Regge ceiling `1.9999999999999999` | binding gap | `SCHEMA_V5_V4_VERIFIED` | `SCHEMA_V5_V4_VERIFIED` | holds |
| L7-19 | strict decimal Regge ceiling `2.0` | holds | `OBSTRUCTED` | `OBSTRUCTED` | holds |
| L7-20 | strict decimal Regge ceiling `2.0000000000000001` | holds | `OBSTRUCTED` | `OBSTRUCTED` | holds |
| L7-21 | BLAS residual threshold minus `1e-16` | holds | `SCHEMA_V5_V4_VERIFIED` | `SCHEMA_V5_V4_VERIFIED` | holds |
| L7-22 | BLAS residual threshold plus `1e-16` | holds | `OBSTRUCTED` | `OBSTRUCTED` | holds |
| L7-23 | binary64 predecessor at BLAS residual threshold | holds | `SCHEMA_V5_V4_VERIFIED` | `SCHEMA_V5_V4_VERIFIED` | holds |
| L7-24 | F0 strict-live-head counterfactual | holds | `PARTIAL_V4` | `PARTIAL_V4` | holds |
| L7-25 | F1 strict-live-head counterfactual | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-26 | F123 strict-live-head counterfactual | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-27 | F2 strict-live-head counterfactual | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-28 | F3 strict-live-head counterfactual | holds | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-29 | F123 signature-content mixed record | wrong acceptance | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |

![Schema v5 v1 to v4 fail-closed fortress and Level-7 closure](figures/01_schema_v5_fortress_v1_to_v4.svg)

## 3. Part B - Reconciled Waves 1-55 Master Rollup

[rollup_v4.py](rollup_v4.py) reconciles all 20 merged pull requests from PR #103 through PR #122 directly from first-parent Git commits, pinning **271** archived artifacts plus **24** nested PR #103 source blobs in [artifact_pins.json](results/artifact_pins.json). All 16 required rollup groups pass, returning `MASTER_ROLLUP_VERIFIED`.

| Track / PRs | Reconciled invariants | Scope and cross-family disclosure |
|---|---|---|
| Finish Line A (#103, #104) | Pure-Dirac C1a-N1 spectrum: $W=411$, $g^*_{UV}=186$, $\mathrm{Str}(M^0)=-129$, $N_{DW}=1$; calibrated areas $1.164\times10^6$ and $1.177\times10^6$ Planck areas. | #104 `AMENDED`; all seven amendments preserved and closed in v4. |
| Boundary 5 (#105, #106) | Distinct regulators R1 (Galerkin), R2 (Gaunt, $L=2$ quartic defect $36/1225$), R3 (scale slope $+1$), R4 (cavity level slope $-2$); zero equated pairs. | #106 `AMENDED`; balanced half-product vs iterated binary product parenthesization kept explicit. |
| Boundary 4 (#107, #109, #113, #115, #120, #122, v4) | Full-precision BLAS maxima $1.1431894559424265\times10^{-23} \le 1.15\times10^{-23}$ (evr vs evd) and $3.8044853542151907\times10^{-16} \le 3.81\times10^{-16}$ (rel vs 60 dps mpmath); SVD unitarity defect $< 10^{-14}$; covariant Page spreads $\le 7.42\times10^{-14}$ across 512 rotations per family; 6 external legs across 8 kinematic configurations with Ward residuals $\le 10^{-20}$; 192 dressed Regge slopes all $< 2$ (max $1.999090205$). | #109, #115, #122 `REFUTED` prior verifier revisions; v4 closes all 6 Level-7 defects. `eight_external_legs_mhv_nmhv` is explicitly kept open (`False`). |
| Boundary 3 (#108, #118) | Born archive fixes projected elastic part; fixed Horner recurrence reduces error below $7.42\times10^{-12}$ across 26 probes; 8 anchors at $\alpha=2.5$ resolve within $1.68\times10^{-14}$; 160-dps displaced-contour secants span $1.1567$ to $1.8262$; 6 A13 cutoff rows audited. | #118 `AMENDED`; crossed/inelastic cuts, dispersive subtractions, and triangle matching remain open (`BOUNDARY3_PARTIALLY_SCOPED`). |
| Boundary 2 (#112, #117) | At $A=2^{23}, N=24$, growing-interior residual is $1.4004\times10^{-12}$ and spectral-band top-shell cross defect is $164.95$; $N=32$ fine-area secant is $-2.00$; coarse-area conditioning amplifies noise by $2.77\times10^{19}$; 480-dim INV1 matter slab complement bound $D_G/(D_G - D_{\mathrm{int}}) \sim N/6$. | #117 `AMENDED`; joint limit and microscopic stress derivation remain open (`BOUNDARY2_PARTIALLY_SCOPED`). |
| Boundary 1 (#116, #119) | **Genuinely open.** UV misaligned-SUSY base integral $-2228.75392$ (61.35 dex at $\tau_2=0.05$, 33.98 dex at $\tau_2=0.08$, level 1,400); rescaled half-level $-132096/7$ non-integral; Barrow $w_a=-0.01283$; primary IR leak $+92.94$ dex; 0/9 DESY5 fits pass. | #119 `REFUTED` integer rescaling and Barrow claims while preserving UV cancellation (`BOUNDARY1_PARTIALLY_SCOPED`). |
| Phase 2 (#110, #111, #114) | 40 provenance-pinned datasets with matching SHA-256 digests, 6 landmark figures, storyboard blueprint, and staged Papers I-IV v2 manuscripts. | Staged editorial drafts; canonical paper folders untouched. |
| Paper V staging (#121) | 35/35 `review_sha256.json` digests verified including `paper5_ncqg_v2.tex` and PDF; consistent boundary evidence (6 audited tree multiplicity, 4 regulators, $-132096/7$, 480-dim slab); 0 Lean declarations added. | Staged Paper V draft; all digests match committed blobs. |
| Track 3 Level-7 audit (#122) | Preserved `REFUTED` / `MASTER_ROLLUP_NOT_VERIFIED` baseline exposing `L7-14`, `L7-16`, `L7-17`, `L7-29`, `L7-05`, `L7-18` plus 24 zero-axiom Lean theorems. | Superseded by Track 4 v4 closure (`SCHEMA_V5_V4_VERIFIED`, `MASTER_ROLLUP_VERIFIED`). |

## 4. Lean 4.36.0 Source Census and Live Read-Only GigaLean Pins

First-parent `git grep` over `*.lean` (excluding `artifacts/`) reconciles every PR delta identically against owned Lean files:

- **Pre-#103 (`74904d84`):** `8,792` source declarations.
- **PR #103 through PR #120 (`394f6a27`):** `+509` -> `9,301` source declarations.
- **PR #121 (`3d6d0dfa`):** `+0` -> `9,301` source declarations.
- **PR #122 (`26d29d13`):** `+24` -> **`9,325`** merged source declarations on `main` (with the `+18` historical unmerged-entry ledger delta explicitly recorded, yielding `9,343` under the historical ledger tally).
- **Wave 55 Track 4 (`Wave55SchemaV5V4.lean`):** **`+36`** new zero-axiom Pure-Init Lean 4.36.0 theorems compiled with `lean -j1 -DwarningAsError=true` (`0` external imports, `0` sorry, `0` warnings, empty `#print axioms` list, `36/36` live semantic mutations killed, SHA-256 `332bae73973d506e1a13bd36e2da0dc35613a8819b702393c77654e9038b2358`), bringing the verified merged source census to **`9,361`** (`9,379` under the historical tally).

Read-only `GET` queries to `https://api.gigalean.org/api/v1/decls` verified all **12/12** live pins (**320** total indexed declarations: 265 across 9 PR #103 pins and 55 across 3 B4b entropy pins; **7** exact heads and **5** advanced heads with preserved declaration SHA-256 signatures; 0 sorries, 0 axioms, 0 VBM writes). All four own-repository pinned paths matched baseline `26d29d13` byte-for-byte against the indexed head disclosure.

![Reconciled Lean 4.36.0 source census and live read-only GigaLean pin coverage](figures/02_lean_census_and_gigalean_pins.svg)

## 5. Figures, Portability, and Reproduction

Both vector figures ([01_schema_v5_fortress_v1_to_v4.pdf](figures/01_schema_v5_fortress_v1_to_v4.pdf) and [02_lean_census_and_gigalean_pins.pdf](figures/02_lean_census_and_gigalean_pins.pdf), with matching `.svg` and 300-dpi `.png` exports) embed Arial CID TrueType fonts exclusively, contain zero raster images in PDF or SVG, contain zero forbidden tokens, and passed visual inspection of the 300-dpi PNGs.

[reproduce.py](reproduce.py) uses path-scoped commit checks (`26d29d13..HEAD -- <lane> <mirror>`) and portable `git cat-file -e` plus `git rev-list` ancestry probes so offline verification passes identically in the lane, in the byte-identical mirror, and in a fresh disposable single-branch simulated squash clone with unrelated sibling commits before and after. Run from either owned folder:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
python3 -B reproduce.py --check
```
