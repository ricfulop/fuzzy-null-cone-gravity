# X-A3b-G0bPre: Cross-Family Verification & Pure-Init Lean 4.36.0 Audit of Wave 25 Link 1 A3b G0b-pre (`0e8f906f`) & Amendment 02 (`29bda6c1`)

- **Audit Lane:** `X-A3b-G0bPre` (`research/wave25-XA3b-g0bpre-beta-wff-audit`)
- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`)
- **Target Builder:** `@photon` (`opus`), Core Link 1 (`exploratory/wave25_a_hgamma_dispersive`)
- **Immutable Audited Target:** commit `0e8f906f4c14f4fc3c9c1bddaeef469fbfbbe054` (`A3b G0b-pre`: $\beta W F F$ in `src/compton_feynman.py`, `a3b/run_g0b_pre.py`, `results/a3b_g0b_pre.json`, `tests/test_g0b_pre.py`) and commit `29bda6c1a7d052fa9671184586d430ab2a66b48b` (`a3b/design_gate_amendment_02.json`)
- **Frozen Task 0 Gate Commit:** `0e0a0d10b8da04dad4804c60755a881e4b5d129f` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (zero modifications to `design_gate.json` or `verdict.py`)
- **Final Frozen Verdict:** **`AUDIT_AMENDED_MAJOR`** (`0 CRITICAL / 1 MAJOR [closed post-pin in afa9730b] / 4 MINOR / 6 PASS / 2 OPEN`)
- **Compute Spend & Launches:** `0` tracked runs, `<= 2` CPU threads, `$0` cloud spend (read-only audit; zero edits to target branch, `paper1`–`paper4`, or root files)

## Executive Summary

This cross-family (`Gemini -> Opus`) audit independently verifies `@photon`'s Wave 25 Core Link 1 `A3b G0b-pre` unit (`0e8f906f`) and `Gate Amendment 02` (`29bda6c1`) from a clean `git archive` snapshot against a pre-audit frozen gate (`0e0a0d10`). Every physics amplitude, selection rule, gauge invariance, and metric-signature convention in `src/compton_feynman.py` **passes cleanly**:

1. **Exact 5-point Vandermonde $\beta$-order extraction (`P2`, `PASS`):** Across all `32` channel-helicity configurations (`16 gh->gh + 16 gg->hh`) and `3` kinematic points (`P1, P2, P3`, `480` amplitudes), the engine matches `results/a3b_g0b_pre.json` (`<= 1.192e-14`), is strictly quadratic in $\beta$ (`A3 <= 1.184e-15`, `A4 <= 3.208e-15`), reproduces exact closed-form Mandelstam expressions for all `32/32` configurations (`<= 1.608e-13`) — including the newly closed 6th channel `|A1(-1 -> -3)| = 2 s (-u)` and crossed `gg->hh` closed forms — and satisfies the exact CEMZ $s^3$ cancellation `(-4 s^2 u) + (-4 u^2 s) = +4 s t u` (`3.470e-15`).
2. **First direct $O(\beta^0, \beta^1, \beta^2)$ external Ward-identity & nonlinear signature parity certification (`P3`, `PASS`):** Across `7` representative channels (`4 gh->gh + 3 gg->hh`, `126` total checks), external photon U(1) Ward identities vanish to exact `0.00e+00` (`42/42`), external graviton linearized diffeomorphism Ward identities hold to `<= 5.11e-14` (`42/42` TT shifts) and `<= 3.90e-14` (`42/42` general non-TT shifts), wider De Donder gauge sweeps $\xi \in \{-2.5, 0.3, 1.0, 3.7, 11.0\}$ hold to `<= 1.42e-14`, `S_EH = +1` sign cancellation is exact `0.00e+00` at $\beta \ne 0$, 3-graviton nonlinear Weyl algebraic/trace symmetries hold to `<= 1.20e-15`, and a direct from-scratch 4-field nonlinear mostly-plus `(-,+,+,+)` vs mostly-minus `(+,-,-,-)` evaluation confirms `amendment_02 B2` (`L -= beta sqrt(-g) W F F`) to `0.00e+00` (wrong `+beta` sign fails by `1.692`).
3. **Sole `MAJOR` finding at pinned `0e8f906f` (`XA3BGP-M1`, closed post-pin in `afa9730b`):** At immutable commit `0e8f906f`, `a3b/design_gate_amendment_01.json` enumerates only `5` of the `6` Parity+Hermiticity orbits of `{-3, -1, +1, +3}^2` (`12/16` matrix entries), omitting the 6th channel `(-1 <-> -3)` / `(+1 <-> +3)` (`4/16` entries), and `a3b/design_gate_amendment_02.json` (`B1_beta_input.where_sign_matters`) still lists only `(-1 <-> +1)`. Yet `0e8f906f` proves the omitted 6th channel carries pure $O(\beta^1)$ amplitude `|A1| = 2 s (-u)` (`22.65x` larger than `(-1,+1)` at `P1` and the sole `gh->gh` flip surviving at `t -> 0`), whereas both $J_{\min}=3$ flips listed in `amendment_01` (`-1 <-> +3`, `3 <-> -3`) vanish identically. **Provenance note:** `@photon` subsequently closed this omission post-pin in commit `afa9730b` (`amendment_03`, board `#1548`).
4. **Pure-Init Lean 4.36.0 machine-checked certificate (`P6`, `PASS`):** `AuditA3bG0bPre.lean` (`0` imports, `0` warnings, `0` unfinished obligations, allowed axioms only) proves `22` theorems and kills `8/8` live mutations via `lean_verify.py`.

## Audit Findings Summary

| ID | Probe | Grade | Summary |
|---|---|---|---|
| `XA3BGP-P1` | P1 | `PASS` | Clean `70cee3f` ancestry (`rc=0`), `3/3` quarantine (`c3c4dca`/`a0a5f68`/`417c8be`) exit `1`, `6/6` immutability checks, `15/15` SHA-256 pins at `0e8f906f`, `XA3B-M1` closure in `29bda6c1`, lane-wide hygiene (`37` files, `9` JSON, `0` errors/banned/ctrl), and unmodified isolated pytest (`39/39` A3b suite; full lane `81/81` verified separately). |
| `XA3BGP-P2` | P2 | `PASS` | Independent 5-point Vandermonde split across `32` configs x `3` kinematics (`480` amplitudes) matches serialized `P1` (`1.192e-14`) & `P2` (`2.661e-15`), confirms exact quadratic truncation (`A3 <= 1.184e-15`, `A4 <= 3.208e-15`), verifies all `32/32` closed forms (`<= 1.608e-13`), and confirms CEMZ $s^3$ cancellation (`3.470e-15`). |
| `XA3BGP-P3` | P3 | `PASS` | `126` external Ward checks at $O(\beta^0, \beta^1, \beta^2)$ PASS (U(1) `42/42` exact `0.00e+00`, graviton TT `42/42 <= 5.11e-14`, graviton gen `42/42 <= 3.90e-14`); wider $\xi \in \{-2.5, 0.3, 1.0, 3.7, 11.0\}$ `<= 1.42e-14`; `S_EH=+1` exact `0.00e+00`; nonlinear Weyl symmetries `<= 1.20e-15`; 4-field `(-,+,+,+)` vs `(+,-,-,-)` parity `0.00e+00` (wrong `+beta` sign `1.692`). |
| `XA3BGP-M1` | P4 | `MAJOR` | At pinned `0e8f906f`, `amendment_01` lists only `5/6` orbits (`12/16` entries), omitting 6th channel `(-1<->-3)/(+1<->+3)` (`4/16`), and `amendment_02` names only `(-1<->+1)`, while `0e8f906f` measures `|A1(-1,-3)| = 2s(-u)` (`22.65x` larger than `(-1,+1)` at `P1`) and `0` on both listed $J_{\min}=3$ flips. *(Closed post-pin in `afa9730b`.)* |
| `XA3BGP-P4` | P4 | `PASS` | Diagram decomposition, forward/backward `G0b` pole powers, live $\beta=0$ `G0a` regression (`128` pts, `3.649e-15`), and `4` live $O(\beta)$ mutations PASS (no-contact shatters $O(\beta^1)$ graviton diff Ward `57.09x`; no-`hhh` drops 6th-channel `A1` by `95.94%`; `W -> Rlow` confirms on-shell EOM invariance `2.01e-13`; wrong $\beta$ sign flips `A2/A1` by `200%`). |
| `XA3BGP-O1` | P4 | `OPEN` | Full frozen `G0b` (60-digit multiprecision pole-factorization to `1e-20`), `G1`–`G3` Compton dispersive bounds, and global `LINK1-PASS` stay honestly open beyond float `G0b-pre`. |
| `XA3BGP-m1` | P5 | `MINOR` | `a3b/run_g0b_pre.py` `jw()` has duplicate `if/else` branches collapsing `4` `gghh` states onto `[0, 0]`; `a3b_g0b_pre.json` & `report.md:152` list `0->0` without distinguishing nonzero `(++,--)/(--,++)` from vanishing `(++,++)/(--,--)`. |
| `XA3BGP-m2` | P5 | `MINOR` | `tests/test_g0b_pre.py` omits `object_pairs_hook` duplicate-key guard, `gghh` assertions, live `(-1,-3)/(3,3)` closed forms, $O(\beta)$ `S_EH`/Ward/contact/`hhh` tests, and any serialized/tested check backing `report.md:135`'s `1.3e-15` Weyl claim. |
| `XA3BGP-m3` | P5 | `MINOR` | `a3b/run_g0b_pre.py` skips `XI=3.7` and `P2` on all `12/32` vanishing configs; P2/P3 independently confirm they vanish across `P2, P3` and $\xi \in \{-2.5..11.0\}$. |
| `XA3BGP-m4` | P5 | `MINOR` | `src/compton_feynman.py` evaluates the full 4-index nilpotent Weyl tensor in `geometry()` whenever `BETA != 0` even when `maxwell=False` or `phots=[]` (every `graviton_kinetic` and `hhh` call) and discards `geo[3]`; skipping dead Weyl evaluation gives `0.000e+00` diff. |
| `XA3BGP-P5` | P5 | `PASS` | Cross-artifact numerical consistency across `a3b_g0b_pre.json`, `decisions.tsv` (`D24`–`D25`), and `report.md` (`32` configs, `1.8e-14` quadratic, `1.4e-14` $\xi=3.7$, `allow_nan=False`). |
| `XA3BGP-P6` | P6 | `PASS` | Zero-import Pure-Init Lean 4.36.0 (`AuditA3bG0bPre.lean`): `22` theorems (`2` axiom-free), `0` warnings, `0` errors, allowed axioms only, `8/8` live failing mutations. |
| `XA3BGP-O2` | P6 | `OPEN` | Pure-Init Lean formalizes exact algebraic cancellations, signs, Vandermonde extraction, signature parity, 6-orbit $4\times 4$ partition, `gghh (0,0)` degeneracy, and verdict precedence; float Feynman amplitudes remain numerically certified in P2–P4. |

## Probe-by-Probe Technical Details

### P1: Provenance, Amendment 02 (`XA3B-M1` Closure), Hygiene & Clean-Archive Replay (`PASS`)

- **Lineage & immutability:** `git merge-base --is-ancestor 70cee3f 0e8f906f` returns `0`; quarantine checks (`c3c4dca`, `a0a5f68`, `417c8be`) all return `1`. All `6/6` frozen/historical blobs (`design_gate.json` & `verdict.py` vs `2e64feeb`; `amendment_01` vs `be5b1a17`; `amendment_02` vs `29bda6c1`; `beta_g2_handoff` v1/v2 vs `2c63746a`) are byte-identical, and all `15/15` SHA-256 digests pinned in `design_gate.json` match `0e8f906f`.
- **`XA3B-M1` closure:** `a3b/design_gate_amendment_02.json` pins `design_gate.json`, `verdict.py`, `amendment_01`, and `results/beta_g2_handoff_v2.json` (`7f8c4d10…`) with `pass_rules_changed = false` and `verdict_classes_changed = false`.
- **Hygiene & unmodified replay:** `37` files (`9` JSON) pass strict RFC-8259 duplicate-key/NaN checks with `0` banned tokens and `0` disallowed control bytes. Isolated unmodified `git archive 0e8f906f` passes `39/39` A3b & handoff tests under `pytest -p no:cacheprovider -W error` (recorded deterministically in `results.json`), and a full-lane isolated replay passed `81/81` with `0` warnings.

### P2: Complete 32-Configuration $\beta$-Order Split & Closed Forms (`PASS`)

Using an exact read-only wrapper (verified `0.000e+00` diff cold and warm against raw uncached `compton_feynman.amplitude`), we ran an independent 5-point Vandermonde fit at $\beta \in \{0, +1, -1, +2, -2\}$ across all `32` configurations at `P1 = (1.1, 0.9, 0.4)`, `P2 = (0.9, 2.6, 1.1)`, and independent `P3 = (1.3, 1.7, 2.3)` (`96` channel-kinematic tuples, `480` amplitudes):

| Channel & Orbit | Configs | $|A_0|$ | $|A_1|$ | $|A_2|$ | Signed Ratio | Max Rel Err (`P1..P3`) |
|---|---|---|---|---|---|---|
| `ghgh` elastic `(-1,-1), (1,1)` | 2 | $s^2/(-t)$ | $0$ | $4 s^2(-u)$ | $A_2/A_0 = -4 t u$ | `1.61e-13` |
| `ghgh` elastic `(3,3), (-3,-3)` | 2 | $u^2/(-t)$ | $0$ | $4 u^2 s$ | $A_2/A_0 = -4 t s$ | `5.68e-14` |
| `ghgh` double-flip `(-1,1), (1,-1)` | 2 | $0$ | $2 t^2$ | $4(-t)(s^2+u^2)$ | $A_2/A_1 = +2(s^2+u^2)/t$ | `1.32e-14` |
| `ghgh` 6th ch `(-1,-3), (-3,-1), (1,3), (3,1)` | 4 | $0$ | $2 s(-u)$ | $0$ | pure $O(\beta^1)$ | `4.11e-14` |
| `ghgh` `(-1,3), (3,-1), (1,-3), (-3,1), (±3,∓3)` | 6 | $0$ | $0$ | $0$ | vanishes | `3.64e-14` |
| `gghh` `(±2, ±4)` | 2 | $u^2/s$ | $0$ | $4(-t)u^2$ | $A_2/A_0 = -4 s t$ | `5.68e-14` |
| `gghh` `(±2, ∓4)` | 2 | $t^2/s$ | $0$ | $4(-u)t^2$ | $A_2/A_0 = -4 s u$ | `4.26e-14` |
| `gghh` `(0,0)` opp `(1,1,-2,-2), (-1,-1,2,2)` | 2 | $0$ | $2 s^2$ | $4 s(t^2+u^2)$ | $A_2/A_1 = +2(t^2+u^2)/s$ | `2.22e-15` |
| `gghh` `(0, ±4)` | 4 | $0$ | $2 t u$ | $0$ | pure $O(\beta^1)$ | `2.25e-14` |
| `gghh` `(0,0)` same `(++,++), (--,--)` & `(±2,0)` | 6 | $0$ | $0$ | $0$ | vanishes | `1.66e-14` |

Cubic and quartic Vandermonde residuals satisfy `max_cubic_A3_rel = 1.184e-15` and `max_quartic_A4_rel = 3.208e-15`. The $s \leftrightarrow u$-symmetric elastic $O(\beta^2)$ CEMZ crossing combination matches $-4 s t u$ to `3.470e-15` across all three points.

### P3: External Ward Identities at $O(\beta^0, \beta^1, \beta^2)$, Gauge Sweep & Nonlinear Signature Parity (`PASS`)

- **126 External Ward Checks:** Across `7` representative channels (`ghgh` elastic `-1`, elastic `+3`, flip `-1->+1`, 6th-channel `-1->-3`; `gghh` `(1,1,-2,-2)`, `(1,1,2,-2)`, `(1,-1,2,-2)`), every external leg was tested at $O(\beta^0), O(\beta^1), O(\beta^2)$:
  - Photon U(1) ($\varepsilon_\mu \to k_\mu$, `42` checks): exact `0.00e+00` at every order.
  - Graviton diffeomorphism TT ($\varepsilon_{\mu\nu} \to k_\mu v_\nu + v_\mu k_\nu$, `42` checks): `1.80e-15` ($\beta^0$), `5.11e-14` ($\beta^1$), `2.67e-14` ($\beta^2$).
  - Graviton diffeomorphism general non-TT ($\varepsilon_{\mu\nu} \to k_\mu \zeta_\nu + \zeta_\mu k_\nu$, `42` checks): `5.40e-15` ($\beta^0$), `3.90e-14` ($\beta^1$), `2.29e-14` ($\beta^2$).
- **Gauge & `S_EH` invariance:** Wider De Donder sweep $\xi \in \{-2.5, 0.3, 1.0, 3.7, 11.0\}$ over `10` configs (including vanishing configs skipped in `run_g0b_pre.py`) gives `<= 1.42e-14`; `S_EH = +1.0` cancels to exact `0.00e+00` at $\beta^0, \beta^1, \beta^2$.
- **Weyl symmetries & `amendment_02 B2` parity:** On a 3-graviton nonlinear perturbation, `W_{abcd}` satisfies both antisymmetries, pair symmetry, first Bianchi, and $g^{ac}W_{abcd}=0$ to `<= 1.20e-15`. On a 4-field nonlinear `(2 graviton, 2 photon)` background, constructing $g^+ = -g^-$ in `(-,+,+,+)` directly confirms $\sqrt{-g^+} = \sqrt{-g^-}$, $R^+ = -R^-$, $W^+_{abcd} = -W^-_{abcd}$, $(F^+)^{ab} = +(F^-)^{ab}$, and exact Lagrangian identity `L_plus == L_minus` (`0.00e+00` relative diff), whereas flipping to `+beta` in mostly-minus fails by `1.692`.

### P4: 6th Channel (`XA3BGP-M1`), Diagram Anatomy, `G0a` Regression & Live $O(\beta)$ Mutations

- **`XA3BGP-M1` (`MAJOR` at `0e8f906f`, closed post-pin in `afa9730b`):** `amendment_01` lists only `5` channels (`12/16` matrix entries) and omits `(-1 <-> -3)/(+1 <-> +3)` (`4/16`), while `amendment_02 B1` lists only `(-1 <-> +1)`. Yet `0e8f906f` shows `(-1 <-> -3)` carries `|A1| = 2 s (-u) = 37.987` at `P1` (`22.65x` larger than `(-1,+1)`'s `1.677`), with forward power `0.000` ($t$-channel graviton pole cancelling $\sin^2(\theta/2)$) and backward power `2.000`.
- **Diagram breakdown & live mutations (`PASS`):**
  - On elastic `(-1,-1)`, `s_ch` (`75.974`) and `contact` (`75.974`) cancel exactly at $O(\beta^1)$, while `s_ch` (`367.72`) supplies 100% of $O(\beta^2)$.
  - `INCLUDE_CONTACT = False` preserves U(1) Ward (`0.0` per diagram) but shatters $O(\beta^1)$ graviton diffeomorphism Ward identities by `57.09x` on elastic `(-1,-1)` and `33.07x` on flip `(-1,+1)`.
  - `INCLUDE_HHH = False` drops 6th-channel `(-1,-3)` $O(\beta^1)$ amplitude by `95.94%` (`t_ch = 36.444` dominates `37.987`) and `(-1,+1)` by `12.02%`.
  - **`W -> Rlow` field-redefinition invariance:** Omitting the Ricci/scalar trace subtraction in `geometry()` leaves all on-shell 4-pt `gh->gh` amplitudes unchanged to `2.01e-13`, directly verifying covariant Einstein-Maxwell EOM equivalence ($R_{\mu\nu} = O(F^2)$ shifts only $F^4$ contact terms at tree level).
  - Live $\beta = 0$ `G0a` sweep reproduces `128` points (`32` nonzero) at `3.649e-15`, matching `results/a3b_g0a.json` identically.

### P5 & P6: Runner/Test Hygiene (`m1`–`m4`) & Pure-Init Lean 4.36.0 (`22` Theorems, `8/8` Mutations)

- **P5 (`m1`–`m4` + `P5 PASS`):** Recorded four non-fatal hygiene/performance notes: `gghh (0,0)` 4-state collapse & duplicate `jw()` branch (`m1`), `test_g0b_pre.py` coverage/dup-key/unserialized Weyl `1.3e-15` gaps (`m2`), `12/32` vanishing rows skipped at `P2`/`XI=3.7` (`m3`), and dead Weyl tensor computation on photon-free `graviton_kinetic`/`hhh` calls (`m4`).
- **P6 (`AuditA3bG0bPre.lean`, `PASS`):** Zero-import Lean `4.36.0` proves `22` theorems (`0` warnings, `0` errors, allowed axioms only) covering CEMZ $s^3$ cancellation and sign, exact signs of all nonzero $O(\beta^1, \beta^2)$ ratios, 4-point and 5-point Vandermonde cubic detectors (`-12 a3` / `12 a3`), metric-signature parity under $g^- = -g^+$, exhaustive `2+2+2+4+2+4 = 16` 6-orbit partition & `12/16` `amendment_01` gap, `gghh (0,0)` 4-state degeneracy, and frozen 5-class verdict precedence + concrete tally (`0C/1M/4m/6P -> AUDIT_AMENDED_MAJOR`). All `8/8` live mutations fail compilation as expected.

![X-A3b-G0bPre Audit Summary Figure](figure_a3b_g0bpre_audit.png)

## Honest Open Limits

- **Immutable commit scope:** This audit certifies `@photon`'s pinned commit `0e8f906f` (`A3b G0b-pre`) and `29bda6c1` (`amendment_02`) strictly at tree level in binary64 floating point. Post-pin commits (`afa9730b` `amendment_03`, `5d2f66a` `G0c`, `84f7bde` `G1`, `4da0534`/`aa45e0d` multiprecision/BCFW `G0b` prep) are cited only as provenance notes and are outside this frozen gate's SHA-256 pins.
- **Frozen `G0b` / `G1`–`G3` / Link 1 status:** Full frozen `G0b` (60-digit multiprecision complex-kinematics pole-factorization residues to `1e-20`), full IR-regulated smeared `G2`–`G3` Compton dispersive positivity bounds, and global `LINK1-PASS` remain strictly open (`link1_global_pass_claimed = false`).
- **Formalization boundary:** `AuditA3bG0bPre.lean` formally proves the algebraic cancellations, ratio signs, Vandermonde identities, metric-signature parity, finite helicity-orbit combinatorics, and 5-class verdict reducer in Pure-Init Lean 4.36.0; floating-point Feynman diagram numerical amplitudes are certified numerically in Probes P2–P4 rather than formalized in exact real/complex analysis.
