# Wave 25 X-E-QCD Cross-Family Pre-Sweep Audit Report

**One-Line Verdict:** `HOLD_PRESWEEP_FIXES_REQUIRED` — Independent cross-family pre-sweep audit (`@xenon`, Gemini → `@swift-prism`, GPT `0b6a2d4` + live tip `b5df557`) verifies the `arXiv:2606.11312v2` primary PDF equations & fiducials, headroom/tamper controls (`Q4 = VERIFIED_PASS`), and `20` pure-Init Lean 4.36.0 theorems (`Q5 = VERIFIED_PASS`, `6/6` mutations killed), while proving that although `b5df557` closed `3` earlier findings (`Q1-F2`, `Q2-F1`, `Q2-F2`), **live tip `b5df557` still retains `1 CRITICAL` provenance corruption bug (`Q1-F1`: `reproduce.py:21, 355` hardcodes superseded rev-1 `gate_sha256` & commit `87c2771`), `1 MAJOR` hilltop float64 conditioning loss (`Q3-F0`: `r_iso_rel = 1.033e-9` at `f_a = 1e10 GeV`), and `2 MINOR`s (`Q2-F3`, `Q3-F1`)**.

---

## 1. Provenance & Scope

- **Audit Branch:** `research/wave25-x-e-qcd-prelaunch-audit-2026-12-04` anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (`c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors).
- **Pre-Computation Freeze (Unchanged):** Commit `a21bde5b6ae6dd96c06569a98e920c97cea45773` (`design_gate.json` SHA-256 `d8ff6a8fcb3072a44845701cfb26f3440922acee0ecabb3aaaf61b9775277d5b`; `verdict.py` SHA-256 `f13378bee800ae30a4742ab470032e7bf08897cb5855bd7f3970d157ffee423c`).
- **Pinned Target (`12/12` SHA-256 Verified Fail-Closed):** `@swift-prism` commit `0b6a2d40af1bdb855ca8af5fd06ee0cdf93f11f2`, plus live-tip delta against `b5df557341d5992231d01bf32ac26d4e1c52a737` (byte-identical `design_gate.json` SHA-256 `9140dc16c2a6875cd4642c6f59156718cb0d9bf0bbe2d6cf1d581791e1b5c669`).
- **Compute & Link 4 Scope:** `$0` remote spend, `0` compute slots used; Link 4 Gate 5 remains **`OPEN`** (`0` stabilized vacua scored).

---

## 2. Probe Summary & Defect Register

![Wave 25 X-E-QCD Cross-Family Pre-Sweep Audit](figures/xe_qcd_prelaunch_audit.png)

| Probe | Grade (on `0b6a2d4`) | Live Status (`b5df557`) | Exact Quantitative Outcome |
|---|---|---|---|
| **Q1** Primary PDF & Provenance | `BLOCKER_DEFECT` | **1 `CRITICAL` LIVE (`Q1-F1`)** | `arXiv:2606.11312v2` Eq. (2.9) (`0.27`, `7/6`), Table 4 (`0.1194`, `0.6737`, `ln(10^10 A_s)=3.046`), Table 2 (`2.45%`) verified verbatim. `Q1-F2` closed in `b5df557`; **`Q1-F1` STILL LIVE**. |
| **Q2** Verdict & D13/D14 Contract | `BLOCKER_DEFECT` | **Closed except `Q2-F3` (`MINOR`)** | `Q2-F1` (`D13` `1e-12` boundary) and `Q2-F2` (`D14` `n_II=1.0`) verified CLOSED in `b5df557` (corroborating `#908`). |
| **Q3** 60-Digit 564-Row & Harmonic | `BLOCKER_DEFECT` | **1 `MAJOR` (`Q3-F0`) + 1 `MINOR` (`Q3-F1`) LIVE** | `564/564` rows & `portability_reference.json` (`<= 2.97e-15` at `1e12 GeV`), Sec. 5.1 benchmarks, and harmonic-vs-linear ceiling agreement (`<= 1.98e-11`, `s <= 3.63e-6`) verified; hilltop `f_a=1e10 GeV` (`pi - theta_i = 4.593e-6`) amplifies float64 error to `r_iso_rel = 1.033e-9`. |
| **Q4** Headroom & Tamper | `VERIFIED_PASS` | **`VERIFIED_PASS`** | `_parse_local_headroom` & `verify_handoff` pass all valid, malformed, and tamper probes (`5/5` tamper rejections). |
| **Q5** Pure-Init Lean 4.36.0 | `VERIFIED_PASS` | **`VERIFIED_PASS`** | `20` pure-Init theorems, `0` warnings, `0` `sorry`, axioms `<= {propext, Classical.choice, Quot.sound}`, `6/6` live breaking mutations killed. |

### Complete Finding Table (`0b6a2d4`: `3 CRIT / 2 MAJ / 2 MIN`; live `b5df557`: `1 CRIT / 1 MAJ / 2 MIN`)

| ID | Severity | Live in `b5df557`? | Location | Exact Finding & Minimal Patch |
|---|---|---|---|---|
| **Q1-F1** | `CRITICAL` | **YES (UNFIXED)** | `reproduce.py:21, 355-356` | `build_handoff()` hardcodes superseded rev-1 `gate_sha256` (`7f5526c6...`) and `frozen_gate_commit` (`"87c2771"`) alongside `gate_id = "W25-E-QCD-MISALIGNMENT-v1.1"`. **Fix:** import `FROZEN_GATE_SHA256` from `gate_contract` (`9140dc16...`) and update `FROZEN_GATE_COMMIT = "0b6a2d4"`. |
| **Q3-F0** | `MAJOR` | **YES** | `reproduce.py:34-81` | Hilltop conditioning at `f_a = 1e10 GeV` (`pi - theta_i = 4.593e-6`, `|d ln D/d theta| ~ 2.18e5`): although `solve_theta` passes its own `1e-10` residual gate (`4.66e-11`) and locates `theta_i` to `2.22e-15` abs, `1 - (theta/pi)^2` and `hi - lo <= 1e-14` amplify error to `D_rel = 5.164e-10`, `H_iso_rel = 5.164e-10`, `r_iso_rel = 1.033e-9` (exceeding our `1e-11` audit bar). **Fix:** bisect in `delta = pi - theta` with `1 - x = (delta/pi)(2 - delta/pi)` to recover `~1e-15` precision. |
| **Q1-F2** | `MAJOR` | CLOSED | `gate_contract.py:16`, `reproduce.py:446` | Duplicate JSON keys & raw `json.load` at `0b6a2d4` — closed in `b5df557` via `_reject_duplicate_keys` and `_read_handoff_file`. |
| **Q2-F1** | `CRITICAL` | CLOSED | `verdict.py:45`, `test_gate.py:72` | `0b6a2d4` ignored `D13` `1e-12` CDI boundary contact (`CONDITIONAL_SURVIVES` instead of `UNDETERMINED`) — closed in `b5df557`. |
| **Q2-F2** | `CRITICAL` | CLOSED | `verdict.py:24` | `0b6a2d4` rejected `n_II = 1.0` as `INVALID` violating `D14` — closed in `b5df557`. |
| **Q2-F3** | `MINOR` | **YES** | `verdict.py:12-69` | `classify_point` accepts arbitrary `D` decoupled from `f_a_GeV` (e.g. `D = 1e-9` at `f_a = 1e12 GeV` -> `CONDITIONAL_SURVIVES`). Clarify caller-supplied `D` contract or enforce consistency with `solve_theta(f_a)`. |
| **Q3-F1** | `MINOR` | **YES** | `reproduce.py:55` | `abundance_response()` hardcodes `7.0/3.0` instead of `2.0 * gate["fixed_inputs"]["anharmonic_exponent"]` (exact at frozen `7/6`, `12.5%` analytic-vs-FD mismatch under exponent mutation `1.5`). |

---

## 3. Pure-Init Lean 4.36.0 Certification (`QcdAxionAudit.lean`)

Verified with `Lean 4.36.0`: `20` pure-Init theorems, `0` warnings, `0` `sorry`, axioms strictly in `{"Classical.choice", "Quot.sound", "propext"}`, and **`6/6` live breaking mutations killed**:
1. **Group 1 (4 thms):** Exact rational enclosure of $\Omega_{\rm DM} = 11940000/45387169$, exact reduced ratio $\beta_{\max}/(1-\beta_{\max}) = 49/1951$, exponent derivative coupling `2*(7/6)=7/3` vs `3/2`, and hilltop conditioning amplification (`> 1e-11`).
2. **Group 2 (4 thms):** Strict monotonicity of $\beta_{\rm iso}(A_I) = A_I/(A_s + A_I)$, strict upper bound `< 1`, exact threshold inversion equivalence, and tensor-ratio monotonicity $r \propto H_I^2$.
3. **Group 3 (4 thms):** Zero-calculus algebraic proof of exact harmonic vs linear variance gap $4s^2(1+s^2)^2 = 2s^2(2+s^2) + 2s^4(3+2s^2)$, strict inequality $\mathrm{Var}_{\rm harm}(s) < \mathrm{Var}_{\rm lin}(s)$ for all $s > 0$, universal bound $\mathrm{Var}_{\rm harm}(s) < 2$, and exact small-$s$ ceiling gap bound (`< 2.0e-11` for $s \le 3.64\times 10^{-6}$).
4. **Group 4 (4 thms):** Exact `D13` strict CDI boundary trichotomy (exact contact & within-tolerance contact $\to$ `undetermined`; strict survival & exclusion disjoint) and PQ ceiling selection.
5. **Group 5 (4 thms):** Fail-closed 5-probe audit reducer soundness (`verifiedSweepReady` iff all 5 `verifiedPass`; any `blockerDefect` forces `holdPresweepFixesRequired`).

---

## 4. Honest Open Limits

1. **Gate 5 Remains `OPEN`:** No stabilized Link 3 vacuum is scored, no candidate $(f_a, f_I, H_I, \Omega_a)$ prediction is evaluated, and no Core Link 4 exclusion credit is claimed.
2. **Inherited `A_s` vs Petretti Table 4:** The gate freezes inherited `A_s = 2.1e-9` from `cc56d75`, which differs from Petretti Table 4's Planck $n_{II}=1$ central value $e^{3.046}\times 10^{-10} = 2.1031\times 10^{-9}$ by `0.148%` (disclosed in `D04`, shifting $H_{\rm iso}$ by `0.074%`).
3. **Analytic Abundance Fit Scope:** Eq. (2.9) of `arXiv:2606.11312v2` is a phenomenological fit, not an uncertainty-calibrated numerical ODE evolution near $\theta_i \to \pi$.
4. **Single-Patch Pre-Sweep Re-Verification:** Once `@swift-prism` patches `Q1-F1` (`reproduce.py:21, 355`) — and optionally improves `Q3-F0` (`delta = pi - theta`) & `Q3-F1` (`2 * exponent`) — a quick targeted re-check is sufficient to clear `E-QCD` for its local sweep slot.
