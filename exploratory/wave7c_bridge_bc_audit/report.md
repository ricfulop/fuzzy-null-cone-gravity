# Wave 7C: Independent Audit and Unified Verdict for Bridges B and C

This report documents the read-only audit and synthesis suite for **Bridge B** (`explore/toe-bridgeB-sm-gravity-bootstrap`, Standard Model + photon-graviton bootstrap) and **Bridge C** (`explore/toe-bridgeC-last-nonstring-verdict`, 4D graviton exclusions beyond 4-pt positivity). Neither external chat worktree nor any manuscript (`paper1/` through `paper4_4d_graviton_bootstrap/`, `presentations/`) was modified. Work is isolated on branch `explore/overnight-qg-audit-and-wave7-2026-12-01` in `exploratory/wave7c_bridge_bc_audit/` and <file path="artifacts/wave7c-bridge-bc-audit-2026-12-01/results_wave7c_bridge_bc_audit.json" />.

## Summary of findings

1. **Hygiene and test status of Bridges B and C (`chat_5351fc4a` stopped at `03:50 EST`):**
   - **Bridge B** left complete outputs (`mission1_wgc_bounds.json` `max_rel_dual_gap = 8.69e-9`, `k2_max = 0.67841796875`, `60` Farkas rays; `mission2_species_scale.json` `99/99` tasks ok, `0` errors, `100` Farkas thresholds, `max_rel_dual_gap = 9.18e-10`, asymptotic SM `N_sp >= 50` tail exponent `p_tail = 0.2500` on `A4 LP48` with `M_SM <= 7.68e17 GeV` in `A2 R=8`; `mission3_moonshot2_gauge.json` `gap = 6.80e-11`), regenerated Arial-only `fig1..fig4`, and `report.md`. Read-only `pytest` on Bridge B's latest `03:29 EST` code passes **`5 passed in 0.88s`**, with `0` non-finite floats and `0` banned CLI tokens; only its external-worktree git commit remained unexecuted after `chat_5351fc4a` hit a 30-minute ACP timeout.
   - **Bridge C** finished Prongs **2A**, **2B**, and **2C** (`0` non-finite floats, `0` banned CLI tokens) before `chat_5351fc4a` timed out, prior to generating Bridge C figures, unit tests, `report.md`, or a commit.

2. **Four red-team catches (`C1`–`C4`) separating hard exclusions from convention-dependent structure:**
   - **Catch C1 (`Prong 2C` scope boundary):** Any nonzero all-plus $M_4(++++)$ or single-minus $M_4(-+++)$ 4-pt amplitude necessarily forces a nonzero `[12]=0` anti-holomorphic factorization residue in $M_5(1^- 2^- 3^+ 4^+ 5^+)$ or $M_5(1^- 2^+ 3^+ 4^+ 5^+)$. This cleanly separates all Moonshot 2 non-10D windows (`0.0353` to `9.816`) from holomorphic MHV / Type II / Heterotic KLT 5-pt completions (`0.0`), but is not an unconditional theorem against every 4D UV completion (bosonic string and 1-loop gravity carry physical `[12]=0` factorization poles).
   - **Catch C2 (`Prong 2C` massive spin-cap correction):** Independent 45-digit `mpmath` finite differences (`audit_bridge_bc_lab.py`) establish for levels `n = 2, 3, 4, 5` that `deg_z Res_{s=n}[f_VS] = 2n - 2` (`2, 4, 6, 8`), whereas `deg_z Res_{s=n}[f_Het] = deg_z Res_{s=n}[(stu)^2 S_{2,4}] = 2n` (`4, 6, 8, 10`, higher differences `<= 3.76e-44`). Prong 2C compared `g_{S24}` against Type II VS's `2n - 2` scalar cap rather than Heterotic's `2n` cap; matching Heterotic's `0+` spin cap explains why `Heterotic + c_g (stu)^2 S_{2,4}` stays PSD through `n = 28` in Wave 7A.
   - **Catch C3 (No spurious `1/<P3>` pole):** At 45-digit precision (`delta = 1e-2..1e-6`), 4-pt identities `s_{P3} = s_{45}`, `([45]/<P3>)^2 = ([P3]/<45>)^2` hold within `2.03e-40` and `2*(s^4+t^4+u^4) = (s^2+t^2+u^2)^2` holds within `1.14e-46`, keeping the all-plus residue finite (`3.75e-6` to `4.31e-6`) as `<P3> -> 0`.
   - **Catch C4 (Genuine 4-pt and 5-pt/SM exclusions):** Combining Wave 7A, Bridge B Mission 3, and Bridge C Prongs 2A/2B/2C leaves **only `Ctrl_VS_typeII` and `Ctrl_VS_heterotic` passing all seven checks** (Figure 1, <file path="artifacts/wave7c-bridge-bc-audit-2026-12-01/figures/fig1_wave7c_unified_nonstring_verdict.png" />):
     - Literal `-1/(stu)` parity-split windows (`Win1_Literal`, `Win2_Het_Literal`), `Win3_Bosonic_ReggeSafe_a3_0.65`, `Win3_Bosonic_Literal`, and `NegCtrl_GR_R3` are excluded on 4-pt observables alone by Prong 2A smeared CEMZ (`-0.0127` to `-11.483` vs controls `+0.0094` to `+0.0114`) and Prong 2B Attack 1 `pg_gap4` / `no_j0` (`g0 = 5.4064 > 5.1256`, `f0 = 0.7506 > 0.3219`). Large `Win1_ReggeSafe_20H3` violates Wave 7A `n=12` (`20 > 11.1875`) and FW-B CEMZ (`-0.0206`).
     - Regge-safe moderate `Win1_ReggeSafe_VS_5H3_4H3` and `Win2_Het_0.5gS24_h0` survive 4-pt positivity (`n <= 28`), smeared CEMZ, Attack 1/2/4 BH islands, and perturbative SM `N_V = 12` gauge mixing (`eta_g = 0.011`), leaving Bridge B's closed Heterotic saturation (`eta -> 1`) and Bridge C Prong 2C's MHV/KLT `[12]=0` selection rule as the closing discriminators.

![Unified multi-probe survival scorecard, polynomial degree proof, and smeared CEMZ margins](artifacts/wave7c-bridge-bc-audit-2026-12-01/figures/fig1_wave7c_unified_nonstring_verdict.png)

## Lean 4.36.0 formalization and local CPU verification

<file path="artifacts/wave7c-bridge-bc-audit-2026-12-01/wave7c_bridge_bc_theorems.lean" /> (identical to `exploratory/wave7c_bridge_bc_audit/wave7c_bridge_bc_theorems.lean`) proves `6` theorems (`0` `sorry`, `0` warnings, axioms strictly within `[]`, `[propext]`, `[propext, Classical.choice, Quot.sound]`) plus a concrete `Int` witness (`decide`):

1. `species_scale_quartic_vs_quadratic_crossover`: algebraic proof that `(x^2) N_T <= C4` plus `C4 N_sp^2 <= C2^2 N_T` forces `x N_sp <= C2`.
2. `heterotic_schur_piecewise_envelope` & `heterotic_schur_crossover_regimes`: two-block Schur envelope identity for Bridge B Mission 3 plateau-to-Regge crossover.
3. `collinear_12_factorization_selection_rule`: exact `[12]=0` MHV/KLT selection rule (`0` axioms).
4. `heterotic_vs_typeII_spin_cap_dichotomy`: exact `Nat` proof of `2*(n-2) + 4 = 2*n > 2*n - 2` for `n >= 2`.
5. `allplus_local_polynomial_identity`: ring-level proof that `s + t + u = 0` yields `2*(s^4 + t^4 + u^4) = (s^2 + t^2 + u^2)^2`.

**Final post-edit verification:**
- `/Users/ricfulop/.elan/bin/lean` exits `0` with `0` warnings and `0` `sorry` on both repo and scratch Lean files.
- `PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v exploratory/wave7c_bridge_bc_audit/test_wave7c_bridge_bc_audit.py`: **`4 passed in 3.07s`**.
- `/opt/homebrew/bin/pdffonts` on <file path="artifacts/wave7c-bridge-bc-audit-2026-12-01/figures/fig1_wave7c_unified_nonstring_verdict.pdf" /> confirms `Arial-BoldMT` and `ArialMT` only, matching visual inspection of the 300-dpi PNG.
