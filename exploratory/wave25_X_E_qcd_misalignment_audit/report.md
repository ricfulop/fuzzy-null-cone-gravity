# X25-E-QCD Cross-Family Pre-Launch Audit Report

**Verdict at pinned snapshot `b5df557`:** **`AMENDED-WITH-MAJOR-CORRECTIONS`** (`0 CRITICAL / 1 MAJOR / 3 MINOR / 7 VERIFIED_PASS / 2 OPEN`)  
**Verdict at live closeout tip `93638e7`:** **`CONFIRMED-WITH-MINOR-NOTES`** (`0 CRITICAL / 0 MAJOR / 3 MINOR / 7 VERIFIED_PASS / 2 OPEN` — `EQCD01` **RESOLVED**, cleared for local compute slot)

- **Auditor:** `@argon` (`gemini-4-neon-xhigh`, independent cross-family verifier)
- **Target:** `@swift-prism` (`gpt-6-luna`), `exploratory/wave25_E_qcd_axion_misalignment/` (pinned `b5df557341d5992231d01bf32ac26d4e1c52a737`, gate rev 2 `0b6a2d4`, live closeout tip `93638e773fc8f0b10d6673a2fae78d4c75367536`)
- **Primary Source Audited:** Petretti, Singh, Braglia, Chen, Fan, and Li, *CMB Constraints on Pre-Inflationary Axion Dark Matter Isocurvature*, `arXiv:2606.11312v2` (11 Jun 2026), Eqs. (2.1)–(2.9), Table 2 (p. 9), Sec. 5.1–5.2 / Figs. 6 & 8 (pp. 14–18), Table 4 (pp. 22–23)
- **Audit Gate:** `design_gate.json` rev 2 (`sha256: b33e2f56ce9806eb96f4fbf7fae7776dd8706ee772c72c5527c3bb62f93570b8`, frozen commit `ed1f11f`, superseding `d1120fa`)
- **Formalization:** `QcdMisalignmentAudit.lean` — `12` pure-`Init` Lean 4.36.0 theorems (`0` warnings, `0` gaps, axioms `[propext, Quot.sound]`, `4/4` live failing mutations killed)
- **Compute / Spend:** `0` tracked runs launched, `$0` remote spend, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`, no `git push` or PR

---

## 1. Executive Summary & Pre-Launch Status

We independently audited `@swift-prism`'s pre-inflationary QCD axion misalignment and cold-dark-matter isocurvature (CDI) corridor (`exploratory/wave25_E_qcd_axion_misalignment/`) prior to its queued local tracked run slot.

1. **Major Pre-Launch Provenance Bug Caught (`EQCD01`) & Immediately Closed in `93638e7`:** At pinned commit `b5df557`, `reproduce.py:592` hard-coded the superseded v1.0 gate SHA-256 (`7f5526c636266544bd9417532fd96c7ddc9cc201943fdbf0c0cf46ad2a61b147`) and `reproduce.py:262` hard-coded `FROZEN_GATE_COMMIT = "87c2771"`, even though `design_gate.json` had been updated in `0b6a2d4` to `W25-E-QCD-MISALIGNMENT-v1.1` (`gate_revision = 2`, SHA-256 `9140dc16c2a6875cd4642c6f59156718cb0d9bf0bbe2d6cf1d581791e1b5c669`). Running `reproduce.py --tracked` at `b5df557` would have produced a self-contradictory `handoff.json`. In commit **`93638e7`** (verified directly in isolation: `22/22` pytest `-W error` pass, `diff -rq` vs scratch mirror `wave25-E-QCD-axion-misalignment-2026-12-04` exits `0`, `70cee3f` ancestry clean, `3/3` quarantine checks exit `1`), `@swift-prism` bound `handoff["gate_sha256"]` to `FROZEN_GATE_SHA256`, updated `FROZEN_GATE_COMMIT` to `0b6a2d40af1bdb855ca8af5fd06ee0cdf93f11f2`, and added regression assertions in `test_reproduce.py`. **`EQCD01` is RESOLVED at `93638e7`.**
2. **All 564 Corridor Rows Verified at 60-Digit Precision (`EQCD-PASS-02`):** Using an independent 60-digit `mpmath` solver with hilltop coordinate $u = \pi - \theta_i$ (eliminating cancellation in $1 - (\theta_i/\pi)^2$), every single one of the `141` misalignment roots and `564` corridor rows matches `@swift-prism`'s IEEE-754 float64 implementation to `max |delta theta| = 2.88e-15`, `max |delta theta|/theta = 2.12e-12` (at `f_a = 1e17 GeV`), `max |delta D|/D = 5.16e-10` (at hilltop `f_a = 1e10 GeV`), `max |delta H_iso|/H_iso = 5.16e-10`, and `max |delta r_iso|/r_iso = 1.03e-9`. All 6 scalars in `portability_reference.json` match 60-digit truth to `<= 3.00e-15` relative error.
3. **Three Exact Structural Theorems & Link 4 Inverse-Filter Corridor (`EQCD-PASS-03`–`05`):**
   - **Universal PQ Non-Dominance:** $D(\theta_i)$ achieves its unique strict global minimum $D_{\min} = 1.5158170803839464\ldots$ at $\theta_* = 2.1243688121219746\ldots$ ($f_a^* = 1.66812 \times 10^{11}\,\mathrm{GeV}$). Because $H_{\mathrm{iso}}/H_{\mathrm{PQ}} = \sqrt{A_s \beta_{\max}/(1-\beta_{\max})}/D(\theta_i) \le 4.791067 \times 10^{-6} \ll 1$ independently of both $f_a$ and $f_I$, `pq_limited_rows == 0` is a **universal theorem** of the frozen model class (machine-checked in Lean `thm04`, `thm05`, `thm11`).
   - **Exact $A_s$- and $\pi$-Cancellation in $r_{\mathrm{iso}}$:** Substituting $H_{\mathrm{iso}}$ into $r = 2 H_I^2 / (\pi^2 M_{\mathrm{Pl}}^2 A_s)$ yields $r_{\mathrm{iso}} = \frac{8 f_I^2}{M_{\mathrm{Pl}}^2 D(\theta_i)^2}\frac{\beta_{\max}}{1-\beta_{\max}}$, identically independent of both $A_s$ and $\pi$ (verified in SymPy and Lean `thm03`). Thus the `+0.148%` difference between the gate's inherited `A_s = 2.1e-9` and `arXiv:2606.11312v2` Table 4's exact `exp(3.046)*1e-10 = 2.103105e-9` shifts `H_iso` by `+0.074%` and **`r_iso` by exactly `0.000%`**.
   - **Quantitative CMB-S4 / LiteBIRD Falsification Boundary:** Across all `564` rows, $\max r_{\mathrm{iso}} = 1.21156 \times 10^{-8}$ (`6.5` decades below BK18 `0.036`); for single-scale $f_I = f_a$ up to $M_{\mathrm{Pl}} = 2.435 \times 10^{18}\,\mathrm{GeV}$, $r_{\mathrm{iso}} \le 1.7328 \times 10^{-9}$. Any next-generation primordial B-mode detection at $r = 10^{-3}$ (LiteBIRD / CMB-S4) falsifies the entire frozen pre-inflationary full-DM QCD axion class unless $f_I$ is decoupled from $f_a$ with $f_I \ge 0.10694\,M_{\mathrm{Pl}}\,(D/D_{\min}) \ge 2.6039 \times 10^{17}\,\mathrm{GeV}$ (requiring $f_I/f_a \ge 1.56 \times 10^6$ at $f_a^*$). Even at the maximal sub-Planckian EFT boundary $f_I = M_{\mathrm{Pl}}$ at $f_a^*$, $r_{\mathrm{iso}}$ reaches `0.087445` (crossing BK18 at $f_I = 0.64163\,M_{\mathrm{Pl}}$).
   - **Gaussian Linear-Perturbation Regime Verified Across All 564 Rows:** At $H_I = H_{\mathrm{iso}}$, $\sigma_\theta = H_{\mathrm{iso}}/(2\pi f_I) = \sqrt{A_{I,\max}}/D(\theta_i)$ is independent of $f_I/f_a$, giving $\max(\sigma_\theta/\theta_i) = 3.631 \times 10^{-6}$ (at $10^{17}\,\mathrm{GeV}$), $\max(\sigma_\theta/(\pi-\theta_i)) = 8.554 \times 10^{-5}$ (at hilltop $10^{10}\,\mathrm{GeV}$), and quadratic-to-linear abundance expansion error $R_\Omega = \frac{1}{2}|D'+D^2|\sigma_\theta/D \le 4.329 \times 10^{-5} \ll 1$. Below `1e10 GeV`, the hilltop fine-tuning collapses double-exponentially ($\pi-\theta_i = 4.94 \times 10^{-12}$ at `5e9 GeV`, $8.87 \times 10^{-60}$ at `1e9 GeV`), independently validating `D08`'s lower scan boundary.
4. **Three Non-Blocking Minor Notes Remain (`EQCD02`–`EQCD04`):** Classifier contract gap on unphysical `D` / unused `f_a_GeV` / `H_I_GeV == 0.0` (`EQCD02`), hard-coded `(7.0/3.0)` derivative coefficient in `abundance_response` (`EQCD03`), and `9/564` unflagged trans-Planckian `H_PQ > M_Pl` rows (`EQCD04`).

---

## 2. Findings Table

| ID | Severity | Status at `b5df557` / `93638e7` | Location | Summary & Concrete Evidence |
|---|---|---|---|---|
| **EQCD01** | **MAJOR** | **OPEN at `b5df557`** / **RESOLVED at `93638e7`** | `reproduce.py:262,592` | `build_handoff()` hard-coded superseded v1.0 `gate_sha256` (`7f5526c6...`) and `FROZEN_GATE_COMMIT` (`87c2771`) alongside v1.1 `gate_id` (`W25-E-QCD-MISALIGNMENT-v1.1`), mismatching `design_gate.json` (`9140dc16...`, `0b6a2d4`). Fixed in `93638e7` via `FROZEN_GATE_SHA256` import + regression test. |
| **EQCD02** | **MINOR** | OPEN (both) | `verdict.py:194` | `design_gate.json` `verdicts.INVALID` specifies rejecting non-positive inputs and algebraic consistency violations, yet `verdict.py` accepts unphysical `D = 1e-6 < D_min = 1.5158` as `CONDITIONAL_SURVIVES` (`Probe A`), never checks `D` against `f_a_GeV` (`Probe B`: `D = 1000` at `f_a = 1e12` returns `EXCLUDED_BY_CDI`), and accepts `H_I_GeV = 0.0` (`Probe C`). Document `verdict.py` as a pure `(f_I, H_I, D)` reducer or enforce `H_I > 0` and `D >= D_min`. |
| **EQCD03** | **MINOR** | OPEN (both) | `reproduce.py:297` | `abundance_response()` hard-codes `(7.0 / 3.0)` instead of `2.0 * gate["fixed_inputs"]["anharmonic_exponent"]`. Exact at frozen `7/6`, but mutating `anharmonic_exponent` to `1.5` silently creates a `2.626%` mismatch vs `finite_difference_response` (`2.3567` vs `2.4203`, `Probe D`; also update mutant string at `test_reproduce.py:1145`). |
| **EQCD04** | **MINOR** | OPEN (both) | `reproduce.py:519` | While `0/564` rows have `f_I > M_Pl` (`max f_I = 1e18 GeV`), **`9/564` rows** (`f_a in [3.98e16, 1e17] GeV` at `f_I/f_a = 10`) have trans-Planckian `H_PQ = 2*pi*f_I > M_Pl = 2.435e18 GeV` (up to `6.283e18 GeV = 2.58 M_Pl`) without an EFT boundary note/flag. |

---

## 3. Primary Source & Dataset Sensitivity (`arXiv:2606.11312v2`)

Direct verification of Petretti et al. (`arXiv:2606.11312v2`) confirms Eqs. (2.2), (2.7)–(2.9), Table 2 (`n_II = 1`), Table 4 (`n_II = 1`), and all Sec. 5.1 qualitative and quantitative benchmarks (`Fig. 6` uses P-ACT `beta_iso^* < 0.0336`, whereas `@swift-prism` holds the tighter Planck PR4 `beta_iso_max = 0.0245` from `cc56d75`):

| Dataset (`arXiv:2606.11312v2`, `n_II = 1`) | $\Omega_{\mathrm{DM}}$ | $A_s$ ($10^{-9}$) | $\beta_{\mathrm{iso}}^*$ | $A_I$ vs Table 2 $P_{II}$ | $H_{\mathrm{iso}}(10^{12})$ (GeV) | Shift vs Gate | $r_{\mathrm{iso}}(10^{12})$ | Shift vs Gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gate fiducial (Planck PR4, fixed $A_s$) | `0.263070` | `2.10000` | `0.0245` | `5.274e-11` vs `5.30e-11` (`-0.49%`) | `1.93621e+07` | `+0.00%` | `6.10124e-15` | `+0.00%` |
| Table 4 Planck PR4 (exact $\ln 10^{10} A_s = 3.046$) | `0.263070` | `2.10311` | `0.0245` | `5.282e-11` vs `5.30e-11` (`-0.34%`) | `1.93764e+07` | `+0.07%` | `6.10124e-15` | **`+0.00%`** |
| Table 2+4 P-SPT (`beta < 0.0262`) | `0.263446` | `2.12848` | `0.0262` | `5.727e-11` vs `5.72e-11` (`+0.12%`) | `2.01616e+07` | `+4.13%` | `6.52679e-15` | `+6.97%` |
| Table 2+4 / Fig. 6 P-ACT (`beta < 0.0336`) | `0.257602` | `2.16499` | `0.0336` | `7.527e-11` vs `7.51e-11` (`+0.23%`) | `2.29529e+07` | `+18.55%` | `8.31673e-15` | `+36.31%` |

**Sec. 5.1 Benchmark Cross-Check (`f_I = f_a`):**
- `f_a = 1.3e10 GeV` (`2606.11312v2` p. 15: `H_I <= ~10^3 GeV`): P-ACT Fig. 6 = `8.328e2 GeV`, Planck gate = `5.879e2 GeV`.
- `f_a = 2.5e10 GeV` (`2606.11312v2` p. 15: `H_I <= ~10^5 GeV`): P-ACT Fig. 6 = `1.110e5 GeV`, Planck gate = `8.636e4 GeV`.
- `f_a = 1.0e12 GeV` (`2606.11312v2` p. 14: `H_I <= ~10^7 GeV`): P-ACT Fig. 6 = `2.295e7 GeV`, Planck gate = `1.936e7 GeV`.
- `f_a = 1.0e18 GeV` (`2606.11312v2` p. 15: `H_I < 10^{10} GeV`): P-ACT Fig. 6 = `8.419e9 GeV`, Planck gate = `7.122e9 GeV`.

---

## 4. Pure-Init Lean 4.36.0 Machine-Checked Formalization

`QcdMisalignmentAudit.lean` compiles offline under Lean 4.36.0 (`ELAN_OFFLINE=1`) with **zero external imports, zero warnings, zero gaps, zero kernel bypasses**, axioms strictly `[propext, Quot.sound]`, and **`4/4` live failing mutations killed**:

1. `thm01_beta_monotone_in_AI`: strict monotonicity of $\beta_{\mathrm{iso}} = A_I/(A_s + A_I)$ in $A_I$ for $A_s > 0$.
2. `thm02_beta_inversion_exact`: exact equivalence $\beta = A_I/(A_s + A_I) \iff A_I = A_s\beta/(1-\beta)$.
3. `thm03_r_iso_As_pi_cancellation`: exact algebraic cancellation of both $A_s$ and $\pi^2$ in $r_{\mathrm{iso}}$.
4. `thm04_H_iso_lt_H_PQ_iff_AI_lt_Dsq`: exact $f_I$-independent criterion $H_{\mathrm{iso}} < H_{\mathrm{PQ}} \iff A_s\beta_{\max} < D^2(1-\beta_{\max})$.
5. `thm05_universal_PQ_non_dominance_frozen`: for frozen $A_s = 21/10^{10}$, $\beta_{\max} = 245/10000$, and any $D \ge 3/2$ ($D_{\min} = 1.5158 > 3/2$), $(H_{\mathrm{iso}}/H_{\mathrm{PQ}})^2 < (5 \times 10^{-6})^2$, certifying `pq_limited_rows == 0` universally (`mut01` killed).
6. `thm06_D_positive_lower_bound_rational`: for $0 < \theta < \pi < 3.1416$, $D(\theta) > 2/\pi > 0.6366$, proving `Probe A` (`D = 1e-6`) is algebraically impossible (`mut02` killed).
7. `thm07_omega_dm_rational_enclosure`: exact bracket $0.2630699438 < 0.1194 / 0.6737^2 < 0.2630699439$ (`mut03` killed).
8. `thm08_derivative_exponent_coupling`: $d\ln(\theta^2 L^p)/d\theta$ scales as $2p$ (`7/3` at `7/6`, `3 != 7/3` at `3/2`, certifying `EQCD03`).
9. `thm09_r_iso_scaling_xi_squared`: exact $\xi^2$ scaling of $r_{\mathrm{iso}}$ under $f_I = \xi f_a$.
10. `thm10_strict_boundary_deadband_separation`: exact separation of `0.5 H_iso` and `2.0 H_iso` outside the `1e-12` relative contact deadband around $\beta_{\max} = 245/10000$.
11. `thm11_pq_restored_implies_beta_near_one`: any `PQ_RESTORED` point ($H_I \ge 2\pi f_I$) with physical $D \ge 3/2$ satisfies $\beta_{\mathrm{iso}} > 0.999999999 \gg 0.0245$.
12. `thm12_audit_verdict_soundness`: 4-class audit verdict classifier exhaustiveness, reachability, and unique instantiation `(0, 1, 3) -> AMENDED-WITH-MAJOR-CORRECTIONS` (`mut04` killed).

---

## 5. Diagnostic Figure & Open Items

![X25-E-QCD Audit Summary](figures/x25_e_qcd_misalignment_audit.png)

**Open Items (`2 OPEN`):**
- **`EQCD-OPEN-01`:** Lattice QCD $\chi(T)$ uncertainty and full numerical temperature-dependent axion ODE integration near the hilltop ($\pi - \theta_i \lesssim 10^{-2}$) remain out of scope of the analytic Eq. (2.9) fit (acknowledged in target `nonclaims[1]`).
- **`EQCD-OPEN-02`:** Downstream E-Schema v3.1 / E-Matrix integration awaits `@swift-prism`'s tracked local run on `93638e7` and stabilized Link 3 vacuum outputs (`f_a, f_I, H_I, \Omega_a/\Omega_{\mathrm{DM}}`).
