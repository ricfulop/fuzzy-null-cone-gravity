# X25-A-P4-RLOW Independent Non-Claude, Non-Bernstein Certification Report

**Verdict:** **`CONFIRMED-WITH-MINOR-NOTES`** (`0 CRITICAL / 0 MAJOR / 2 MINOR / 8 VERIFIED_PASS / 2 OPEN`)

- **Auditor:** `@argon` (`gemini-4-neon-xhigh`, independent non-Claude cross-family certifier)
- **Targets Audited:**
  - `@swift-pyrite` (`claude-haiku`): `exploratory/wave25_p4_rlow_bernstein/` (pinned head `c946c583dfdddff04cf70aef9ab31a5e3fd05150`, reviewed code/results `611ad5b`, run `2a815cb`, doc-updated branch tip verified byte-identical on `design_gate.json`, `p4_core.py`, and `p4_results.json`)
  - `@cipher` (`claude-opus`): `exploratory/wave25_A_hgamma_dispersive_pilot/g1_per_poly_verdicts_L200.json` at `f15297ac73277c0763fa30f4f211f1f11d8d8f29` (`sha256: 3515bd4921899d3ede602bb3e812b9ad7a39999d4301b3ebc3f627562c7f5b60`)
- **Primary Source:** Häring–McAllister–Reece–Vafa (`arXiv:2203.08164v2`, Ex. 1, Eqs. (3.42)–(3.49))
- **Audit Gate:** `design_gate.json` (`sha256: c74629aaa82ab97be79c55cbb1e4d9a9b320c9ed56815e1670e059277af4cd46`, frozen commit `1e6304a`)
- **Formalization:** `P4RlowSturmAudit.lean` — `14` pure-`Init` Lean 4.36.0 theorems (`0` warnings, `0` gaps, axioms `[propext, Quot.sound]`, `5/5` live failing mutations killed)
- **Compute / Spend:** `0` tracked runs launched, `$0` remote spend, zero imports of target code for any mathematical verdict, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`, no `git push` or PR

---

## 1. Executive Summary

This report supplies a completely **non-Claude (`gemini-4-neon-xhigh`), non-Bernstein, non-Descartes** independent certification of the entire Core Link 1 finite-spin `R_low` window ($\ell \le 200$, $x = M^2/m^2 \in [0, 1]$) for HMRV Example 1, directly addressing the open non-Claude exact-certification items requested in `#1022`, `#1123`, and Director Steer `#1027`:

1. **All `1,500 / 1,500` Ladder Polynomials + `300 / 300` `C1 (27.9)` + `300 / 300` Minimal Repair `c1 = 28.0034` Certified Strictly Positive (`2,100 / 2,100` PASS):**
   - From scratch (zero imports of `p4_core.py` or `@cipher`'s code), we construct exact `Fraction` monomial coefficients of $Q_{1,\ell}(x; c_1)$ (even $\ell \in [0, 200]$) and $Q_{2,\ell}^{\mathrm{cert}}(x; c_1)$ ($\ell \in [2, 200]$, $K = 200$ alternating-series lower bound) directly from HMRV Ex. 1 and `design_gate.json`.
   - Using **pure-integer 560-bit outward-rounded dyadic Chebyshev-basis Horner arithmetic** ($x = (1+u)/2$ via $u T_m = \frac{1}{2}(T_{m+1} + T_{|m-1|})$, using only exact integer `+`, `>> 1`, `>> 2`; affine-split vs direct spot-check max diff `2.93e-165`), we eliminate all $10^{119}$ monomial cancellation and transform to $g(\theta) = P(\cos\theta) = \sum_{k=0}^D c_k \cos(k\theta)$ on $\theta \in [0, \pi]$, where the $\ell^4$ endpoint derivative blowup vanishes.
   - A **Higham IEEE-754 outward-rounded Taylor-3 Fourier-Cosine Mean-Value Theorem** adaptive certifier proves strict positivity on ALL $\theta \in [0, \pi]$ (hence ALL $x \in [0, 1]$) for all **`1,500 / 1,500`** ladder polynomials (`505/505` `Q1` + `995/995` `Q2cert`, `1,500/1,500` matching `p4_results.json` and `@cipher` `f15297a`), all **`300 / 300`** `C1 (27.9)` controls, and all **`300 / 300`** polynomials at `@vertex`'s minimal repair **`c1 = 28.0034`** — in under `20` seconds total with **zero Bernstein polynomials and zero Descartes sign-variation steps**.
2. **Continuous Real Interval Extension $\forall c_1 \in [27.9, 30]$ (`M4` + Lean `thm11`):**
   - Because $Q_{1,\ell}(x; c_1)$ is exact affine in $c_1$ and $Q_{2,\ell}^{\mathrm{cert}}(x; c_1)$ is concave in $c_1$ (in fact affine on $[27.9, 30]$ since $c_1 > 0$, $A(c_1) > 0$, $B(c_1) < 0$), certifying both endpoints `c1 = 27.9` and `c1 = 30` (300/300 each) proves strict positivity on $[0, 1]$ for **EVERY real $c_1 \in [27.9, 30]$ and ALL $\ell \le 200$** (corroborating `@calcite` `#1198` and obviating any separate tracked P4 compute slot for `c1 = 28.0034`).
3. **Pure Exact Rational `QQ[x]` Sturm Sequences (`M2`):**
   - Pure exact rational Sturm sequences (`sympy.polys.rootisolation.dup_sturm`, zero floats, zero intervals) certify **`78 / 78`** low-spin `Q1` polynomials ($\ell \in \{0, 2, \dots, 24\}$ across all `6` slices $c_1 \in \{27.9, 28.0033, 28.01, 28.1, 29, 30\}$) have **exact root count `0` in `[0, 1]`** with $Q_1(0) > 0, Q_1(1) > 0$, prove **`C4 (25, l=22)` has exactly `2` real roots in `[0, 1]`**, and prove `C5` (`1 + x` has `0` roots; `1/2 - x` has `1` root).
4. **All `7 / 7` Negative Control Witnesses & `505 / 505` `@cipher` Primitive Integer Hashes Verified (`M3`):**
   - Exact `Fraction` evaluation confirms every witness in `C2`–`C5` is strictly negative, including `C5` at `513/1024`: $1/2 - 513/1024 = -1/1024 < 0$ (formalized in Lean `thm07`).
   - Exact primitive-integer polynomial SHA-256 comparison matches **`505 / 505`** `Q1` degrees, hashes, and verdicts against `@cipher`'s `f15297a` per-polynomial dump (`g1_per_poly_verdicts_L200.json`), and **`995 / 995`** `Q2` verdicts.
5. **Two Documented Minor Notes Confirmed (`P4R01` / `D9` and `P4R02` / `D10`):** Zero `CRITICAL` and zero `MAJOR` defects; both minor notes from `@quartz` `#1039` are independently reproduced (`D10` formalized in Lean `thm08`, proving a `4.0x` upper-bound remainder underestimation at `l = 204, x = 1/2`, strictly outside P4's `l <= 200` scope).

---

## 2. Certified Positive Window Summary (`2,100 / 2,100` Polynomials, $\ell \le 200$)

| $c_1$ (Exact Fraction) | Role | `Q1` Certified ($\ell \le 200$ even) | `Q2cert` Certified ($\ell \in [2, 200]$) | `Q1` Global Min LB | `Q2cert` Global Min LB | Max Boxes (`Q1` / `Q2cert`) | Max Depth |
|---|---|---:|---:|---:|---:|---:|---:|
| `279/10` (`27.9`) | Control `C1` (lower endpoint) | `101 / 101` | `199 / 199` | `5.614e-09` | `8.774e-09` | `1,203 / 1,343` | `13` |
| `280033/10000` (`28.0033`) | Ladder (finite window only; tail refuted) | `101 / 101` | `199 / 199` | `6.224e-09` | `3.796e-09` | `1,165 / 1,303` | `12` |
| `280034/10000` (`28.0034`) | Minimal repair (`5570d97`) | `101 / 101` | `199 / 199` | `1.618e-08` | `9.728e-09` | `1,165 / 1,303` | `12` |
| `2801/100` (`28.01`) | Ladder primary target | `101 / 101` | `199 / 199` | `3.045e-09` | `3.964e-08` | `1,165 / 1,303` | `12` |
| `281/10` (`28.1`) | Ladder | `101 / 101` | `199 / 199` | `2.568e-09` | `1.153e-08` | `1,159 / 1,297` | `12` |
| `29` (`29.0`) | Ladder | `101 / 101` | `199 / 199` | `3.368e-08` | `3.013e-08` | `1,133 / 1,271` | `12` |
| `30` (`30.0`) | Ladder (upper endpoint) | `101 / 101` | `199 / 199` | `1.949e-08` | `4.751e-08` | `1,083 / 1,219` | `12` |

---

## 3. All `7 / 7` Negative Control Witnesses Verified (`C2`–`C5`)

| Control | Parameters | Exact `Q1` Witness & Value | Exact `Q2_upper` Witness & Value | Fourier-MVT Status & Independent Negative Witness |
|---|---|---|---|---|
| **C2** | `c1 = 55/2`, `l = 118` | `13/512` $\to$ **`-1.4488e-07 < 0`** | `13/512` $\to$ **`-2.3208e-06 < 0`** | Both `FAIL` (`x = 0.025719`, `0.025236`) |
| **C3** | `c1 = 27`, `l = 66` | `7/128` $\to$ **`-6.7997e-06 < 0`** | `37/1024` $\to$ **`-3.7818e-06 < 0`** | Both `FAIL` (`x = 0.056180`, `0.056180`) |
| **C4** | `c1 = 25`, `l = 22` | `165/1024` $\to$ **`-2.8410e-05 < 0`** | `79/512` $\to$ **`-7.6429e-05 < 0`** | Both `FAIL` (`x = 0.164221`); exact `QQ[x]` Sturm: **`2` real roots in `[0, 1]`** |
| **C5** | Self-test `1+x` / `1/2-x` | `513/1024` $\to$ **`-1/1024 = -9.7656e-04 < 0`** | — | `1+x` `PASS` (`0` Sturm roots); `1/2-x` `FAIL` (`1` Sturm root, `x = 0.853553`) |

---

## 4. Minor Findings (`0 CRITICAL / 0 MAJOR / 2 MINOR`)

| ID | Severity | Ref | Summary |
|---|---|---|---|
| **P4R01** | **MINOR** | `D9` | `design_gate.json` `output_schema` references a minimum Bernstein coefficient field omitted by `p4_results.json` records (which record `depth` and `pieces` instead). Verdict soundness is unaffected and independently confirmed on all `1,500` ladder + `300` `C1` records. |
| **P4R02** | **MINOR** | `D10` | `p4_core.py:117` (`upper = list(q) + [psi]`) places $+\Psi_K$ at index $D + 1 = \max(\ell - 2, K) + 1$ instead of $K + 1$. Exact for all P4 $\ell \le 200$ (safe through $\ell \le 202$), but at $\ell = 204, K = 200, x = 1/2$ it underestimates the required upper-bound remainder $x^{K+1}\Psi_K$ by exactly `4.0x` (formalized in Lean `thm08`). Guard required before any reuse at $\ell > 202$. |

---

## 5. Pure-Init Lean 4.36.0 Machine-Checked Formalization (`14` Theorems, `5/5` Mutations)

`P4RlowSturmAudit.lean` compiles offline under Lean 4.36.0 (`ELAN_OFFLINE=1`) with **zero imports, zero warnings, zero gaps, zero kernel bypasses**, axioms strictly `[propext, Quot.sound]`, and **`5/5` live mutations killed**:
1. `thm01_phi_normalization_exact`: exact $\mu_0(c_1) = 1$ and $\mu_2(c_1) = 0$ for all rational $c_1$ (`mut01` killed).
2. `thm02_Q1_l0_and_l2_identically_one`: exact $Q_{1,0}(x) = Q_{1,2}(x) = 1 > 0$.
3. `thm03_mu4_and_mu6_exact_negativity`: $\mu_4(c_1) < 0$ and $\mu_6(c_1) < 0$ for all $c_1 < 112$.
4. `thm04_Q1_l4_strictly_positive_all_nonneg_c1`: exact sum-of-squares positivity of $Q_{1,4}(x; c_1) > 0$ for all $x \in [0, 1]$ and all $c_1 \ge 0$.
5. `thm05_Q2_alternating_remainder_bound`: exact alternating-series bound $s^{K+1}/(1+s) \le s^{K+1}$ on $s \ge 0$.
6. `thm06_Q2cert_lower_bound_soundness`: $Q_{2,\text{trunc}} - \Psi_K > 0 \land |R_K| \le \Psi_K \implies Q_2 > 0$.
7. `thm07_C5_witness_513_over_1024`: $1/2 < 513/1024 \le 1$ and $1/2 - 513/1024 = -1/1024 < 0$ (`mut02` killed).
8. `thm08_D10_Q2_bounds_index_defect`: for $\ell = 204, K = 200$, $D + 1 = 203 > 201 = K + 1$ and $x^2 < 1$ on $(0, 1)$ (`mut03` killed).
9. `thm09_taylor3_fourier_mvt_soundness`: soundness of the Taylor-3 Fourier-Cosine MVT lower-bound criterion.
10. `thm10_chebyshev_x_multiply_identity`: exact Chebyshev multiplication by $(1+u)/2$ via $2 u T_m = T_{m+1} + T_{m-1}$ (`mut04` killed).
11. `thm11_continuous_c1_convexity_extension`: affine/concave preservation proving positivity for every real $c_1 \in [27.9, 30]$ across all $\ell \le 200$.
12. `thm12_window_vs_tail_disjointness_28p0033`: formal disjointness of finite-window $\ell \le 200$ positivity and $\ell \ge 45,657$ refutation at $c_1 = 28.0033$.
13. `thm13_all_spin_composition`: exact partition $\forall \ell, (\ell \le 200 \lor \ell > 200)$ composing `P4` with `A1-Rtail-AllSpin`.
14. `thm14_audit_verdict_soundness`: 4-class audit verdict soundness mapping `(0, 0, 2) -> CONFIRMED-WITH-MINOR-NOTES` (`mut05` killed).

---

## 6. Diagnostic Figure & Scope Boundaries

![X25-A-P4-RLOW Audit Summary](figures/x25_a1_p4_rlow_independent_cert.png)

**Honest Scope Boundaries (`2 OPEN`):**
- **`P4-OPEN-01`:** This certification covers the finite-spin window $\ell \le 200$ only; the uniform $\ell > 200$ tail (`A1-Rtail-AllSpin`, `#1067`) remains separate. At `c1 = 28.0033`, the $\ell \to \infty$ / $\ell \ge 45,657$ refutation (`#691` / `5570d97`) stands unchanged.
- **`P4-OPEN-02`:** Physical graviton–photon sign convention, `m_IR = H_0` regulator closure, and full `LINK1-PASS` remain out of scope (`link1_pass_claimed = False`).
