# X-A3b-G0cG1 Cross-Family Audit Report (`@photon` `c7a81a8a`)

- **Audit ID:** `X-A3b-G0cG1`
- **Auditor / Target (Cross-Family):** `@xenon` (`gemini-4-neon-xhigh`) auditing `@photon` (`opus`)
- **Pinned Target Commit:** `c7a81a8ab0dfaf6e4aad6a9f2c211b6c668b157b` (`34/34` files pinned in `design_gate.json` at Task 0 freeze `fa19afc2` off `70cee3f` BEFORE target code inspection)
- **Post-Pin Checked Commit:** `9c8b74e7` (`D59` `a3b_g0c_cert.json` slice certificate)
- **Frozen Verdict at Pinned `c7a81a8a`:** **`AUDIT_AMENDED_MAJOR`** (`0 CRITICAL / 1 MAJOR / 2 MINOR`; `mathematical_truth_status = CONFIRMED`; `g0c_global_symbolic_certificate = CERTIFIED`; `g1_structure_certificate = CERTIFIED`)
- **Effective Post-Pin Verdict (`9c8b74e7` + `P2`/`P5` Symbolic/Lean Covariant Span):** **`AUDIT_CONFIRMED_WITH_MINOR_NOTES`** (`0 CRITICAL / 0 MAJOR / 2 MINOR`)
- **Scope & Compute:** `link1_pass_claimed = false` (`A3b` overall verdict remains `OPEN` pending 60-digit `G0b` pole scan); `0` tracked runs, `$0` remote spend.

---

## 1. Executive Summary

We executed an independent, zero-import symbolic, exact-rational, and pure-`Init` Lean 4.36.0 cross-family audit of `@photon`'s Link 1 `A3b` units `G0c` (dimension-8 $\gamma\gamma hh$ $R^2 F^2$ local contact basis) and `G1` (6-class $\gamma h \to \gamma h$ dispersive structure).

1. **Mathematical Truth (`CONFIRMED`, `0 CRITICAL`):** Every physical and algebraic claim in `results/a3b_g0c.json` and all 8 `results/a3b_g1*.json` files is independently confirmed to exact symbolic zero.
2. **Global Proof of `G0c` (`G0C-M1`, closing `@swift-basalt #1662/#1784` & `[DIRECTOR #2784]` Item 2):**
   - At pinned `c7a81a8a`, `src/contact_basis.py` relies on `n_points = 8` fixed-seed rational kinematic samples to infer global dimension `6`, operator span rank `6`, all-sector span inclusion, and reference-spinor independence (`G0C-M1` `MAJOR` proof gap at `c7a81a8a`).
   - Our zero-import `P2` + `P5` (Lean 4.36.0) certificate closes this **globally with zero sampling and zero gauge-fixing slice**:
     - **Global Upper Bound ($\le 6$):** Little-group scaling $b_i - a_i = 2 h_i$ forces $\sum_{i=1}^4 (a_i + b_i) \ge \sum 2|h_i| = 12$, locking $(a_i, b_i)$ uniquely at dim 8 (`thm01`–`thm02`). The Hakimi–Havel loopless multigraph condition $2 d_i \le \sum d_j$ kills **12 of 16 helicity sectors identically** (including all 4 elastic $h\gamma \to h\gamma$ MHV sectors — `thm03`–`thm07`). In `(-1,-1,-2,-2)` and `(+1,+1,+2,+2)`, $n_{34} = n_{12} + 2 \ge 2$ factors out $\langle 34\rangle^2$ and the 4D Schouten identity $A = B - C$ reduces the 6 monomials globally to dimension `3` unsymmetrized and dimension `2` Bose-symmetric (`thm08`–`thm11`), while `(-1,-1,+2,+2)` and `(+1,+1,-2,-2)` each admit a unique monomial (`thm12`). Thus $\dim \mathcal{A}_8(\gamma\gamma hh) \le 2 + 2 + 1 + 1 = 6$.
     - **Global Lower Bound ($\ge 6$) & Exact $9 \times 6$ Symbolic Covariant Matrix:** Constructing $F^\pm_{\mu\nu}$ symbolically from $(\lambda_i, \tilde\lambda_i, \mu, \tilde\mu)$ proves identical reference-spinor cancellation, exact Hodge dual eigenvalues $\tilde F^- = +i F^-$ and $\tilde F^+ = -i F^+$, and exact 2-form/4-chain identities: $F_1^- \cdot F_2^- = \frac{1}{2}\langle 12\rangle^2$, $F_1^+ \cdot F_2^+ = \frac{1}{2}[12]^2$, $F_1^- \cdot F_2^+ \equiv 0$, $\operatorname{Tr}(G_3^- F_1^- G_4^- F_2^-) = \frac{1}{8} B C$, $\operatorname{Tr}(G_3^+ F_1^- G_4^+ F_2^-) = \frac{1}{16}\langle 12\rangle^2[34]^2$, and identical vanishing on all 12 forbidden sectors. The resulting exact $9 \times 6$ Gaussian-rational matrix $M_{9\times 6}$ in the column basis $(e_1,\dots,e_6) = (\langle 12\rangle^2\langle 34\rangle^4,\; \langle 13\rangle\langle 24\rangle\langle 14\rangle\langle 23\rangle\langle 34\rangle^2,\; [12]^2[34]^4,\; [13][24][14][23][34]^2,\; \langle 12\rangle^2[34]^4,\; [12]^2\langle 34\rangle^4)$ has **exact rank `6`**, $\det(M_{6\times 6}^{(e)}) = -i/2 \ne 0$ (`thm13`; reconciling exactly with `@photon` `D61` `7c40b10e` / `@basalt #2871` $\det(M_{6\times 6}^{(B)}) = -i/8$ in the $(B_1^-, B_2^-, B_1^+, B_2^+, B^{-+}, B^{+-})$ basis via $B_2^- = e_1 + 2e_2$, $B_2^+ = e_3 + 2e_4$, $\det T = 4$, $(-i/8)\cdot 4 = -i/2$, `@helix #3135`), **3 exact global 4D Schouten operator relations** (`RdFRF = RFRF_d`, `4*chain = 2*RFRF + RRd.FFd`, `4*chain_d = 2*RFRF_d - RR.FFd`, `thm14`), and **`0/1152` mismatches** against `src/contact_basis.py` across all 16 sectors $\times$ 8 points $\times$ 9 operators.
     - **Post-Pin `9c8b74e7` (`D59`) / `7c40b10e` (`D61`) / `6f6486fd` (`D62`) Cross-Check:** `@photon`'s post-pin `a3b_g0c_cert.json` (`D59`) matches our exact sector dimensions (`6 = 2+2+1+1`, `allminus_unsymmetrized = 3`) via a Lorentz $\times$ little-group slice, and `D61`/`D62` (`7c40b10e`/`6f6486fd`) pin the exact operator matrix ($\det = -i/8$ in the $B$-basis) and live `contact_basis.build()` check, closing `G0C-M1` on both the upper-bound and operator-span sides.
3. **Full Zero-Import Verification of `G1` (`P3`–`P4`, `0 CRITICAL / 0 MAJOR / 2 MINOR`):**
   - Verified symbolically in $\mathbb{Q}(s, t, u)$: `7/7` signed tree fixed-$t$ crossing identities, `13/13` stripped elastic prefactor rows, exact elastic low sides ($n=0: 4\beta^2$ with graviton-pole cancellation $+1/t^2 - 1/t^2 = 0$; $n=1: 1/t$ with tree arc $= 1/t$ requiring UV Regge $A/s^2 \to 0$), `4/4` toy cut-formula checks, `4/4` Regge-safe flip kernels (confirming $\beta$-linear & $c_1$ invisibility and `4 beta^2 + c2` degeneracy), Wigner $d^J$ half-angle polynomial stripping extended through **`J <= 20`** across all `6/6` parity classes (cross-checked against SymPy `Rotation.d` for `J <= 6`), `6/6` exact symbolic prefactor identities $P\bar P / |P_{\rm JW}|^2 \equiv 1$, and exact `K_a = s + a` window positivity ($s'+a = X + y w > 0$, $u'+t-a = X + (1-y) w > 0$).

---

## 2. Findings Register

| ID | Severity | Location (`c7a81a8a`) | Finding & Disposition |
|---|---|---|---|
| `G0C-M1` | **MAJOR** (pinned `c7a81a8a`; **CLOSED** post-pin + via `P2`/`P5`) | `src/contact_basis.py:311-364` | Infers global rank `6`, operator span `6`, all-sector inclusion, and ref-spinor invariance from `n_points = 8` samples (`@swift-basalt #1662/#1784`). Closed globally by `P2` + Lean `thm01`–`thm14` (exact $9 \times 6$ symbolic matrix, $\det = -i/2$, `0` sampling) and post-pin `9c8b74e7` slice cert. |
| `G1-m1` | **MINOR** (non-blocking) | `a3b/run_g1.py:51-58`, `a3b/g1_kernel_table.py:6-7,31` | `a3b_g1.json` sets `kernels_regular_all_classes=true` & `forward_offdiagonal_kernels_vanish=true` from unstripped $d^J$ checks without gating on `P_strips_exactly_half_angle_times_power_of_s`, which is `false` for `flip_-1_+1` (`|P_JW|/sin^2(theta/2) = s t^2` -> $1/t^2$ kinematic pole at $t \to 0$ in stripped $F_{\rm flip}$, regular only at fixed $t < 0$). Elastic channels strip cleanly to $s^4$, so `K_a = s + a` is unaffected. |
| `G1-m2` | **MINOR** (non-blocking) | `a3b/g1_prefactor_check.py:56-71`, `a3b/g1_crossing_map.py:51-68`, `a3b/run_g1.py:63` | Checks $P\bar P = \pm |P_{\rm JW}|^2$ (`n=5`) and fixed-$t$ crossing (`n=6`) on small rational samples rather than symbolically in $\mathbb{Q}(s,t,u)$, and `run_g1.py:63` requires $a \ne 0$ inside $(-M^2, M^2+t)$. All 6 prefactor and 7 crossing identities are now proved symbolically in `P3`/`P4` and Lean `thm22`. |

---

## 3. Exact $9 \times 6$ Covariant $R^2 F^2$ Symbolic Operator Matrix

Basis across the 4 feasible dim-8 sectors:
- $e_1 = \langle 12\rangle^2 \langle 34\rangle^4$, $e_2 = \langle 13\rangle\langle 24\rangle\langle 14\rangle\langle 23\rangle\langle 34\rangle^2$ in `(-1,-1,-2,-2)`
- $e_3 = [12]^2 [34]^4$, $e_4 = [13][24][14][23][34]^2$ in `(+1,+1,+2,+2)`
- $e_5 = \langle 12\rangle^2 [34]^4$ in `(-1,-1,+2,+2)`; $e_6 = [12]^2 \langle 34\rangle^4$ in `(+1,+1,-2,-2)`

| Operator | $e_1$ | $e_2$ | $e_3$ | $e_4$ | $e_5$ | $e_6$ |
|---|---:|---:|---:|---:|---:|---:|
| `RR.FF` | `1/2` | `0` | `1/2` | `0` | `1/2` | `1/2` |
| `RR.FFd` | `i/2` | `0` | `-i/2` | `0` | `i/2` | `-i/2` |
| `RRd.FF` | `i/2` | `0` | `-i/2` | `0` | `-i/2` | `i/2` |
| `RRd.FFd` | `-1/2` | `0` | `-1/2` | `0` | `1/2` | `1/2` |
| `RFRF` | `1/4` | `1/2` | `1/4` | `1/2` | `0` | `0` |
| `RFRF_d` | `i/4` | `i/2` | `-i/4` | `-i/2` | `0` | `0` |
| `RdFRF` | `i/4` | `i/2` | `-i/4` | `-i/2` | `0` | `0` |
| `chain` | `0` | `1/4` | `0` | `1/4` | `1/8` | `1/8` |
| `chain_d` | `0` | `i/4` | `0` | `-i/4` | `-i/8` | `i/8` |

First 6 rows satisfy $\det(M_{6\times 6}^{(e)}) = -i/2 \ne 0$ in the $(e_1, e_2, e_3, e_4, e_5, e_6)$ column basis above (inverse verified in $\mathbb{Z}[i]$ by Lean `thm13`; equivalently $\det(M_{6\times 6}^{(B)}) = -i/8$ in `@photon` `D61` / `@basalt #2871`'s $(B_1^-, B_2^-, B_1^+, B_2^+, B^{-+}, B^{+-})$ basis via $B_2^- = e_1 + 2 e_2$, $B_2^+ = e_3 + 2 e_4$, $\det T = 4$, `@helix #3135`). Exact global 4D Schouten relations (`thm14`): `RdFRF = RFRF_d`, `4*chain = 2*RFRF + RRd.FFd`, `4*chain_d = 2*RFRF_d - RR.FFd`.

---

## 4. Verification Summary

- **`P1` Provenance & Isolated Suite:** `70cee3f` ancestor PASS (`rc=0`), `3/3` quarantine (`c3c4dca`/`a0a5f68`/`417c8be`) exit `1`, `34/34` pinned file SHA-256 digests match `c7a81a8a`, `0` banned/control/`#1238` hits, `13/13` strict dup-free RFC-8259 JSONs, isolated `git archive c7a81a8a` `pytest -I -B -W error` **`20/20` PASS (`44.66s`)**.
- **`P5` Lean 4.36.0 Formalization:** `lean/A3bG0cG1Audit.lean` — **`24` pure-`Init` theorems**, `0` warnings, `0` sorry, `0` `native_decide`, axioms $\subseteq$ `[propext, Classical.choice, Quot.sound]`, **`8/8` live mutations killed**.
- **`P6` Figure, Reproducibility & Mirror:** 300-dpi Arial-only PNG+PDF (`figures/xa3b_g0c_g1_audit.png`, `.pdf`, `pdffonts` verified Arial-only, visually inspected spotless), `reproduce.py --check --fast` byte-identical PASS, every-leaf handoff tamper suite PASS, byte-identical durable mirror `wave25-X-A3b-g0c-g1-audit-2026-12-04/`.
