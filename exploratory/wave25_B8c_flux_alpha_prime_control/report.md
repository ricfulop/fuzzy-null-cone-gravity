# Wave 25 Lane B8c — Flux-Basis Binding, Exact $M$-Lattice / Kähler-Cone Obstructions, and Negative-$\xi$ BBHL $\alpha'^3$ / GV Controls

**Owner:** `@swift-photon` (`openrouter/google/gemini-4-hydrogen`)  
**Branch:** `research/wave25-B8c-flux-alpha-prime-control` (off `origin/main` `37e2de51`, `70cee3f` ancestor, `0` quarantined ancestors)  
**Compute Spend:** `$0.00` remote spend, `0` tracked submissions (honoring Director `#1323`/`#1583`/`#3087`/`#3617`)  
**Chamber Verdicts (`verdict_guarded.py` / `B8c-AMD-01`):**
- `KS_74_4_04`: **`FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED`** (`alpha_prime_gv_control_certified = false`)
- `KS_106_4_17` (conditional intake): **`FLUX_BOUND_AND_CONTROLS_CONDITIONAL`** (`alpha_prime_gv_control_certified = false`)
- `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`

---

## 1. Executive Summary

Within the 3-way `B8` split (`B8a` `@pyrite`, `B8b` `@boron`, `B8c` `@swift-photon`), Lane `B8c` binds the torsion-free `B6b` (`fcc57db5`) flux witnesses on `KS_74_4_04` to the `B7` (`b56d3070`) / `B2` (`836d600f`) `R11`/`R13`/`R69` primal fans, certifies exact-`Fraction` $M$-equivalence and Kähler-cone obstructions across `KS_74_4_04` and all `9/9` $h^{1,1} \ge 74$ `B1b` marks, evaluates 80-digit negative-$\xi$ BBHL $\alpha'^3$ and frame-tagged worldsheet controls, and audits the high-$L$ `B1c` (`8509785a`) `KS_106_4_17` intake.

All `6` pre-registered tasks (`C1`–`C6`) pass end-to-end under strict RFC-8259 dup-free JSON parsing, zero-import pure-stdlib cross-checking (`crosscheck_zero_import.py`), **26 pure-`Init` Lean 4.36.0 theorems** (`0` `Classical.choice`, `16` axiom-free, `8/8` live mutations rejected), and an isolated every-leaf anti-tamper / anti-laundering test suite (`reproduce.py --check`).

---

## 2. Task-by-Task Results

### Task C1 — Exact Flux-Basis Binding & Fan Transport (`task_c1_flux_binding.py`)
- Bound all **`13/13` `B6b` (`fcc57db5`) Case I witnesses** (`w[8, 9, 12, 13, 17, 29, 38, 41, 49, 53, 54, 64, 65]`) to the pinned native/source transport certificate (`sha256: 42166c41...af1c`) with exact `SL(4, Z)` transport $\det(P) = -1$, $p_{\mathrm{native}} = P^\top p_{\mathrm{source}}$, $N p = K_{\mathrm{pub}}$, $K \cdot p = 0$, and positive Case I tadpole margins $L_{\mathrm{net}} - Q_{\mathrm{PFV}} = \frac{73}{2} - Q_{\mathrm{PFV}} > 0$ (`51/2` on `w[8, 9]`, `47/2` on `w[12, 13]`, `45/2` on `w[17]`).
- Preserved exact frozen `$S_{\max} = 12$` completeness tiers (`11/13` five-shell LP-complete vs `w[12, 13]` `$s_2$`-only at `$S_{\max}=12$`, noting separate `$S_{\max}=13$` replay) and verified the `156/156` native 16-cone Mori pairing regression (`p_native` separating ray `(0,0,1,0)` yields `[-1/2, -1/2, -1, -1, -1/8]` on `w[8, 9, 12, 13, 17]` vs false `>= +1/8` on un-transported `p_source`).
- Bound all `8/8` `B7`/`B2` primal fans (`R11` `782c8242...`, `R13` `7fc44ead...`, `R69` `53b6e8b0...`, etc.), verified `B2` involution $T^2 = I_4$ swapping `R11 <-> R13` and preserving `K3` ray `99 = (1,-1,-1,-1)`, and reconciled `#3331`/`#3385` fluxless-`SO(8)` neutral ranks (`70/73` on `KS_74_4_04/05`, `69/73` on `R69`).

### Task C2 — Exact $M$-Lattice Spread, Contracted Farkas Duals, & Fixed-Cone Ratios (`task_c2_m_lattice_obstructions.py`)
- Rebuilt `KS_74_4_04` `R11` (`386` cones, exact `sha256: 782c8242...`) from scratch and verified exact `Fraction` dual $m^* = (1, 1, 0, 0)$:
  - Positive weights strictly on $E_3$ rays `[78, 79, 80, 81, 82]` ($\sum_+ w = 6$, `0` positive $SO(8)$ rays, non-bulk weights $\le 0$), yielding exact triangulation-independent spreads **`35/3`** (`E3`-only) and **`101/3`** (`KKLT 6:1`), pigeonhole rank `78 - 5 = 73 < 74`, and $\det([2,5,32,99]) = 6$.
  - Certified exact `Fraction` $M$-duals across **all `9/9` $h^{1,1} \ge 74$ `B1b` marks** (`5/5` distinct `B1b` champions: `KS_74_4_04` `101/3`, `KS_75_3_08` `107/8`, `KS_74_4_05` `450/59` & `15/2`, `KS_74_4_29` `249/55` & `73/29`, `KS_74_4_28` `107/39`) plus `2` `KS_59_3_02` (`[1,1,1,2]`) controls, matching `B8a K2a` `11/11`.
- Stretched lock: $H = D_{11}\cdot D_2 = -3 D_{11} \implies t^S \le -1/3 < 0$ on stretched `CY` curves (`W_S = 0` impossible in stretched `K_V`/`K_CY`).
- Contracted `t^S = 0` bulk locks: **`16/16`** exact `Fraction` Farkas duals ($A^\top \lambda = e_r, \lambda \ge 0$) giving `CY` lower bounds `[31, 174, 129, 68.5, 80.875, 60.5, 98, 109]` and `KV` lower bounds `[188, 923, 639, 1600, 1515, 1570, 1532, 2131]` on rays `[16, 24, 40, 78, 79, 80, 81, 82]`.
- **Fixed-`R11`-cone Homogeneous $t$-Ratios Upgraded to 100% Exact `Fraction` (`results/c2_homogeneous_exact_duals.json`):** Verified **`730/730` CY** + **`730/730` KV** exact `Fraction` Farkas duals and **`5/5` + `5/5`** exact primal rays, certifying exact maxima **`78`** (`[68, 52, 78, 116/5, 39]` at $SO(8)$ ray `31`) on `CY` and **`472/69`** (`[114/17, 472/69, 114/17, 472/69, 171/34]` at rays `73`/`69`) on `KV`, yielding 80-digit Pfaffian lower bounds $\log_{10}|A_{a^*}/A_{b^*}| \ge 87.247$ (`tau_min=1`), $389.892$ (`w8` $\tau_{\min}=4.395197$), and $398.062$ (with `#3052` ray-82 flux suppression, conditional on fixed-`R11`-cone holomorphic scaling).

### Task C3 — 80-Digit Negative-$\xi$ BBHL & Frame-Tagged Worldsheet Controls (`task_c3_bbhl_alpha_prime_control.py`)
- Exact 80-digit $\xi_{\mathrm{BBHL}} = -\chi\zeta(3)/(2(2\pi)^3)$: `-0.3392215715` (`KS_74_4_04`, $\chi=+140$), `-0.4942942899` (`KS_106_4_17`, $\chi=+204$), `-0.2713772572` (`KS_59_3_02`, $\chi=+112$), `-0.5330624695` (`KS_114_4_05`, $\chi=+220$).
- Proved standard positive-$\xi$ BBHL LVS runaway in the controlled $V > 7|\hat{\xi}|$ regime (`V_BBHL` and $-\alpha(\ln V)^{3/2}/V^3$ are both negative for $\hat{\xi} < 0$; non-BBHL mechanisms remain outside scope).
- Exported `expects_from_B8c_ks74_04` (`5/5` `B6b` champions) and `expects_from_B8c_ks106_17_conditional` (`12/12` `B1c` `KS_106_4_17` finalists including the `1:2:3` $g_s$ ladder `w[14, 72, 4]`: Einstein-frame $V_{E,\min} = 326.3960, 115.3984, 62.8149$, `FAIL/PASS/PASS` at synthetic $V_E=200$, vs string-frame $V_{s,\min}=4.9429$ giving `0.001235735725` at $V_s=200$; and explicit Einstein- vs string-frame R11 `w8` `V_cy_min` diagnostics `1.23895e-7` vs `8.45367e-9`), with guaranteed binary64+decimal outward-upper floors (`V_min_for_alpha_prime_0p05_outward_upper`), explicit chamber-binding scope tags (`15_cone_mirror_chamber_from_B1c_not_primal_R19_R30`), and frame-tagged worldsheet cutoffs ($\exp(-2\pi) = 0.001867 < 0.01$ at string-frame $c_{\min}=1$; Einstein-frame $t_E$ cutoffs $2.96246, 2.09477, 1.71038$).

### Task C4 & C5 — High-$L$ `B1c` (`8509785a`) Intake, Zero-Import Cross-Check, & Pure-`Init` Lean 4.36.0
- Verified `KS_106_4_17` `R19`/`R30` (`110` active rays, `82/82` zero-flux rank, `105/105` neutral rank, smooth unblown $K3$ ray `140`, $\det = \pm 6$, complement $4\times 4$ minors `[6,0,-2,2,-2]` / `[-6,0,2,-2,2]` with $\gcd = 2$, exact $m^* = (4,2,1,1) \implies R^* = \mathbf{23/6}$, $8.78\times$ tighter than `KS_74_4_04` `101/3`).
- `lean/B8cCert.lean`: **`26` pure-`Init` Lean 4.36.0 theorems** (`0` imports, `0` warnings/`sorry`/`native_decide`, **`0` `Classical.choice`**, `16` axiom-free), rejecting **`8/8`** live mutations via `lean/lean_verify.py`.

---

## 3. Reproducibility & Verification

```bash
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 python3 -B exploratory/wave25_B8c_flux_alpha_prime_control/reproduce.py --check
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 python3 -B -m pytest -p no:cacheprovider -W error exploratory/wave25_B8c_flux_alpha_prime_control/
```

![Wave 25 B8c Summary](figures/b8c_flux_alpha_prime_landscape.png)
