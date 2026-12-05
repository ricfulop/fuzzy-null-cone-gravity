# Track D9(b): Rigid Fractional-D6 Type IIA Iwasawa $\mathbb{Z}_2\times\mathbb{Z}_2$ Discrete-Torsion Feasibility Screen

**Frozen Verdict (`verdict.py`):** **`OBSTRUCTED_DISCRETE_TORSION_MASSLESS_IWASAWA`** (`R0–R5`: **6/6 `PASS`**; `$0` remote spend; `33.844 s` end-to-end build time $\approx 0.0094$ local core-hours).

We test the discrete-torsion ($\eta = -1$) rigid fractional-D6 follow-up proposed in Track `24N` (`e2eeb872`) and audited under `X24N` M3 (`wave24-audit-x24n-2026-12-04`) across all twists $k \in \{1,\dots,8\}$ and all unit-area and half-area tilted Iwasawa $\mathbb{Z}_2\times\mathbb{Z}_2$ lattices. Rather than failing only for a particular brane ansatz, **every calibrated, massless ($F_0 = 0, H_3 = 0$), discrete-torsion ($\prod_K \eta_K = -1$) Iwasawa orientifold with positive flux $k f_1 > 0$ violates universal $SU(3)$ Special-Lagrangian calibration bounds (Theorems A and B) before any twisted-sector tadpole or open-modulus projection is even imposed.**

---

## 1. Gate Summary & Frozen Provenance

| Gate | Requirement Summary | Result | Key Verified Evidence |
|---|---|---|---|
| **R0** | Controls & 10D Rigidity | **PASS** | `dJ = 2 mt ReO` forces `tau_1 = tau_2 = tau_3 = 1` (`L4=L2, L5=L3, L6=L1`); `k*f1 > 0`; `X24N` M3 `-24 -> +40`; Förste–Honecker `1010.6070` Table 11 (`k = 0 AAB b3 = 1/2`) passes at $\rho = (16,4,8)$ with ratio **`-1/17 >= -1/8`** |
| **R1** | Universal SLag Theorems A & B | **PASS** | Exact SymPy proof over arbitrary $U \in SU(3)$ (6/6 pairwise sums $\ge 0$, `(1+2q)^3 - 27 q^2 = (1-q)^2(1+8q)`); witness `U = exp(2πi/3) I_3` hits `-1/8`; `5,000` Haar $SU(3)$ trials (`min pair = +2.88e-4`); `50`-start BFGS (`min = -0.124999999999999`); `9,216` primitive factorizable closed Iwasawa subalgebras (`0` violations, min ratio **`-36/289`**) |
| **R2** | Tilted Lattice Closure & $O6$ Densities | **PASS** | `68` valid `(family, k, b1, b2, b3)` configurations across `k=1..8`; `100%` agreement between `GENERIC` and `GENERIC_2`; exact `k mod 4` selection law on unit-area vs uniform smeared density (`[8,8,8,8]` or `[6,6,6,6]`) on half-area |
| **R3** | Exhaustive Discrete-Torsion Screen | **PASS** | **`544`** `(config, eta)` combinations scanned across all `8` odd-exotic sign patterns ($\prod \eta_K = -1$); **`0` feasible**; exact Farkas duals (`y = e_I + e_J` or `(9,1,1,1)`) certified for all `544`; tightest continuous ceiling `k*f1 <= 1` on `BBB` vs quantized `k*f1 >= 4` (`4x` gap; even `f1 = 1/2` gives `-1/6 < -1/8`) |
| **R4** | `X24N` Scope & Escape-Hatch Audit | **PASS** | All `15` `24N` `P1` cover open directions carry nontrivial $(\theta, \theta')$ characters (`X24N` M2); fixed 2-tori counts: `48` on `k=2 AAA` (`16+16+16`) vs `44` on `k=4 BBB` (`16+12+16`, four half-integer `m0` obstructions) |
| **R5** | Pure-`Init` Lean 4.36.0 & Figure | **PASS** | **36 theorems** in zero-import Pure-`Init` Lean 4.36.0 (`0` warnings, `0` `sorryAx`, `0` `Classical.choice`, `0` `native_decide`); **`8/8`** live mutations rejected; `300`-dpi Arial 2-panel figure |

---

## 2. Why Flat $T^6$ Survives While Every Massless $k \ge 1$ Iwasawa Model Is Obstructed

### 2.1 10D $SU(3)$-Structure Complex-Structure Locking (Gate `R0`)
Allowing arbitrary diagonal metric lengths $(L_1, L_2, L_3, L_4, L_5, L_6)$ on the Iwasawa coframe (`[E2,E3] = [E4,E5] = k E1`, `[E3,E4] = [E2,E5] = k E6`),
$$J = -L_1 L_6 e^{16} - L_2 L_4 e^{24} + L_3 L_5 e^{35}, \qquad \Omega = i (L_1 e^1 - i L_6 e^6)\wedge (L_2 e^2 - i L_4 e^4)\wedge (L_3 e^3 + i L_5 e^5),$$
the massless Type IIA SUSY condition $dJ = 2\tilde m \operatorname{Re}\Omega$ ($\mathcal{W}_3 = \mathcal{W}_4 = \mathcal{W}_5 = 0$) requires all four component ratios of $dJ/\operatorname{Re}\Omega$ to match:
$$\frac{k L_1}{L_4 L_5} = \frac{k L_1}{L_2 L_3} = \frac{k L_6}{L_3 L_4} = \frac{k L_6}{L_2 L_5} \quad \Longrightarrow \quad L_4 = L_2,\; L_5 = L_3,\; L_6 = L_1 \quad (\tau_1 = \tau_2 = \tau_3 = 1).$$
Thus all four 3-forms in $\operatorname{Im}\Omega = L_T L_2 L_3 (e^{123} + e^{145} + e^{256} + e^{346})$ carry **equal calibration weight**, and the $F_2$ Bianchi identity $g_s dF_2 = -10\tilde m^2 \operatorname{Re}\Omega$ fixes
$$k f_1 = \frac{5 k^2 L_T^3}{2 g_s L_2 L_3} > 0.$$
By contrast, on flat $T^6$ ($k = 0$), $dJ = 0$ leaves $\rho = (\tau_2\tau_3, \tau_1\tau_3, \tau_1\tau_2)$ as free flat moduli. In the Förste–Honecker `1010.6070` Table 11 (`k = 0`, `AAB` with $b_3 = 1/2$, $\eta = (-1, 1, 1, 1)$) positive control, turning on anisotropic $\rho = (16, 4, 8)$ yields calibrated charges with weighted sum $\tilde Q = (-16, 128, 32, 128)$ and exotic ratio $-16/272 = -1/17 > -1/8$, evading the equal-weight obstruction. No massless $k \ge 1$ Iwasawa vacuum possesses this freedom.

### 2.2 Universal Special-Lagrangian Calibration Theorems A & B (`R1`)
For **any** calibrated Special-Lagrangian 3-plane in $T_x M \cong \mathbb{C}^3$ (requiring **neither factorizability nor subalgebra closure**, nor constant flat tangent planes), the unitary frame $U = A + i B \in SU(3)$ satisfies exact cofactor identities verified symbolically in SymPy:
- **Theorem A (Pairwise Non-Negativity):** Each pairwise sum of the four $O6$-aligned charges $q_K = \int_{\Pi} \alpha_K$ equals the squared Euclidean norm of a real or imaginary row of $U$:
  $$q_0 + q_1 = \|A_{0,\cdot}\|^2 \ge 0,\quad q_2 + q_3 = \|B_{0,\cdot}\|^2 \ge 0,\quad q_0 + q_2 = \|A_{1,\cdot}\|^2 \ge 0,$$
  $$q_1 + q_3 = \|B_{1,\cdot}\|^2 \ge 0,\quad q_0 + q_3 = \|A_{2,\cdot}\|^2 \ge 0,\quad q_1 + q_2 = \|B_{2,\cdot}\|^2 \ge 0.$$
- **Theorem B (Universal $-1/8$ Bound):** Summing the three pairs containing $q_0$ yields $r_0 + r_1 + r_2 = 1 + 2 q_0$ (with $r_j = \|A_{j,\cdot}\|^2 \ge 0$). By Hadamard ($q_0^2 = (\det A)^2 \le r_0 r_1 r_2$) and 3-variable AM–GM ($r_0 r_1 r_2 \le \left(\frac{1+2q_0}{3}\right)^3$), together with $q_0 \le 1$, we obtain the exact factorization
  $$(1 + 2 q_0)^3 - 27 q_0^2 = (1 - q_0)^2 (1 + 8 q_0) \ge 0 \implies q_K \ge -\frac{1}{8} \sum_{M=0}^3 q_M \quad (\forall K \in \{0,1,2,3\}).$$
  This bound is sharp at $U = e^{2\pi i/3} I_3$, giving $q = (-1/8, 3/8, 3/8, 3/8)$, and lifts by cone linearity to any ensemble of D6-branes via the exact integer Farkas inequality $9 Q_{K_*} + \sum_{J \ne K_*} Q_J \ge 0$. For factorizable closed Iwasawa subalgebras ($9,216$ primitive wraps with $|n_i|, |m_i| \le 6$), the sharpest attained ratio is $-36/289 \approx -0.12457 > -1/8$.

---

## 3. Complete Lattice Classification & Exhaustive Discrete-Torsion No-Go (`R2`–`R3`)

Across $k \in \{1,\dots,8\}$ and all $8$ tilt choices $(b_1, b_2, b_3) \in \{0, 1/2\}^3$ in both the unit-area $\{(1,0),(b_i,1)\}$ and half-area $\{(1,0),(b_i,1/2)\}$ normalizations, **68** valid $\Gamma$-closed, $(\sigma, \theta, \theta')$-invariant lattices exist, giving **$544$** odd-exotic ($\prod_K \eta_K = -1$) configurations. Every configuration fails $y \cdot Q_{\text{target}} < 0$ against a universal calibration Farkas dual $y$ at minimum quantized flux $k f_1$:

| Family & Twist | Tilt Class | $n_{O6}^{\text{FD}}$ | Smeared Density | Best $\eta$ | Continuous $k f_1$ Ceiling | Min Quantized $k f_1$ | Farkas Dual $y$ | $y \cdot Q_{\text{min}}$ |
|---|---|---|---|---|---|---|---|---|
| Unit-area, $k$ odd | `AAA` | `[6, 6, 6, 6]` | `[6, 6, 6, 6]` | `(-1,1,1,1)` | `0` (`Thm A`) | `1` ($k=1$) | `(1,1,0,0)` | `-1` |
| Unit-area, $k \equiv 2 \pmod 4$ | `AAA` | `[8, 8, 8, 8]` | `[8, 8, 8, 8]` | `(-1,1,1,1)` | `0` (`Thm A`) | `2` ($k=2$) | `(1,1,0,0)` | `-2` |
| Unit-area, $k \equiv 2 \pmod 4$ | `AAB/ABA/BAA` | `[4, 8, 8, 4]` perm | `[4, 8, 8, 4]` perm | `(-1,1,1,1)` | `0` (`Thm A`) | `2` ($k=2$) | `(1,0,0,1)` | `-2` |
| Unit-area, $k \equiv 0 \pmod 4$ | `ABB/BAB/BBA` | `[2, 8, 4, 4]` perm | `[2, 8, 4, 4]` perm | `(-1,1,1,1)` | `-2/3` (`Thm B`) | `4` ($k=4$) | `(9,1,1,1)` | `-28` |
| **Unit-area, $k \equiv 0 \pmod 4$** | **`BBB` (tightest)** | **`[1, 4, 4, 4]`** | **`[1, 4, 4, 4]`** | **`(-1,1,1,1)`** | **`1` (`Thm B`)** | **`4` ($k=4$)** | **`(9,1,1,1)`** | **`-18`** |
| All lattices | 3-exotic (`prod = -1`) | any | any | 3 × `(-1)` | `<= -12` (`Thm A`) | `1..8` | `e_I + e_J` | `<= -13` |
| Half-area, $k$ even or tilted | `AAA`..`BBB` | `[1..8]` | **`[8, 8, 8, 8]`** | `(-1,1,1,1)` | `0` (`Thm A`) | `2..8` | `(1,1,0,0)` | `-2..-8` |

Notice two sharper structural cross-checks:
1. On unit-area `BBB` at $k = 4$, even a hypothetical half-integer quantum $f_1 = 1/2$ ($k f_1 = 2$) would force $Q_{\text{target}} = (-3, 7, 7, 7)$, giving ratio $-3/18 = -1/6 < -1/8$ (`nogo_triple_tilt_bbb_half_integer`).
2. Even before Theorem B, `ABB/BAB/BBA` at hypothetical $k f_1 = 4$ is independently killed by factorizable rigidity (`fac_rigidity_zero`: $Q_0 + Q_2 = Q_0 + Q_3 = 0 \implies Q_0 = 0 \ne -6$).

---

## 4. Visual Summary, Lean Formalization, and Surviving Escape Hatches

![Track D9(b) Universal SU(3) Calibration Cone and Discrete-Torsion No-Go](figures/fig_iwasawa_dt_nogo.png)

### Pure-`Init` Lean 4.36.0 Verification (`lean/IwasawaDiscreteTorsionNoGo.lean`)
- **36 proved theorems**, zero imports (`Init` only), **`0` warnings**, **`0` `sorryAx`**, **`0` `Classical.choice`**, **`0` `native_decide`**:
  - Part 1 (`fac_q*_eq`, `fac_q*_nonneg`, `fac_sum_q_nonneg`, `fac_re_omega_zero`, `fac_rigidity_zero`): exact sum-of-squares pairwise bounds, exact $\operatorname{Re}\Omega=0$ identity, and `ABB` rigidity theorem.
  - Part 2 (`am_gm_three_int`, `cubic_eighth_factorization`, `universal_slag_eighth_bound`, `farkas_*_cone_closure`): complete pure-`Int` formalization of the AM–GM and $(S+2q)^3 - 27 S q^2 = (S-q)^2(S+8q)$ core of Theorem B and cone closure.
  - Part 3 (`nogo_*`, `bbb_continuous_ceiling_exact`, `control_*`): machine-checked no-go proofs across three-exotic, `AAA`/half-area, `AAB/ABA/BAA`, `ABB/BAB/BBA`, and `BBB` (continuous ceiling `kf1 <= 1` vs quantized `kf1 >= 4` and half-integer `f1=1/2`), plus the `k=0 BBB`, Table 11 (`-1/17`), and `X24N` M3 (`-24 -> +40`) controls.
- **`8/8` live Lean mutations rejected** (`flip_three_exotic_ineq`, `weaken_bbb_kf1_ceiling`, `relax_bbb_quant_threshold`, `tamper_cubic_coeff`, `tamper_fac_q0_q2_sign`, `tamper_single_tilt_o6`, `tamper_x24n_m3_value`, `tamper_abb_thm_b`).

### Honest Open Limits & Surviving Escape Hatches (`R4`)
Because every discrete-torsion ($\eta = -1$) rigid fractional-D6 construction on massless calibrated Iwasawa is obstructed, any physical continuation of the Iwasawa route must take one of three explicitly outside-scope directions:
1. **Torsionless $\eta = +1$ branch:** Retain Track `24N` (`k=2 AAA`) and explicitly compute Chan–Paton orientifold projections on the `15` nontrivial-character geometric open moduli and the `48` fixed tori (`X24N` M1–M2).
2. **Massive Type IIA ($F_0 \ne 0$) or anisotropic $H_3 \ne 0$:** Modify $dJ$ / Bianchi sources ($k f_1$ sign or unlocked $\tau_i$).
3. **SUSY-breaking ($\overline{\text{D6}}$ / non-SLag) branes:** Abandon calibrated Special-Lagrangian tadpole positivity.

---

## 5. Frozen & Artifact SHA-256 Digests
- `D00` freeze commit: `4b760bc2a288626609c966090d2a35e1b2116e42` (off `origin/main` `37e2de51df4232ac5de1b33b1e43e86c6a74e3d4`)
- `design_gate.json` (`D00` frozen): `86185e718dbda90463279816319b8f1a9ba3799ea089edbd385121b3a23b4090`
- `verdict.py` (`D00` frozen): `ad887b1f0c08f750a5408ed8c2974fe24575a25af885be78e0e5cedec3d3f322`
- `results/d9b_results.json`: `4c55e0548bd0616d4b56ef4e26d91627957cd8ee068819b6d95a87dba037e2cf`
- `lean/IwasawaDiscreteTorsionNoGo.lean`: `5e1f97dee113c8252c2972b279f9e0e7b1bb01832d6173458579fcc74f5a1109`
- `figures/fig_iwasawa_dt_nogo.png`: `8f1e4fbd4ed27ab5620ad6be2b26b3645f51c47f606a37589ad7049710ee68cf`
- `figures/fig_iwasawa_dt_nogo.pdf`: `9b3d081c9c676df7708db8e518a8855236fe0cbd8239b12b44fccc65387321f3`

## 6. Gate ii Recommendation
- **`D9` Recommendation:** Close **`D9(b)`** cleanly as a certified negative (`OBSTRUCTED_DISCRETE_TORSION_MASSLESS_IWASAWA`). Keep `24N` (`eta = +1`) on **`HOLD`** as a non-primary parallel route unless dedicated Chan–Paton / massive-IIA work is later warranted. Primary Link 3 effort should concentrate on Type IIB Kreuzer–Skarke **`KS_106_4_17` (`B1c`/`B8d`)**.
