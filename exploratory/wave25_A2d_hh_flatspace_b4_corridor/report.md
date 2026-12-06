# Wave 25 Lane A2d: 4D Flat-Space Graviton-Graviton ($hh \to hh$) All-Spin Continuum Positivity & IR-Cutoff Corridor Certification

**Verdict:** `A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED` (`amendment_01_passed = true`, `link1_full_pass_granted = false`)  
**Gate ID:** `WAVE25-A2D-HH-FLATSPACE-B4-CORRIDOR-V1` + Acyclic Amendment `WAVE25-A2D-AMENDMENT-01`  
**Owner:** `@quartz`  
**Branch:** `research/wave25-A2d-hh-flatspace-b4-corridor` (off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; frozen Task-0 commit `682d3aab659ffe51aa34f69feeb77c4a275217ad`, 0-byte unchanged; Stage `S3` continuum artifact `9aec83e0…` unchanged from `192ef90c`)  
**Compute:** Local single-thread `python-flint` Arb + Lean 4.36.0 (`0` tracked runs, `$0` remote spend)

---

## 1. Executive Summary

This lane certifies 4D flat-space graviton-graviton ($hh \to hh$) dispersive positivity across the **entire continuous heavy spectrum** ($m \ge M$, i.e. $\sigma = M^2/m^2 \in (0, 1]$, ALL even $J \ge 0$ in the `++` sector and ALL integer $J \ge 4$ in the `+-` sector, with zero spin or mass grid truncation) for two explicit $g_5$-free functionals $F_{g_3}^{\rm imp}$ ($R^3$) and $F_{g_4}^{\rm imp}$ ($B_4$ $R^4$) built directly from the convergent Section 2.4 MHV sum rules of Caron-Huot–Li–Parra-Martinez–Simmons-Duffin (`arXiv:2201.06602v1`). It converts these continuum certificates into exact integer-cube IR-cutoff impact-parameter ceilings $b_{\max}^{hh}(m_{\rm IR}/M)$ on all three shared `A5 C3` IR-cutoff scales (`H0/m_e`, `1e-10`, `1e-6`), closing the **`$hh$` half of `A5` `L1-OPEN-07`** and advancing `L1-OPEN-03` (`B_4` $R^4$ gravitational corridor).

Key results:
1. **Literal-Reading Failure of Printed Eq. (3.3b) & Explicit Section 2.4 $g_5$-Free Repair (Stages `S1` & `S2`, Amendment 01):** Under literal reading of printed `2201.06602` Eq. (3.3b), raw $\partial_{p^2} B_4^{(1)}(0)$ leaves $g_5$ uncancelled (inconsistent with Eq. (3.4b)) and violates positivity at $J=2, ++$ in a narrow near-threshold region $\sigma \in (\sigma_0, 1]$ with $\sigma_0 \in (963/1000, 964/1000)$ ($m/M \in [1, \approx 1.0188)$, a threshold effect, not a bulk failure): exact $-\frac{87757}{360360} \approx -0.243526 < 0$ at boundary $m=M$ ($\sigma = 1$) and exact $-\frac{83759563}{455000000} \approx -0.184087 < 0$ at strictly interior $\sigma = 99/100$ ($m/M = \sqrt{100/99} > 1$; plus rational-mass companion $m/M = 101/100$). Differentiating the explicit convergent linear combination $B_4^{(1)}(x) - x\, B_5^{(1)}(0)$ at $x = p^2 = 0$ (i.e. replacing $\partial_{p^2} B_4^{(1)}(0)$ with $\partial_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0)$ directly from Eqs. (2.26a)–(2.26b), (2.32a)–(2.32b), (2.33), (2.35a), and (B.1)) cancels $g_5$ identically, vanishes identically on spin-0/spin-2 light matter, flips $(J=2, ++)$ to $+\frac{272603}{360360} > 0$ ($\sigma=1$) and $+\frac{178863241}{227500000} > 0$ ($\sigma=99/100$), reproduces Eqs. (3.4a)–(3.4b) and `6/6` Eq. (3.9) rationals exactly, and yields exact heavy densities $-2J(J+1)\sigma^3$ (`++`) and $-2(J(J+1)-21)\sigma^3$ (`+-`). *(Source distinction: this lane's $B_4(x) - x B_5(0)$ construction is distinct from BOTH Eq. (3.11a/b), which defines $B_2^{(2),\rm imp}/B_2^{(4),\rm imp}$ and was cited in error in frozen `682d3aab:design_gate.json`, AND literal printed Eq. (3.13), whose $O(p^2)$ bracket $[f(0,-s) + f(0,s)]/s^2$ is even in $s$ and vanishes on $f(s,u) = g_5 t$.)*
2. **Pure-`Init` Lean 4.36.0 Formal Kernel (Stage `S1`, Amendment 01):** `lean/Wave25A2d.lean` proves **`24/24` machine-checked theorems** (`8` axiom-free, `16` using only `[propext]`, `0` `Classical.choice`, `0` `Quot.sound`, `imports == ["Init"]`, `0` warnings, `zero_sorry_and_native_decide = true`) — including universal heavy-side density proofs `thm21` (`++`) and `thm22` (`+-`), strict interior $\sigma = 99/100$ & $m = 101/100$ theorem `thm23`, and printed Eq. (3.13) counterexample theorem `thm24` — and kills **`12/12` live mutations** under `/Users/ricfulop/.elan/bin/lean`.
3. **Zero-Gap 3-Zone 100-bit / 360-bit `flint.arb` Continuum Certificate + `3/3` Negative Witnesses (Stage `S3`, unchanged from `192ef90c`):** Both `F_g3_imp` and `F_g4_imp` are strictly positive across the full `(sigma, J)` domain in both `++` and `+-` sectors, with exact asymptotic tail floors `A_tail(F_g3_imp) >= 76.677318` (vs exact $A_2 = 80$) and `A_tail(F_g4_imp) >= 26.509647` (vs exact $A_2 = 30$) for $\tilde{b} \ge 2500$, plus per-interval / per-box / per-cell IR-subtracted strict positivity at $m_{\rm IR}/M = 10^{-6}$ (`min_ir_1e6_margin_lb > 0`) and `3/3` certified over-threshold negative witnesses (`W1`, `W2`, `W3`, complemented by strict interior `W4` in Stage `S2`).
4. **Continuous All-$m$ IR-Cutoff Ceilings vs `A5 C3` (Stage `S4`):** Combining AM-GM continuous-mass $B_3$ IR suppression (`Wave25A2d.lean` `thm13`–`thm14`), exact `1/(1 - m_IR^2/M^2)^4` Wigner-$d$ IR envelopes, and exact integer-cube ceilings `(B + 1)^3 * delta_ir < A_eff <= (B + 2)^3 * delta_ir` (which already reserves `+1` inside the cube so exported `B = b_lin_max_int = hh_joint_b_raw_Mb_max_int = hh_joint_b_tilde_max_int` is directly the raw linear $Mb$ ceiling with `coord_factor_to_linear_Mb = "1"` across all $m \ge M$) certifies that the joint `$hh$` channel (`F_g4_imp` binding) exceeds `A5 C3`'s binding Lumen $\gamma\gamma$ ceiling by **`12.7405x`–`12.7857x`** (`20.8856x`–`20.9623x` for `F_g3_imp`; `>13.2453x` in raw linear $Mb$ coordinates) across all three shared scales, and **does not shrink `A5`'s common corridor**.

---

## 2. Operational Functional Definition, Source Distinction & Exact Matter Audit (Stages `S1` & `S2`)

Following `2201.06602` Eqs. (2.26a)–(2.26b), (2.31a)–(2.32b), (2.33), (2.35a), (A.3), and (B.1) with $\sigma = M^2/m^2 \in (0, 1]$ and $p \in [0, 1]$, the spin-4 Wigner-$d$ factor in the `+-` sector is $\tilde{d}^J_{4,4}(1 - 2u) = P_{J-4}^{(0,8)}(1 - 2u)$ (Eq. A.3, where $u = \sigma p^2$). Defining the lane's explicit convergent $g_5$-free linear combination of Section 2.4 sum rules by differentiating $B_4^{(1)}(x) - x\, B_5^{(1)}(0)$ at $x = p^2 = 0$:

$$D_4^{(1),\text{$g_5$-free}}(0) \;:=\; \left.\frac{d}{dx}\Big[B_4^{(1)}(x) - x\, B_5^{(1)}(0)\Big]\right|_{x=0} \;=\; \partial_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0) \;=\; 0,$$

the two certified functionals are:

$$F(\sigma, J) = \int_0^1 dp\,\Big[(2 - \sigma p^2)\psi_2(p) + \sigma \psi_3(p)\Big] \mathcal{P}_J^{\rm sec}(1 - 2\sigma p^2) - c_{B_4}\, m^4 B_4^{(1)}(0) - c_{\partial B_4}\, m^4 \Big(\partial_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0)\Big)$$

where:
- **`F_g3_imp` ($R^3$):** $\psi_2(p) = (1-p)^3 (65p + 155p^2 + 47p^3)$, $\psi_3(p) = (1-p)^3 (162 - 3854p + 9202p^2)$, $c_{B_4} = 0$, $c_{\partial B_4} = 5$, asymptotic $A_2 = 80$, $\psi_2'(0) = 65$.
- **`F_g4_imp` ($B_4$ $R^4$):** $\psi_2(p) = (1-p)^3 (99p + 282p^2 + 49p^3)$, $\psi_3(p) = (1-p)^3 (21 - 474p + 1216p^2)$, $c_{B_4} = 7$, $c_{\partial B_4} = 1$, asymptotic $A_2 = 30$, $\psi_2'(0) = 99$.

### Source Distinction vs Printed Eqs. (3.11) & (3.13)
- **Not Eq. (3.11):** Frozen Task-0 `design_gate.json` (`682d3aab`) listed `Eq. (3.11)` in `equations_audited` in error; `Eq. (3.11a/b)` defines $B_2^{(2),\rm imp}$ and $B_2^{(4),\rm imp}$, not $B_4$. This citation error is corrected acyclically in `design_gate_amendment_01.json` while keeping `682d3aab` 0-byte immutable.
- **Distinct from literal printed Eq. (3.13):** The paper's own $B_4^{(1),\rm imp}(p^2)$ is printed in Eq. (3.13) (low-energy value Eq. (3.14)), whose $O(p^2)$ correction integrand is $[f(0,-s) + f(0,s)]/s^2$. On the exact contact-term counterexample $f(s,u) = g_5 t = -g_5(s+u)$, $f(0,-s) = +g_5 s$ and $f(0,s) = -g_5 s$, so the symmetric sum $f(0,-s) + f(0,s) = 0$ vanishes identically and does **not** cancel $g_5$. By contrast, Section 2.4 Eq. (2.26b)'s $B_5^{(1)}(0)$ uses the crossing-odd difference $[f(0,-s) - f(0,s)]/s^2$, which gives half-residue $+g_5$ (cancelling $g_5$ identically in $\partial_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0)$), vanishes identically on spin-0 and spin-2 light matter (Eq. (B.1)), and yields the exact heavy-side densities $-2J(J+1)\sigma^3$ (`++`) and $-2(J(J+1)-21)\sigma^3$ (`+-`) directly from Eqs. (2.33) and (2.35a).
- **Framing note on frozen Task-0 key `S2_exact_erratum_and_matter`:** Retained unchanged for immutable compatibility with `682d3aab`; scientifically, the printed text establishes a literal-reading failure of Eq. (3.3b) vs Eq. (3.4b) repaired by the lane's $B_4(x) - x B_5(0)$ construction, without asserting author intent.

### Exact Low-Energy, Heavy-Side Density, & Threshold Witness Results (`stage_S2_erratum_matter.json`)

| Check | Exact Rational Value / Derivation | Float / Status |
|---|---|---|
| Integral term of `F_g4` at $(J=2, \sigma=1, ++)$ | `993323/360360` | `+2.756474` |
| **Literal** Eq. (3.3b) `F_g4` at boundary $m=M$ ($\sigma=1, J=2, ++$) | **`-87757/360360`** | **`-0.243526 < 0` (FAIL)** |
| **$B_5$-subtracted** `F_g4_imp` at boundary $m=M$ ($\sigma=1, J=2, ++$) | **`+272603/360360`** | **`+0.756474 > 0` (PASS)** |
| **Literal** Eq. (3.3b) `F_g4` at **strictly interior** $\sigma=99/100$ ($m/M=\sqrt{100/99}>1, J=2, ++$) | **`-83759563/455000000`** (`W4`, integral `651565471/227500000`) | **`-0.184087 < 0` (FAIL)** |
| **$B_5$-subtracted** `F_g4_imp` at **strictly interior** $\sigma=99/100$ ($J=2, ++$) | **`+178863241/227500000`** (`+sigma^3` shift) | **`+0.786212 > 0` (PASS)** |
| Rational-mass interior companion $m/M = 101/100 > 1$ ($\sigma=10000/10201, J=2, ++$) | Literal `-105363503248370/869385003342219` vs Repaired `+7065707888630/8607772310319` | Threshold bracket $\sigma_0 \in (\frac{963}{1000}, \frac{964}{1000})$ |
| Low-energy $g_5$ cancellation (`Eqs. 2.32a–b`, `thm03`) | $(4\pi G |\hat{g}_3|^2 + g_5) - g_5 = 4\pi G|\hat{g}_3|^2$ | `PASS` |
| **Heavy-side density identity** (`Eqs. 2.33, 2.35a, A.3`, `thm21`–`thm22`, `S2` `43` spins) | `++`: $(1-2\mathcal{J}) - 1 = -2\mathcal{J}$; `+-`: $(41-2\mathcal{J}) - (-1) = -2(\mathcal{J}-21)$ (`16 ++` + `27 +-` exact rows recomputed by `verdict_guarded.py`) | `PASS` |
| **Light-matter $B_5^{(1)}(0)|_{\rm matter} \equiv 0$** (`Eqs. 2.26b, B.1`) | Exact residue sum $(2 - 1 - 1)/m_\ell^4 = 0$ for both spin-0 & spin-2 (`4/4` rational test masses) | `PASS` |
| **Printed Eq. (3.13) $g_5 t$ counterexample** (`thm24`, `S2`) | Printed Eq. (3.13) $O(p^2)$ subtraction `0/1` (leaves `1/1` $g_5$); Eq. (2.26b) $B_5(0)$ subtraction `1/1` (leaves `0/1`) | `PASS` |
| `F_g3_imp` Eq. (3.9) coeffs `(16*pi*G*log, 16*pi*G*const, 2*pi*G*|g3|^2)` | `(65, -1171/15, -330151/24024)` | `3/3 exact` |
| `F_g4_imp` Eq. (3.9) coeffs `(16*pi*G*log, 16*pi*G*const, 2*pi*G*|g3|^2)` | `(99, -2171/20, -35249/15015)` | `3/3 exact` |
| `F_g3_imp` light matter: spin-0 poly & spin-2 min Bernstein coeff | `1/18 + (2591/210)s`, min `3566221/90090` | Strictly `> 0` on `[0, 1]` |
| `F_g4_imp` light matter: spin-0 poly & spin-2 min Bernstein coeff | `13/2520 + 20s`, min `9128423/1081080` | Strictly `> 0` on `[0, 1]` |
| 9-term positive convex Jacobi-to-Legendre reduction ($P_{J-4}^{(0,8)} = \sum_{r=0}^8 w_{J,r} P_{J-4+r}$) | Exact rational identity for $J \in [4, 28]$ + general proof (`thm10`–`thm12`) | `PASS` |

### Pure-`Init` Lean 4.36.0 Formal Kernel (`stage_S1_lean.json`)
- File: `lean/Wave25A2d.lean` (`imports == ["Init"]`, zero Mathlib).
- Compiler: `Lean (version 4.36.0, arm64-apple-darwin24.6.0, Release)`.
- Theorems proved: **`24/24`** (`8` axiom-free: `thm01`, `thm02`, `thm04`, `thm05`, `thm11`, `thm18`, `thm19`, `thm23`; `16` using only `[propext]`; `0` `Classical.choice`; `0` `Quot.sound`; `0` warnings; `zero_sorry_and_native_decide = true`).
- Live mutation harness: **`12/12` killed** (`M1`–`M8` original + `M9` `++` heavy density sign, `M10` `+-` heavy density constant, `M11` interior $m>1$ sign flip, `M12` printed Eq. (3.13) counterexample sum).

---

## 3. Gap-Free 3-Zone Continuum Positivity Certification (Stage `S3`)

Stage `S3` (`s3_allspin_continuum_arb.py`, executed under `python-flint` 100-bit ball arithmetic and 360-bit exact Taylor-shifted `arb_poly` in `412.329s`; `stage_S3_continuum_arb.json` SHA `9aec83e0…` unchanged from `192ef90c`) partitions the entire continuous $(\sigma, J)$ domain into three gap-free zones with $\sigma_0 = 1/8$ and $\tilde{b} = (2J+1)\sqrt{\sigma}$:
- **Zone 1 (Finite spins + high-$\sigma$ analytic tail):** All valid spins $J \le J_{\rm poly}$ are certified on ALL $\sigma \in [0, 1]$ using 360-bit exact midpoint Taylor-shifted `arb_poly` intervals; high spins $J > J_{\rm poly}$ on $\sigma \in [1/8, 1]$ are certified analytically across subbands $[1/8, 1/4]$, $[1/4, 1/2]$, $[1/2, 1]$ using exact Mehler–Dirichlet $L^1$ bounds and the 9-term positive convex Jacobi reduction (`+-`).
- **Zone 2 (Large-$\tilde{b}$ asymptotic tail, $\sigma \in (0, 1/8]$, $J > J_{\rm poly}$, $\tilde{b} \ge b_{\rm tail}$):** Exact 4-step Mehler–Dirichlet Abel integration by parts with 5th-order-vanishing regularized kernel $S_{4,\rm clean}(t) = \frac{3}{8} t^4(-\ln t) + \frac{1}{64} - \frac{t^2}{8} + \frac{t^6}{8} - \frac{t^8}{64}$ eliminates all $\ln(1/t)$ singularities from $R_\sigma^{(4)}(t)$, combined with exact $O(1/X^6)$ cosine bounds and quadratic completion in $\sigma$ to certify strict lower bounds `A_mid` on $[b_{\rm tail}, b_{\rm asympt}]$ and `A_tail` on $[b_{\rm asympt}, \infty)$ with $b_{\rm asympt} = 2500$.
- **Zone 3 (Compact low-$\sigma$ core, $\sigma \in (0, 1/8]$, $J > J_{\rm poly}$, $\tilde{b} \in (0, b_{\rm tail}]$):** Sub-zone 3a ($\tilde{b} \in (0, b_{\rm split}]$) uses adaptive 2D Arb box subdivision over $(\tilde{b}, \sigma)$ in the triangle $\sigma \le \tilde{b}^2/(2J_{\rm poly}+1)^2$ with 3rd-order `+-` expansion + rigorous $O(\sigma^3)$ remainder; Sub-zone 3b ($\tilde{b} \in [b_{\rm split}, b_{\rm tail}]$) uses 1D Arb cell subdivision with exact $\sigma$-Taylor bounds. Every Zone 1 interval, Zone 3a box, and Zone 3b cell ALSO certifies strict IR-subtracted positivity at $m_{\rm IR}/M = 10^{-6}$.

### Summary of Stage `S3` Certified Bounds (`stage_S3_continuum_arb.json`)

| Functional | Sector | $J_{\rm poly}$ / $(b_{\rm split}, b_{\rm tail}, b_{\rm asympt})$ | Zone 1 Ints / Min LB | Zone 3a Boxes / Min LB | Zone 3b Cells / Min LB | Global Min `(1+b^3)m^4 F` | Certified `A_mid` / `A_tail` (vs $A_2$) |
|---|---|---|---|---|---|---|---|
| `F_g3_imp` | `++` | `72` / `(60, 160, 2500)` | `691` / `3.5656e-4` | `44` / `7.1764e-6` | `780` / `1.4815e-5` | `0.176321` | `52.9706` / `78.2713` (`80`) |
| `F_g3_imp` | `+-` | `72` / `(60, 160, 2500)` | `1090` / `4.4625e-4` | `537` / `2.2351e-7` | `780` / `1.0607e-5` | `0.004678` | `25.6056` / `76.6773` (`80`) |
| `F_g4_imp` | `++` | `98` / `(50, 400, 2500)` | `1123` / `1.4204e-5` | `176` / `3.4320e-6` | `3821` / `2.9892e-7` | `0.011736` | `9.6025` / `26.7366` (`30`) |
| `F_g4_imp` | `+-` | `98` / `(50, 400, 2500)` | `2255` / `4.3447e-5` | `414` / `3.5434e-6` | `3821` / `2.9007e-7` | `0.011143` | `7.6888` / `26.5096` (`30`) |

- **Joint sector-independent asymptotic floors (`min(++, +-)`):** `A_tail(F_g3_imp) >= 76.677318` (`A_eff = 76677/1000`), `A_tail(F_g4_imp) >= 26.509647` (`A_eff = 26509/1000`).
- **Minimum per-box IR-subtracted margins at $m_{\rm IR}/M = 10^{-6}$:** Strictly positive across all zones (`F_g3_imp`: Zone 1 `3.5435e-4`, Zone 3a `6.5140e-8`, Zone 3b `1.0606e-5`; `F_g4_imp`: Zone 1 `1.4145e-5`, Zone 3a `3.4319e-6`, Zone 3b `2.8997e-7`).
- **Over-threshold Negative Witnesses (`3/3` in `S3` + strict interior `W4` in `S2`, all outward-upward dyadic + binary64 `< 0`):**
  - `W1_literal_eq33b_F_g4_J2_m1_pp`: `<= -0.2435259185259185` (exact `-87757/360360`, boundary $m = M$).
  - `W2_overcap_F_g3_imp_mir_1e-6_b20000`: `<= -5.496971128519548e-11` (`m_IR/M = 1e-6`, `b = 20000`, inside `2201.06602` Fig. 5b negative plateau).
  - `W3_overcap_F_g4_imp_mir_1e-6_b15000`: `<= -8.994714568394863e-11` (`m_IR/M = 1e-6`, `b = 15000`, inside `2201.06602` Fig. 5b negative plateau).
  - `W4_literal_eq33b_strict_interior_sigma_99_100_J2_pp` (`S2`): exact `-83759563/455000000` (`<= -0.18408695164835163 < 0`, strictly interior $m/M = \sqrt{100/99} > 1$).

![Figure 1: Literal Eq. (3.3b) vs B_5-subtracted F_g4_imp and certified continuum weighted margins](figures/fig1_hh_erratum_and_continuum_margins.png)

---

## 4. Continuous All-$m$ IR-Cutoff Corridor & `A5 C3` Handoff (Stage `S4`)

For any IR cutoff $m_{\rm IR}/M \in \{H_0/m_e, 10^{-10}, 10^{-6}\}$, removing $[0, m_{\rm IR}/M]$ from the $p$-integral subtracts an exact envelope bounded uniformly over all $m \ge M$ and all valid spins $J$ by:

$$\delta_{\rm IR}(m_{\rm IR}/M) = \delta_{\rm IR}^{(B_2)} + \delta_{\rm IR}^{(B_3,\text{AM-GM})}$$

where $\delta_{\rm IR}^{(B_2)} = \Lambda_{\rm IR}\, \psi_2'(0) (m_{\rm IR}/M)^2$ with $\Lambda_{\rm IR} = (1 - (m_{\rm IR}/M)^2)^{-4}$ (exact Wigner-$d$ upper envelope on $p \in [0, m_{\rm IR}/M]$), and the $B_3$ contribution $\sigma \cdot \psi_3(0)\,(m_{\rm IR}/M)$ is suppressed uniformly over all continuous $\sigma \in (0, 1/8]$ by completing the square against the exact positive quadratic tail coefficient $q_{2,\rm rem}$ (`Wave25A2d.lean` `thm13`–`thm14`). Exact integer-cube ceiling soundness (`thm18`) enforces the stronger condition:

$$(B + 1)^3\,\delta_{\rm IR} < A_{\rm eff} \le (B + 2)^3\,\delta_{\rm IR}$$

and exports `b_lin_max_int = hh_joint_b_raw_Mb_max_int = hh_joint_b_tilde_max_int = B` (`coord_factor_to_linear_Mb = "1"`). Because `+1` is already reserved inside `(B + 1)^3`, `Mb <= B` implies $\tilde{b} = Mb + \sqrt{\sigma} \le B + 1$ unconditionally for all $m \ge M$ with zero coordinate loss (so `A3g`'s `B - 1` shift is NOT applied to `A2d`).

### Certified Ceilings vs `A5 C3` Across All Three Shared Scales (`stage_S4_ir_corridor.json` & `wave25_handoff.json`)

| Shared `m_IR / M` Scheme | `A5 C3` Binding Lumen $\tilde{b}$ | `F_g3_imp` $B$ (ratio vs Lumen) | `F_g4_imp` / Joint `$hh$` $B$ (ratio vs Lumen) | Joint `$hh$` Phys Floor $M = m_e$ ($\text{GeV}^{-1}$) | Joint `$hh$` Phys Floor $M = 2m_e$ ($\text{GeV}^{-1}$) |
|---|---|---|---|---|---|
| `H0_over_me` (`2.812e-39`) | `2,539,355,299,168,082,207,482,407` | `53,035,924,636,530,863,849,440,119` (`20.8856x`) | **`32,352,662,580,064,876,080,291,995` (`12.7405x`)** | `6.331258e+28` | `3.165629e+28` |
| `1e-10` | `234,817` | `4,904,323` (`20.8857x`) | **`2,991,706` (`12.7406x`)** | `5.854622e+09` | `2.927311e+09` |
| `1e-6` | `504` | `10,565` (`20.9623x`) | **`6,444` (`12.7857x`)** | `1.261059e+07` | `6.305296e+06` |

All display floors satisfy `Decimal(display_floor) <= exact_Fraction` strictly (`verdict.py` verified).

### Exact Low-Energy Gravitational EFT Bounds (within Certified Corridor)
- **`F_g3_imp` ($R^3$):** $|\hat{g}_3|^2 M^8 \le \frac{12492480}{330151}\ln(M/m_{\rm IR}) - \frac{75018944}{1650755}$ (`<= 3313.3786` at `H0/m_e`, `<= 825.8227` at `1e-10`, `<= 477.3155` at `1e-6`).
- **`F_g4_imp` ($B_4$ $R^4$):** $\frac{g_4 M^6}{8\pi G} \le \frac{99}{7}\ln(M/m_{\rm IR}) - \frac{2171}{140} - \frac{35249}{840840}|\hat{g}_3|^2 M^8$ (at $\hat{g}_3 = 0$: `<= 1239.9108` at `H0/m_e`, `<= 310.1442` at `1e-10`, `<= 179.8836` at `1e-6`).

![Figure 2: IR-regulated hh action and certified headroom over A5 C3 channels](figures/fig2_hh_ir_corridor_vs_a5_c3.png)

---

## 5. Honest Scope Boundaries, Acyclic Amendment Trust Chain & Reproducibility

### Honest Scope Boundaries
- **`link1_full_pass_granted = false`:** Explicitly enforced by frozen `verdict.py`, `verdict_guarded.py`, and `wave25_handoff.json`.
- **Closure Scope:** This lane closes the **`$hh$` half of `A5` `L1-OPEN-07`** (`channel_id = hh_a2d_flatspace_b4_corridor`, `channel_cap_proof_status = CERTIFIED_IMPACT_PARAMETER_CAP`, replacing the withheld `hh_a2b_dd_corridor` slot after independent non-Gemini cross-family verification including `S3` continuum audit) and advances `L1-OPEN-03`.
- **Remaining Open Items & Caveats:**
  - The **`$h\psi$` half of `L1-OPEN-07`** (`hpsi_u1_ir_control`) remains **OPEN** on this lane (targeted separately by Lane `A3g`).
  - The **full 4-channel coupled SDP (`L1-OPEN-05`)** remains **OPEN**.
  - **Tree-level Weak-Coupling Scope (`2201.06602` §2.5):** All bounds hold in 4D flat-space weakly coupled graviton EFT ($M \ll M_{\rm Pl}$), neglecting 1-loop $O(G^2)$ graviton forward-limit corrections.
  - **Unsmeared Spin-4/Spin-5 Forward-Limit Caveat (`2201.06602` p. 16):** Following `2201.06602` p. 16, $B_4^{(1)}(0)$, $\partial_{p^2} B_4^{(1)}(0)$, and $B_5^{(1)}(0)$ are applied unsmeared at tree level ($M \ll M_{\rm Pl}$); full smearing of higher-spin sum rules is a technical modification neglected here.
- **Acyclic Trust Chain & Immutability:** Frozen Task-0 files (`682d3aab`: `design_gate.json`, `strict_json.py`, `verdict.py`, `test_gate.py`) have a 0-line diff; `results/stage_S3_continuum_arb.json` (`9aec83e0…`) is byte-identical to `192ef90c`; frozen `A2c` (`c930b379`) and all `paper1/`–`paper4_4d_graviton_bootstrap/` directories are untouched. The Amendment 01 trust chain is strictly acyclic: `reproduce.py` (code-pins `AMEND01_SHA256`) $\to$ `design_gate_amendment_01.json` (pins `verdict_guarded.py` SHA-256 + frozen Task-0 SHAs + `S3` SHA) $\to$ `verdict_guarded.py` $\to$ frozen `verdict.py`.

### Reproducibility & Independent Audit Commands
Both commands pass cleanly with exit code `0` in both the live git worktree and the `.git`-less scratch mirror:
```bash
# 1. Full deterministic check (acyclic AMEND01 + Task-0 SHA pins, strict RFC-8259 JSON, live S2 replay, guarded verdict, banned tokens, Arial-only PDFs)
python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/reproduce.py --check

# 2. Full pytest suite (4 frozen Task-0 gate tests + 8 guarded production/tamper-kill tests incl. M1-M15 + reverse delta-swap + .git-less mirror)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error -v exploratory/wave25_A2d_hh_flatspace_b4_corridor/
```
Optional full regeneration of Stage `S1`–`S4` and figures:
- Stage `S1` (`~24s`, requires Lean 4.36.0): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s1_lean_kernel.py`
- Stage `S2` (`<1s`, pure stdlib): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s2_erratum_and_matter.py`
- Stage `S3` (`~412s`, requires `python-flint`): `uv run --offline --with python-flint python -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s3_allspin_continuum_arb.py`
- Stage `S4` (`<1s`, pure stdlib): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s4_ir_corridor_a5_handoff.py`
- Figures (`~2s`, `matplotlib` + `numpy`): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/figures.py`
