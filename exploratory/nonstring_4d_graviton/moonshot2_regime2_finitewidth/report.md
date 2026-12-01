# Moonshot 2: Basis-Independent Regime-II Non-KLT 5-Point Cauchy Bootstrap & Escape from Zero-Width 10D Ansätze (Finite-Width + Intrinsically 4D Helicity)

**Branch:** `explore/moonshot2-regime2-finitewidth-4d` (branched from `a0f5669`; `paper1/` and `paper2/` untouched)  
**Code directory:** `exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/`  
**Artifacts directory:** `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/`  
**Automated verification:** `python3 exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/verify_moonshot2.py` — **10/10 checks PASS**

---

## Executive Summary & Verdict Classification

Moonshot 2 closes two open structural gaps left by Sprint 1 and Sprint 2 Front 1: (1) replacing Front 1's 144-element Hurwitz basis (which failed on the `VS - EH` positive control at `rel_err = 0.884`) with a positive-control-validated, basis-independent double-residue + multi-line Cauchy 5-point solver, and (2) directly breaking the two core assumptions behind every Attack 3 and Front 1 obstruction — **zero-width meromorphic real-axis poles** and **10D-liftable scalar $s^4 F(s,t,u)$ helicity conservation**.

To prevent overclaiming, every finding below is separated into **Positive-Control-Validated Proofs**, **Live Discoveries**, and **Open Boundaries**.

### 1. Positive-Control-Validated Proofs
1. **Exact $W_{12|345}$ Hodges/BGK Basis & Multi-Line Cauchy Closure (`unitA1`):** Using $W_{12|345} = \langle 12\rangle^8 / \prod_{i<j}\langle ij\rangle$, we verify $M_5^{\mathrm{EH}} = -W_{12|345}\,\mathrm{tr}_5(1234)$ to **`9.18e-41`**, eliminate all four $n=0$ poles (`<= 3.6e-12`), verify the universal rational holomorphic boundary formula $\mathrm{tr}_5^{\mathrm{hol}}$ across all 10 boundaries to **`6.71e-31`**, and converge multi-line Cauchy dispersion of `VS - EH` along $\mathcal{L}_{12}, \mathcal{L}_{34}, \mathcal{L}_{23}$ to **`7.58e-6 .. 2.08e-4`** (with crossing difference `1.15e-4` in $\delta C_{\mathrm{even}}$, `9.26e-4` in $\delta C_{\mathrm{odd}}$). (We also identified and fixed a subtle `lams[0]` vs `tlams[0]` typo in Front 1's `tr5_mp` inside `core_moonshot2.py` without modifying `sprint2_nonklt_5pt/`.)
2. **Exact Double-Residue Polynomial Theorem (`Exp A1`, `< 1e-10` Gate Passed Across All 3 Double-Pole Orbits):** Across all 15 non-overlapping channel pairs (3 orbits under $S_2(1,2)\times S_3(3,4,5)$: `D_mm_pp`, `D_mp_pp`, `D_mp_mp`), every double residue $D_{n,m}^{(ab|cd)}(X_{ab}, X_{cd}, Z)$ of `VS - EH` is an exact finite polynomial of spin degrees $(2n, 2m)$ in $\delta C_{\mathrm{even}}$ and $(2n+1, 2m+1)$ in $\delta C_{\mathrm{odd}}$ (`OOS = 3.18e-16 .. 7.11e-12` across all 7 tested `(n, m)` blocks), whereas `SpinCap` ($J \le 2n - 4$) rejects `VS - EH` at **51%–101%**. Exact 1D subchannel Cauchy reconstruction of $\mathrm{Res}_{s_{12}=1}(\delta C_{\mathrm{even}}, \delta C_{\mathrm{odd}})$ from double residues alone converges to **`1.21e-5` (1-sub Ce), `3.29e-6` (2-sub Ce), `1.13e-4` (2-sub Co)** at $M_{\max}=12$, with zero overlapping poles (`2.62e-19`).
3. **Finite-Width Trajectory Obstructions & Second-Sheet Ghost Persistence (`Prong B1`):**
   - **FW-A Obstruction:** Direct unregulated gravitational trajectories $\sigma_{3/2}(s) = s + c_\Gamma(-s)^{3/2}$ spawn a **physical-sheet tachyon** (e.g., $s = -101.971$ at $c_\Gamma = 0.10$, Cauchy winding `1.000`), while strictly Herglotz $\sigma_{1/2}(s) = s - c_\Gamma(-s)^{1/2}$ has zero UHP poles (`winding = 4.82e-5`) yet breaks Phragmén–Lindelöf ($\alpha_{\mathrm{eff}}(R=64) = 4.46 > 2$) inside $\Gamma(1-\sigma)$ because $\sigma(s)+\sigma(t)+\sigma(u)\neq 0$.
   - **Second-Sheet Ghost Persistence Theorem:** Moving massive resonances strictly onto the second Riemann sheet via crossing-symmetric dispersive smearing (**FW-B**, up to $c_\Gamma = 1.20$) OR via level-dependent gravitational width $\Gamma_n = c_\Gamma G_N M_n^3$ using an exact Herglotz self-energy $\Pi_H(s)$ (**FW-C**, UHP winding **`-9.89e-34`**, zero physical-sheet poles) **fails to heal concave spinning ghosts**. Both `Coon q=0.85` (`min Im a_J(d44) = -4.19e-5` at $c_\Gamma=0.15$, ghost in 20/20 FW-C grid points) and `Curved n^{0.85}` (`min Im a_J(d44) = -7.17e-2`, ghost in 20/20 FW-C grid points) remain unphysical at every width tested. `CHR` likewise preserves its Attack 3 Regge/arc violations ($j(-0.37) = 2.26$ for $\lambda=2$; $j = 2.94$ with Shapiro time advance $\min\operatorname{Re}\delta = -0.654 < 0$ and negative absorption $\min\operatorname{Im}\delta = -2.41\times 10^{-3}$ for $\lambda=0.5$).
   - **Exact Elastic Gravitational Width Wall (FW-C):** At resonance peak $s = M_n^2$, $G_N$ cancels identically in $\operatorname{Im} a_J(M_n^2)$, proving the exact lower bound **`c_Gamma >= 0.2500`** on any elastic 2-graviton Breit-Wigner tower.
4. **Celestial $w_{1+\infty}$ Jacobi Separation & 5-Point $[12]=0$ Pole (`Prong B2`):** Symbolic proof that all $a_3 = 0$ deformations — including $S_{2,4}$, $H_\gamma^{(2)}$, parity-split all-plus $M_4(++++)$, and massive single-minus $g_{S_{2,4}}$ — preserve exact leading $w_{1+\infty}$ (`Jacobi = 0`), while $R^3$ ($a_3 \neq 0$) breaks pure $w_{1+\infty}$ (`O(a_3) = 21/8, O(a_3^2) = 3003/32`). Turning on $M_4(-+++) \neq 0$ opens a genuine 5-point anti-holomorphic $[12]=0$ pole (`100x` scaling ratio `99.999642`, residue constancy `3.58e-6`) that decouples at $O(a_3)$ from the 9 holomorphic MHV boundaries.

### 2. Live Discoveries
1. **Exact Closed-Form Level-2 Minimal Scalar-Graviton Residue $K_2$ (`Exp A2`):** We proved Front 1's $\delta\mathcal{R}_2^{(12)}$ violates $J_{45} \le 2m - 4$ at every $m \ge 2$ with negative leading-Regge coefficient $-(2/15)/((m-2)! m \cdot m!)$, and discovered the strictly superior closed-form minimal gravitational coupling
   $$\delta\mathcal{R}_2^{\mathrm{min}} = \frac{2}{15}\,P_{12|345}\,\frac{-(8 + s_{34}s_{45}s_{35})}{4\,s_{34}s_{45}s_{35}(s_{34}-2)(s_{45}-2)(s_{35}-2)},$$
   verified to 20–40 digits: exact $S_3(3,4,5)$ Bose (`0.00e+00`), exact $s_{34}\to 0$ massless limit (`1.51e-20`), zero $m=1, 3, 4$ poles (`<= 5.27e-21`), pure $J_{12}=0$ and pure $J_{45}=0$ minimal coupling at $m=2$ (`3.74e-20`), $O(R^{-2})$ fixed-$s_{34}$ Regge decay, AND exact `SpinCap (2,2)` double residue in $W_{12|345}$ (**`1.92e-15` in $\delta C_{\mathrm{even}}$, `9.95e-14` in $\delta C_{\mathrm{odd}}$**).
2. **Global Multi-Line Cauchy Survival of Regime-II Candidates at $n \le 2$ + Dispersive Tail (`Exp A3`):** Inside our positive-control-validated overdetermined multi-line Cauchy bootstrap (`FullDegen_AllowN1` recovers `VS - EH` to `in_max = 5.84e-5`, `OOS_bnd = 2.96e-4`, while `SpinCap_NoN1` rejects `VS - EH` at `dual_LB = 0.766`, `NEG_DoublePole_n2` at `dual_LB = 0.422`, and `NEG_Spin2_n2_viol` at `dual_LB = 6.52e-3`), **$S_{2,4}$, $H_1^{(2)}$, $H_2^{(2)}$, $H_3^{(2)}$, and their optimal linear combination ALL PASS** `SpinCap_NoN1` (5.86x overdetermined: 2509 rows vs 428 cols) with calm parameter norms `max|theta| = 0.23` and `bnd = 9.83e-5 .. 2.49e-4`, `res12 = 6.43e-5 .. 1.07e-4`, `crs = 1.45e-4 .. 2.07e-4`, `dp = 6.51e-5 .. 7.72e-5`, `OOS_bnd = 2.56e-4 .. 6.37e-4`. No naive level-2 SpinCap obstruction kills Regime-II crossing.
3. **Three Full-5-Gate Finite-Width 4D Graviton Amplitudes (`Prong B1`, FW-B & FW-C):** Finite-width crossing-symmetric dispersive smearing of `TypeII_VS`, `VS + 1.5 S_{2,4}`, and `VS + 5.0 H_3^{(2)}` passes **all 5 causality/unitarity gates** at $c_\Gamma = 0.15$ (zero ghosts, Regge $j(-0.37) \le 1.58 < 2$, $\Delta_{\mathrm{arc}} = 0$, dispersion closure $\le 1.66\times 10^{-5}$, positive Shapiro delay $\min\operatorname{Re}\delta \ge +0.163$, positive absorption $\min\operatorname{Im}\delta \ge +7.85\times 10^{-4}$). Remarkably, `VS + 5.0 H_3^{(2)}` raises the 4D unitarity coupling ceiling to **`8*pi*G_N M^2 = 4.53`** (vs `3.85` for Type II VS), and in FW-C all three pass `17/20` self-consistent $(8\pi G_N M^2, c_\Gamma)$ points with `0/20` ghosts (failing only below the exact elastic Breit-Wigner bound $c_\Gamma < 0.25$).
4. **Three Genuinely New Non-10D Intrinsically 4D UV Windows (`Prong B2`, 80-digit $2\times 2$ PSD, $n = 1..20$, Inside Attack 1 Islands):**
   - **Pure Parity-Split All-Plus Window ($a_3 = 0, M_4(++++) \neq 0$, exact $w_{1+\infty}$):** Pure all-plus $h = c_h S_{2,4}$ (`|c_h| <= 2.5455`) and $h = c_h H_3^{(2)}$ (`|c_h| <= 10.0000`) pass full $2\times 2$ PSD; `VS + 5.0 H_3^{(2)}` parity-split sits at $(g_0 = 2.444, f_0 = 1.475, a_3 = 0)$ strictly inside Attack 1 `std`, `pg_gap4`, and `no_j0`.
   - **Massive Single-Minus Non-10D Window ($a_3 = 0, M_4(-+++) \neq 0$, exact $w_{1+\infty}$):** While `VS + c_g g_{S24}` is **obstructed** at $n=2, J=4$ (because Type II VS lacks $J=4$ at $n=2$), **`Heterotic + c_g (stu)^2 S_{2,4}` OPENS a wide window `|c_g| <= 3.2578`** (driven by $n=4, J=4$) strictly inside Attack 1 `std`, `pg_gap4`, `no_j0`!
   - **All-Three-Helicity Parity-Tuned $R^3$ Window ($a_3 \neq 0, f_0 \neq 0$):** Pure parity-even Bosonic ($f_0 = 5.404$) lies outside Attack 1 `std` (`f_0 <= 5.0395`), but breaking parity via **`Bosonic (h = 0.5 f_Bos) + 0.5 S_{2,4} + 0.5 g_{S24}` at $a_3 = 0.65$** passes full 80-digit $2\times 2$ PSD with large margin (`min_det_rel = +0.279`) at $(g_0 = 5.406, f_0 = 2.703, a_3 = 0.65)$ strictly inside Attack 1 `std`, `pg_gap4`, and `no_j0`!

### 3. Open Boundaries (Explicitly Quantified)
1. **All-Level ($n \ge 4$) Regime-II 5-Point Existence vs Obstruction:** Our adversarial negative-control audit proved that while a **zero-tail Pure-Level-2 SpinCap** ansatz fails cleanly at Regge-bounded `deg_poly = 0` (`bnd = 1.08e-2, dual_LB = 3.90e-3`) and only closes by inflating unphysical polynomial growth (`deg_poly = 4, max|theta| = 1140`), ANY finite-degree dispersive tail ($n \ge 4$) fails held-out $n = 4, 5$ massless residue generalization even on `VS - EH` (and allows `NEG_SinglePole_n2` to mimic 5-point boundaries inside the Euclidean ball at `max|theta| = 35.8`, 150x larger than `S_{2,4}/H_3`). Therefore, settling **all-level ($n \to \infty$)** 5-point existence vs obstruction for $S_{2,4}$ / $H_\gamma^{(2)}$ remains an **open boundary** requiring an all-level analytic double-residue / Koba–Nielsen parameterization with growing spin degree $2n - 4$ at every $n$ plus 5-point coupled $2\times 2$ partial-wave Gram positivity at $n \ge 3$.
2. **Non-Perturbative 5-Point Finite-Width & Multi-Graviton Cuts:** Prong B1 constructs full-5-gate crossing-symmetric finite-width 4-point amplitudes with exact second-sheet cuts; extending dispersive smearing to 5-point amplitudes and 1-loop massless IR graviton cuts (`log(-s)`) remains open.
3. **Full 5-Point Completion of Intrinsically 4D Helicity-Split Windows:** Prong B2 proves 4-point 80-digit coupled $2\times 2$ PSD + Attack 1 island inclusion + 5-point $[12]=0$ pole decoupling at $O(a_3)$; full 5-point $O(a_3^2)$ crossing of the parity-tuned Bosonic and massive single-minus Heterotic families is an explicit next-sprint target.

---

## Prong A: Basis-Independent Regime-II 5-Point Double-Residue & Multi-Line Cauchy Bootstrap

### A.1 Exact $W_{12|345}$ Multi-Line Cauchy & Double-Residue Positive Controls

Front 1's 144-element Hurwitz basis failed on `VS - EH` (`rel_err = 0.884`). By moving to the exact Hodges/BGK spinor basis $W_{12|345} = \langle 12\rangle^8 / \prod_{i<j}\langle ij\rangle$ and splitting $\delta M_5 = W_{12|345}(-\mathrm{tr}_5\,\delta C_{\mathrm{even}} + \delta C_{\mathrm{odd}})$, all four $n=0$ poles disappear (`<= 3.6e-12`), $\delta C_{\mathrm{even}}$ is once-subtracted, $\delta C_{\mathrm{odd}}$ is twice-subtracted, and all 9 non-(12) massless factorizations become exact algebraic boundaries $\delta C_{\mathrm{even}} - \delta C_{\mathrm{odd}}/\mathrm{tr}_5^{\mathrm{hol}} = stu\,\delta F$.

On every non-overlapping double pole $(s_{ab} = n, s_{cd} = m)$ (3 orbits under $S_2(1,2)\times S_3(3,4,5)$), using the Bose-adapted kinematic coordinates $X_{ab} = s_{ae} - s_{be}$, $X_{cd} = s_{ce} - s_{de}$, and $Z = s_{ac} - s_{ad} - s_{bc} + s_{bd}$, `Exp A1` proves that exact double residues $D_{n,m}^{(ab|cd)}$ of `VS - EH` are exact finite-degree polynomials to machine precision (`< 1e-10` mandatory residue gate passed by 1 to 6 orders of magnitude):

| Double-Pole Orbit | `(n, m)` | `Ce` FullDegen (cols) | `Ce` FullDegen OOS | `Ce` SpinCap OOS | `Co` FullDegen (cols) | `Co` FullDegen OOS |
|---|---:|---:|---:|---:|---:|---:|
| `D_mm_pp` `{(12),(34)}` | `(1, 1)` | 6 | `3.18e-16` | `9.01e-01` | 10 | `2.08e-15` |
| `D_mm_pp` `{(12),(34)}` | `(2, 1)` | 10 | `4.36e-14` | `6.97e-01` | 16 | `6.11e-14` |
| `D_mm_pp` `{(12),(34)}` | `(2, 2)` | 19 | `5.68e-14` | `7.11e-01` | 28 | `5.27e-13` |
| `D_mp_pp` `{(13),(45)}` | `(1, 1)` | 14 | `3.39e-15` | `8.14e-01` | 30 | `5.34e-15` |
| `D_mp_pp` `{(13),(45)}` | `(2, 1)` | 26 | `6.12e-12` | `7.27e-01` | 50 | `4.17e-12` |
| `D_mp_mp` `{(13),(24)}` | `(1, 1)` | 14 | `6.26e-15` | `1.01e+00` | 30 | `4.92e-14` |
| `D_mp_mp` `{(13),(24)}` | `(2, 1)` | 26 | `2.61e-12` | `5.10e-01` | 50 | `7.11e-12` |

Furthermore, 1D subchannel Cauchy dispersion of $\mathrm{Res}_{s_{12}=1}(\delta C_{\mathrm{even}}, \delta C_{\mathrm{odd}})$ along $\mathcal{L}_{45}$ summing purely over non-overlapping double poles $s_{45} = m, s_{35} = m$ ($M_{\max}=12$) converges to `1.21e-5` (1-sub `Ce`), `3.29e-6` (2-sub `Ce`), and `1.13e-4` (2-sub `Co`), with overlapping pole residual `2.62e-19` (`Ce`) and `3.01e-19` (`Co`).

### A.2 Exact Level-2 Minimal Scalar-Graviton Construction $K_2$ vs Front 1

Front 1's $\delta\mathcal{R}_2^{(12)}$ satisfies $J_{12}=0$ but leaks leading-Regge spin $J_{45} = 2m - 2$ (violating `SpinCap` $J_{45} \le 2m - 4$) at every $m \ge 2$ with negative leading coefficient $-(2/15)/((m-2)! m \cdot m!)$. Our exact minimal rational coupling $\delta\mathcal{R}_2^{\mathrm{min}} = \frac{2}{15} P_{12|345} K_2(s_{34}, s_{45}, s_{35})$ eliminates all $m \neq 2$ poles (`m=1: 5.27e-21`, `m=3: 2.59e-22`, `m=4: 1.07e-22`), obeys $S_3(3,4,5)$ Bose (`0.00e+00`), exact $s_{34}\to 0$ massless limit (`1.51e-20`), pure $J_{45}=0$ minimal coupling (`3.74e-20`), $O(R^{-2})$ fixed-$s_{34}$ decay (`3.26e-3 -> 2.02e-4 -> 1.26e-5` at $R = 4, 16, 64$), and has an **exact `SpinCap (2,2)` double residue** in $W_{12|345}$ (`Ce[6] OOS = 1.92e-15`, `Co[10] OOS = 9.95e-14`). Analogously, $K_1(x,y,z) = -(1+xyz)/(xyz(x-1)(y-1)(z-1))$ cancels both the $m=0$ and $m=1$ poles of $M_5^{\mathrm{VS}}$ at level $n=1$ (`1.56e-10`, `3.45e-10`).

![Prong A Positive Controls & Exact Level-2 K_2 Theorem](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/figures/fig1_prongA_positive_control_and_K2.png)

### A.3 Global Multi-Line Cauchy Dispersion Bootstrap & Adversarial Control Audit

Using our vectorized exact partial-fraction residue-tower model (exact $(X_{ab}, X_{cd}, Z)$ double-pole numerators + smooth polynomial + dispersive Regge tail summed to $N_{\max}=28$ across all 5 cyclic lines $\mathcal{L}_{12..51}$), we enforce simultaneously: (i) multi-line plaquette crossing (`430` rows), (ii) all 9 massless boundaries (`189` train + held-out OOS), (iii) level-$n=1,2$ massless residue factorization across all 3 orbits (`1080` rows), and (iv) exact double-pole crossing across all 3 double-pole orbits at $(1,1), (2,1), (2,2)$ (`810` rows; total `2509` rows).

| Regime (cols, overdet.) | Target Family | `max|theta|` | `bnd` rel | `res12` rel | `crs` rel | `dp` rel | `OOS_bnd` | Exact Dual $L_\infty$ LB | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`FullDegen_AllowN1`** (1350, 1.86x) | **`VS_minus_EH`** | `1.22e+01` | **`5.84e-05`** | **`5.67e-05`** | **`5.51e-05`** | **`2.47e-05`** | **`2.96e-04`** | `1.31e-05` | **PASS (< 1e-3 gate!)** |
| `FullDegen_AllowN1` | `NEG_DoublePole_n2` | `1.02e-07` | `1.00e+00` | `5.72e-06` | `5.27e-04` | `3.81e-06` | `1.00e+00` | **`4.22e-01`** | **REJECTED** |
| **`FullDegen_NoN1`** (1132, 2.22x) | `VS_minus_EH` | `1.39e+02` | `1.75e-03` | `1.00e+00` | `9.04e-04` | `5.14e-04` | `3.19e-03` | **`7.81e-01`** | **REJECTED (needs n=1)** |
| **`SpinCap_AllowN1`** (774, 3.24x) | `VS_minus_EH` | `6.72e+02` | `1.42e-03` | `8.61e-02` | `3.15e-03` | `2.25e-03` | `8.63e-03` | **`3.29e-02`** | **REJECTED (SpinCap)** |
| **`SpinCap_NoN1`** (428, **5.86x**) | `VS_minus_EH` | `2.32e+03` | `7.38e-03` | `1.00e+00` | `5.30e-03` | `2.09e-03` | `2.34e-02` | **`7.66e-01`** | **REJECTED** |
| `SpinCap_NoN1` | `NEG_DoublePole_n2` | `2.58e-07` | `1.00e+00` | `5.11e-06` | `5.25e-04` | `7.59e-07` | `1.00e+00` | **`4.22e-01`** | **REJECTED** |
| `SpinCap_NoN1` | `NEG_Spin2_n2_viol` | `2.62e+00` | `3.48e-03` | `1.97e-02` | `3.83e-03` | `3.27e-03` | `6.17e-03` | **`6.52e-03`** | **REJECTED (SpinCap)** |
| `SpinCap_NoN1` | **`S_2_4`** | `2.32e-01` | **`2.49e-04`** | **`1.07e-04`** | **`2.07e-04`** | **`6.51e-05`** | **`6.37e-04`** | `4.89e-05` | **SURVIVES (n<=2+tail)** |
| `SpinCap_NoN1` | **`H_1_m2`** | `2.34e-01` | **`1.98e-04`** | **`8.53e-05`** | **`1.66e-04`** | **`6.69e-05`** | **`5.12e-04`** | `4.10e-05` | **SURVIVES (n<=2+tail)** |
| `SpinCap_NoN1` | **`H_2_m2`** | `2.32e-01` | **`1.46e-04`** | **`6.99e-05`** | **`1.46e-04`** | **`7.36e-05`** | **`3.77e-04`** | `3.63e-05` | **SURVIVES (n<=2+tail)** |
| `SpinCap_NoN1` | **`H_3_m2`** | `2.29e-01` | **`9.83e-05`** | **`6.43e-05`** | **`1.45e-04`** | **`7.72e-05`** | **`2.56e-04`** | `3.50e-05` | **SURVIVES (n<=2+tail)** |
| `SpinCap_NoN1` | **`Combo_Opt`** | — | **`7.11e-04`** | **`3.62e-04`** | **`2.82e-04`** | **`1.26e-04`** | **`8.23e-04`** | `1.53e-04` | **SURVIVES (n<=2+tail)** |
| `SpinCap_NoN1` | `NEG_SinglePole_n2` | `3.58e+01` | `1.22e-04` | `1.02e-04` | `1.41e-04` | `7.04e-05` | `1.62e-04` | `3.58e-05` | **Tail absorber warning** |

**Adversarial Zero-Tail Audit (`PureLevel2`):** Stripping the $n \ge 3$ tail completely for $\sum 1/(2-s)$ shows a sharp Regge-bounded SpinCap obstruction at `deg_poly = 0` (`bnd = 1.08e-2, res = 1.05e-2, crs = 1.17e-2, exact dual LB = 3.90e-3`), which only drops (`3.90e-3 -> 5.55e-4 -> 1.99e-4 -> 1.04e-4 -> 3.13e-5`) by inflating unphysical subchannel polynomial growth (`deg_poly = 4, max|theta| = 1140.6`). This directly explains why a single level-2 residue like $K_2$ cannot cross globally without an infinite massive tower $n \ge 3$, while leaving all-level ($n \ge 4$) Regime-II survival an open boundary.

![Prong A Global Multi-Line Cauchy Bootstrap Verdict](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/figures/fig2_prongA_global_cauchy_bootstrap.png)

---

## Prong B1: Finite-Width & Second-Sheet Unitarized 4D Graviton Amplitudes

We tested three physically distinct finite-width mechanisms against all **5 causality/unitarity gates**: (1) Attack 1/4 4D EFT islands, (2) UHP analyticity & Phragmén–Lindelöf $\alpha < 2$, (3) 4D spinning partial-wave unitarity $0 \le \operatorname{Im} a_J \le 2, |a_J| \le 1$, (4) fixed-$t$ Cauchy dispersion closure, and (5) eikonal Shapiro time delay $\operatorname{Re}\delta(b,s) \ge 0$ & positive absorption $\operatorname{Im}\delta(b,s) \ge 0$.

### B1.1 FW-A: Direct Nonlinear Trajectories (Proven Obstructed)
- **$\sigma_{3/2}(s) = s + c_\Gamma(-s)^{3/2}$:** Produces an exact **physical-sheet tachyon** at $s = -w_0^2$ (`s = -2502.0, -402.0, -101.971, -26.89` for $c_\Gamma = 0.02, 0.05, 0.10, 0.20$; Cauchy winding `1.000` around tachyon, $\operatorname{Im}\sigma_{3/2}(\theta=120^\circ) < 0$; flipping sign creates complex UHP ghosts).
- **$\sigma_{1/2}(s) = s - c_\Gamma(-s)^{1/2}$ (strictly Herglotz):** Zero physical-sheet poles (`UHP winding = 4.82e-5`; poles strictly on 2nd sheet at $s_n = n - 0.01125 - i\,0.15\sqrt{n}$), yet plugging $\sigma_{1/2}$ into $\Gamma(1-\sigma)$ breaks Phragmén–Lindelöf ($\alpha_{\mathrm{eff}}(R) = 2.06, 2.39, 2.86, 3.52, \mathbf{4.46} > 2$ at $R = 4, 8, 16, 32, 64$) because $\sigma(s)+\sigma(t)+\sigma(u) \neq 0$ ruins Stirling cancellation.

### B1.2 FW-B: Exact Crossing-Symmetric Second-Sheet Dispersive Smearing (All 5 Gates)
Gate 0 partial-wave formula parity verified to `6.80e-15` ($J=0$) and `1.52e-14` ($J=2$). Smearing the mass scale via a strictly positive Herglotz spectral density $\rho(\mu)$ with exact threshold $M_{\mathrm{gap}}^2 = 1$ preserves full $S_3(s,t,u)$ crossing, UHP analyticity, and Phragmén–Lindelöf automatically:

| Family (at $c_\Gamma = 0.15$) | $g_0^{\mathrm{FW}}$ | Gate 1 (EFT) | Gate 2 ($j(-0.37), \Delta_{\mathrm{arc}}$) | Gate 3 (Ghosts @ $0.15 / 1.20$; $\max 8\pi G M^2$) | Gate 4 (Disp err) | Gate 5 ($\min\operatorname{Re}\delta, \min\operatorname{Im}\delta$) | 5-Gate Verdict |
|---|---:|:---:|---|---|---:|---|:---:|
| **`TypeII_VS`** | `0.972` | PASS | `1.556 < 2`, `0.00` | **0 ghosts** / **0 ghosts**; `3.85` | `1.64e-05` | `+0.198`, `+7.85e-4` | **PASS (5/5)** |
| **`VS + 1.5 S_{2,4}`** | `0.975` | PASS | `1.556 < 2`, `0.00` | **0 ghosts** / **0 ghosts**; `3.85` | `1.66e-05` | `+0.261`, `+8.20e-4` | **PASS (5/5)** |
| **`VS + 5.0 H_3^{(2)}`** | `0.989` | PASS | `1.581 < 2`, `0.00` | **0 ghosts** / **0 ghosts**; **`4.53`** | `1.58e-05` | `+0.163`, `+9.25e-4` | **PASS (5/5)** |
| `Coon q=0.85` | `1.372` | PASS | — | **GHOST** (`-4.19e-5`) / **GHOST** | — | — | **FAIL (Gate 3)** |
| `Curved n^{0.85}` | `5.04e24` | FAIL | — | **GHOST** (`-7.17e-2`) / **GHOST** | — | — | **FAIL (Gates 1,3)** |
| `CHR lam=2, rho_*` | `0.604` | PASS | **`2.261 > 2`**, **`12.53`** | 0 ghosts; `14.61` | `5.25e-04` | `+0.465`, `+2.16e-5` | **FAIL (Gate 2)** |
| `CHR lam=0.5` | `1.012` | PASS | **`2.937 > 2`**, `inf` | 0 ghosts; `0.16` | `8.22e-04` | **`-0.654`**, **`-2.41e-3`** | **FAIL (Gates 2,5)** |

### B1.3 FW-C: Level-Dependent Gravitational Width $\Gamma_n = c_\Gamma G_N M_n^3$ via Exact Herglotz $\Pi_H(s)$
Using the closed-form once-subtracted Herglotz gravitational self-energy $\Pi_H(s)$ with positive spectral density $\operatorname{Im}\Pi_H(s+i0^+) > 0$ ($\min_{\mathrm{UHP}}\operatorname{Im}\Pi_H = +0.0514$, exact adaptive `mp.quad` Cauchy winding number **`-9.89e-34`**, strictly zero physical-sheet poles):
- **Analytic peak unitarity wall:** At $s = M_n^2$, $G_N$ cancels identically in $\operatorname{Im} a_J(M_n^2) = \frac{M_n^4 c_{n,J}}{2(2J+1) c_\Gamma M_n^2} \le 2$, giving the exact universal lower bound **`c_Gamma >= 0.2500`** (`VS`, `VS+1.5 S_{2,4}`, `VS+5.0 H_3^{(2)}`, `Coon`), and `4331.9` for `Curved n^{0.85}`.
- Over the $4 \times 5$ phase grid $c_\Gamma \in \{0.15, 0.30, 0.60, 1.20\} \times (8\pi G_N M^2) \in \{0.5, 2, 6, 12, 18\}$: `TypeII_VS`, `VS + 1.5 S_{2,4}`, and `VS + 5.0 H_3^{(2)}` all pass **`17/20`** grid points (`0/20` ghosts, failing only the 3 strong-coupling points at $c_\Gamma = 0.15 < 0.25$), while **`Coon q=0.85`** and **`Curved n^{0.85}`** pass **`0/20`** (`20/20` spinning ghosts even under massive $M_n^3$ gravitational broadening!).

![Prong B1 Finite-Width & Second-Sheet 5-Gate Audit](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/figures/fig3_prongB1_finite_width_5gate_audit.png)

---

## Prong B2: Intrinsically 4D Helicity-Split & $w_{1+\infty}$ Celestial-Soft Amplitudes

Breaking the 10D-liftable scalar $s^4 F(s,t,u)$ ansatz allows independent 4D helicity amplitudes $(f = M_4(--++),\, g = M_4(-+++),\, h = M_4(++++))$ constrained by exact $2\times 2$ coupled partial-wave PSD matrices $\begin{pmatrix}\rho_{0^+}(n,J) & g_{04}(n,J) \\ g_{04}(n,J) & \rho_{4^+}(n,J)\end{pmatrix} \succeq 0$ (even $J \ge 4$), $\rho_{0^\pm} \ge 0, \rho_{4^\pm} \ge 0$, Attack 1 coupled $(g_0, f_0, a_3)$ islands, and $w_{1+\infty}$ soft theorems.

### B2.1 Exact 80-Digit Coupled $2\times 2$ PSD Audit ($n = 1..20$)
**Positive Control:** Bosonic string $n=1, J=4$ exact $2\times 2$ Rank-1 saturation verified to **`err = 2.32e-80`** (`ratio = 1.000000000000`).

| 4D Helicity-Split Model | $g_0$ | $a_3$ | $f_0$ | Full $2\times 2$ PSD ($n=1..20$) | $\min \det_{\mathrm{rel}}$ | Attack 1 `std` | Attack 1 `pg_gap4` / `no_j0` |
|---|---:|---:|---:|:---:|---:|:---:|:---:|
| `Bosonic_parity_even_a3_1.0` (ctrl) | `5.404` | `1.00` | `5.404` | PASS | `-7.68e-17` | NO (`f_0 > 5.04`) | YES / YES |
| **`Bosonic_h0.5 + 0.5 S_{2,4} + 0.5 g_{S24}`** | `5.406` | `0.65` | `2.703` | **PASS** | **`+2.79e-01`** | **YES** | **YES / YES** |
| **`Heterotic + 1.5 S_{2,4}` (parity-split)** | `3.411` | `0.00` | `1.707` | **PASS** | `0.00e+00` | **YES** | **YES / YES** |
| **`Heterotic + 0.2 g_{S24}` ($a_3=0, M_{-+++}\neq 0$)** | `3.404` | `0.00` | `1.702` | **PASS** | `-8.75e-134` | **YES** | **YES / YES** |
| **`VS + 5.0 H_3^{(2)}` (parity-split all-plus)** | `2.444` | `0.00` | `1.475` | **PASS** | `0.00e+00` | **YES** | **YES / YES** |
| `VS + nonzero a_3 = 0.01` | `2.404` | `0.01` | `0.000` | **FAIL (`n=1, J=4`)** | `-1.00e+00` | YES | YES / YES |
| `VS + g_{S24}` ($a_3 = 0$) | `2.404` | `0.00` | `0.000` | **FAIL (`n=2, J=4`)** | `-1.00e+00` | YES | YES / YES |

- **Exact Pure All-Plus Windows ($a_3 = 0$):** `|c_h| <= 2.5455` for $S_{2,4}$ and `|c_h| <= 10.0000` for $H_3^{(2)}$ (both strictly inside Attack 1 `std`).
- **Exact Massive Single-Minus Window on Heterotic ($a_3 = 0$):** **`|c_g| <= 3.2578`** for `Heterotic + c_g (stu)^2 S_{2,4}` (limiting mode: $n=4, J=4$), whereas `VS + c_g (stu)^2 S_{2,4}` is obstructed immediately at $n=2, J=4$ because Type II VS lacks a spin-4 state at $n=2$.

### B2.2 Symbolic $w_{1+\infty}$ Algebra & 5-Point $[12] = 0$ Anti-Holomorphic Pole
- Pure $a_3 = 0$ (including all $R^4$, $S_{2,4}$, $H_\gamma^{(2)}$, parity-split all-plus $M_4(++++)$, and massive single-minus $g_{S_{2,4}}$ deformations) satisfies exact `Jacobi = 0`, whereas $R^3$ ($a_3 \neq 0$) yields symbolic witnesses `O(a_3) = 21/8` and `O(a_3^2) = 3003/32`, requiring the accompanying massive higher-spin tower.
- In 5-point $M_5(1^- 2^- 3^+ 4^+ 5^+)$, nonzero $M_4(-+++)$ opens a genuine anti-holomorphic $[12] = 0$ pole scaling strictly as $1/[12]$ (`ratio_R3_over_EH` jumps `1.939e5 -> 1.939e7` across $\epsilon = 10^{-6} \to 10^{-8}$, scaling ratio `99.999642`, residue constancy `3.58e-6`), while vanishing at $\langle 12\rangle = 0$ (`|M_5^{EH}| = 7.45e-44`). Its leading $O(a_3)$ contribution decouples cleanly from the 9 holomorphic MHV boundaries and enters $M_4(--++)$ only at $O(a_3^2)$ via the coupled $2\times 2$ PSD channel.

![Prong B2 Intrinsically 4D Helicity-Split & w_{1+infty} Windows](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/figures/fig4_prongB2_4d_helicity_winfty.png)

---

## Reproducibility & Artifact Manifest

### Code (`exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/`)
- `core_moonshot2.py` — Exact $W_{12|345}$ Hodges/BGK engine, corrected `tr5_mp`, universal rational `tr5_hol_exact`, multi-line Cauchy positive control (`Unit A1`), and `decisions.tsv` logger.
- `prongA_global_cauchy_bootstrap.py` — `Exp A1` (double-residue `< 1e-10` control & 1D subchannel Cauchy), `Exp A2` (exact $K_2$ theorem vs Front 1), and `Exp A3` (4-regime overdetermined multi-line Cauchy bootstrap + negative controls + PureLevel2 zero-tail audit).
- `prongB1_finite_width_audit.py` — 5-gate finite-width & second-sheet audit across FW-A, FW-B (7 families), and FW-C (Herglotz $\Pi_H(s)$ gravitational width $\Gamma_n = c_\Gamma G_N M_n^3$).
- `prongB2_4d_helicity_winfty.py` — 80-digit coupled 3-helicity $(f,g,h)$ $2\times 2$ PSD audit, symbolic $w_{1+\infty}$ Jacobi verification, and 5-point $[12]=0$ pole check.
- `make_moonshot2_figures.py` — 300-dpi Arial-only PNG/PDF/SVG generator.
- `verify_moonshot2.py` — Automated 10-gate verification suite (JSONs, controls, Arial-only `pdffonts`, `decisions.tsv`, repo hygiene).

### Artifacts (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/`)
- `unitA1_W_basis_positive_control.json`
- `prongA_cauchy_bootstrap_results.json`
- `prongB1_finite_width_results.json`
- `prongB2_4d_helicity_winfty_results.json`
- `decisions.tsv`
- `report.md`
- `figures/fig1_prongA_positive_control_and_K2.{png,pdf,svg}`
- `figures/fig2_prongA_global_cauchy_bootstrap.{png,pdf,svg}`
- `figures/fig3_prongB1_finite_width_5gate_audit.{png,pdf,svg}`
- `figures/fig4_prongB2_4d_helicity_winfty.{png,pdf,svg}`
