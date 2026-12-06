# Wave 26 Track W26-1: Coupled Multi-Channel $(hh, h\gamma, \gamma\gamma, h\psi)$ Dispersive Positivity SDP (`L1-OPEN-05`), $h\gamma$ `G2–G3` Closure (`L1-OPEN-01`), and Link-3 UV-Matching Gate

**Track Verdict:** `W26_1_COUPLED_MULTICHANNEL_CERTIFIED`  
**Stage Grades:** `W1 = CERTIFIED`, `W2 = CERTIFIED`, `W3 = CERTIFIED`, `W4 = CERTIFIED`, `W5 = CERTIFIED`  
**Closures:** `l1_open_01_closed = true`, `l1_open_05_closed = true` (within flat-space weakly coupled tree-level Regge $< s^2$ scope)  
**Honest Scope Policy:** `link1_full_pass_claimed = false`, `link1_full_pass_granted = false`  
**Compute:** Local single-threaded CPU only (`$0` remote cloud spend, `0` tracked cloud runs)  
**Branch:** `research/wave26-1-coupled-multichannel-eft-sdp-2026-12-06` (branched directly from `origin/main` commit `37e2de51df4232ac5de1b33b1e43e86c6a74e3d4`; quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors)

---

## 1. Executive Summary

Wave 26 Track `W26-1` executes three Link-1 deliverables on top of Wave 25's pinned single-channel artifacts (`A5`, `A1c`, `A2d`, `A3g`, and `A3b` at `21ccfbd5`), verified end-to-end with outward-rounded ball arithmetic (`python-flint` Arb), exact rationals (`fractions.Fraction`), a pure-`Init` Lean 4.36.0 kernel certificate with zero `Classical.choice`, and a fail-closed deterministic Link-3 UV-matching evaluator:

1. **`L1-OPEN-01` Closed (`W1`, `w1_hgamma_g2_g3_sm.py`):** Resolved `A3b` (`21ccfbd5`)'s undecided `c1 = 84` cutoff band `4.4144e-4 < eps < 4.4145e-4` to a certified rational bracket of width $10^{-19}$ ($10^{11}\times$ narrower), certified all-spin continuum $h\gamma$ positivity (`A_eff = 12863/50 = 257.26`), verified flat-space impact-parameter ceilings dominating Wave 25 `A5`'s binding Lumen R2 cap by $>36.1\times$ at all three IR scales, and integrated exact 1-loop Standard Model charged-matter $(e, \mu, \tau, q, \pi^\pm/K^\pm, W^\pm)$ helicity discontinuities (`I_1`, `I_3`) in `Erratum E1` mostly-plus `(-,+,+,+)` conventions.
2. **`L1-OPEN-05` Closed (`W2`, `w2_coupled_multichannel_sdp.py`):** Formulated and certified all-spin continuum coupled multi-channel block-PSD dispersive witnesses simultaneously linking $(\gamma\gamma, h\gamma, hh, h\psi)$ heavy spectral density matrices $\rho_J(m^2) \succeq 0$ up to $5 \times 5$ matrix blocks across every spin $J \ge 0$ and continuous $x = M^2/m^2 \in (0, 1]$. By injecting a universal all-spin positive $h\gamma$ functional $\phi_{\rm univ}(p) = (1-p)^6(23p + 30p^2 + 395p^3)$ to eliminate the positive $\beta^2$ contamination in the $\gamma\gamma$ sum rule, the coupled SDP achieves strictly tighter bounds than both Wave 25 `A5`'s Cartesian intersection (`28.40%–33.95%` tighter on RN-WGC; `24.94%` tighter on pure $g_2$), Wave 25 `A1c`'s $\gamma\gamma$-only $2 \times 2$ matrix (`3.33%–10.82%` tighter on RN-WGC; `18.97%` tighter on pure $g_2$), and Henriquez-Baez–Miró–Rattazzi–Vichi (HMRV, `arXiv:2203.08164v2` Eq. (1.12))'s single-channel optimal $g_2$ bound (`13.33%` tighter: $c_1 = 21.023695$ vs $24.2571$).
3. **Turnkey Link-3 UV-Matching Gate (`W3`, `uv_eft_gate.py`):** Implemented and unit-tested (`16/16` cases) a pure-stdlib fail-closed evaluator taking UV Wilson coefficients and cutoff scales $(M_s, M_{\rm KK}, g_2, f_2, g_3, \beta, c_{R^2}, c_{h\psi})$ (plus optional $c_{R^2F^2}, c_{hh}, c_{4\psi}$), grading admissibility against both single-channel and coupled multi-channel bounds, strictly separating Cartesian single-channel survivors excluded by coupled witnesses, rejecting malformed/Planckian inputs fail-closed, and reporting explicit scope disclosures.

---

## 2. Frozen Task-0 Gate & Pinned Provenance

Before any main calculation ran, `design_gate.json`, `verdict.py`, and `test_gate.py` were committed at `0ca79154fda28b8706021c386b576ce8e82e6bbc`. Both frozen gate files remain byte-identical at completion:

| File | Frozen SHA-256 |
|---|---|
| `design_gate.json` | `f9d2abd37f7fdc8db7d68f02c53663aa20db2f577626b25c1e795ffdcbf0c839` |
| `verdict.py` | `7439598f94715c57720119577249fc33315dece094f169eecfed9add029db2e1` |

All seven vendored Wave 25 inputs under `inputs/` (`a5_handoff.json`, `a1c_handoff.json`, `a2d_handoff.json`, `a3g_handoff.json`, `sm_light_spectrum_v1.json`, `u2t3_amendment_v3.json`, `w_sector_v1.json`) and all three pinned `A3b` (`21ccfbd5`) git blobs are SHA-256 verified on every `reproduce.py --check`.

Conventions match `Erratum E1` / `A5` / HMRV `2203.08164v2`: MTW mostly-plus signature `(-,+,+,+)`, reduced Planck mass $M_P = M_{\rm Pl}/\sqrt{8\pi} = 2.43536 \times 10^{18}\text{ GeV}$ ($\kappa = 2/M_P$), and $\mathcal{L}_{\rm MP} = -\mathcal{L}_E$, yielding 1-loop $\beta_{\rm Dirac} = +\frac{1}{360}\frac{\alpha}{\pi m^2}$, $\beta_{\rm scalar} = -\frac{1}{720}\frac{\alpha}{\pi m^2}$, and $\beta_{W^\pm} = -\frac{1}{240}\frac{\alpha}{\pi m^2}$.

---

## 3. Stage `W1`: `L1-OPEN-01` Closure ($h\gamma$ `G2–G3` & Exact 1-Loop SM Loops)

### 3.1 Exact Resolution of `A3b` (`21ccfbd5`) Undecided Cutoff Band

For the `c1 = 84` $h\gamma$ smearing functional $\phi_{84}(p) = 21 p (1 - p)^4 (4 - 9p)$ (exact moments $\mu_0 = 1$, $\mu_2 = 0$, $c_0 = -1064/5$, leading Hankel coefficient $525$), `A3b` left an undecided transition band $4.4144 \times 10^{-4} < \varepsilon < 4.4145 \times 10^{-4}$ at $J \le 200$. Using 200-digit outward-rounded Arb interval bisection with exact rational Jacobi tables:

| Quantity | Certified Value |
|---|---|
| Certified positive lower bracket $\varepsilon_{\rm cert, lb}$ | `1103611850583901/2500000000000000000` ($\approx 4.414447402335604 \times 10^{-4}$) |
| Certified negative upper bracket $\varepsilon_{\rm refute, ub}$ | `882889480467121/2000000000000000000` ($\approx 4.414447402335605 \times 10^{-4}$) |
| Resolved gap $\varepsilon_{\rm refute, ub} - \varepsilon_{\rm cert, lb}$ | $10^{-19}$ ($10^{11}\times$ narrower than `A3b`) |
| Refutation witness at $\varepsilon_{\rm refute, ub}$ | Channel $\lambda_3^{(I)}$, $J = 200$, $z = 9998431741958843/10^{16}$, $I_3 \le -2.7013 \times 10^{-21} < 0$ |
| Negative control (`c1 = 30`, $J = 5, z = 1$) | Exact $I_3 = -61/572 < 0$ (rejected) |

All four spin-helicity channels ($\lambda_3^{(I)}, \lambda_3^{(K)}, \lambda_{-1}^{(I)}, \lambda_{-1}^{(K)}$) are strictly positive at $\varepsilon_{\rm cert, lb}$ across $J \le 200$ (`32,468` certified Arb boxes) and at $\varepsilon = 0$ across the full all-spin continuum ($J \ge 1, z \in (0, 1]$) via Mehler-Dirichlet complex contours, $C^5$ bump splitting at $z_0 = 3/4$, and exact convex Jacobi-to-Legendre Jensen decomposition, yielding a uniform continuum floor $A_{{\rm eff}, h\gamma} = 12863/50 = 257.26$.

### 3.2 Certified $h\gamma$ Impact-Parameter Corridor vs Wave 25 `A5`

| IR Cutoff Scheme $m_{\rm IR}/M$ | Wave 25 `A5` Lumen R2 Cap $\tilde b_{\max}$ | `W26-1` Certified $h\gamma$ $\tilde b_{\max}$ | Certified Headroom Ratio |
|---|---:|---:|---:|
| $10^{-6}$ | `504` | `18,296` | **`36.30x`** |
| $10^{-10}$ | `234,817` | `8,492,606` | **`36.17x`** |
| $H_0 / m_e$ | `2,539,355,299,168,082,207,482,407` | `91,840,004,104,850,050,388,752,657` | **`36.17x`** |

### 3.3 Exact 1-Loop Standard Model Charged-Matter Discontinuities (`I_1`, `I_3`)

Four-dimensional Feynman-diagram Ward identities (`exact zero` at rational kinematic point $b = 3/5, m = 4/5, \cos\theta = 5/13$) and Holstein low-energy ratios (`exact 1/8`) are verified symbolically for complex scalars, Dirac fermions, and $W^\pm$ bosons. Exact $s$-channel dispersive moments match HMRV `2203.08164v2` Table 3 and `u2t3_amendment_v3.json` identically:

| Species (unit charge) | $M_1(3) = M_3(3)$ | $M_1(4)$ | $M_3(4)$ | $\beta_{\rm 1-loop} / [\alpha/(\pi m^2)]$ |
|---|---:|---:|---:|---:|
| Complex scalar ($S$) | `1/700` | `4/4725` | `2/4725` | `-1/720` |
| Dirac fermion ($D$) | `13/1575` | `19/4725` | `2/675` | `+1/360` |
| Massive $W^\pm$ boson ($W$) | `149/2100` | `38/1575` | `16/525` | `-1/240` |
| Massive $\mathcal{N}=4$ BPS ($1W + 5S + 4D$) | $I_1(s) \equiv I_3(s)$ pointwise | `4/105` | `4/105` | **`0` (exact cancellation)** |

All three SM light-hadron rosters (`hadronic_piK`, `sm_light_spectrum_v1_msbar_uds`, `quark_uds_constituent_proxy`) yield $\beta_{\rm SM} \in [24.7104, 26.6534]\text{ GeV}^{-2}$ (`M^4 \beta^2 \le 4.84 \times 10^{-11}` at $M = m_e$), sitting $>4.8 \times 10^{12}\times$ inside the certified `c1 = 84` $h\gamma$ bound $M^4 \beta^2 \le 21 \ln(M/m_{\rm IR}) - 266/5$.

![Figure 1: L1-OPEN-01 h-gamma closure and 1-loop SM charged-matter loops](figures/fig1_w26_1_hgamma_closure_and_sm_loops.png)

---

## 4. Stage `W2`: `L1-OPEN-05` Coupled Multi-Channel Dispersive Positivity SDP

### 4.1 Multi-Channel Block-PSD Architecture

Across the four coupled bosonic/fermionic sectors $(\gamma\gamma, h\gamma, hh, h\psi)$, heavy spectral matrices $\rho_J(m^2) \succeq 0$ decompose by charge-conjugation parity:
- **$C = +1$ even spins ($J = 0, 2, 4, \dots$):** up to $5 \times 5$ matrix blocks spanning $\big(|\gamma\gamma_+\rangle, |\gamma\gamma_-\rangle, |hh_+\rangle, |hh_-\rangle, |\psi\bar\psi\rangle\big)$ coupled by exact $s$-channel helicity-conserving/flipping Wigner-$d$ kernels and $u$-channel crossing cuts (`M13_s`, `M24_s`, `M34_s`, `M45_s` with $C^6$-smooth off-diagonal envelopes $\psi_5(p) = 5544 p^5(1-p)^6$, $\psi_4(p) = 2310 p^4(1-p)^6$).
- **$C = -1$ all spins ($J \ge 1$):** $2 \times 2$ matrix blocks spanning $\big(|h\gamma_{\lambda=-1}\rangle, |h\gamma_{\lambda=+3}\rangle\big)$ coupled by helicity-flip `H12_flip` and $u$-channel cuts `u13_hg`, `u24_hg`.
- **Fermionic $h\psi$ sector ($J \ge 0$):** diagonal $h\psi$ kernel minus $u$-channel cross-cut `u45_hpsi`.

In any pure $\gamma\gamma$ sum rule, the $t$-channel graviton pole plus $\beta R F^2$ vertex generates a strictly positive $+\gamma_{\beta^2} \beta^2 M^4$ term ($\gamma_{\beta^2} = 4 \mu_{1,g} + 5\mu_{1,f} - \mu_{1,b} > 0$) that relaxes single-channel bounds. Coupling the universal all-spin positive $h\gamma$ functional $\phi_{\rm univ}(p) = (1-p)^6(23p + 30p^2 + 395p^3)$ (which satisfies $\mu_0 = 1$, $c_1 = 23$, $A_0 = 108$, and $\alpha_3 = 3/4$, contributing $-3 w_{h\gamma} \beta^2 M^4$) cancels $\gamma_{\beta^2}$ identically into a strictly non-positive penalty $(\gamma_{\beta^2} - 3 w_{h\gamma})\beta^2 M^4 \le 0$ while keeping total $c_1 = c_{1,\gamma\gamma} + 23 \sum_s w_s$ sharply below single-channel and Cartesian baselines.

Positivity is certified across **five exhaustive continuum zones** covering every spin $J \ge 0$ and continuous $x \in (0, 1]$ with outward-rounded Arb ball arithmetic and exact Schur-complement Sylvester leading principal minors $D_1, \dots, D_d > 0$:
1. `R_low` ($0 \le J \le 200$, $x \in [0, 1]$): exact dyadic $B = (2J+1)\sqrt{x}$ binning with 2nd-order IBP Taylor-jet cancellation for $1/(1-y)$ poles.
2. `T3-compact` ($J \ge 201$, $B \in (0, 20]$): Hankel series + Volterra remainder.
3. `T3-mid` ($J \ge 201$, $B \in [20, b_{\rm tail}]$, $x \le 1/10$): simultaneous-$T$ Cauchy-Schwarz correlation bound + 2-fold Sturm-Liouville universal $O(B^{-4})$ off-diagonal bounds.
4. `T3-tail` ($J \ge 201$, $B \ge b_{\rm tail}$, $x \le 1/10$): Lommel asymptotic expansion + Young-inequality error budgets ($\varepsilon_{\rm tail} \le 0.3185$).
5. `T2` ($J \ge 201$, $x \in [1/10, 1]$, $B \ge 127.4$): $C^6$ Hermite bump splitting + 6-fold Legendre / 3-fold Jacobi Sturm-Liouville IBP.

### 4.2 Certified Coupled SDP Bounds vs Wave 25 `A5`, `A1c`, and HMRV `2203.08164v2`

| Certified Witness | Block Dim | Channels Coupled | Exact $c_1$ | Float $c_1$ | Tighter vs `A5` | Tighter vs `A1c` | Tighter vs HMRV |
|---|---:|---|---:|---:|---:|---:|---:|
| **`coupled_gg_hgamma_beta2_g2` (W1)** | `2x2` | $\gamma\gamma, h\gamma$ | `1369209/20000` | `68.46045` | **`-33.95%`** (vs `103.646`) | **`-10.82%`** (vs `76.764`) | — |
| **`coupled_gg_hh_4x4_cross` (W2)** | `4x4` | $\gamma\gamma, h\gamma, hh$ | `1447409/20000` | `72.37045` | **`-30.18%`** (vs `103.646`) | **`-5.72%`** (vs `76.764`) | — |
| **`coupled_4sector_hh_hgamma_gg_hpsi` (W3)** | `5x5` | $\gamma\gamma, h\gamma, hh, h\psi$ | `1484209/20000` | `74.21045` | **`-28.40%`** (vs `103.646`) | **`-3.33%`** (vs `76.764`) | — |
| `coupled_gg_hgamma_pure_g2` (companion) | `2x2` | $\gamma\gamma, h\gamma$ | `4204739/200000` | `21.02370` | **`-24.94%`** (vs `28.010`) | **`-18.97%`** (vs `25.944`) | **`-13.33%`** (vs `24.257`) |
| `pure_hgamma_phi_univ_beta2` (companion) | `1x1` | $h\gamma$ | `23/3` | `7.66667` | — | — | **`-63.49%`** vs `W1` `phi_84` (`21`) |

Exact cross-channel Wilson-coefficient sensitivities certified by the 4-sector `5x5` witness (`W3`):
$$\hat g_2 - |\hat f_2| - \left(4 + \frac{1}{1000}\right)|\hat\beta| - \frac{10889026859}{64864800000}\hat\beta^2 + \frac{3}{25}\hat c_{hh} + \frac{1}{25}\hat c_{4\psi} - \frac{9}{260000}|\hat\beta \hat g_3| - \frac{3}{26000}|\hat c_{R^2F^2}| - \frac{3}{26000}|\hat g_3| - \frac{1}{19500}|\hat c_{h\psi}| + \frac{1484209}{20000}\ln\frac{M}{m_{\rm IR}} + c_{0,W3} \ge 0.$$

### 4.3 Live Off-Diagonal PSD Mutation Controls & SM / Cartesian Checks

- **3/3 Live Off-Diagonal PSD Mutation Controls Caught:** Inflating `phi_h` by $5/2$ (`2x2`, $J=4$, $D_2 \le -42.76$), inflating $d_{34}$ from `1/1000` to `5/2` (`4x4`, $J=4, x=1/2$, $D_4 \le -0.1080$), and inflating $d_{45}$ from `1/1000` to `3/2` (`5x5`, $J=4, x=1/2$, $D_5 \le -6.30 \times 10^{-4}$) all preserve strictly positive diagonals and lower leading minors while flipping the top Sylvester determinant strictly negative.
- **SM 1-Loop Consistency:** All three SM rosters evaluated at both $M = m_e$ and $M = 2 m_e$ (across $\pm 2\%$ $g_2$ and all sign flips of $f_2, \beta$) lie strictly inside all coupled SDP witnesses.
- **Cartesian-Survivor Separation:** Both `(g_2/L, beta/L) = (-20, 13)` (which passes `A5` Cartesian AND `A1c` $2\times 2$ $\gamma\gamma$-only) and `(-23, 0)` (which passes `A5`, `A1c`, AND HMRV single-channel optimal $g_2$) are strictly excluded by `W2`.

![Figure 2: Coupled multi-channel SDP exclusion geometry and c1 tightening](figures/fig2_w26_1_coupled_multichannel_sdp_vs_a5.png)

---

## 5. Stage `W3`: Turnkey Link-3 UV-Matching Gate (`uv_eft_gate.py`)

`uv_eft_gate.py` is a pure-stdlib deterministic evaluator loading certified exact rationals directly from `results/w1_hgamma_g2_g3_sm.json`, `results/w2_coupled_multichannel_sdp.json`, and pinned Wave 25 handoffs. Given any candidate Link-3 vacuum `(M_s, M_KK, g_2, f_2, g_3, beta, c_R2, c_hpsi)` (plus optional `c_R2F2, c_hh, c_4psi`), it identifies the binding UV cutoff $M_{\rm eff} = \min(M_s, M_{\rm KK})$, enforces weak coupling $M_{\rm eff} < 0.5 M_P$, evaluates all 6 single-channel margins (`A5`, `A1c`, `W1`) and all 5 coupled multi-channel SDP margins (`W2`), and returns one of four unambiguous verdicts: `ADMISSIBLE`, `REJECT_COUPLED_SDP`, `REJECT_SINGLE_CHANNEL`, or `FAIL_CLOSED_INVALID`.

All **`16/16`** unit cases in `w3_uv_gate_runner.py` pass (`stage_grade = CERTIFIED`):
- **4 `ADMISSIBLE` benchmarks:** SM 1-loop hadronic $\pi/K$ EFT in physical GeV units, weakly coupled string benchmark, KK-dominated ($M_{\rm KK} < M_s$) vacuum, and 4D Gauss-Bonnet $c_{R^2} = 10^6$ topological-invariance check.
- **5 `REJECT_COUPLED_SDP` Cartesian survivors:** individually targeting `W2_coupled_pure_g2`, `W2_witness1_gg_hgamma_2x2` (passing all 6 single-channel bounds including `W1` $\beta^2$), `W2_pure_hgamma_beta2_univ`, `W2_witness2_gg_hh_4x4` (cross-channel $c_{R^2F^2}$ / $\beta g_3$), and `W2_witness3_4sector_5x5` ($h\psi$ operator $c_{h\psi}$).
- **1 `REJECT_SINGLE_CHANNEL` control:** gross $g_2$ violation.
- **6 `FAIL_CLOSED_INVALID` controls:** missing required key (`c_hpsi`), `NaN`, boolean masquerading as numeric (`True`), negative cutoff scale, Planckian cutoff ($M_{\rm eff} \ge 0.5 M_P$), and `Inf` in $c_{R^2}$.

![Figure 3: Link-3 UV-matching gate margins and off-diagonal PSD mutation controls](figures/fig3_w26_1_link3_uv_eft_gate.png)

---

## 6. Stage `W4` & `W5`: Pure-`Init` Lean 4.36.0 Certificate, Hygiene, & Full Replay

- **Lean 4.36.0 Certificate (`lean/Wave26CoupledEftSdp.lean`, `lean_verify.py`):**
  - Imports: `["Init"]` only (zero Mathlib / external libraries).
  - Build: `0` warnings, `0` `sorry`/`admit`, `0` `native_decide`, `0` user axioms.
  - Exhaustive `#print axioms` audit across all **30 theorems** (`14` completely axiom-free `[]`, `16` using only `["Quot.sound", "propext"]`): **ZERO `Classical.choice`**.
  - Live kernel mutation suite: **`10/10` mutations rejected** by the Lean 4.36.0 kernel.
  - Covers exact `phi_84` and `phi_univ` moments, `A3b` cutoff bracket, `psi_5`/`psi_4` off-diagonal moments, $36\times$ `A5` dominance, `Erratum E1` mostly-plus SM & $\mathcal{N}=4$ BPS cancellation, universal constructive `2x2` / `3x3` / `4x4` / `5x5` Schur-Sylvester PSD theorems, positive-cone sum-rule soundness, strict ordering vs `A5` / `A1c` / HMRV, Cartesian-survivor separation, graviton-pole cancellation, and honest-scope enforcement.
- **Packaging, Figures, & Tamper Audit (`reproduce.py`, `figures.py`, `test_w26_1_full.py`):**
  - All 3 figures verified at `300 x 300` DPI (`pHYs` chunk) with `Arial-only` embedded PDF fonts (`GOFYPY+ArialMT`, `GOFYPY+Arial-BoldMT`) via live `pdffonts`.
  - Strict RFC-8259 JSON, zero secrets, zero hardcoded host paths, and zero banned tokens across every file (including decompressed PDF streams and PNG bytes).
  - Every graded scalar leaf in `wave26_handoff.json` tampered individually: **100% caught** by frozen `verdict.py`.

---

## 7. Honest Open Assumptions & Scope Boundaries

Consistent with Caron-Huot et al. (`arXiv:2201.06602v1`), HMRV (`arXiv:2203.08164v2`), and Wave 25 `A5`, **all bounds in `W26-1` hold within the weakly coupled, tree-level Regge ($< s^2$), flat-space $m_{\rm IR}$-regulated dispersive EFT regime ($M_{\rm eff} \ll M_P$)**:
- **`link1_full_pass_claimed = false`, `link1_full_pass_granted = false`.**
- Outside current tree-level scope (remain open for future waves):
  1. `L1-OPEN-03`: 4-subtracted $R^4$ ($g_0$) smeared continuum positivity beyond flat-space tree-level $B_4^{(1)}$.
  2. Non-perturbative QCD hadronic light-by-light contributions below $\mu_{\rm IR} = 1\text{ GeV}$.
  3. Strong-coupling / Planckian ($M \sim M_P$) gravitational loop corrections and curved-spacetime (dS/AdS) dispersive deformations.
  4. In pure 4D gravity, the Gauss-Bonnet invariant $R^2 - 4 R_{\mu\nu}^2 + R_{\mu\nu\rho\sigma}^2$ is topological and does not enter tree-level 4-graviton scattering; dispersive sensitivity to $R^2$-type terms enters through modulus/dilaton mixing or mixed curvature-photon operators ($c_{R^2F^2}$).

---

## 8. Deterministic Reproduction Commands

Run from repository root (or directly inside the standalone mirror directory):

```bash
# 1. Fail-closed verification of all stages, Lean 4.36.0 parity, figures, hygiene, and 100% leaf-tamper audit
PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 19 python3 -I -B exploratory/wave26_1_coupled_multichannel_eft_sdp/reproduce.py --check

# 2. Full pytest suite (frozen Task-0 gate + W1..W5 + tamper audit) with warnings as errors
PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 \
  pytest -p no:cacheprovider -W error -v exploratory/wave26_1_coupled_multichannel_eft_sdp/

# 3. Optional full from-scratch regeneration of W1, W2, W3, W4, figures, and handoff
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 uv run --offline --with python-flint --with sympy python3 -I -B exploratory/wave26_1_coupled_multichannel_eft_sdp/w1_hgamma_g2_g3_sm.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 uv run --offline --with python-flint --with sympy python3 -I -B exploratory/wave26_1_coupled_multichannel_eft_sdp/w2_coupled_multichannel_sdp.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 python3 -I -B exploratory/wave26_1_coupled_multichannel_eft_sdp/w3_uv_gate_runner.py
ELAN_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 python3 -I -B exploratory/wave26_1_coupled_multichannel_eft_sdp/lean_verify.py --write
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 python3 -B exploratory/wave26_1_coupled_multichannel_eft_sdp/figures.py
ELAN_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 python3 -I -B exploratory/wave26_1_coupled_multichannel_eft_sdp/reproduce.py --write-handoff
```
