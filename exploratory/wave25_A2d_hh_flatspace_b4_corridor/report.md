# Wave 25 Lane A2d: 4D Flat-Space Graviton-Graviton ($hh \to hh$) All-Spin Continuum Positivity & IR-Cutoff Corridor Certification

**Verdict:** `A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED` (`link1_full_pass_granted = false`)  
**Gate ID:** `WAVE25-A2D-HH-FLATSPACE-B4-CORRIDOR-V1`  
**Owner:** `@quartz`  
**Branch:** `research/wave25-A2d-hh-flatspace-b4-corridor` (off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; frozen Task-0 commit `682d3aab659ffe51aa34f69feeb77c4a275217ad`, 0-byte unchanged)  
**Compute:** Local single-thread `python-flint` Arb + Lean 4.36.0 (`0` tracked runs, `$0` remote spend)

---

## 1. Executive Summary

This lane certifies 4D flat-space graviton-graviton ($hh \to hh$) dispersive positivity across the **entire continuous heavy spectrum** ($m \ge M$, i.e. $\sigma = M^2/m^2 \in (0, 1]$, ALL even $J \ge 0$ in the `++` sector and ALL integer $J \ge 4$ in the `+-` sector, with zero spin or mass grid truncation) for both Caron-Huot–Li–Parra-Martinez–Simmons-Duffin (`arXiv:2201.06602v1`) $g_5$-free improved functionals $F_{g_3}^{\rm imp}$ ($R^3$) and $F_{g_4}^{\rm imp}$ ($B_4$ $R^4$). It converts these continuum certificates into exact integer-cube IR-cutoff impact-parameter ceilings $b_{\max}^{hh}(m_{\rm IR}/M)$ on all three shared `A5 C3` IR-cutoff scales (`H0/m_e`, `1e-10`, `1e-6`), closing the **`$hh$` half of `A5` `L1-OPEN-07`** and advancing `L1-OPEN-03` (`B_4` $R^4$ gravitational corridor).

Key results:
1. **Published Literal Eq. (3.3b) Erratum & Exact Repair (Stage `S1` & `S2`):** Literal printed `2201.06602` Eq. (3.3b) uses un-improved $\partial_{p^2} B_4(0)$, which leaves uncancelled $g_5$ and **violates positivity** at $(J=2, m=1, ++)$ with exact rational value $-\frac{87757}{360360} \approx -0.243526 < 0$. Replacing $\partial_{p^2} B_4(0)$ by the $g_5$-free improved derivative $\partial_{p^2} B_4^{\rm imp}(0) := \partial_{p^2} B_4(0) - B_5(0)$ cancels $g_5$ identically, flips $(J=2, m=1, ++)$ to $+\frac{272603}{360360} \approx +0.756474 > 0$, reproduces Eqs. (3.4a)–(3.4b) and `6/6` Eq. (3.9) low-energy rationals exactly, and yields strict light spin-0/spin-2 matter positivity via degree-3 positive Bernstein certificates.
2. **Pure-`Init` Lean 4.36.0 Formal Kernel (Stage `S1`):** `lean/Wave25A2d.lean` proves **`20/20` machine-checked theorems** (`7` axiom-free, `13` using only `[propext]`, `0` `Classical.choice`, `0` `Quot.sound`, `imports == ["Init"]`, `0` warnings, `zero_sorry_and_native_decide = true`) and kills **`8/8` live mutations** under `/Users/ricfulop/.elan/bin/lean`.
3. **Zero-Gap 3-Zone 100-bit / 360-bit `flint.arb` Continuum Certificate + `3/3` Negative Witnesses (Stage `S3`):** Both `F_g3_imp` and `F_g4_imp` are strictly positive across the full `(sigma, J)` domain in both `++` and `+-` sectors, with exact asymptotic tail floors `A_tail(F_g3_imp) >= 76.677318` (vs exact $A_2 = 80$) and `A_tail(F_g4_imp) >= 26.509647` (vs exact $A_2 = 30$) for $\tilde{b} \ge 2500$, plus per-interval / per-box / per-cell IR-subtracted strict positivity at $m_{\rm IR}/M = 10^{-6}$ (`min_ir_1e6_margin_lb > 0`) and `3/3` certified over-threshold negative witnesses (`W1`, `W2`, `W3`).
4. **Continuous All-$m$ IR-Cutoff Ceilings vs `A5 C3` (Stage `S4`):** Combining AM-GM continuous-mass $B_3$ IR suppression (`Wave25A2d.lean` `thm13`–`thm14`), exact `1/(1 - m_IR^2/M^2)^4` Wigner-$d$ IR envelopes, and exact integer-cube ceilings `(b_lin_max_int + 1)^3 * delta_ir < A_eff` (conservatively setting `b_tilde_max_int = b_lin_max_int`, which covers $\tilde{b} - b_{\rm lin} = \sqrt{\sigma} < 1$ across all $m > M$) certifies that the joint `$hh$` channel (`F_g4_imp` binding) exceeds `A5 C3`'s binding Lumen $\gamma\gamma$ ceiling by **`12.7405x`–`12.7857x`** (`20.8856x`–`20.9623x` for `F_g3_imp`) across all three shared scales, and **does not shrink `A5`'s common corridor**. Byte-identity of `A5 Amendment 04` (`16108025`) `c3_results.json` with `A5 Amendment 03` (`004b29de`, `sha256: 43f922548012cfa9…`) is verified directly.

---

## 2. Published Erratum Audit & Exact Matter Positivity (Stages `S1` & `S2`)

Following `2201.06602` Eqs. (2.26)–(2.35) and (3.3)–(3.11) with $\sigma = M^2/m^2 \in (0, 1]$ and $p \in [0, 1]$, the spin-4 Wigner-$d$ factor in the `+-` sector is $\tilde{d}^J_{4,4}(1 - 2u) = P_{J-4}^{(0,8)}(1 - 2u)$ (Eq. A.3, where $u = \sigma p^2$). The two pinned functionals are:

$$F(\sigma, J) = \int_0^1 dp\,\Big[(2 - \sigma p^2)\psi_2(p) + \sigma \psi_3(p)\Big] \mathcal{P}_J^{\rm sec}(1 - 2\sigma p^2) - c_{B_4}\, m^4 B_4^{(1)}(0) - c_{\partial B_4}\, m^4 \partial_{p^2} B_4^{(1),\rm imp}(0)$$

where:
- **`F_g3_imp` ($R^3$):** $\psi_2(p) = (1-p)^3 (65p + 155p^2 + 47p^3)$, $\psi_3(p) = (1-p)^3 (162 - 3854p + 9202p^2)$, $c_{B_4} = 0$, $c_{\partial B_4} = 5$, asymptotic $A_2 = 80$, $\psi_2'(0) = 65$.
- **`F_g4_imp` ($B_4$ $R^4$):** $\psi_2(p) = (1-p)^3 (99p + 282p^2 + 49p^3)$, $\psi_3(p) = (1-p)^3 (21 - 474p + 1216p^2)$, $c_{B_4} = 7$, $c_{\partial B_4} = 1$, asymptotic $A_2 = 30$, $\psi_2'(0) = 99$.

### Exact Low-Energy & Erratum Results (`stage_S2_erratum_matter.json`)

| Check | Exact Rational Value | Float / Status |
|---|---|---|
| Integral term of `F_g4` at $(J=2, m=1, ++)$ | `993323/360360` | `+2.756474` |
| **Literal** `2201.06602` Eq. (3.3b) `F_g4(J=2, m=1, ++)` | **`-87757/360360`** | **`-0.243526 < 0` (FAIL)** |
| **$g_5$-free improved** `F_g4_imp(J=2, m=1, ++)` | **`+272603/360360`** | **`+0.756474 > 0` (PASS)** |
| $g_5$ cancellation via $\partial_{p^2} B_4^{\rm imp}(0) = \partial_{p^2} B_4(0) - B_5(0)$ | Exact polynomial identity (`thm03`) | `PASS` |
| `F_g3_imp` Eq. (3.9) coeffs `(16*pi*G*log, 16*pi*G*const, 2*pi*G*|g3|^2)` | `(65, -1171/15, -330151/24024)` | `3/3 exact` |
| `F_g4_imp` Eq. (3.9) coeffs `(16*pi*G*log, 16*pi*G*const, 2*pi*G*|g3|^2)` | `(99, -2171/20, -35249/15015)` | `3/3 exact` |
| `F_g3_imp` light matter: spin-0 poly & spin-2 min Bernstein coeff | `1/18 + (2591/210)s`, min `3566221/90090` | Strictly `> 0` on `[0, 1]` |
| `F_g4_imp` light matter: spin-0 poly & spin-2 min Bernstein coeff | `13/2520 + 20s`, min `9128423/1081080` | Strictly `> 0` on `[0, 1]` |
| 9-term positive convex Jacobi-to-Legendre reduction ($P_{J-4}^{(0,8)} = \sum_{r=0}^8 w_{J,r} P_{J-4+r}$) | Exact rational identity for $J \in [4, 28]$ + general proof (`thm10`–`thm12`) | `PASS` |

### Pure-`Init` Lean 4.36.0 Formal Kernel (`stage_S1_lean.json`)
- File: `lean/Wave25A2d.lean` (`sha256: bf82561ec684aeeccdd15cc07b28b9a316fdb37775300dcca67f46b18d9885ce`).
- Compiler: `Lean (version 4.36.0, arm64-apple-darwin24.6.0, Release)`.
- Theorems proved: **`20/20`** (`7` axiom-free: `thm01`, `thm02`, `thm04`, `thm05`, `thm11`, `thm18`, `thm19`; `13` using only `[propext]`; `0` `Classical.choice`; `0` `Quot.sound`; `0` warnings; `zero_sorry_and_native_decide = true`).
- Live mutation harness: **`8/8` killed** (`M1` literal sign flip, `M2` improved sign flip, `M3` $g_5$ cancellation break, `M4`/`M5` Bernstein floor inflation, `M6` AM-GM constant inflation, `M7` `+-` $J \ge 4$ false bound, `M8` wrong asymptotic $A_2$).

---

## 3. Gap-Free 3-Zone Continuum Positivity Certification (Stage `S3`)

Stage `S3` (`s3_allspin_continuum_arb.py`, executed under `python-flint` 100-bit ball arithmetic and 360-bit exact Taylor-shifted `arb_poly` in `412.329s`) partitions the entire continuous $(\sigma, J)$ domain into three gap-free zones with $\sigma_0 = 1/8$ and $\tilde{b} = (2J+1)\sqrt{\sigma}$:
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
- **Over-threshold Negative Witnesses (`3/3`, outward-upward dyadic + binary64 `< 0`):**
  - `W1_literal_eq33b_F_g4_J2_m1_pp`: `<= -0.2435259185259185` (exact `-87757/360360`).
  - `W2_overcap_F_g3_imp_mir_1e-6_b20000`: `<= -5.496971128519548e-11` (`m_IR/M = 1e-6`, `b = 20000`, inside `2201.06602` Fig. 5b negative plateau).
  - `W3_overcap_F_g4_imp_mir_1e-6_b15000`: `<= -8.994714568394863e-11` (`m_IR/M = 1e-6`, `b = 15000`, inside `2201.06602` Fig. 5b negative plateau).

![Figure 1: Published Eq. (3.3b) erratum vs improved F_g4_imp and certified continuum weighted margins](figures/fig1_hh_erratum_and_continuum_margins.png)

---

## 4. Continuous All-$m$ IR-Cutoff Corridor & `A5 C3` Handoff (Stage `S4`)

For any IR cutoff $m_{\rm IR}/M \in \{H_0/m_e, 10^{-10}, 10^{-6}\}$, removing $[0, m_{\rm IR}/M]$ from the $p$-integral subtracts an exact envelope bounded uniformly over all $m \ge M$ and all valid spins $J$ by:

$$\delta_{\rm IR}(m_{\rm IR}/M) = \delta_{\rm IR}^{(B_2)} + \delta_{\rm IR}^{(B_3,\text{AM-GM})}$$

where $\delta_{\rm IR}^{(B_2)} = \Lambda_{\rm IR}\, \psi_2'(0) (m_{\rm IR}/M)^2$ with $\Lambda_{\rm IR} = (1 - (m_{\rm IR}/M)^2)^{-4}$ (exact Wigner-$d$ upper envelope on $p \in [0, m_{\rm IR}/M]$), and the $B_3$ contribution $\sigma \cdot \psi_3(0)\,(m_{\rm IR}/M)$ is suppressed uniformly over all continuous $\sigma \in (0, 1/8]$ by completing the square against the exact positive quadratic tail coefficient $q_{2,\rm rem}$ (`Wave25A2d.lean` `thm13`–`thm14`). Exact integer-cube ceiling soundness (`thm18`) enforces the stronger condition:

$$(b_{\rm lin,max} + 1)^3\,\delta_{\rm IR} < A_{\rm eff}$$

and conservatively exports `b_tilde_max_int = b_lin_max_int`, which covers $\tilde{b} - b_{\rm lin} = \sqrt{\sigma} < 1$ identically for all $m > M$.

### Certified Ceilings vs `A5 C3` Across All Three Shared Scales (`stage_S4_ir_corridor.json` & `wave25_handoff.json`)

| Shared `m_IR / M` Scheme | `A5 C3` Binding Lumen $\tilde{b}$ | `F_g3_imp` $\tilde{b}_{\max}$ (ratio vs Lumen) | `F_g4_imp` / Joint `$hh$` $\tilde{b}_{\max}$ (ratio vs Lumen) | Joint `$hh$` Phys Floor $M = m_e$ ($\text{GeV}^{-1}$) | Joint `$hh$` Phys Floor $M = 2m_e$ ($\text{GeV}^{-1}$) |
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

## 5. Honest Scope Boundaries, Provenance & Reproducibility

### Honest Scope Boundaries
- **`link1_full_pass_granted = false`:** Explicitly enforced by frozen `verdict.py` and `wave25_handoff.json`.
- **Closure Scope:** This lane closes the **`$hh$` half of `A5` `L1-OPEN-07`** (`channel_id = hh_a2d_flatspace_b4_corridor`, `channel_cap_proof_status = CERTIFIED_IMPACT_PARAMETER_CAP`, replacing the withheld `hh_a2b_dd_corridor` slot after independent non-Gemini cross-family verification) and advances `L1-OPEN-03`.
- **Remaining Open Items:**
  - The **`$h\psi$` half of `L1-OPEN-07`** (`hpsi_u1_ir_control`) remains **OPEN**.
  - The **full 4-channel coupled SDP (`L1-OPEN-05`)** remains **OPEN**.
  - **Tree-level Weak-Coupling Scope (`2201.06602` §2.5):** All bounds hold in 4D flat-space weakly coupled graviton EFT ($M \ll M_{\rm Pl}$), neglecting 1-loop $O(G^2)$ graviton forward-limit corrections.
- **Immutability:** Frozen Task-0 files (`682d3aab`: `design_gate.json`, `strict_json.py`, `verdict.py`, `test_gate.py`) have a 0-line diff; frozen `A2c` (`c930b379`) and all `paper1/`–`paper4_4d_graviton_bootstrap/` directories are untouched.

### Reproducibility & Independent Audit Commands
Both commands pass cleanly with exit code `0` in both the live git worktree and the `.git`-less scratch mirror:
```bash
# 1. Full deterministic check (strict dup-free RFC-8259 JSON, SHA-256 pins, frozen verdict, banned tokens, Arial-only PDFs)
python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/reproduce.py --check

# 2. Full pytest suite (4 frozen Task-0 gate tests + 8 live production-payload tamper-kill & .git-less mirror tests)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error -v exploratory/wave25_A2d_hh_flatspace_b4_corridor/
```
Optional full regeneration of Stage `S1`–`S4` and figures:
- Stage `S1` (`~15s`, requires Lean 4.36.0): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s1_lean_kernel.py`
- Stage `S2` (`<1s`, pure stdlib): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s2_erratum_and_matter.py`
- Stage `S3` (`~412s`, requires `python-flint`): `uv run --offline --with python-flint python -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s3_allspin_continuum_arb.py`
- Stage `S4` (`<1s`, pure stdlib): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/s4_ir_corridor_a5_handoff.py`
- Figures (`~2s`, `matplotlib` + `numpy`): `python3 -I -B exploratory/wave25_A2d_hh_flatspace_b4_corridor/figures.py`
