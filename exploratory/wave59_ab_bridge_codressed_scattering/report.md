# Wave 59 Track 2: A-plus-B Bridge Test -- Co-Dressed Finite-Horizon Algebra and 4D Regge-Softened Scattering (`W59-AB-BRIDGE-CODRESSED-SCATTERING`)

**Frozen Verdict:** `AB_BRIDGE_PARTIALLY_SCOPED`
**Baseline Commit:** `dcb589b52578da2f167aea38dc118fdf794c2d74` (PR #153)
**Task-0 Immutable Freeze Commit:** `af31256dd14e30130818d5977cde9f9e6de11a14` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` in both lane and mirror, preserved byte-unchanged through final `HEAD`)
**Compute Custody:** Strictly local single-host CPU (`$0` paid spend, `0` Spark launches, `0` GigaLean VBM writes, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`).

---

## Executive Summary

This track executes the **A-plus-B Bridge Test**, directly testing whether Pillar 1 (co-dressed finite-horizon relational algebra from PR #150 / Wave 58 Track 3, hardened by Track 3A's steering) and Pillar 2 (4D Regge-softened gravitational scattering from PR #153 / Wave 58 Track 2, hardened by Track 2A's multichannel EWS steering) coexist cleanly in one dynamical quantum-gravity framework in the flat-space scaling limit ($A / \ell_P^2 \to \infty$ at fixed dimensionless scattering energy $E / M_P$ and impact parameter $b M_P$).

Under the immutable Task-0 fail-closed gate (`design_gate.json`, `verdict.py`), direct classification of disk `results/evidence.json` returns **`AB_BRIDGE_PARTIALLY_SCOPED`**:
1. **Asymptotic Interior Coexistence Passes With Zero Obstruction:** On interior low-energy wavepackets in the bilateral signed-$q$ co-dressed algebra under smooth $C^\infty$ Friedrichs bandwidth windowing and correlated double scaling ($A / \ell_P^2 \to \infty$ with clock rank $K(A) \to \infty$), Pillar 1 and Pillar 2 coexist cleanly. Co-dressed Lorentz residuals decay as exact $O(\ell_P^4 / A^2)$ raw (`slope = -1.99952`) and $O(\ell_P^2 / A)$ stress-normalized (`slope = -0.99952`, reaching `1.842e-7` at $A / \ell_P^2 = 2^{26}, K = 512$), spacelike commutator leakage vanishes cleanly (`-0.99999` linear ADM/Donnelly-Giddings, `-1.99887` nonlinear PR #150 mass-shell clock, bilateral $K$-ceiling down to `2.70e-114`), 2-to-2 IR Lorentz violation decays as $O(\ell_P^2 / A)$ (`slope = -0.99950`), smooth Friedrichs Regge slopes lock identically onto Paper IV / PR #153 (`1.708657` at $q^2 = 0.25$, max `< 2.0` on $0 < -t < 2 M^2$), and physical causal EWS observables stay strictly nonnegative (`>= +2.268e-2`) and unitary (`||S_el|| <= 1`, unitarity error `2.22e-16`).
2. **Four Quantitative Scope Walls Prevent Overclaiming Unconditional Closure:** Our independent solver explicitly measures four structural walls that strictly scope coexistence away from unconditional `AB_BRIDGE_CLOSED_ASYMPTOTICALLY`:
   - **Fixed-$K$ turnover wall:** At fixed finite clock rank ($K = 64$), the stress-normalized residual turns over and diverges linearly as $O(A)$ (`secant = +1.0000` on $2^{23} \to 2^{26}$), requiring correlated double scaling $K(A) \to \infty$.
   - **Physical $q \ge 0$ projection & full operator-norm $O(K^2)$ walls (Wave 58 Track 3A):** On low-radial-number states (`shape=4, j=4`), `44.54%` probability spills into negative $q < 0$; projecting back onto physical $q \ge 0$ explodes the boost defect from `1.470e-6` to `1.046e+6` (`7.12e11x`) and leaves a permanent $K$-independent `1.688e-8` lower-wall microcausality floor. Exact Lanczos full operator norm grows monotonically as $O(K^{1.9758})$ (`5.132e+8` at $K = 64$ to `8.182e+9` at $K = 256$), and the $l = 3$ angular wall fails permanently at `3.175e+7` across all $K \in \{32, \dots, 512\}$.
   - **Energy-dependent co-dressing EWS wall (Wave 58 Track 2A):** Real-axis unitarity of an energy-dependent observer-clock rotation $U_{\text{dress}}(E)$ does not protect causality: elastic $P_{\text{el}} Q P_{\text{el}}$ plunges to **`-20.541`** at unitarity error `2.68e-16`, and a signed dark-clock base generator with weak UHP dressing stays positive in $P_{\text{el}} Q P_{\text{el}} = +0.0128$ while full $W S$ reaches **`-5.364`**. Causal scattering requires simultaneous UHP analyticity (or energy independence) of $U_{\text{dress}}$ and causal base positivity.
   - **Inherited microscopic & dispersion boundaries:** Co-dressing modifies the observer generator on a finite-sector model (microscopic background-independent NCQG Hamiltonian remains open from PR #150), while $c_2(t)$ and the massless two-graviton non-factorized box-vs-triangle remainder remain open from PR #153.

---

## Pillar AB1: Co-Dressed Boost Scaling, Numerical Hardening, Scope Walls & Microcausality

### AB1a. Numerical Hardening (Track 3A Fixes + 31-Digit Double-Double Resolvent)

Our independent solver (`pillar_ab1.py`) removes three distinct numerical artifacts present in earlier float64 implementations:
1. **Cancellation-free $q$-deformation (`sinh(h*v)/(h*v)`):** Evaluating $[\sinh(hv)/(hv)] / [\sinh(h)/h] - 1$ term-by-term via $(h^{2k}/(2k+1)!)(v^{2k}-1)$ matches 60-digit `mpmath` to **`2.70e-16`** across $A / \ell_P^2 \in [2^{12}, 2^{27}]$, eliminating PR #150's float64 `sinh(h)/h - 1` cancellation (`2.17e-4` at $A = 2^{23}$, `1.08%` at $A = 2^{26}$, and `7.88%` at $A = 2^{27}$).
2. **Full $|\Delta\omega| > 2$ boost matrix elements retained:** Retaining all nonzero $|\Delta\omega|$ shifts on the complete depth-16 $SL(2,\mathbb{C})_q$ shell (`320`-dim) reproduces Wave 58 Track 3A's `8.59%` correction on the excited benchmark state (`1.471e-6` full shell vs `1.355e-6` when dropping $|\Delta\omega| > 2$, confirming `full_delta_omega_included = true`).
3. **31-digit vectorized double-double tridiagonal resolvent for $H = \sqrt{p^2 + 9 + 6\lambda}$:** Standard float64 `eigh_tridiagonal` introduces an $O(K \epsilon_{\text{mach}})$ eigenvector roundoff floor (`1.11e-12` at $K = 128$, `2.19e-12` at $K = 256$, `3.82e-12` at $K = 512$) that swamps the true `3.03e-13` curvature residual at $A = 2^{26}$. Evaluating $H v = \frac{2c}{\pi} \int_0^{\pi/2} (c^2 \sin^2\theta I + \cos^2\theta M)^{-1} M v \, d\theta$ with a vectorized 106-bit double-double Thomas solver reduces $\|H^2 v - M v\|$ to `7.1e-31`, cleanly revealing the true super-exponential clock-truncation decay across 30 orders of magnitude (`33.54` at $K = 32$ -> `5.043e-3` at $K = 64$ -> `2.362e-13` at $K = 128$ -> `5.864e-26` at $K = 256$ -> `1.719e-29` at $K = 512$, suppression ratio `1.95e+30`).

### AB1b. 30-Point $(A, K)$ Scaling Sweep & Scope Walls

Sweeping $A / \ell_P^2 \in \{2^{12}, 2^{15}, 2^{18}, 2^{20}, 2^{23}, 2^{26}\} \times K \in \{32, 64, 128, 256, 512\}$ across all 15 Lorentz algebra relations (`results/pillar_ab1.json`, `fiber_constraint_defect = 0.0`, `signed_chart_roundtrip_err = 0.0`, `adjoint_defect_max = 2.78e-17`):

| Regime / Diagnostic | Measured Value | Scaling / Interpretation |
| --- | ---: | --- |
| Co-dressed excited raw residual exponent ($K = 512$) | `-1.99952` | Exact $O(\ell_P^4 / A^2)$ $q$-deformation curvature |
| Co-dressed excited norm residual exponent ($K = 512$) | `-0.99952` | Exact $O(\ell_P^2 / A)$ after dividing by $\lambda \propto A^{-1}$ |
| Co-dressed excited norm at $(2^{23}, 128)$ / $(2^{26}, 512)$ | `1.471e-6` / `1.842e-7` | Cleanly below $10^{-5}$ target |
| Fixed-$K = 64$ high-$A$ secant ($2^{23} \to 2^{26}$) | `+1.00000` | Linear blowup at fixed $K$ (requires double scaling) |
| Pure-$K$ raw truncation ($K = 32 \to 512$, 31-digit DD) | `33.54` -> `1.72e-29` | `1.95e+30x` super-exponential suppression |
| Negative-$q$ spill (`shape=4, j=4`, $A = 2^{23}, K = 128$) | `44.54%` | Signed-$q$ `1.470e-6` -> physical $q \ge 0$ **`1.046e+6`** |
| Exact Lanczos full operator norm ($K = 64 \to 256, A = 2^{23}$) | `5.132e+8` -> `8.182e+9` | Monotonic $O(K^{1.9758})$ operator-norm blowup |
| Angular wall $l = 3$ defect ($K = 32 \to 512, A = 2^{23}$) | `3.437e+7` -> `3.175e+7` | Permanent wall failure across all $K$ |
| Undressed shared-clock control ($A = 2^{23}, K = 128$) | `101337.88` / `205959.07` | Exact PR #150 reproduction (`1.40e11x` above co-dressed) |

### AB1c. Spacelike Commutator Leakage `[O_dress(x), O_dress(y)]`

Constructing bare commuting local operators $[O_x, O_y] = 0$ on $\mathcal{H}_x \otimes \mathcal{H}_y \otimes \mathcal{H}_{\text{clock}}(K)$ yields four cleanly separated microcausality channels across all 30 $(A, K)$ grid points:
- **Ideal bilateral shift co-dressing (uncoupled, untruncated):** exact **`0.0`** (verified algebraically in Lean 4 theorem `codressed_spacelike_microcausality_preserved`).
- **Finite-$K$ truncated shift boundary:** On the bilateral signed-$q$ clock, the upper rank-$K$ ceiling leakage decays super-exponentially from `0.1774` ($K = 32$) to `1.236e-5` ($K = 64$), `1.273e-18` ($K = 128$), `4.590e-49` ($K = 256$), and **`2.705e-114`** ($K = 512$). Projecting onto the physical half-line $q \ge 0$ leaves a permanent $K$-independent lower-wall floor of **`1.688e-8`**.
- **Linear ADM / Donnelly-Giddings canonical gravitational dressing ($g_A = 4\pi / A$):** Exact exponent **`-0.99999`** ($O(\ell_P^2 / A)$), decaying to **`3.616e-6`** at $A / \ell_P^2 = 2^{26}, K = 512$.
- **Nonlinear PR #150 mass-shell clock coupling $H_{\text{obs}}(T_x + T_y; A)$:** Exact exponent **`-1.99887`** ($O(\ell_P^4 / A^2)$), decaying from `5.704e-5` at $A = 2^{12}$ to **`2.155e-13`** at $A = 2^{26}, K = 512$.

![AB1 co-dressed boost scaling and scope walls](figures/01_ab1_codressed_scaling_and_scope_walls.png)

*Figure 1.* **(a)** Stress-normalized co-dressed Lorentz residual across $A / \ell_P^2 \in [2^{12}, 2^{26}]$ showing exact $O(\ell_P^2 / A)$ decay at $K = 256, 512$, fixed-$K = 64$ high-$A$ turnover, undressed breakdown (`2.06e5`), and physical $q \ge 0$ projection explosion (`1.05e6`). **(b)** Interior pure-$K$ clock-truncation decay (31-digit DD resolvent vs float64 `eigh` noise floor) contrasted with monotonic $O(K^{1.98})$ full operator-norm growth (`8.18e9`) and the permanent $l = 3$ angular wall (`3.18e7`). Vector PDF: `figures/01_ab1_codressed_scaling_and_scope_walls.pdf`.

---

## Pillar AB2 & AB3: Explicit 2-to-2 Relational S-Matrix `S_rel(E, b; A, K)` & Flat-Space Limit

### AB2a. Flat-Space IR Lorentz-Violation Decay (`results/pillar_ab2_ab3.json`)

Evaluating the unitary 2-to-2 relational S-matrix $S_{\text{rel}}(E, b; A, K)$ at fixed dimensionless scattering energy $E / M_P$ and impact parameter $b M_P$ across $8$ energies ($\alpha \in [0.1, 316.23]$ at $M = \Lambda_{\text{sp}}$) and $4$ impact parameters ($b / R_s \in \{1, 2, 5, 10\}$):
- **Co-dressed boost covariance of $S_{\text{rel}}$ ($K = 512$, rapidity $\eta = 0.5$):** Decays cleanly as $O(\ell_P^2 / A)$ with exponent **`-0.99950`**, reaching **`2.341e-8`** at $A / \ell_P^2 = 2^{26}$.
- **Finite-horizon 1PM curvature deflection shift $|(b / R_H) K_1(b / R_H) - 1|$:** Decays cleanly with exponent **`-0.91153`** (reflecting $(b^2 / A) \ln(A / b^2)$), reaching **`7.828e-7`** at $A / \ell_P^2 = 2^{26}$.
- **Mandatory negative & scope controls in $S_{\text{rel}}$:** The undressed shared-clock control leaves an $O(1)$ non-vanishing IR Lorentz violation **`0.1526`** even at $A = 2^{26}$; projecting `shape=4, j=4` onto physical $q \ge 0$ amplifies the $S_{\text{rel}}$ boost defect by **`2.275e+6x`**; and the full operator-norm boost defect stands at **`8.182e+9`**.

![AB1 microcausality and AB2 flat-space IR limit](figures/02_ab1_ab2_microcausality_and_ir_limit.png)

*Figure 2.* **(a)** Spacelike commutator leakage $\|[O_{\text{dress}}(x), O_{\text{dress}}(y)]|\Psi\rangle\|$ across $A / \ell_P^2$ at $K = 512$, showing exact $O(A^{-1})$ ADM/DG linear decay, $O(A^{-2})$ PR #150 mass-shell decay, vanishing bilateral $K = 512$ ceiling (`< 1e-16`), and the permanent half-line $q \ge 0$ wall floor (`1.69e-8`). **(b)** Flat-space 2-to-2 $S_{\text{rel}}$ IR Lorentz-violation decay (boost covariance `-1.000`, horizon deflection `-0.912`) contrasted against non-vanishing undressed control (`0.153`) and physical $q \ge 0$ breakdown. Vector PDF: `figures/02_ab1_ab2_microcausality_and_ir_limit.pdf`.

### AB2b. Smooth $C^\infty$ Friedrichs Windowing vs Sharp Rank/Boxcar Truncation

Comparing smooth $C^\infty$ Friedrichs spectral/bandwidth windowing against sharp boxcar truncation at finite $S_{\max}$:

| Observable | Smooth $C^\infty$ Friedrichs | Sharp Truncation ($S_{\max}$) | Undressed Control |
| --- | ---: | ---: | ---: |
| Asymptotic Regge slope ($q^2 = 0.25$, $64 \to 128$) | **`1.708657`** (`0.0` diff vs PR #153) | `1.6968` (masked by jumps) | N/A |
| Max Regge slope across strip $0 < -t < 2 M^2$ | **`1.939078`** (`< 2.0`) | N/A (discontinuous) | N/A |
| Asymptotic local Regge slope ($s' \in [48, 128]$) | **`[1.616, 1.800]`** (`< 2.0`) | **`[-17.3, +4.79]`** (permanent Gibbs spikes) | N/A |
| Unitarity error / Optical error / $\max \|S_{\text{el}}\|$ | `2.22e-16` / `1.11e-16` / `1.0` | Unitary, non-analytic cusps | Unitary, frame-broken |
| Physical EWS delay ($P_{\text{el}} Q P_{\text{el}}$ & $W S$) | **`>= +0.02268`** (all 32/32 $> 0$) | **`-211.093`** (acausal threshold plunge) | Frame LV `0.1526` |
| Time-domain acausal precursor ($t < -0.5$) | **`2.724e-8`** | **`3.462e-4`** (`1.27e+4x` larger) | N/A |

Note on the resonance-threshold band $s' \in [12, 48)$: before enough Regge poles populate the compact bump width $[1, 2.5]$, individual smooth resonances oscillate locally (`0.59 .. 3.01`), after which Euler-Maclaurin $O((s')^{-\infty})$ damping drives the smooth local slope cleanly inside `[1.616, 1.800] < 2.0` for $s' \ge 48$, whereas sharp boxcar $O(1/s')$ jumps cancel the $s'$ logarithmic-derivative prefactor to produce permanent $O(1)$ Gibbs sawtooth spikes (`-17.3` to `+4.79`) that never decay.

### AB2c. Wave 58 Track 2A Multichannel Energy-Dependent Co-Dressing EWS Audit

Testing a $4 \times 4$ ($2$ elastic $\oplus$ $2$ clock/dark) unitary causal S-matrix (`results/pillar_ab2_ab3.json`):
- **Static co-dressing $U_0$ + causal UHP Breit-Wigner $W(E)$:** Exact unitarity (`2.68e-16`), strictly positive in BOTH $P_{\text{el}} Q P_{\text{el}} \ge +2.713$ AND full one-sided $W S \ge +0.527$.
- **Energy-dependent real-axis unitary co-dressing rotation $U_{\text{dress}}(E) = \exp(i \omega_{\text{rot}} (E - E_0) G_{\text{mix}})$:** Maintains exact real-axis unitarity (`2.68e-16`) across $\omega_{\text{rot}} \in \{0.5, 2, 6, 14, 40, 80\}$, yet drives the dressed elastic delay $P_{\text{el}} Q_{\text{rot}} P_{\text{el}}$ deeply negative down to **`-20.541`** (exact analytical shift $U^*(S^* A S - A)U$ proved in Lean 4 theorem `ews_energy_dependent_rotation_extra_term`).
- **Signed/indefinite dark-clock base generator + weak UHP causal dressing $W(E)$:** Keeps $P_{\text{el}} Q P_{\text{el}} = +0.0128 > 0$ while full one-sided $W S$ plunges to **`-5.364`** (unitarity error `3.53e-16`).

![AB2 smooth vs sharp Regge slopes and causal wavepacket precursors](figures/03_ab2_regge_precursors_and_track2a_ews.png)

*Figure 3.* **(a)** Asymptotic local effective Regge slope $d \ln \operatorname{Im} M / d \ln s'$ on $s' \in [48, 128]$ at $q^2 = 0.25$: smooth $C^\infty$ Friedrichs stays strictly below `2.0` (`max 1.800`, converging onto Paper IV / PR #153 `1.7087`), while sharp boxcar truncation exhibits non-decaying Gibbs sawtooth spikes (`+4.79` / `-17.3`). **(b)** Direct time-domain wavepacket scattering showing `1.27e4x` precursor suppression under smooth Friedrichs windowing (`2.72e-8`) vs sharp step truncation (`3.46e-4`), annotated with smooth/sharp EWS delays and Track 2A multichannel co-dressing bounds. Vector PDF: `figures/03_ab2_regge_precursors_and_track2a_ews.pdf`.

---

## Counterfactuals, Regulator Separation, Formal Proofs & Custody

### Named Counterfactuals (`F0..F5`, `results/counterfactuals.json`)

Executed live through the immutable frozen `verdict.classify`:
- `F0_baseline` (measured evidence): **`AB_BRIDGE_PARTIALLY_SCOPED`**
- `F1_all_scope_closed` (hypothetical closure of all 4 scope walls): **`AB_BRIDGE_CLOSED_ASYMPTOTICALLY`**
- `F2_undressed_only` (substitute undressed shared-clock boost defect): **`AB_BRIDGE_OBSTRUCTED`**
- `F3_sharp_truncation_only` (substitute sharp Regge spike & negative EWS delay): **`AB_BRIDGE_OBSTRUCTED`**
- `F4_microcausality_nondecay` (set linear gravitational leakage slope to `0.0`): **`AB_BRIDGE_OBSTRUCTED`**
- `F5_r_conflated` (equate `slope_R4 = +1` with `slope_R3`): **`AB_BRIDGE_OBSTRUCTED`**

### Four-Regulator Non-Conflation & Honest Boundary Ledger

Regulators `R1` (Paper I Galerkin matrix cutoff, mass dim `0`, slope `0`), `R2` (Paper II binary Gaunt projection, mass dim `0`, slope `0`), `R3` (RG scale $k$, mass dim `1`, slope `+1`), and `R4` (discrete cavity level $k(A)$, mass dim `0`, slope `-2`) remain strictly separated (`slope_R3 * slope_R4 = -2 < 0`) and are never equated. Finite-grid numerical checks and asymptotic scaling laws are never promoted into an unconditional proof of all-loop 4D quantum gravity.

### Formal Certificates, Read-Only GigaLean Pins & Verification Custody

- **Lean `4.36.0` (`lean/Wave59ABBridge.lean`):** **`26`** NEW universally-quantified zero-axiom Pure-`Init` public theorems (`14` private helpers, `0` imports, `0` sorry/admit, `0` axioms via `#print axioms` on all 40 declarations, `0` warnings under `-j1 -DwarningAsError=true`, `0` ground filler, **`26/26` live semantic mutations killed** in isolated temporary directories).
- **Read-Only GigaLean Pins (`results/gigalean_pins.json`, `0` VBM writes):** **`5/5`** live HTTPS GET pins verified covering **`295` declarations** (`0` sorry, `0` axioms):
  - `leanprover-community/mathlib4`: `Mathlib/Algebra/Order/Ring/Defs.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `10` decls)
  - `leanprover-community/mathlib4`: `Mathlib/Algebra/Order/Field/Basic.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `139` decls)
  - `leanprover-community/mathlib4`: `Mathlib/LinearAlgebra/Matrix/PosDef.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `95` decls)
  - `ricfulop/fuzzy-null-cone-gravity`: `exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean` (`8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`, `15` decls)
  - `ricfulop/fuzzy-null-cone-gravity`: `exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean` (`8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`, `36` decls)
- **Dynamic Tamper Suite, AST Zero-Import Hygiene & Portability:** **`48`** live dynamic tamper kills verified in `assemble.py` and frozen `tests/test_gate.py` (plus AST zero-import hygiene test proving `verdict.py` and all independent solvers never import `reproduce.py` or Wave 56/58 modules, plus `4` integration tests in `tests/test_integrity.py` = **`58/58` pytest checks**). Lane (`exploratory/wave59_ab_bridge_codressed_scattering/`) and mirror (`artifacts/wave59-ab-bridge-codressed-scattering-2026-12-10/`) are byte-identical (`diff -rq` exit `0`) and verified offline in lane, mirror, and a disposable single-branch simulated squash clone bracketed by unrelated sibling commits.
