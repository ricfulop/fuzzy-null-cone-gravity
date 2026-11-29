# Wave 5 Track 2 Curated: Unitary UV Completion Bakeoff (U1, U2, U3) & Explicit 2-Loop Goroff–Sagnotti $I_3 = C^3$ Audit

**Date:** 2026-11-29  
**Read-Only Base Reference (`origin/main`):** `99f2ea6372c94074679ebbad6c190b5ede36b7d3` (verified via `git rev-parse origin/main`; `git status --short` clean; zero git working-tree modifications)  
**Untouched Upstream Directories (Read-Only Verified):**
- `track2-unitary-uv-and-2loop/` (SHA-256 unchanged: `unitary_uv_2loop_lab.py` `ed173780...`, `test_unitary_uv_2loop.py` `037d655f...`, `results_unitary_uv_2loop.json` `3916b565...`, `report.md` `e47896f6...`)
- `redteam-track2/` (untouched read-only audit baseline)  
**Compute Backend:** 100% local CPU (`uv` isolated Python 3.12 with `cvxpy` + `clarabel`, `sympy`, `mpmath`, `scipy`, `pytest`; `modal_launched = false`; `--modal` strictly gated behind CLI flag and verified via full `ast.walk(tree)` + local `decorate_only=True` check with zero cloud launches)  
**Production Wall Time (`results_unitary_uv_2loop_curated.json`):** **`61.25s`** (`61.2475s` at `n_max = 30`, `dps = 140`, `overall_pass = true`, `redteam_fixes = 12/12 FIXED`)  
**Deliverables Directory:** `paper2/verification/wave5_20261129/`
- `unitary_uv_2loop_curated_lab.py` — curated non-circular numerical, symbolic, and Clarabel cutting-plane SDP engine (`61.25s` local CPU production run)
- `test_unitary_uv_2loop_curated.py` — local CPU `pytest` suite (`20/20 passed, 0 skipped` under `uv` with Clarabel; `19 passed, 1 skipped` transparently skipping `test_clarabel_q_sdp_live` under bare system Python without `cvxpy`)
- `results_unitary_uv_2loop_curated.json` — full persisted ledger with explicit 12-item `redteam_fixes` (`RI-1`..`RI-7`, `M-1`..`M-5` all `"FIXED"`) and `"overall_pass": true`
- `report.md` — this curated report

---

## 0. Red-Team Audit Remediation Ledger (`12/12 FIXED` — `0 CRITICAL`, `7 REAL_ISSUE`, `5 MINOR`)

Every finding raised by the independent adversarial Red-Team Audit (`redteam-track2/`) has been resolved surgically with live numerical/symbolic verification in `unitary_uv_2loop_curated_lab.py` and `test_unitary_uv_2loop_curated.py`:

| ID | Red-Team Finding | Curated Remediation & Measured Proof (`results_unitary_uv_2loop_curated.json`) | Status |
| :--- | :--- | :--- | :---: |
| **`RI-1`** | False Heterotic tree-level $\alpha'^2 C^3$ claim (`True`) | Set `"tree_alpha_prime2_C3_present": False`. Added explicit complexified KLT 3-graviton check (`verify_klt_3pt_graviton_C3_selection`): $\lvert\mathcal{M}_3^{\mathrm{het}}(+++)\rvert = \lvert A_3^{\mathrm{super}}(+++) A_3^{\mathrm{bos}}(+++)\rvert = \mathbf{3.15\times 10^{-17}} = 0$ (Metsaev–Tseytlin 1987; Gross–Sloan 1987), $\lvert\mathcal{M}_3^{\mathrm{het}}(++,++,\phi)\rvert = \mathbf{0.4218} \neq 0$ (tree-level $\alpha' R_{\mathrm{GB}}^2$), contrasted against bosonic closed string $\lvert\mathcal{M}_3^{\mathrm{bos}}(+++)\rvert = \mathbf{0.1937} \neq 0$ (gauge inv. `3.43e-16`). | **`FIXED`** |
| **`RI-2`** | Under-sampled Clarabel `Q_SDP` (`-0.258` / `-1.66` dense violations) & $Q_{\mathrm{low}}\succeq 0$ contamination | Implemented dense cutting-plane Clarabel loop over $m^2 \in [1, 500], J \le 50$ (4,234 joint / 1,508 Legendre points, 6 rounds) + out-of-sample midpoint/high-$J$ check ($J \le 64$). Relaxed to $-c Q_{m1} \preceq Q_{\mathrm{low}} \preceq c Q_{m1}$ with exact moment-zeroing: **`g0_max = 100.3215`** (`0` dense viols, `worst_dense_slack = -1.97e-8`, `Tr(M_p4 Q_low) = -1.37e-17`, `Tr(M_p6 Q_low) = -3.63e-18`), **`g0_max_leg_only = 69.4333`** (`worst_dense_slack = +1.45e-11`), **`g2_max = 334.7530`** (`0` dense viols, `worst_dense_slack = -2.99e-8`, `Tr(M_p2 Q_low) = -5.32e-16`, `Tr(M_p6 Q_low) = +3.90e-16`). Cross-checked Phase 8A single-$Q$ (`34.65` / `106.91`) and symbolic $B_0$ $p^4$-coeffs (`Leg: +1/4, +13/4`; `Jac08 J=5: -19/4`). Both VS & Het sit strictly inside. | **`FIXED`** |
| **`RI-3`** | Circular projector Ward check & trivial $E_1(m^2/(\xi\Lambda^2))$ $\xi$-check | Replaced with 3 independent non-circular checks: (1) curved 4D active diffeomorphism $\Phi^*\bar g$ & $\bar g + \epsilon\mathcal{L}_\zeta\bar g$ via exact SymPy derivatives (`half_a2 err = 2.08e-15`, `K_s err = 3.54e-16`, Lie `3.43e-10`; non-covariant frame tamper fails at **`123.1%`**); (2) 4D 1-loop Goldberg graviton+FP ghost momentum integral via 24-cell $S^3$ 5-design (`grav_only = 7.35e-2`, `ghost_only = 2.43e-1`, **`grav+ghost = 1.82e-15`** = `4.04e13x` cancellation; wrong-sign ghost tamper `1.16e-1`); (3) exact $SO(5)$ York derivation of Barvinsky–Vilkovisky / KTT $\frac{1}{2}a_2(S^4,r=1;\xi) = 36\xi^2 - 60\xi + \frac{779}{15}$ verified against numerical $SO(5)$ eigenvalue sums (`max_err = 1.17e-7`) vs exact Ricci-flat $\frac{d}{d\xi}a_2 \equiv 0$. | **`FIXED`** |
| **`RI-4`** | Part 2D epistemic boundary, hardcoded `1.0` obstruction, tautological T7 | Labeled $\frac{209}{2880(4\pi)^4}$ explicitly as `QUOTED_LITERATURE_BENCHMARK` (listing derived audits vs uncomputed 2-loop tensor diagrams). Computed `field_redefinition_obstruction_ratio` live via physical-scale SVD/`lstsq`: **`1.000000`** on Ricci-flat (including Eguchi–Hanson & Schwarzschild), **`0.8317`** off-shell on curved 4D metrics (`1.56e-16` on positive Ricci-dependent control). Replaced T7 with live `lstsq` Ricci-absorption failure (`1.0` Ricci-flat, `0.9262` curved) + $D=6$ Lovelock counterexample (`max |I_2/I_3 - 1/2| = 7.022`). | **`FIXED`** |
| **`RI-5`** | Overclaimed `(U2, G3) = PASS` & loose `(U2, G7)` wording | Downgraded `(U2, G3)` to **`DOMAIN_LIMITED`** in both JSON and report (torus $\mathcal{F}$ gives IR $\tau_2 \to \infty$ structure, but matching pure-GR 1-loop logs requires SUSY breaking & light moduli decoupling). Tightened `(U2, G7)` to cite exact Siegel $\mathcal{F}_2$ UV-pinch excision ($\det\mathrm{Im}\,\Omega \ge 9/16$), Type II SUSY $C^3=0$, KLT $\mathcal{M}_3^{\mathrm{het}}(+++)=0$, and explicitly state that an explicit 4D non-SUSY genus-2 string amplitude is not computed. | **`FIXED`** |
| **`RI-6`** | Silent HiGHS fallback in pytest & hardcoded `0.0` slack | Replaced HiGHS fallback with signed rank-1 mixture LP computing actual dense UV slacks (`g0_max = 147.46`, `worst_dense_slack = -4.20e-14`; `g2_max = 567.48`, `worst_dense_slack = -2.70e-13`). Separated `test_clarabel_q_sdp_live` with `@pytest.mark.skipif(not lab.HAS_CVXPY, ...)`: `uv ... pytest` runs **20/20 PASSED (0 skipped)** while bare `pytest` transparently reports **19 passed, 1 skipped**. | **`FIXED`** |
| **`RI-7`** | Broken `--modal` nested decorator, Python 3.11 mismatch, shallow AST check | Lifted `_u2_high_n_sweep_worker` to module scope, added `serialized=True`, matched runtime `python_version=f"{major}.{minor}"`, configured `MODAL_PROFILE='ricfulop'`, verified locally with `decorate_only=True` (`decorated_ok=True`, `launched=False`). Upgraded pytest to walk the ENTIRE AST (`ast.walk(tree)` + parent map). | **`FIXED`** |
| **`M-1`** | Report wall-time (`27.20s`) vs persisted JSON (`26.95s`) drift | Recorded exact synchronized wall time **`61.25s`** (`61.2475s`) directly from `results_unitary_uv_2loop_curated.json`. | **`FIXED`** |
| **`M-2`** | 64-pt GL quadrature error (`1.79e-7`) on U1a UHP complex ghost poles & docstring typo | Refined both first-sheet UHP complex ghost poles with adaptive `mp.quad` (`dps=30`): amplitude pole `12.634139 + 3.873710i` (**`res = 9.90e-23`**) and propagator pole `12.698948 + 8.265523i` (**`res = 1.58e-30`**), both `< 1e-13`; fixed docstring factor to $e^{-(k^2+m^2)/\Lambda^2}$. | **`FIXED`** |
| **`M-3`** | Missing $\kappa^2$ in displayed $\Gamma_{\mathrm{div}}^{(2)}$ & `-0.5` Weyl sign | Restored $\kappa^2$ in displayed $\Gamma_{\mathrm{div}}^{(2)} = \frac{\kappa^2}{\epsilon}\frac{209}{2880(4\pi)^4}\int d^4x\sqrt{g}\,I_3$ and aligned MTW linearized Weyl prefactor to `+0.5` under $\partial_\mu \to +ik_\mu$ yielding $\mathcal{M}_3^{+++}/([12]^2[23]^2[31]^2) = \mathbf{+3/4}$ (noting `-3/4` under $\partial_\mu \to -ik_\mu$). | **`FIXED`** |
| **`M-4`** | Undocumented Heterotic $s \leftrightarrow u$ asymmetry & Jacobi comment mismatch | Quantified `Het_su_crossing_asymmetry_mmpp = 0.494517`, added explicit Phase 8A $S_3$-symmetry caveat (`phase8a_crossing_caveat`) on Heterotic placement, and aligned Jacobi comment with stripped $(1-p^2/m^2)^4$ code. | **`FIXED`** |
| **`M-5`** | Trivial T4 (negative $g_0$) & T2 (`math.exp(20.0)`) tampers | Upgraded T4 to a **positive-moments** negative-residue ghost (`[1.7, 1.645, 1.74325, 1.8350125]`, all $>1.6 > 0$, $\lambda_{\min}(H^{(0)}) = +0.0765 > 0$) rejected by Clarabel $H^{(1)} \succeq 0$ ($\lambda_{\min}(H^{(1)}) = -0.1410$, `dist = 0.1390`). Upgraded T2 to evaluate the actual flipped-sign Pius–Sen bubble `eval_u1a_bubble_flipped(-20.0)` (`Re = -11513.76`, acausal `Im = +0.01987`, `5.74e5x` causal QFT). | **`FIXED`** |

---

## Executive Summary & Strict Regulator Separation

Paper II v0.4 (`paper2/verification/wave4_20261129/covariant_pv_curated.py`) established a symmetry-preserving 1-loop covariant background-field higher-order Pauli–Villars + finite-rank 4D spectral EFT regulator valid strictly below $M_{\mathrm{PV}}$ ($E \ll M_{\mathrm{PV}} \ll \Lambda_{\mathrm{spec}}$), while explicitly documenting its two structural ceilings: (i) negative-weight Pauli–Villars ghosts ($c_r < 0$) violate unitarity above $s > 4M_{\mathrm{PV}}^2$, and (ii) pure 4D Einstein gravity requires an independent non-renormalizable counterterm $I_3 = C^3$ at two loops. Meanwhile, Paper I's archived fuzzy-sphere action $S_{\mathrm{FSG}}$ remains **retired/falsified** and strictly distinct from Paper II and all Wave 5 candidates.

| Candidate | Core Verdict | Sharp Quantitative Summary |
| :--- | :--- | :--- |
| **Paper I $S_{\mathrm{FSG}}$** | **`RETIRED / FALSIFIED`** | Preserved strictly separated; $U(1)$ symmetry in Eq. (A.1) kills $M_3$ and spin-2 poles, non-covariant Moyal phase breaks 4D Ward/Lorentz. |
| **Wave 4 PV EFT** | **`DOMAIN_LIMITED`** | `PASS` 1-loop covariant IR EFT ($E \ll M_{\mathrm{PV}}$, 't Hooft–Veltman err `9.99e-16`); **`FALSIFIED`** above $4M_{\mathrm{PV}}^2$ ($c_r < 0$ ghosts) and non-renormalizable at 2 loops ($I_3 = C^3$). |
| **U1: Entire-Function ($e^{-\Delta/\Lambda^2}$ / $s \ge 1/\Lambda^2$)** | **`FALSIFIED`** (Lorentzian UV) | `PASS` Euclidean 1-loop curved active diffeomorphism invariance (`2.08e-15`), 1-loop graviton+ghost Slavnov–Taylor cancellation (`1.82e-15`), exact $SO(5)$ $S^4$ $\xi\neq 1$ vs Ricci-flat $\xi$-independence, and IR $R^2/C^2/E_4$ logs (`5.55e-16`); **`FALSIFIED`** above $\Lambda$: U1a real-axis explosion $\mathrm{Re}\,\mathcal{B} = -9.45\times 10^9$ (`|M_0|/(16\pi/\beta) = 4.70\times 10^5 \gg 1` at $s=35\Lambda^2$) + adaptive-verified UHP complex ghost poles ($s/\Lambda^2 = 12.634139 + 3.873710i$, `res = 9.90e-23`); U1b imaginary-axis blowup `2.69e43` at $s = 10i\Lambda^2$, Cerulus–Martin violation (`22.39x`), and $g_2 = -1 < 0$ / Hankel $\det = -1/12 < 0$ outside Phase 8A. |
| **U2: Positive-Weight Linear-Regge / Modular** | **`PASS`** (Pert. On-Shell UV) / **`DOMAIN_LIMITED`** (G3 Pure-GR Logs & Non-Pert. 4D Off-Shell) | All spectral weights strictly $\ge 0$ through $n=30$ (`dps=140`) in $D=4$ Legendre $C_J^{(1/2)}$ & spin-2 Jacobi $P_{J-4}^{(0,8)}$ and $D=10$ $C_J^{(7/2)}$ (Type II VS & Heterotic MHV); optical theorem $>0$ (`5.27e-10`); Regge $\alpha_M = 1.3004 < 2$; KLT proves $\mathcal{M}_3^{\mathrm{het}}(+++)=0$ (no tree-level $C^3$, tree $\alpha' R_{\mathrm{GB}}^2$ only, vs bosonic tree $C^3$); Clarabel Hankel + contamination-free dense cutting-plane $Q$-SDP (`g0 <= 100.32`, `g2 <= 334.75`, `0` dense viols); modular $\mathcal{F}$ 1-loop & Siegel $\mathcal{F}_2$ 2-loop ($\det\mathrm{Im}\,\Omega \ge 9/16$). `DOMAIN_LIMITED` on pure-GR 1-loop logs (needs SUSY breaking & light moduli decoupling), $D=10$/compactification moduli, and non-perturbative 4D off-shell cavity embedding. |
| **U3: Holographic BMN / SYK Matrix QM Dual** | **`PASS`** (Dual QM) / **`DOMAIN_LIMITED` (`FALSIFIED` for 4D Flat Bulk)** | `PASS` exact positive-norm QM Hilbert space ($c_r = +1$, Hermiticity `0.0`, $U^\dagger U = I$ err `8.90e-16`, Phase 7B/8B/8C Page curve, Petz decoding, FDT `1.04e-14`, QNM damping `0.00032 -> 0.1005`); **`FALSIFIED`** as direct 4D asymptotically flat bulk: 2D SYK/JT has `0` Weyl components & `0` gravitons with exact Maldacena–Stanford gap $h_1 = 3.77354$ ($\ell_s/L_{\mathrm{AdS}} \approx 0.265$, failing HPPS sub-AdS locality), and finite-$N$ bosonic BMN lacks 4D $ISO(3,1)/\mathrm{BMS}_4$ Ward identities while lifting fuzzy $S^2_N$ by $O(N^3)$ at 1 loop. |

---

## 2A. Candidate U1: Ghost-Free Entire-Function ($e^{-\Delta/\Lambda^2}$ / Proper-Time $s \ge 1/\Lambda^2$) Regulator

### 1. Non-Circular Euclidean 4D 1-Loop Audits Below $\Lambda$ (`PASS`, `RI-3` Remediated)
Using the covariant background-field spin-2 fluctuation operator $\Delta^{(2)}[\bar g]$ ($10\times 10$) and spin-1 Faddeev–Popov ghost operator $\Delta^{(1)}[\bar g]$ ($4\times 4$) in 4D Euclidean signature with proper-time UV cutoff $s \ge 1/\Lambda^2$,
$$\Gamma^{(1)}_{\mathrm{U1}}[\bar g] = -\frac{1}{2}\int_{1/\Lambda^2}^{\infty}\frac{ds}{s}\,\mathrm{Tr}\!\left(e^{-s(\Delta^{(2)}[\bar g]+m_{\mathrm{IR}}^2)}\right) + \int_{1/\Lambda^2}^{\infty}\frac{ds}{s}\,\mathrm{Tr}\!\left(e^{-s(\Delta^{(1)}[\bar g]+m_{\mathrm{IR}}^2)}\right),$$
the independent curvature-tensor regression confirms Paper II v0.4's exact Seeley–DeWitt coefficients:
- $a_0^{\mathrm{net}} = 10 - 2\times 4 = \mathbf{2}$, $a_1^{\mathrm{net}}/R = \mathbf{-23/3}$ (`err = 8.88e-16`),
- $\frac{1}{2} a_2^{\mathrm{net}} = \mathbf{\frac{53}{90} E_4 + \frac{7}{20} R_{\mu\nu}^2 + \frac{1}{120} R^2}$ (`max_err = 5.55e-16`), equivalently $\mathbf{\frac{149}{360} E_4 + \frac{7}{40} C^2 + \frac{1}{8} R^2}$ (`max_err = 1.11e-15`),
- Proper-time cutoff integral $\int_{1/\Lambda^2}^\infty \frac{ds}{s} e^{-s m_{\mathrm{IR}}^2} = E_1(m_{\mathrm{IR}}^2/\Lambda^2)$ matches exact `mpmath.e1` to `2.34e-13`.

Replacing the circular flat-space projector checks flagged by `RI-3`, we execute three genuinely non-circular Euclidean symmetry and gauge-parameter audits:
1. **Curved 4D Active Diffeomorphism Invariance (`_compute_curved_diff_invariance_audit`):** Evaluating exact SymPy analytical Christoffel/Riemann/Ricci/Weyl tensors on a curved off-diagonal 4D metric $\bar g(x)$ and its pullback $\tilde g = \Phi^*\bar g$ under a nonlinear diffeomorphism $\Phi$ across 4 test points yields:
   - Finite active diffeomorphism invariance of local heat-kernel densities: `a_1` rel err **`1.62e-14`**, $\frac{1}{2}a_2$ rel err **`2.08e-15`**, regulated heat-kernel density $K(s; x)$ rel err **`3.54e-16`**, and volume-weighted $\sqrt{g}\,K(s)$ rel err **`3.78e-16`**.
   - Infinitesimal Lie-derivative Ward identity $\delta_\zeta(\frac{1}{2}a_2) = \mathcal{L}_\zeta(\frac{1}{2}a_2)$: rel err **`3.43e-10`**.
   - **Non-covariant frame tamper** (breaking covariance by omitting off-diagonal coordinate coupling): fails loudly with `a_1` err **`34.6%`** and `a_2` err **`123.1%`**.
2. **Explicit 4D 1-Loop Graviton + Faddeev–Popov Ghost Momentum Integral (`_compute_1loop_graviton_ghost_momentum_integral`):** Using the Goldberg variable $\tilde g^{\mu\nu} = \sqrt{g}\,g^{\mu\nu} = \delta^{\mu\nu} + \phi^{\mu\nu}$ in harmonic gauge, we assemble the full 3-graviton vertex $V_3$ and ghost-graviton vertex directly from the Einstein–Hilbert expansion and integrate the proper-time regulated 1-loop self-energy over $S^3$ via an exact 24-cell spherical 5-design:
   - Tree-level nonlinear 3-graviton diffeomorphism Ward identity: **`2.93e-15`**.
   - Exact 1-loop Capper–Leibbrandt–Ramón Medrano Slavnov–Taylor identity $k_\mu k_\rho (D\Pi D)^{\mu\nu,\rho\sigma} = 0$: graviton loop alone violates transversality by **`7.345e-2`**, FP ghost loop alone violates by **`2.426e-1`**, and their covariant sum cancels to **`1.817e-15`** (a **`4.04e13x`** longitudinal cancellation!).
   - **Gauge-breaking tamper** (flipping the FP ghost fermionic minus sign): fails loudly with residual **`1.158e-1`**.
3. **Explicit $\xi \neq 1$ Curvature Audit on Round $S^4$ vs Ricci-Flat Geometries (`_compute_s4_vs_ricciflat_xi_curvature_audit`):** Performing an exact symbolic $SO(5)$ York decomposition of the 1-parameter harmonic gauge family $\Delta[\xi]$ on an Einstein background $R_{\mu\nu} = \Lambda_E g_{\mu\nu}$ proves:
   - Exact on-shell CC Einstein gauge invariance ($M_{\mathrm{EH}} v_{\mathrm{gauge}} \equiv 0$) and Landau-gauge ($\xi=0$) operator match to the FP ghost spectra ($\Delta_1 - 3$, $\Delta_0 - 6$).
   - **Exact Ricci-flat ($\Lambda_E = 0 \implies R_{\mu\nu} = 0$) $\xi$-independence:** $\frac{d}{d\xi}\big(\frac{1}{2}a_2\big)\big|_{R_{\mu\nu}=0} \equiv \mathbf{0}$ identically (all $\xi$-shifts multiply $\Lambda_E$).
   - **Explicit off-shell $S^4$ ($r=1, \Lambda_E = 3$) Barvinsky–Vilkovisky / Kallosh–Tarasov–Tyutin shift:**
     $$\frac{1}{2} a_2(S^4, r=1; \xi) = 36\xi^2 - 60\xi + \frac{779}{15} = \frac{419}{15} + 12(\xi - 1) + 36(\xi - 1)^2, \qquad B_4^{\mathrm{net}}(S^4; \xi) = \frac{419}{90} + 2(\xi - 1) + 6(\xi - 1)^2.$$
     Independent numerical $SO(5)$ eigenvalue sums ($\ell_{\max} = 450$, heat-kernel Richardson extraction) match the exact analytical $\Delta B_4(\xi) = 2(\xi-1)+6(\xi-1)^2$ across $\xi \in \{0.5, 1.0, 2.0, 4.0\}$ (`0.5, 0.0, 8.0, 60.0`) to **`max_err = 1.17e-7`** (`half_a2(S^4; xi) = 30.933, 27.933, 75.933, 387.933`), confirming strong off-shell $\xi$-dependence per the Nielsen identity contrasted with exact on-shell Ricci-flat invariance.
   - Flat-space Barnes–Rivers completeness (`5.28e-16`), DeWitt identity at $\xi=1$ (`1.49e-15`), and TT propagator $\xi$-independence (`2.43e-16`) also hold to machine precision.

### 2. Lorentzian Stress-Test Above $\Lambda$ (**`FALSIFIED`**, `M-2` Remediated)
1. **U1a ($e^{-(k^2+m^2)/\Lambda^2}$ / Schwinger proper-time $s_i \ge 1/\Lambda^2$) — Exact Pius–Sen Analytic Continuation:**
   $$\mathcal{B}_{\mathrm{U1a}}(-s - i0^+) = \frac{1}{(4\pi)^2} \int_0^1 dx\, E_1\!\left(\frac{m^2 - x(1-x)(s + i0^+)}{\Lambda^2 \min(x, 1-x)}\right).$$
   At $m/\Lambda = 0.1$, $\lambda = 0.05$:
   - Cutkosky imaginary part matches $\frac{1}{16\pi}\sqrt{1 - 4m^2/s}$ to **`2.25e-16`**, while $\mathrm{Re}\,\mathcal{B}_{\mathrm{U1a}}$ explodes on the real timelike axis from `+1.755e-2` ($s=0.1\Lambda^2$) to **`-1.151e+4`** ($s=20\Lambda^2$) and **`-9.446e+9`** ($s=35\Lambda^2$, `3.067e11x` causal QFT), breaking the partial-wave unitarity circle $|\mathcal{M}_0|/(16\pi/\beta)$ by **`4.696e+5x`**.
   - **Adaptive `mp.quad` (`dps=30`) First-Sheet UHP Complex Ghost Poles (`M-2` fix):**
     - Resummed amplitude $1 - \lambda \mathcal{B}_{\mathrm{U1a}}(s) = 0$: **$s/\Lambda^2 = 12.634138928 + 3.873709609\,i$** (adaptive `mp.quad` residual **`9.90e-23`** $< 10^{-13}$).
     - Dressed propagator $(-s + m^2) - g^2 \mathcal{B}_{\mathrm{U1a}}(s) = 0$: **$s/\Lambda^2 = 12.698947853 + 8.265522820\,i$** (adaptive `mp.quad` residual **`1.58e-30`** $< 10^{-13}$).
   - **Negative UV Moments:** $c_1^{\mathrm{UV}} = -4.749\times 10^{-3}, \dots, c_6^{\mathrm{UV}} = -4.155\times 10^{-7}$ are all strictly negative.
   - **Sign-Flip No-Escape (`M-5`):** Flipping the exponent to $e^{+(k^2+m^2)/\Lambda^2}$ produces the actual flipped Pius–Sen spacelike bubble $\mathcal{B}_{\mathrm{U1a}}^{\mathrm{flipped}}(t=-20\Lambda^2) = \mathbf{-11513.76 + 0.01987\,i}$ (`5.74e+5x` causal QFT, with acausal spacelike imaginary part).
2. **U1b ($e^{-(p^2/\Lambda^2)^2}$ / $e^{-(s^2+t^2+u^2)/(2\Lambda^4)}$):** Super-exponential blowup **`2.688e+43`** at $s=10i\Lambda^2$ (crossing factor `2.457e+43`), upper-arc divergence **`2.510e+13`** at $R=6\Lambda^2$, Cerulus–Martin violation **`22.39x`** at $s=20\Lambda^2$, $g_2 = -1 < 0$, and $2\times 2$ Hankel determinant `-1/12` ($\lambda_{\min}(H^{(0)}) = -0.06752$, Clarabel cone distance `0.07727`).
3. **U1c ($e^{-(s+t+u)/\Lambda^2}$):** Identically **`1.000000`** on massless on-shell kinematics $s+t+u = 0$ (zero UV regulation).

**Verdict for U1:** **`FALSIFIED`** as a unitary Lorentzian UV completion above $\Lambda$.

---

## 2B. Candidate U2: Positive-Weight Linear-Regge / String-Inspired / Modular UV Completion

### 1. KLT 3-Graviton $C^3$ Selection Theorem (`RI-1` Fixed)
Evaluating explicit complexified 4D massless 3-point amplitudes ($\lambda_1=\lambda_2=\lambda_3$, $\langle ij\rangle=0$, $[ij]\neq 0$) proves from first principles via Kawai–Lewellen–Tye factorization $\mathcal{M}_3 = A_3^L A_3^R$:
- **Open superstring:** $\lvert A_3^{\mathrm{super}}(+++)\rvert = \mathbf{7.16\times 10^{-17}} = 0$ (gauge inv. `3.16e-18`), forbidding $\alpha' F^3$.
- **Open bosonic string:** $\lvert A_3^{\mathrm{bos}}(+++)\rvert = \mathbf{0.4401} \neq 0$ (gauge inv. `3.43e-16`), carrying $\alpha' F^3 \propto [12][23][31]$.
- **Type II closed superstring:** $\lvert\mathcal{M}_3^{\mathrm{TypeII}}(+++)\rvert = \mathbf{5.13\times 10^{-33}} = 0$ (`typeII_tree_C3_present = False`).
- **Heterotic closed string:** $\lvert\mathcal{M}_3^{\mathrm{het}}(+++)\rvert = \lvert A_3^{\mathrm{super}}(+++) A_3^{\mathrm{bos}}(+++)\rvert = \mathbf{3.15\times 10^{-17}} = 0$ (**`tree_alpha_prime2_C3_present = False`**, Metsaev–Tseytlin 1987 / Gross–Sloan 1987). Meanwhile, the dilaton–graviton–graviton coupling $\lvert\mathcal{M}_3^{\mathrm{het}}(++,++,\phi)\rvert = \lvert A_3^{\mathrm{super}}(++-) A_3^{\mathrm{bos}}(+++)\rvert = \mathbf{0.4218} \neq 0$ ($\mathcal{M}_3^{\mathrm{het}}(++,++,\phi)/[12]^4 = \mathbf{+1/8}$) confirms **tree-level $\alpha' R_{\mathrm{GB}}^2$**.
- **Bosonic closed string:** $\lvert\mathcal{M}_3^{\mathrm{bos}}(+++)\rvert = \lvert A_3^{\mathrm{bos}}(+++)\rvert^2 = \mathbf{0.1937} \neq 0$ ($\mathcal{M}_3^{\mathrm{bos}}(+++)/([12]^2[23]^2[31]^2) = \mathbf{+1/32}$), confirming **tree-level $\alpha'^2 C^3$**. In non-SUSY loop-level string compactifications, $C^3$ is absorbed into finite $\alpha'^2$ threshold corrections.

### 2. Partial-Wave Spectral Positivity, Crossing & Regge Bound (`n = 1..30`, `dps = 140`, `M-4` Remediated)
- **Wigner-$d^J_{4,4}$ $SU(2)$ verification:** `max_err = 1.60e-15`.
- **Zero negative spectral weights across $n=1\dots 30$:**
  - Open superstring KLT: `PASS` $D=4,6,8,10$ ($D_{\mathrm{crit}}=10$); fails $D=11$ at `n=3, J=0` (`-1/240 = -4.167e-3`).
  - Closed Type II VS: `PASS` $D=4$ Legendre (`min = +1.090e-13`, odd-spin err `0.0`), $D=4$ spin-2 Jacobi $P_{J-4}^{(0,8)}$ (`min = +5.687e-16`), $D=10$ (`+9.706e-19`), $D \le 23$; fails $D=24$ at `n=4, J=4` (`-1.319e-7`).
  - Closed Heterotic MHV: `PASS` $D=4$ Legendre (`+2.012e-13`), $D=10$ (`+1.622e-18`), $D=4$ Jacobi $P_{J-4}^{(0,8)}$ (`+1.763e-14`).
- **Crossing, Optical Theorem & Regge Bound:** $F_{\mathrm{VS}}$ $S_3$ crossing err **`0.0`**; Heterotic $t\leftrightarrow u$ / $F^{--++} \leftrightarrow F^{-+-+}$ crossing err **`1.02e-61`**; explicit Heterotic $s\leftrightarrow u$ asymmetry **`Het_su_crossing_asymmetry_mmpp = 0.494517`** (`M-4`); smeared optical theorem $\mathrm{Im}\,F_{\mathrm{VS}}^{\mathrm{reg}}(s+i\gamma, 0) > 0$ at all 12 points matching the positive-weight pole sum to **`5.27e-10`**; Regge exponent $\alpha_M = \mathbf{1.30035}$ vs exact $1.30000 < 2.0$.

### 3. Refined Contamination-Free Clarabel Cutting-Plane $Q$-SDPs & Phase 8A Reconciliation (`RI-2`, `RI-6`, `M-4`)
- **Paper II Einstein–Hilbert IR Match:** `1.25e-18`; $B_{-1}(p^2=0.5)$ sum rule err `5.99e-6`.
- **Clarabel Hankel / Hausdorff Moment Cone ($H^{(0)} \succeq 0, H^{(1)} \succeq 0$):**
  - Type II VS `(2.4041, 2.0739, 2.0167, 2.0040)`: `CLARABEL optimal`, $\lambda_{\min}(H^{(0)}) = +0.1275$, $\lambda_{\min}(H^{(1)}) = +2.708\times 10^{-3}$, cone distance **`4.93e-9`** (`inside = True`).
  - Heterotic MHV `(3.4041, 3.0739, 3.0167, 3.0040)`: `CLARABEL optimal`, $\lambda_{\min}(H^{(0)}) = +0.1305$, $\lambda_{\min}(H^{(1)}) = +2.708\times 10^{-3}$, cone distance **`2.28e-9`** (`inside = True`).
  - U1b Control ($1-e^{-s^2}$): `CLARABEL optimal`, strictly **outside** (`distance = 0.07727`).
- **Contamination-Free Dense Cutting-Plane Clarabel $Q$-SDPs ($p_{\mathrm{ir}} = 0.01$):**
  Relaxing $Q_{\mathrm{low}} \succeq 0$ to $-c_{\mathrm{asymp}} Q_{m1} \preceq Q_{\mathrm{low}} \preceq c_{\mathrm{asymp}} Q_{m1}$ allows signed $B_0(p^2)/B_2(p^2)$ smearing functionals that **exact-zero** subleading Wilson contaminations while iterating a dense cutting-plane loop over $m^2 \in [1, 500], J \le 50$ (`4,234` joint / `1,508` Legendre UV points) until `worst_dense_slack >= -1e-6`:

  | Refined Clarabel Cutting-Plane Q-SDP | Status | Upper Bound | Rounds / Active | Dense Viols | Worst Dense Slack | Worst OOS Slack ($J \le 64$) | Zeroed Contamination Moments |
  | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
  | **`g0_max`** (Joint Leg + Jac08, $c=4$) | `optimal` | **`100.3215`** | `6` / `633` | **`0`** / `4234` | **`-1.97e-8`** | `-6.63e-5` | `Tr(M_p4 Q_low) = -1.37e-17`, `Tr(M_p6 Q_low) = -3.63e-18`, `Tr(M_p8 Q_low) = +1.09e-3` |
  | **`g0_max_leg_only`** (Leg only, $c=4$) | `optimal` | **`69.4333`** | `6` / `296` | **`0`** / `1508` | **`+1.45e-11`** | `-1.36e-5` | `Tr(M_p4 Q_low) = +3.58e-16`, `Tr(M_p6 Q_low) = -1.97e-16`, `Tr(M_p8 Q_low) = +1.36e-2` |
  | **`g2_max`** ($B_2$ Joint Leg + Jac08, $c=16$) | `optimal` | **`334.7530`** | `6` / `611` | **`0`** / `4234` | **`-2.99e-8`** | `-6.96e-4` | `Tr(M_p2 Q_low) = -5.32e-16`, `Tr(M_p6 Q_low) = +3.90e-16`, `Tr(M_p4 Q_low) = -3.70e-12` |

- **Phase 8A Single-$Q$ Cross-Check & $B_0$ vs $B_2$ Mechanism:**
  - Single-$Q$ + polynomial $B_0$ cross-check yields `g0_max_leg_only = 34.65` and `g0_max_joint_jac08 = 106.91` (confirming our $Q_{m1}, Q_{\mathrm{low}}$ cutting-plane joint bound `100.32` is actually tighter than the 6-term polynomial $B_0$ formulation).
  - Exact SymPy series expansion of $B_0(p^2)$ confirms why Phase 8A's $B_0$-only polygon (`g0 <= 41.055`, `g2 in [-1.216, 509.56]`) differs from our $B_2(p^2)$ bound: in $B_0(p^2) = g_0 + \frac{3}{4} p^4 g_2 - \frac{1}{4} p^6 g_3 + \dots$, $g_2$ is suppressed by $\frac{3}{4} p^4$ (inflating $g_{2,\max}$ to `509.56`), and the $J=5$ spin-2 Jacobi polynomial has **negative $p^4$ coefficient `-19/4`** (vs positive `+1/4, +13/4` for Legendre $J=0, 2$), permitting $g_2 \ge -1.216$. Isolating $g_2$ directly at $O(p^0)$ in $B_2(p^2)$ with zeroed $g_3, g_5$ tightens the contamination-free upper bound to **`334.75`**.
- **Placement & `M-4` Caveat:** Type II VS `(2.4041, 2.0739)` sits strictly inside all refined Clarabel $Q$-SDPs and all 24 Phase 8A Legendre (`max_viol = -2.074`) and Joint-Jacobi (`-2.404`) halfspaces. Heterotic MHV `(3.4041, 3.0739)` likewise sits inside all bounds, with the explicit `M-4` caveat that because $F_{\mathrm{het}}^{--++}$ carries a $-1/s$ dilaton-$R^2$ pole and breaks $s \leftrightarrow u$ crossing (`asymmetry = 0.4945`), its placement inside Phase 8A's $S_3$-symmetric pure-$R^4$ polygons is illustrative, whereas its Clarabel Hankel cone membership and $D=4/D=10$ partial-wave positivity are exact. U1b `(0, -1)` and `(-1, -1)` are strictly excluded (`+0.966` to `+1.414`).
- **SciPy HiGHS Fallback (`RI-6`):** When `cvxpy`/`clarabel` are absent (e.g., bare system Python), the signed rank-1 mixture HiGHS fallback solves cleanly to `optimal` with `0` dense violations and real computed slacks (`g0_max = 147.46`, `worst_dense_slack = -4.20e-14`; `g2_max = 567.48`, `worst_dense_slack = -2.70e-13`), providing a genuine outer approximation without any hardcoded `0.0` slack.

### 4. Fundamental Modular Domain $\mathcal{F}$ 1-Loop Torus Finiteness & `RI-5` Scope Honesty
- Numerical 2D Gauss–Legendre integration over $\mathcal{F}$ ($\tau_2 \ge \sqrt{3}/2$) reproduces $\mathrm{Vol}(\mathcal{F}) = \frac{\pi}{3} = \mathbf{1.0471975511965974}$ (`abs_err = 2.22e-16`), exact Narain $SL(2,\mathbb{Z})$ invariance ($T$: `0.0`, $S$: `1.60e-16`) and $T$-duality (`1.61e-16`), and finite torus integrals (`I_F_log = 2.7248`, `I_F_quartic = 0.5108`, `I_F_narain = 1.5295`) vs `9549x` strip volume and `9.79e7x` quartic divergence at $\epsilon = 10^{-4}$.
- **`RI-5` Honesty on G3:** While $\mathcal{F}$ removes the UV region $\tau_2 \to 0$ and reproduces IR $\tau_2 \to \infty$ asymptotics structurally, matching pure-GR's 1-loop logs (`53/90, 7/20, 1/120`) requires SUSY breaking and decoupling of extra light string/KK moduli (Type II on $T^6$ has zero 1-loop $a_2$, and Heterotic $\alpha' R_{\mathrm{GB}}^2$ is tree-level). Accordingly, **`(U2, G3)` is rated `DOMAIN_LIMITED`**.

---

## 2C. Candidate U3: Holographic BMN / SYK Matrix Quantum Mechanics Dual (Phase 7B / 8B / 8C)

- **Dual Quantum-Mechanical Sector (`PASS`):** Live $N=8$ $q=4$ SYK diagonalization confirms `clifford_err = 8.88e-16`, `hermiticity_err = 0.0`, positive norms ($c_r = +1$), unitary evolution $\|U^\dagger U - I\| = \mathbf{8.90\times 10^{-16}}$, positive spectral weights, and positive von Neumann entropy. Read-only Phase 7B/8B/8C audit confirms Lean 4 QEC (`13` theorems, `0` sorry), PSSY Page curve (`mp_err = 1.13e-13`), Petz recovery (`2.56e-12`), MSS bound $\lambda_L/(2\pi T) \le 0.7433 < 1$, traversable wormhole unitarity (`2.22e-16`), microscopic FDT (`1.04e-14`), and monotonic QNM damping (`0.000317 -> 0.1005`).
- **4D Asymptotically Flat Bulk & Sub-AdS Locality Obstructions (`DOMAIN_LIMITED` / `FALSIFIED` for 4D Flat Bulk):** 2D SYK/JT has **`0`** independent Weyl components and **`0`** propagating graviton polarizations (vs `10` and `2` in 4D); the exact Maldacena–Stanford bulk tower gap is $h_1 = \mathbf{3.773536} = O(1)$ (`schwarzian_h2_err = 2.22e-16`), giving $\ell_s/L_{\mathrm{AdS}} \approx 0.2650$ and violating HPPS sub-AdS locality ($\Delta_{\mathrm{gap}} \gg 1$); $(0+1)$D bosonic BMN lacks 4D $ISO(3,1)/\mathrm{BMS}_4$ Ward identities, lifts fuzzy $S^2_N$ by $O(N^3)$ at 1 loop, and exhibits the $O(8)/SU(3)$ coset obstruction.

---

## 2D. Explicit 2-Loop Goroff–Sagnotti $I_3 = C^3$ Audit (`RI-4` & `M-3` Remediated)

### 1. Explicit Epistemic Boundary (`RI-4`)
- **Derived & audited live in this script:** Exact symbolic & numerical $I_3 = C^3$ across 7 geometry families (`D=3`, $S^4$, conformally flat, pp-wave, Schwarzschild, Eguchi–Hanson, and 20 random Petrov Type I Weyl tensors); exact 4D Lovelock identity $I_2 = \frac{1}{2} I_3$ vs live $D=6$ counterexamples; exact 4D off-shell $G^{\mu\nu} X_{\mu\nu}$ trace reduction of all 6 Ricci-dependent dim-6 invariants; live SVD/`lstsq` field-redefinition obstruction regression; exact complexified 3-graviton on-shell matrix element $\mathcal{M}_3^{+++}(C^3)$ & $\mathcal{M}_3^{++-}(C^3)=0$; and the genus-2 Siegel $\mathcal{F}_2$ Minkowski bound $\det\mathrm{Im}\,\Omega \ge 9/16$.
- **Quoted Literature Benchmark (NOT computed from scratch in this script):** The numerical 2-loop tensor Feynman/worldline diagram coefficient $\frac{209}{2880(4\pi)^4} = 2.91014308\times 10^{-6}$ is explicitly tagged `provenance_epistemic_status = "QUOTED_LITERATURE_BENCHMARK"` (Goroff & Sagnotti 1985/1986; van de Ven 1992).

### 2. Geometry Audit, Live `lstsq` Obstruction, $D=6$ Lovelock & On-Shell $\mathcal{M}_3^{+++}(C^3)$ (`M-3`)
- **Exact Symbolic Geometries:** $I_3 \equiv 0$ on $D=3$ curved, $S^4$ ($R=12/a_s^2$), conformally flat, and Ricci-flat Petrov Type N pp-wave; $I_3 = \frac{96 M^3}{r^9}$ on Schwarzschild (`0.1875` at $r=2M$, $I_2/I_3 = 1/2$); $I_3 = \frac{3072 a^{12}}{r^{18}}$ on smooth complete Ricci-flat Eguchi–Hanson ($\chi_{\mathrm{bulk}} = 3/2$, global integral $\int_{\mathrm{EH}} d^4x\sqrt{g}\,I_3 = \frac{1536\pi^2}{7 a^2} = \frac{2165.673194}{a^2}$, quad rel err **`2.10e-16`**); 20 random Petrov Type I 4D Weyl tensors give $|I_3| \in [0.2818, 67.069]$ with $I_2 = \frac{1}{2} I_3$ to **`4.27e-14`**.
- **Live $D=6$ Lovelock Counterexample (`RI-4`):** Evaluating 8 random 6D Weyl tensors yields $I_2/I_3 \in [-1.130, +0.968]$ (`max |I_2/I_3 - 1/2| = 1.630`; `7.022` in Tamper T7), proving $I_2 = \frac{1}{2} I_3$ is strictly 4D-specific.
- **Live Off-Shell Trace Reduction & SVD/`lstsq` Obstruction (`RI-4`):** Exact 4D off-shell $G^{\mu\nu} X_{\mu\nu}$ factorization of all 6 Ricci-dependent dim-6 invariants holds to **`4.03e-15`**. Regressing $I_3$ live against all 6 Ricci-dependent invariants yields:
  - Positive non-circular control (Ricci-dependent dim-6 target): residual **`1.56e-16`**.
  - Generic curved 4D metrics (off-shell): residual **`0.8317`** (`0.9262` on T7 seed).
  - Ricci-flat 4D geometries (Petrov Type I + Schwarzschild + Eguchi–Hanson): **`field_redefinition_obstruction_ratio = 1.000000`** (100% unabsorbable by local metric field redefinitions!).
- **Displayed 2-Loop Counterterm (`M-3`):** In $d = 4 - \epsilon$ with explicit $\kappa^2$ (`[\kappa^2]=M^{-2}`, `[\int\sqrt{g}\,I_3]=M^2`),
  $$\Gamma_{\mathrm{div}}^{(2)} = \frac{\kappa^2}{\epsilon} \frac{209}{2880 (4\pi)^4} \int d^4x\sqrt{g}\, I_3 \qquad \left(\text{factor } \tfrac{1}{2} \text{ in } d = 4 - 2\varepsilon\right).$$
- **Exact On-Shell 3-Graviton Matrix Element (`M-3` Aligned):** Using MTW linearized Riemann with $\partial_\mu \to +ik_\mu$ (`+0.5` prefactor), $\mathcal{M}_3^{+++}(C^3) / ([12]^2[23]^2[31]^2) = \mathbf{+3/4}$ (`0.7500000000000022 + 6.28e-16i`, spinor-helicity scaling err `1.14e-14`; `-3/4` under $\partial_\mu \to -ik_\mu$), $\lvert\mathcal{M}_3^{++-}(C^3)\rvert = \mathbf{2.16\times 10^{-16}}$, and pure-gauge Ward shift err **`9.55e-17`**.
- **Genus-2 Siegel Fundamental Domain $\mathcal{F}_2$ (`RI-5`):** Minkowski reduction enforces $\det\mathrm{Im}\,\Omega \ge \mathbf{9/16 = 0.5625}$ (product corner `0.75`), excising short proper-time UV pinches ($\det\mathrm{Im}\,\Omega \to 0$). Type II SUSY gives $C^3 = 0$ and KLT gives $\mathcal{M}_3^{\mathrm{het}}(+++) = 0$; an explicit 4D non-SUSY genus-2 string amplitude is not computed here (`explicit_4d_non_susy_genus2_amplitude_computed = False`).

---

## 2E. Honest 8-Gate Verdict Matrix & 8 Non-Circular Adversarial Tampers

### 1. 8-Gate Comparison Matrix Across All Five Models (`RI-5` Updated)

| Gate | Paper I $S_{\mathrm{FSG}}$ (retired) | Wave 4 PV EFT | U1 Entire-Function | U2 Linear-Regge / Modular | U3 BMN / SYK Dual |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **G1: 4D Diff / Ward / BRST** | **`FALSIFIED`** (non-covariant Moyal) | **`PASS`** ($E\ll M_{\mathrm{PV}}$; `<=1e-12` cont., `~1e-8` $P_R$) | **`PASS`** (Eucl. curved active-diff `2.08e-15`, 1L grav+ghost ST `1.82e-15`, Ricci-flat $\xi$-indep vs $S^4$ KTT shift) | **`PASS`** (on-shell $S_3$ err `0.0`) | **`FALSIFIED`** (4D flat); `PASS` (1D $SU(N)$) |
| **G2: 4D Lorentz & GR Tree** | **`FALSIFIED`** ($U(1)$ kills $M_3$ & poles) | **`PASS`** (KLT/ADM/BS `<=4.75e-14`, `|beta|~0.60`) | **`DOMAIN_LIMITED`** (IR ok; UV $e^{-p^2}$ blows up, $e^{-(s+t+u)}=1$) | **`PASS`** (IR $1/(stu)$ match `1.25e-18`) | **`FALSIFIED`** (2D SYK `0` Weyl/`0` gravitons; no 4D $S$-matrix) |
| **G3: 1L IR Logs ($R^2,C^2,E_4$)** | **`FALSIFIED`** (non-covariant cutoff) | **`PASS`** (tHV `53/90, 7/20, 1/120`, err `9.99e-16`) | **`PASS`** (Eucl. $s\ge 1/\Lambda^2$ tHV err `5.55e-16`) | **`DOMAIN_LIMITED`** (torus $\mathcal{F}$ IR $\tau_2\to\infty$ structural; pure-GR logs need SUSY breaking & light moduli decoupling) | **`FALSIFIED`** (no 4D local $C^2/E_4$) |
| **G4: UV Unitarity ($c_r > 0$)** | **`DOMAIN_LIMITED`** (Eucl. lattice only) | **`FALSIFIED`** ($s>4M_{\mathrm{PV}}^2$, $c_r<0$ ghosts) | **`FALSIFIED`** (`|M_0|/(16pi/beta)=4.70e5`, UHP ghost poles `res=9.90e-23`) | **`PASS`** ($D\le 10$ open; $D=4$ $P_J, P_{J-4}^{(0,8)} \ge 0$, $n\le 30$) | **`PASS`** (QM Hilbert $c_r=+1$, $U^\dagger U=I$ err `8.90e-16`) |
| **G5: Lorentzian Causality / Disp.** | **`FALSIFIED`** | **`DOMAIN_LIMITED`** (causal below $M_{\mathrm{PV}}$ only) | **`FALSIFIED`** (U1a `Re B=-9.45e9`; U1b `2.69e43` at $10i$; CM `22.39x`) | **`PASS`** (`Im M(s+ig,0)>0`; Regge $\alpha_M=1.3004 < 2$) | **`DOMAIN_LIMITED`** (`PASS` 1D FDT/MSS; `FALSIFIED` 4D $S$-matrix) |
| **G6: Phase 8A EFT-Hedron SDP** | **`FALSIFIED`** | **`DOMAIN_LIMITED`** (IR EFT only) | **`FALSIFIED`** ($g_2=-1<0$, Hankel `-0.0675`, SDP excluded) | **`PASS`** (VS & Het strictly inside clean cutting-plane Clarabel $Q$-SDPs `g0<=100.32`, `g2<=334.75`, Hankel cone & Phase 8A [Het $s\leftrightarrow u$ caveat]) | **`DOMAIN_LIMITED`** (SYK $h_1=3.7735$, violates HPPS locality) |
| **G7: 2-Loop $I_3=C^3$ & UV Finite** | **`FALSIFIED`** | **`FALSIFIED`** (non-renorm. $\frac{209}{2880}I_3$) | **`FALSIFIED`** (Lorentzian essential singularity) | **`PASS`** (1L $\mathrm{Vol}(\mathcal{F})=\pi/3$, exact 2L $\mathcal{F}_2$ $\det\mathrm{Im}\,\Omega\ge 9/16$, Type II $C^3=0$ & KLT $\mathcal{M}_3^{\mathrm{het}}(+++)=0$; 4D non-SUSY genus-2 amplitude not computed) | **`DOMAIN_LIMITED`** (finite QM, not 4D $C^3$) |
| **G8: Non-Pert. 4D Off-Shell / BH** | **`FALSIFIED`** (retired) | **`FALSIFIED`** (1-loop pert. EFT only) | **`FALSIFIED`** | **`DOMAIN_LIMITED`** (pert. on-shell; $D=10$/moduli/cavity open) | **`DOMAIN_LIMITED`** (`PASS` QM BH/Page/QNM; `FALSIFIED` 4D flat bulk) |
| **Overall Verdict** | **`RETIRED / FALSIFIED`** | **`DOMAIN_LIMITED`** (IR EFT $E\ll M_{\mathrm{PV}}$) | **`FALSIFIED`** (Lorentzian UV) | **`PASS`** (Pert. On-Shell UV) / **`DOMAIN_LIMITED`** (G3 Pure-GR Logs & 4D Off-Shell) | **`PASS`** (Dual QM) / **`DOMAIN_LIMITED`** (`FALSIFIED` 4D Flat) |

### 2. Non-Circular Adversarial Tamper Probes (`8/8` Failed Decisively)

| Tamper | Mutated Physics / Gate | Measured Loud Failure | Status |
| :--- | :--- | :--- | :---: |
| **T1** | Drop spin-1 FP ghost from U1 Euclidean heat kernel | $a_0: 2 \to 10$ (`400%` err); $R^2$ coeff: $1/120 \to 7/24$ (**`3400%` err**) | **`FAILED LOUDLY`** |
| **T2 (`M-5`)** | Evaluate actual flipped-sign Pius–Sen bubble `B_U1a_flipped(t = -20 Lambda^2)` | `Re B_flipped = -11513.76`, acausal `Im = +0.01987` (**`5.74e+5x`** causal QFT) | **`FAILED LOUDLY`** |
| **T3** | Evaluate U2 partial waves in supercritical $D=11$ (open) / $D=24$ (closed) | Open $D=11$ fails at `n=3, J=0` (`-4.167e-3`); closed VS $D=24$ fails at `n=4, J=4` (`-1.319e-7`) | **`FAILED LOUDLY`** |
| **T4 (`M-5`)** | Positive-moments negative-residue ghost `[1.7, 1.645, 1.74325, 1.8350125]` | All $g_k > 1.6 > 0$ & $\lambda_{\min}(H^{(0)}) = +0.0765 > 0$, YET Clarabel $H^{(1)} \succeq 0$ rejects ($\lambda_{\min}(H^{(1)}) = -0.1410$, **`dist = 0.1390`**) | **`FAILED LOUDLY`** |
| **T5** | Drop modular $|\tau| \ge 1$ boundary (point-particle strip $\epsilon = 10^{-4}$) | Strip volume `10,000` (`9549x` $\mathrm{Vol}(\mathcal{F})$); quartic divergence **`9.79e+7x`** finite modular value | **`FAILED LOUDLY`** |
| **T6** | Test U3 SYK / 2D bulk against 4D Weyl & HPPS sub-AdS locality ($\Delta_{\mathrm{gap}} > 10$) | Exact $h_1 = \mathbf{3.7735} < 10$ and $D=2$ Weyl components $= \mathbf{0}$ | **`FAILED LOUDLY`** |
| **T7 (`RI-4`)** | Live `lstsq` absorption of $I_3$ into 6 Ricci invariants + $D=6$ Lovelock check | Ricci-flat `lstsq` residual **`1.0000`** (`100%` failure), curved residual **`0.9262`**, $D=6$ `max |I_2/I_3 - 1/2| = 7.022` | **`FAILED LOUDLY`** |
| **T8** | Feed U1b entire-function Wilson coefficients into Phase 8A & Clarabel Hankel SDP | Hankel $\lambda_{\min} = -0.0675 < 0$ (`inside = False`); Phase 8A Legendre violation **`+1.000`** | **`FAILED LOUDLY`** |

### 3. Reproducibility & Dual-Environment Verification Commands
- **Production run (Clarabel cutting-plane Q-SDP, `n_max=30, dps=140`, `61.25s`, local CPU only, `12/12 FIXED`, `overall_pass=True`):**
  ```bash
  uv run --isolated --no-project --with cvxpy --with clarabel --with sympy --with mpmath --with scipy \
    python3 paper2/verification/wave5_20261129/unitary_uv_2loop_curated_lab.py
  ```
- **Pytest under isolated `uv` with Clarabel (`20 passed, 0 skipped` in `64.50s`):**
  ```bash
  uv run --isolated --no-project --with cvxpy --with clarabel --with sympy --with mpmath --with scipy --with pytest \
    pytest -v paper2/verification/wave5_20261129/test_unitary_uv_2loop_curated.py
  ```
- **Pytest under bare system Python without `cvxpy` (`19 passed, 1 skipped` [`test_clarabel_q_sdp_live`] in `52.97s`, exercising HiGHS fallback with real computed UV slacks):**
  ```bash
  pytest -v paper2/verification/wave5_20261129/test_unitary_uv_2loop_curated.py
  ```
- **Local Modal decoration check (zero cloud launches; `decorated_ok=True`, `worker_module_scope=True`, `serialized=True`, `modal_profile='ricfulop'`, `launched=False`):**
  Verified locally in Python 3.13 via `lab.run_modal_extended_sweep(decorate_only=True)` after confirming `"modal" not in sys.modules`.
