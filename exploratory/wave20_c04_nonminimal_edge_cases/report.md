# Wave 20 Audit: Remaining `C04` ($F_5$) Non-Minimal Edge Cases & Discovery of the `rem = (3, 10)` ($F_8$, $U(1)_{B-L}$) Survivor

- **Branch:** `research/wave20-c04-nonminimal-edge-cases-2026-12-03` (branched from `main` at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`)
- **Quarantine check:** `c3c4dca`, `a0a5f68`, `417c8be` verified NOT ancestors of `HEAD`; all files scoped strictly inside `exploratory/wave20_c04_nonminimal_edge_cases/`
- **Compute & execution:** Single-threaded local CPU (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `TORCH_NUM_THREADS=1`), zero GPU spend (`` `$0` ``), zero disturbance to live Wave 20 Track `20A`
- **Artifacts:** [handoff.json](handoff.json), [reproduce.py](reproduce.py), [c04_geometry.py](c04_geometry.py), [edge_cases.py](edge_cases.py), [C04EdgeCases.lean](C04EdgeCases.lean), [test_c04_edge_cases.py](test_c04_edge_cases.py), [decisions.tsv](decisions.tsv)

---

## Executive Verdict

1. **Canonical `C04` ($F_5$, single-corner $d_8 \equiv 0$) and ALL 64 single-corner $F_2 \to F_5$ deletions are 100% CLOSED.**
   Across non-inherited hypercharge mixings (Test A), arbitrary $\mathbb{Z}_N$ ($N=2\ldots 24$) and $U(1)'$ discrete/continuous charges with split families, multi-Higgs pairs, and $\mu=0$ options (Test B, `13,824` tuples), holomorphic Froggatt–Nielsen spurions $S_\pm$ (Test C, `1,728` tuples), and all 16 minimal $F_2$ tops $\times$ 4 single-corner deletions (Test D-single, `64` cases), **zero** viable parity-protected MSSM/3-generation escapes exist on canonical `C04` or any single-corner $F_2 \to F_5$ polytope.
2. **Unexpected Genuine Double-Corner Survivor Discovered in Test D (`rem = (3, 10)` / $F_8$ / $U(1)_{B-L}$).**
   Extending Test D to all `96` double-corner $F_2 \to F_6/F_8$ deletions (`16` tops $\times$ `6` corner pairs) revealed `32` unifying configurations across four $D_4$-orbits of size `8`: three ($[[1,8]]$, $[[3,8]]$, $[[8,10]]$) are specializations of `C04` sharing $d_1$ triviality at $(v_K, v_7, v_9) = (1, 2, 0)$, whereas the fourth orbit **$[[3, 10]]$ ($d_3 = d_{10} = 0$, $F_8$ fibre at $W_2 = W_3 = S_7 = \bar{K}, S_9 = 0$)** shifts the cone apex to $(v_K, v_7, v_9) = (1, 1, 0)$, retains a non-empty $d_1$ up-antiquark curve of class $\bar{K}^2$, achieves exact tree-level unification ($\sin^2\theta_W = 3/8$, $B/\bar{K} = \frac{1}{6}\begin{pmatrix} 5 & 1 \\ 1 & 5 \end{pmatrix}$, $\det = 2/3 > 0$), realizes **exact gauged $U(1)_{B-L}$** with zero 4D gauge/gravitational anomalies (`5/5` mixed/cubic + gravitational vanish identically with $3\,\nu^c$), forbids `LQD`, `LLE`, `UDD`, and `LHu` while allowing `up`, `down`, `lep`, `mu`, and `dirac_nu` (`L nu^c Hu`), and is locally smooth across `13/13` 4D ambient charts mod `32003` (both generically and on `d_1 = 0`). **Four global 4D gates remain open and untested** (Section 4).

---

## 1. Dual-Method `C04` ($F_5$) Geometry Verification (`c04_geometry.py`)

Both independent derivations — **Method 1** (symbolic ambient blow-up Chow pushforward over a general smooth base $B_3$) and **Method 2** (exact equivariant fixed-point localization over 13 smooth compact 3D toric fans over $\mathbb{P}^1$) — agree identically (`method1_equals_method2 = true`):

| Quantity | Exact Value ([results/geometry.json](results/geometry.json)) |
|---|---|
| Untuned $F_5$ height $B_{\text{untuned}}$ | $\begin{pmatrix} 2\bar{K} & -\bar{K} + S_7 + S_9 \\ -\bar{K} + S_7 + S_9 & 2\bar{K} + 2S_9 \end{pmatrix}$ |
| Stack shifts $\Delta B_{Q_2},\; \Delta B_{Q_3}$ | $\Delta B_{Q_2} = \begin{pmatrix} -W_2/2 & 0 \\ 0 & 0 \end{pmatrix},\quad \Delta B_{Q_3} = -\frac{2}{3}W_3\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$ |
| Full `C04` height $B_{\text{C04}}(\bar{K},S_7,S_9,W_2,W_3)$ | $\begin{pmatrix} 2\bar{K} - W_2/2 - 2W_3/3 & -\bar{K} + S_7 + S_9 - 2W_3/3 \\ -\bar{K} + S_7 + S_9 - 2W_3/3 & 2\bar{K} + 2S_9 - 2W_3/3 \end{pmatrix}$ |
| Canonical `C04` apex ($W_2=W_3=\bar{K}, S_7=2\bar{K}, S_9=0$) | $B_{\text{can}}/\bar{K} = \begin{pmatrix} 5/6 & 1/3 \\ 1/3 & 4/3 \end{pmatrix},\quad \det = 1 > 0$ |
| Bifundamental `Q` (`E1 * F2s * y2`) | $(Y, q') = (1/6,\; -1/3)$, $w_{E_1} = -1$, $w_{SU(3)} = [1, -1]$ |
| Stack doublets ($e_0, e_1$) & triplets ($f_0, f_1, f_2$) | `e0(1/2, 1)`, `e1(1/2, 0)` survive; `f0_d1(-2/3, 1/3)` missing on `C04`; `f0(-1/3, 2/3)`, `f1(2/3, 2/3)`, `f2(1/3, 1/3)` survive |
| Off-stack singlets (`S_pm`, horizontal, vertical) | `(0, ±1)` & `(1, 0)` generically non-empty; `(1, 1)` generically empty (`vertical_Y1_qp1_generically_empty = true`) |

---

## 2. Closure of Canonical `C04` Edge Cases (Tests A–D Single)

| Audit Test | Search Space & Method | Result on Canonical `C04` | Key Witness / Obstruction |
|---|---|---|---|
| **Test A** ([results/test_a.json](results/test_a.json)) | All $(Q, u^c, d^c)$-valid hypercharge mixings $Y_{\text{mix}} = \alpha\sigma_Y + \beta\sigma_2$; exact 3D V-representation LP over the 8-inequality `C04` cone (`5` recession rays) + quadratic form on `Q`-line | **CLOSED** (`test_a_closed = true`) | Unique non-inherited SM candidate `(-1, -1)` has exact LP min $\alpha_1^{-1}/\alpha_2^{-1} = 17/5$ (worse than $Y_{31}$'s $11/5$) at `(1, 2, 0)`. `(-1/3, -2/3)` reaches `1` (`min_v_b = 5/6`) but lacks $\pm 1/2$ doublets and generic $\pm 1$ singlets. `(5/3, 1/3)` fails doublets/singlets and gives `17/5`. Unconstrained `Q`-line quadratic min `1/5` at `(1/3, -1/3)` has $Y_{\text{mix}}(f_1) = 0$ and all triplets in $\{0, \pm 1/3\}$ (no $u^c$). |
| **Test B** ([results/test_b.json](results/test_b.json)) | `13,824` tuples: $\mathbb{Z}_N$ ($N=2\ldots 24$) + $U(1)'$, all $(n_A, n_B)$, $(m_0, m_1)$, $(k_0, k_1)$ splits, all non-empty $H_u \subseteq \{0,1\}$, $H_d \subseteq \{-1,0\}$, with/without bare $\mu$, antisymmetric `UDD` & `LLE` | **CLOSED** (`dichotomy_proved = true`, `0` full-3-gen `UDD`-free or strict-MP tuples) | `112` full-3-gen tuples forbid `LQD` (`UDD` active); `276` partial-Yukawa strict-MP tuples exist, **all `276`** have `requires_tuned_ec1 = true` (`0` generic `ec0`-only) and fail non-Abelian `SU3^2 * U1'`/`Z_N` + gravitational anomalies (`SU3^2 = -5`, `SU2^2 = -5` in minimal $\mathbb{Z}_{3..24}$ examples). |
| **Test C** ([results/test_c.json](results/test_c.json)) | `1,728` Froggatt–Nielsen tuples across `S_+` only (`q'=+1`), `S_-` only (`q'=-1`), and `2`-spurion (`(S_+, S_-)` both allowed) | **CLOSED** for `C04` viability (`0` C4-viable escapes) | `S_+` only (`516` viable) & `2`-spurion (`576` viable): `0` strictly forbid `UDD`/`LQD`, max $p_{\text{LQD}} + p_{\text{UDD}} = 4$ (at best $\sim 10^{-4}$ when $\varepsilon \sim y_b$, 21+ orders above Super-K). `S_-` only (`44` viable) yields `4` lepton-parity tuples `(nA=3, m0=3, k1=3)` that strictly forbid `LQD` & `LLE` by holomorphy, **but fail C4** on 4 independent grounds: `O(1)` `UDD` baryon violation ($p_{\text{UDD}}=0$), `O(1)` `L*Hu` bilinear RPV ($p_{\text{LHu}}=0$), generically empty tuned `ec1` (`k1=3`), and `SU3^2 * U1' = -3` anomaly. |
| **Test D (Single)** ([results/test_d.json](results/test_d.json)) | All `16` minimal $F_2$ tops (3 $D_4$-orbits of sizes `[4, 4, 8]`) $\times$ `4` single-corner deletions = `64` $F_2 \to F_5$ cases via exact 3D LP + $D_4$ classification | **CLOSED** (`8/8` unifying cases are $D_4$ images of `C04`) | Orbit 0 (`SM` hypercharge, size `4`): min ratios `{'1', '8/5', '11/5'}` matching `rem 8`, `3`, `1` (`rem 10` infeasible/larger); `8/64` reach ratio `1`, and `single_corner_d4_classes = {"[[8]]": 8}`. Non-SM orbits (`1`, `2`) give formal ratios `{'12/5', '4'}` and `{'8/5', '12/5', '14/5'}` with integral $SU(2)$ Cartan projections (no $\pm 1/2$ doublets). |

### Test D (Double-Corner $F_2 \to F_6 / F_8$, `96` Cases)

Out of `96` double-corner deletions across all `16` tops, `32` reach $\alpha_1^{-1}/\alpha_2^{-1} = 1$, partitioning cleanly into four $D_4$-orbits of size `8`:
- `[[1, 8]]` (`8`), `[[3, 8]]` (`8`), and `[[8, 10]]` (`8`): all `24` keep $d_8 \equiv 0$, share `C04`'s $(1, 2, 0)$ apex, and remain trapped by empty $d_1$ (`u^c`) or `C04` Yukawa/B-L obstructions.
- Evaluated directly on $Y_{31}$'s 6 corner pairs: `(1, 3)` min `8/5` at `(5/4, 7/4, 1/2)`; `(1, 10)` min `11/5` at `[(3/2, 3/2, 0), (3/2, 5/2, 1)]`; `(1, 8)`, `(3, 8)`, `(8, 10)` min `1` at `(1, 2, 0)`; **`(3, 10)` min `1` at `(1, 1, 0)`** ($W_2 = W_3 = S_7 = \bar{K}, S_9 = 0$).

---

## 3. Unexpected Survivor: `rem = (3, 10)` ($F_8$ Fibre, Exact $U(1)_{B-L}$) ([results/rem310_survivor.json](results/rem310_survivor.json))

Deleting opposite bottom corners $d_3 = d_{10} = 0$ replaces $F_2$ by the `F8` polyhedron (dual rays `x1=(1,0)`, `R10=(1,1)`, `y3=(0,1)`, `R3s=(-1,1)`, `t2=(-1,0)`, `s0=(0,-1)`). At the canonical apex $W_2 = W_3 = S_7 = \bar{K}, S_9 = 0$:

- **Exact 2x2 Height Matrix (Chow Pushforward == 3D Localization):**
  $$B(\bar{K},S_7,S_9,W_2,W_3) = \begin{pmatrix} 2\bar{K} - \frac{1}{2}W_2 - \frac{2}{3}W_3 & \bar{K} - S_9 - \frac{1}{2}W_2 - \frac{1}{3}W_3 \\ \bar{K} - S_9 - \frac{1}{2}W_2 - \frac{1}{3}W_3 & 2\bar{K} - \frac{1}{2}W_2 - \frac{2}{3}W_3 \end{pmatrix} \;\xrightarrow{\text{can.}}\; \bar{K}\begin{pmatrix} 5/6 & 1/6 \\ 1/6 & 5/6 \end{pmatrix},\quad \det = \frac{2}{3}\bar{K}^2 > 0$$
  Tree-level gauge coupling unification is exact: $\alpha_1^{-1}/\alpha_2^{-1} = \frac{6}{5}\cdot \frac{5}{6} = 1$, giving $\sin^2\theta_W = 3/8$.
- **Natural Basis Choice & Exact Gauged $U(1)_{B-L}$:** Under $P \equiv q_2 - Y = -(B - L)$:

| State | Curve Locus ([results/rem310_survivor.json](results/rem310_survivor.json)) | Base Class | $Y$ | $q_2$ | $P = q_2 - Y$ |
|---|---|---|---|---|---|
| $Q$ | $W_2 \cap W_3$ (`E1*F1*(t2+R3s)` via 4D Chow ring) | $\bar{K}^2$ | $+1/6$ | $-1/6$ | $-1/3$ |
| $u^c$ | $W_3 \cap \{d_1=0\}$ (`f0` drop `d1`, **non-empty**) | $\bar{K}^2$ | $-2/3$ | $-1/3$ | $+1/3$ |
| $d^c_A$ | $W_3 \cap \{d_1 d_7 - d_2 d_6 = 0\}$ (`f1` split) | $\bar{K}^2$ | $+1/3$ | $+2/3$ | $+1/3$ |
| $d^c_{B,\text{conj}}$ | $W_3 \cap \{d_1 w_2 d_9^2 - d_5 d_6 d_9 + d_8 d_6^2 = 0\}$ (`f0p` split; needs $\chi=0$) | $2\bar{K}^2$ | $+1/3$ | $-1/3$ | $-2/3$ |
| $H_u$ / $H_d$ | $W_2 \cap \{e_{1,\text{res}} = 0\}$ (`e1` / `e1 bar`) | $2\bar{K}^2$ | $\pm 1/2$ | $\pm 1/2$ | $0$ |
| $L$ | $W_2 \cap \{e_{0,\text{res}} = 0\}$ (`e0 bar`) | $\bar{K}^2$ | $-1/2$ | $+1/2$ | $+1$ |
| $e^c$ | $\{d_1 d_9 - d_2 d_8 w_3 = 0\} \cap \{d_5 d_9^2 - d_6 d_8 d_9 + d_7 d_8^2 w_3 = 0\}$ (`(0,1,0,0)+(2,1,1,1)`) | $\bar{K}^2$ | $+1$ | $0$ | $-1$ |
| $\nu^c$ | $\{d_1 d_7^2 d_8 + d_2^2 d_9^2 w_2 - d_2 d_5 d_7 d_9 = 0\} \cap \{d_1 d_7 d_9 - d_2 d_6 d_9 + d_2 d_7 d_8 w_3 = 0\}$ (`(1,1,0,1)+(1,1,1,0)`) | $\bar{K}^2$ | $0$ | $-1$ | $-1$ |

- **Exact Selection Rules & Codimension-3 Yukawas:** Under $P = -(B - L)$ (using $d^c_A$):
  - **Allowed ($P=0$):** `up` ($Q u^c H_u$), `down` ($Q d^c_A H_d$), `lep` ($L e^c H_d$), `mu` ($H_u H_d$), `dirac_nu` ($L \nu^c H_u$). All four chiral Yukawa intersections are verified by exact SymPy polynomial identities (`e1_res|_{w3=0} = d1*(d1*d7 - d2*d6)`, `e1_res|_{ec_eq1=0} = (d2^2*w3/d9^2)*e0_res`, and `nuc_eq1 = w2 = e0_res = 0 => nuc_eq2 = e1_res = 0`).
  - **Strictly Forbidden ($P=+1$):** `LQD`, `LLE`, `UDD`, and `LHu` are all forbidden identically by both $U(1)_{B-L}$ and its discrete $\mathbb{Z}_2$ remnant $(-1)^{3(B-L)}$.
  - **Empty Exotic Singlets:** The remaining algebraic `F8` singlet splittings `(Y, q2) = +/-(-1, 1)` ($P = \pm 2$) and `+/-(-1, -1)` ($P = 0$) are empty off-stack at the canonical point because $d_7, d_8, d_9$ have class `0` (nonzero constants).
- **Exact 4D Anomaly Cancellation:** With 3 chiral families on $(Q, u^c, d^c_A, L, e^c)$ + $3\,\nu^c$ + $(H_u, H_d)$, all six anomaly traces vanish identically: `SU3_SU3_P = 0`, `SU2_SU2_P = 0`, `Y_Y_P = 0`, `Y_P_P = 0`, `P_3 = 0`, `grav_P = 0`.
- **Local Smoothness (`F_32003`, `grevlex`):** `13/13` 4D ambient charts at $W_2 \cap W_3$ are smooth both generically (`0` bad) and along $d_1 = 0$ (`0` bad).

---

## 4. Honest Open Limits (`rem = (3, 10)` Is Locally Clean, Not a Global Vacuum Yet)

1. **Global 4D $G_4 + c_2/2$ Quantization & Mandatory Erratum 26 Point-Fibre Screen:** The local toric/Chow calculation uses an unspecified smooth 3-fold base $B_3$. Global shifted flux integrality, tadpole cancellation, **and the mandatory Erratum 26 point-fibre $\mathbb{P}^1\times\mathbb{P}^1$ screen** on a concrete $h^{1,1}(B)\ge 2$ hit base (such as `Sage 410 T2` at $\tau_* = 21$, `356 T0` at `24`, or `420 T2` at `24`) have **not** been run.
2. **Stückelberg Mass for Non-Anomalous $U(1)_{B-L}$:** Unlike an anomalous Green–Schwarz $U(1)$, $U(1)_{B-L}$ here is anomaly-free. Giving the $Z'$ a Stückelberg mass via vertical/harmonic two-form fluxes in $h^{1,1}_-(B)$ or non-harmonic couplings while preserving $U(1)_Y$, avoiding $\nu^c$ tadpoles, and leaving an exact $\mathbb{Z}_2$ matter-parity remnant has not been constructed.
3. **Exact Vector-Like Cohomology ($d^c_B$ & $N_H = 1$):** The extra curve $d^c_{B,\text{conj}}$ (`f0p` split, class $2\bar{K}^2$, $P = -2/3$) has verified $P = 0$ codimension-3 couplings $L Q d^c_{B,\text{conj}}$ (at $W_2 \cap W_3 \cap \{d_5 d_9 - d_6 d_8 = 0\}$) and $u^c d^c_A d^c_{B,\text{conj}}$ (at $W_3 \cap \{d_1 = d_6 = 0\}$). Thus global flux must yield $\chi(d^c_B) = 0$ with zero light vector-like exotics, alongside $N_H = 1$ on the $2\bar{K}^2$ Higgs curve.
4. **Dimension-5 Proton Decay & Neutrino Mass Scale:** $P = -(B-L)$ permits dim-5 `QQQL` and `udue` ($P = 0$). Furthermore, because the `F8` off-stack $(Y, q_2) = (0, \pm 2)$ / $P = \pm 2$ singlet curve is empty on the canonical slice, generating a high-scale Majorana mass for $\nu^c$ vs pure sub-eV Dirac neutrinos (from a suppressed/extended instanton or non-canonical tuning) remains open.

---

## 5. Formal Lean 4.36.0 & Replay Certification

[C04EdgeCases.lean](C04EdgeCases.lean) compiles in pure `Init` (`0` imports, `0` `native_decide`, `0` warnings, `0` unfinished proofs) and rejects all `6/6` adversarial mutations in [test_c04_edge_cases.py](test_c04_edge_cases.py):

| Domain | Theorems Proved (`18` total) | `#print axioms` Audits (`10` total) |
|---|---|---|
| **Test A** | `c04_apex_feasible`, `c04_neg1_neg1_farkas`, `c04_neg1_neg1_apex_sharp`, `int_sq_nonneg`, `c04_qline_quadratic_min` | `c04_neg1_neg1_farkas`, `c04_qline_quadratic_min` $\subseteq$ `{propext, Quot.sound}` |
| **Test B** | `zero_vanishesMod`, `neg1_not_vanishesMod`, `neg2_vanishesMod_iff`, `c04_tree_yukawa_udd_dichotomy` | `c04_tree_yukawa_udd_dichotomy` $\subseteq$ `{propext, Quot.sound}` |
| **Test C** | `fn_s_plus_udd_lqd_never_positive`, `fn_s_minus_down_forces_udd_tree` | `fn_s_minus_down_forces_udd_tree` $\subseteq$ `{propext, Classical.choice, Quot.sound}` |
| **Test D & `rem=(3,10)`** | `y31_rem1_farkas`, `y31_rem3_farkas`, `y31_rem8_farkas`, `y31_rem310_farkas`, `rem310_height_pos_def_and_unification`, `rem310_selection_rules`, `rem310_anomaly_cancellation` | `y31_rem1_farkas`, `y31_rem3_farkas`, `y31_rem8_farkas`, `y31_rem310_farkas` $\subseteq$ `{propext, Quot.sound}`; `rem310_selection_rules`, `rem310_anomaly_cancellation` use **no axioms** |

End-to-end replay ([reproduce.py](reproduce.py)) and `pytest` ([test_c04_edge_cases.py](test_c04_edge_cases.py)) re-verify Method 1 == Method 2, exact replay of `test_a..d.json` and `rem310_survivor.json`, `8/8` `handoff.json` field-mutation rejections, `6/6` live Lean mutation rejections, zero control chars, and git quarantine cleanly.
