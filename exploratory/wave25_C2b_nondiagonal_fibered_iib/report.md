# Wave 25 Lane C2b — Non-Diagonal Fibered Type IIB Moduli Stabilization & Chiral Orientifold Preflight

**Verdict: `CONDITIONAL_C1_C2_OPEN`** — Pure perturbative LVS (`W_np = 0`) and decoupled/coupled non-diagonal fibered LVS are obstructed within scope (certified in SymPy + 8 pure-Init Lean 4.36.0 theorems), while exact $\mathcal{N}=1$ SUGRA **non-diagonal K3-fibered KKLT** on Polytope 249, $\mathbb{P}^4_{1,1,2,2,6}[12]$, and $\mathbb{P}^4_{1,1,2,2,2}[8]$ escapes both Decision D2's diagonal LVS stretch floor and pLVS loop breakdown with strictly positive $2h^{1,1}\times 2h^{1,1}$ Hessians inside unit stretch ($\tau_{\mathrm{str}} \ge 3.0$) and $\alpha'$ control ($\le 0.074$), surviving **conditionally** on explicit K3 divisor rigidification, complex-structure PFV $|W_0|$, and non-pullback chiral flux / tadpole closure.

- **Owner / Track:** `@boron` · `exploratory/wave25_C2b_nondiagonal_fibered_iib/` · branch `research/wave25-C2b-nondiagonal-fibered-iib` (anchored at `origin/main` `70cee3f`; quarantined `c3c4dca` verified non-ancestor).
- **Frozen Design Gate:** `design_gate.json` committed at `eac2aa2` before sweeps (`sha256: 4f1f76168edbe3c16293f6b73fd3d72f43d23542d08821fc4ab40cb84dd27c33`).
- **Compute & Guardrails:** Local CPU only (`4.45 s` full replay, `$0` remote spend, 0 GPU jobs, no push/PR, zero edits outside `exploratory/wave25_C2b_nondiagonal_fibered_iib/`).
- **Core Link Scoreboard:**
  - **Core Link 3 (C1+C2):** `OPEN_PARTIAL` — closes two major non-diagonal IIB failure modes (decoupled/coupled fibered LVS and pure perturbative pLVS) with formal proofs, uncovers a **MAJOR** primary-source erratum in LS22 (`arXiv:2203.03362v3`), and identifies a concrete conditional C1+C2 window (non-diagonal K3-fibered KKLT) together with its exact remaining bottlenecks (K3 rigidification-vs-tadpole margin `76` vs `77.33` covering units, pullback chirality parity `gcd = 2`, and PFV $|W_0|$).
  - **Core Link 4 (Inverse Phenomenology):** Exports structured Day-0 handoffs (`link4_handoff.json`) to `@voxel` (axion kinetic/Stückelberg data with `scope_verified: false`), `@calcite` (KK/modulus spectra with `TEMPLATE_CHECK_REQUIRED`), `@swift-prism` (BCLS24 Fibre Inflation $r \in [0.0060, 0.0086]$ stretch & loop failure), and `@swift-krypton` (Polytope 249 axion decay constants $f_a \in [3.46\times 10^{14}, 2.28\times 10^{16}]\;\mathrm{GeV}$).

---

## 1. Per-Task Verdict Summary & Severity Ledger

Severity tally across findings: **`0 CRITICAL / 1 MAJOR / 2 MINOR / 6 VERIFIED_PASS / 3 OPEN`** (the `1 MAJOR` and `2 MINOR` items are verified primary-source discrepancies in published reference `arXiv:2203.03362v3`, NOT defects in our implementation).

| Task | Scope | Frozen Gate Grade | Audit Status | Epistemic Class | Key Quantitative Result |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **T1** | Decoupled & coupled fibered LVS | `INHERITED_WITH_COUPLED_TEST` | `VERIFIED_PASS` | Certified + Numerical | Symbolic `0` diff vs diagonal LVS to all orders in $\hat\xi/\mathcal{V}$; $\chi=-224,\mathbb{P}^2 \Rightarrow u=1.44481 < 2$ (`FAIL`); $\chi=-420 \Rightarrow u=2.194109 > 2$ (`PASS`); coupled $\epsilon \in \{1/20, 1/10, 1/5\}$ triggers K3 fiber runaway ($dV_F/d\tau_1 > 0$) |
| **T2** | Pure pLVS (`W_np=0`) control & axions | `OBSTRUCTED_PURE_PERTURBATIVE` | `VERIFIED_PASS` | Certified (SymPy + Lean) | $|\Delta Y_{\mathrm{1-loop}}|/|\Delta Y_{\mathrm{BBHL}}| = 1 + \frac{8\zeta(2)}{3\zeta(3)} g_s^2 > 1$ (LS22) and $1 + \frac{26\zeta(2)}{3\zeta(3)} g_s^2 > 1$ (exact $P_3$) for all $g_s > 0$; universal $\ge 1$ massless physical axion for arbitrary $h^{1,1}_+, r, k$ (`100/100` random checks + Lean) |
| **T3** | Polytope 249 exact SUGRA (LS22/BCLS24) | `OBSTRUCTED_CONTROL` | `MAJOR` (source) + `MINOR` ($\times 2$, source) | Certified + Numerical | **MAJOR:** LS22 Eq. (2.13)/(2.16) omits square on $(1+Y_1')$ in $P_3$, shifting $\langle\mathcal{V}\rangle$ by $e^3 \approx 20.09\times$ ($10.6\text{--}20.1\times$ on S1–S9) and loop ratio to `1.12–2.58`; **MINOR:** $\Pi_7 = 144 \ne 124$ (Eq. 5.19) and S2 $\langle\mathcal{V}\rangle = 10^8$ typo (true $1.08014\times 10^{12}$); BCLS24 M1–M8 fail stretch (`0.0072–0.251 < 2`) & loop control (`1.18–1.29`) |
| **T4** | Non-diagonal K3-fibered KKLT | `CONDITIONAL_ADS_SUSY` | `VERIFIED_PASS` (method) / `OPEN` (rigidification & PFV) | Numerical (60-digit) + SymPy check | 5/5 benchmarks satisfy $D_i W = 0$ (`<1e-65`), strict positive $2h^{1,1}$ Hessian ($m^2 L_{\mathrm{AdS}}^2 \ge 233.2 \gg 0 > -2.25$), $\tau_{\mathrm{str}} \ge 3.0$, $t_{\mathrm{str}} \ge 1.02$, $\alpha' \le 0.074$, $m_{\mathrm{KK}}L_{\mathrm{AdS}} \ge 6{,}441$; open-cone condition forces $N_{c,2}/N_{c,1} > 2$ on $\mathbb{P}^4[12],[8]$ |
| **T5** | Orientifold, tadpole, chirality & Link 4 | `CONDITIONAL` | `VERIFIED_PASS` (topology) / `OPEN` (3-gen flux) | Certified (`Fraction` + Lean) + Inference (TC) | Polytope 249 `x7_flip` clears X23G TC inference before rigidification (`88 > 77.33`, `120` SO(8)), avoids repeated-K3 trap, has even Freed–Witten parity, but minimal K3-root rigidification (`-12`) drops budget to `76 < 77.33` and pullback integer flux forces even chirality (`gcd = 2 != 3`) |
| **T6** | Lean 4.36.0 & independent cross-check | `PASS` | `VERIFIED_PASS` | Certified (Lean + SymPy) | **8** pure-Init Lean 4.36.0 theorems (`0` warnings, `0` sorry, `0` `native_decide`, standard axioms only, `4/4` live mutations fail); independent 60-digit SymPy cross-check max rel error `0.0` (T3 3x3 & 4x4), `3.86e-16` (T4 $V_F$), `4.49e-16` (T4 6x6 Hessian) |

---

## 2. Epistemic Separation: Certified vs. Numerical vs. Inference

- **Certified (Exact Algebraic / Rational / Lean 4.36.0 Machine-Checked):**
  1. All-orders invariance of $K^{ss}$, $K^{sA}K_A$, and $K^{AB}K_A K_B - 3$ for any decoupled fibered volume $\mathcal{V} = f_{3/2}(\tau_{\mathrm{big}}) - d\tau_s^{3/2}$ vs. diagonal Swiss-cheese LVS (`sugra_independent.py` exact Sherman–Morrison `K_mat * K_inv == I`, Lean `fibred_lvs_euler_contraction`, `fibred_lvs_chi224_p2_fails_unit_stretch`, `fibred_lvs_chi420_p2_passes_unit_stretch`).
  2. Universal pLVS 1-loop $>$ BBHL dominance for all rational $g_s > 0$ under BOTH LS22 Eq. (3.27) ($1 + \frac{8\zeta(2)}{3\zeta(3)} g_s^2 > 1$) and true $P_3$ ($1 + \frac{26\zeta(2)}{3\zeta(3)} g_s^2 > 1$) (Lean `plvs_one_loop_strictly_exceeds_bbhl`, `ls22_p3_missing_square_shift`).
  3. Universal Perturbative-Axion No-Go Theorem for arbitrary dimensions $(h^{1,1}_+, r, k)$, charge matrices $(Q, q)$, and D-flat VEVs $v$ (Lean `universal_perturbative_axion_nogo`, pure `Init`).
  4. LS22 Eq. (2.13)/(2.16) missing-square erratum in $P_3$ (SymPy exact Taylor expansion + direct 35-digit Cartesian `sp.diff(K, T1, T1b)` residual `5.74e-42` vs `1.63e-10`).
  5. Polytope 249 exact topology: $D_7^3 = 96$, $\Pi_7 = 144 \ne 124$, $\chi(D_7) = 240$, Noether $\chi(\mathcal{O}_{D_7}) = 28$, Lefschetz $(h^{2,1}_+, h^{2,1}_-) = (0, 115)$ (`x7_flip`) and $(48, 67)$ (`x1_flip`), covering tadpoles $Q_{\mathrm{D3}}^{\text{cover}} = 88$ (3-stack) / $120$ (SO(8)), post-rigidification $76$, and pullback chirality parity $I_{ab} = 2(f_{a,c}-f_{b,c}) \ne 3$ (Lean `poly249_exact_topology_and_tadpoles`, `poly249_pullback_chirality_never_three`).
- **Numerical (60- to 160-Digit `mpmath` Cross-Checked by Independent 50/60-Digit SymPy):**
  1. Coupled intersecting-divisor LVS fiber-runaway slope $dV_F/d\tau_1 > 0$ at fixed $(\mathcal{V}, \tau_s)$ for $\epsilon \in \{1/20, 1/10, 1/5\}$.
  2. Polytope 249 S1–S9 exact $3\times 3$ and $4\times 4$ SUGRA minima + 160-digit S8 NP axion-lifting 6×6 Hessian.
  3. Non-diagonal KKLT $D_i W = 0$ solutions, $2h^{1,1}\times 2h^{1,1}$ saxion+axion Hessians, canonical $m^2 L_{\mathrm{AdS}}^2$, $\alpha'$ ratios, winding-loop sensitivity, and KK scale separation $m_{\mathrm{KK}} L_{\mathrm{AdS}}$.
- **Inference / Conjectural Benchmarks (Explicitly Labelled per Erratum 53):**
  1. Refined Tadpole Conjecture threshold $Q_{\mathrm{D3}}^{\text{cover}} > \frac{2}{3}(h^{2,1}_- + 1)$ (X23G baseline) and strong sensitivity $\frac{4}{3}(h^{2,1}_- + 1)$ — empirical/conjectural flux-stabilization inferences, NOT proved theorems.
  2. Berg–Haack–Pajer winding-loop scaling $C_W / (t_\cap \mathcal{V}^3)$ and $F^4$ combinatorial coefficient $\lambda = -0.01$ from LS22.

---

## 3. Detailed Technical Findings (Tasks T1–T6)

### 3.1 Task T1 — All-Orders Decoupled Fibered-LVS Inheritance & Coupled Intersecting-Divisor Runaway

For ANY decoupled non-diagonal K3-fibered Swiss-cheese volume $\mathcal{V} = f_{3/2}(\tau_1, \dots, \tau_m) - d\tau_s^{3/2}$ where $f_{3/2}$ is homogeneous of degree $3/2$, Euler's theorem gives $H_{\mathrm{big}}^{-1} g_{\mathrm{big}} = 2\tau_{\mathrm{big}}$ and $g_{\mathrm{big}}^T H_{\mathrm{big}}^{-1} g_{\mathrm{big}} = 3 f_{3/2}$. Applying Sherman–Morrison block inversion to $K_{i\bar j} = \frac{1}{2Y^2}(g_i g_j - Y H_{ij})$ with $Y = \mathcal{V} + \hat\xi/2$ proves identically to **all orders in $\hat\xi/\mathcal{V}$**:

$$K^{ss} = \frac{4\sqrt{\tau_s}(2\mathcal{V}+\hat\xi)(4\mathcal{V}+6 d\tau_s^{3/2}-\hat\xi)}{3 d (4\mathcal{V}-\hat\xi)}, \qquad K^{AB} K_A K_B - 3 = \frac{3\hat\xi}{4\mathcal{V}-\hat\xi},$$

with **exact symbolic difference `0`** relative to 2-modulus diagonal Swiss-cheese LVS (`sugra_independent.py`) and numerical relative difference $\le 9.9\times 10^{-17}$ across fiber ratios $\tau_1 \in \{100, 10^4\}$ (`sugra_core.py`). Consequently, decoupled K3-fibered LVS inherits Decision D2's exact $|\hat\chi|$ floor:

| Control Geometry ($g_s = 0.1$) | $\hat\chi$ | $\kappa_{sss}$ | $u_{\mathrm{leading}}$ | $u_{\mathrm{exact}}$ (3-mod fibred) | Unit Stretch ($u \ge 2$) | Fiber-Ratio Diff |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Polytope-249-scale $\mathbb{P}^2$ hole | `-224` | `9` | `1.439463` | `1.444810` | **FAIL** (Lean-certified) | `0.0` |
| X23G App. A control ($\mathbb{P}^2$) | `-420` | `9` | `2.188777` | `2.194109` | **PASS** (Lean-certified, matches X23G to 6 digits) | `0.0` |
| $dP_5$ hole at $\chi = -224$ | `-224` | `4` | `1.098516` | `1.103876` | **FAIL** | `0.0` |

**Coupled Intersecting-Divisor Test:** Turning on a non-diagonal intersection coupling $\mathcal{V} = t_1 t_2^2 - \frac{3}{2} t_s^3 - \epsilon t_2 t_s^2$ ($\epsilon > 0$; the $+\epsilon$ sign forces $t_s > \frac{4}{9}\epsilon\sqrt{\tau_1}$, immediately obstructing small blowup) increases $K^{ss} \approx 4\mathcal{V}\sqrt{(2\epsilon t_2)^2 + 18\tau_s}$, which **does** raise the fixed-$\tau_1$ stationary point $\tau_s^*(\tau_1)$ via $\tau_s^2 / \sqrt{(2\epsilon\sqrt{\tau_1})^2 + 18\tau_s} = \frac{3}{4}\hat\xi$ (reaching $u_s^* = 2.409$ at $\epsilon=1/10$ and $3.281$ at $\epsilon=1/5$ for $t_2 = 200$). However, evaluating the exact 3-modulus SUGRA gradient at fixed $(\mathcal{V}, \tau_s)$ reveals $dV_F/d\tau_1 > 0$ for **every** $\epsilon \in \{1/20, 1/10, 1/5\}$ (`5.27e-155`, `9.54e-199`, `1.33e-269` vs `0.0` at $\epsilon=0$), because lowering $\tau_1$ lowers $\tau_s^*(\tau_1)$ and drives $V_{F,\min}(\tau_1) \sim -e^{-3a\tau_s^*(\tau_1)}$ exponentially deeper toward $-\infty$. Thus the coupled intersection triggers a **runaway collapse of the K3 fiber $\tau_1 \to 0$** unless stabilized by an additional higher-order fiber potential that dominates over the exponential LVS well.

### 3.2 Task T2 — Pure Perturbative IIB (`W_np = 0`) Double Obstruction

1. **Universal pLVS 1-Loop Dominance Theorem:** At the leading pLVS minimum balancing tree-level BBHL $\alpha'^3$ against the logarithmic 1-loop correction $Y = \mathcal{V} + \frac{\hat\xi}{2} + \hat\eta(\ln\mathcal{V} - 1)$ ($\hat\xi/\hat\eta = -\zeta(3)/(\zeta(2)g_s^2)$):
   - Under **LS22 printed Eq. (3.27)** ($\ln\langle\mathcal{V}\rangle = \frac{\zeta(3)}{2\zeta(2)g_s^2} + \frac{7}{3}$, $a = 0.365381$):
     $$\frac{|\Delta Y_{\mathrm{1-loop}}|}{|\Delta Y_{\mathrm{BBHL}}|} = 1 + \frac{8\zeta(2)}{3\zeta(3)} g_s^2 > 1, \qquad \frac{|V_{\mathrm{1-loop}}|}{|V_{\mathrm{BBHL}}|} = 1 + \frac{2\zeta(2)}{3\zeta(3)} g_s^2 > 1 \quad \forall g_s > 0.$$
   - Under the **exact $K = -\ln(-i(S-\bar S)) - 2\ln Y$ derivative** (see T3 MAJOR finding below, $\ln\langle\mathcal{V}\rangle = \frac{\zeta(3)}{2\zeta(2)g_s^2} + \frac{16}{3}$):
     $$\frac{|\Delta Y_{\mathrm{1-loop}}|}{|\Delta Y_{\mathrm{BBHL}}|} = 1 + \frac{26\zeta(2)}{3\zeta(3)} g_s^2 > 1 \quad \forall g_s > 0.$$
   In both formulations, the 1-loop term **strictly exceeds** the tree-level BBHL term for every $g_s > 0$ (failing the perturbative loop-control floor $\le 0.5$ universally; Lean `plvs_one_loop_strictly_exceeds_bbhl`).
2. **Universal Perturbative-Axion No-Go Theorem:** At $W_{\mathrm{np}} = 0$, every $C_4$ axion $c_\alpha$ enjoys a continuous perturbative shift symmetry. Gauging $r$ $U(1)$ symmetries with charge matrices $(Q, q)$ and D-flatness $Q t_{\mathrm{norm}} = q v$ ($t_{\mathrm{norm}}^\alpha = t^\alpha/(2\mathcal{V})$, $v_a = |\phi_a|^2$) implies that the linear functional $\Phi(\delta c, \delta\theta) = t_{\mathrm{norm}}\cdot \delta c - v\cdot\delta\theta$ vanishes identically on the entire Stückelberg gauged subspace $\{(Q^T\lambda, q^T\lambda)\}$, whereas $\Phi(\tau, 0) = t_{\mathrm{norm}}\cdot\tau = 3/2 > 0$. Therefore $(\tau, 0)$ can **never** be absorbed by any Stückelberg gauge transformation: **at least one physical axion remains strictly massless to all orders in perturbation theory** for arbitrary $h^{1,1}_+, r, k$ (certified in pure-Init Lean `universal_perturbative_axion_nogo` and confirmed on `100/100` random D-flat systems).

![Figure 1: pLVS loop dominance and unit-stretch control across fibered IIB mechanisms](figures/fig1_plvs_vs_nondiag_kklt_control.png)

### 3.3 Task T3 — Primary-Source Audit of Polytope 249 (`LS22` `2203.03362v3` & `BCLS24` `2406.01694`)

Re-deriving LS22 directly from $K = -\ln(-i(S-\bar S)) - 2\ln Y$ uncovered **three verified published-source discrepancies**:

1. **`MAJOR` — Missing square on $(1 + Y_1')$ in $K_{T_\alpha \bar T_\beta}$ (LS22 Eq. 2.13 & Eq. 2.16):**
   Differentiating LS22 Eq. (2.12), $K_{T_\alpha} = -\frac{i t_\alpha}{2Y}(1 + Y_1')$, with respect to $\bar T_\beta$ using $\partial_{\bar T_\beta} Y = -\frac{i t_\beta}{4}(1 + Y_1')$ yields a **squared** prefactor on the $t_\alpha t_\beta$ term:
   $$P_3^{\mathrm{exact}} = \frac{(1 + Y_1')^2 - Y Y_1''}{8 Y^2} \quad \text{vs.} \quad P_3^{\mathrm{LS22}} = \frac{(1 + Y_1') - Y Y_1''}{8 Y^2}.$$
   Direct Cartesian differentiation `sp.diff(K, T1, T1b)` in SymPy matches $P_3^{\mathrm{exact}}$ to `5.74e-42` and rejects $P_3^{\mathrm{LS22}}$ at `1.63e-10`. Exact Taylor expansion proves that LS22's missing square reproduces **every integer coefficient** of LS22 Eq. (3.19), (3.21), (3.22), (3.27), and (6.1) at **both** $O(\mathcal{V}^{-3})$ (`xh - 4*eh + 2*eh*ln V`) and $O(\mathcal{V}^{-4})$ (`6*C1*(3*eh*xh + 4*eh^2 + xh^2 - 2*eh*xh*ln V - 2*eh^2*ln V)`), whereas the exact derivative replaces $-4\hat\eta \to -10\hat\eta$ in **both** the $4\times 4$ $(S,T)$ metric ($D_S W = 0$) and the $3\times 3$ frozen-$S$ metric — shifting the stationary volume $\langle\mathcal{V}\rangle$ upward by **$e^3 \approx 20.0855\times$** in the weak-coupling limit (`10.58x`–`20.09x` across S1–S9) and raising $|\Delta Y_{\mathrm{1-loop}}|/|\Delta Y_{\mathrm{BBHL}}|$ to `1.12–2.58`!
2. **`MINOR` (Lean-certified) — $\Pi_7 = 144 \ne 124$ (LS22 Eq. 5.19):** For $D_7 = 2(D_1+D_2+D_3)$ with $\kappa_{123}=2$ and $\Pi_i = c_2\cdot D_i = 24$, linearity, adjunction ($\chi(D_7) = 96 + 144 = 240$), and Noether ($12(1+27) = 2(96) + 144 = 336$) all certify $\Pi_7 = 144$, whereas LS22 Eq. (5.19) prints `124`.
3. **`MINOR` — Table 3 Row S2 Volume Exponent Typo:** LS22 Table 3 prints $\langle\mathcal{V}\rangle = 1.08014\times 10^8$ at $g_s=0.12$, whereas $2\langle t_\alpha\rangle^3 = 2(8143.59)^3 = 1.08014\times 10^{12}$ (a $10^4$ typographical exponent error).

| Row | $g_s$ | $\langle\mathcal{V}\rangle_{\mathrm{LS22\ pub}}$ | $\langle\mathcal{V}\rangle_{\mathrm{Eq.6.1}}$ | $\langle\mathcal{V}\rangle_{\mathrm{exact\ 4\times 4}}$ | Ratio (Exact / Eq. 6.1) | $\tau_{\mathrm{str}}$ (exact) | $|\Delta Y_{\mathrm{1L}}/\Delta Y_{\mathrm{BBHL}}|$ ($4\times 4$) | Saxion Pos. Def. |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| S1 | `0.10` | `7.61522e16` | `7.61522e16` | `1.52953e18` | `20.085x` | `1.67e11` | `1.1186` (**FAIL**) | Yes (3 zero axions) |
| S2 | `0.12` | `1.08014e8`* | `1.08014e12` | `2.16806e13` | `20.072x` | `1.18e8` | `1.1708` (**FAIL**) | Yes (3 zero axions) |
| S4 | `0.16` | `1.6901e7` | `1.69011e7` | `3.31676e8` | `19.625x` | `9.66e4` | `1.3046` (**FAIL**) | Yes (3 zero axions) |
| S6 | `0.20` | `1.14605e5` | `1.14611e5` | `2.05279e6` | `17.911x` | `4068.7` | `1.4817` (**FAIL**) | Yes (3 zero axions) |
| S8 | `0.30` | `1332.63` | `1333.33` | `16074.4` | `12.056x` | `237.90` | `2.1393` (**FAIL**) | Yes (3 zero axions) |
| S9 | `0.35` | `567.081` | `567.496` | `6003.68` | `10.579x` | `142.68` | `2.5816` (**FAIL**) | Yes (3 zero axions) |

*Adding illustrative rigidified gaugino condensation ($a = 2\pi/30$, evaluated at 160-digit precision) on S8 lifts all 3 axions to strictly positive eigenvalues (`1.037e-81`, canonical $m^2 L_{\mathrm{AdS}}^2 = 5.86\times 10^{-60}$; realistic $N_c = 8$ gives $e^{-a\tau} = 3.29\times 10^{-271}$), confirming axions can be lifted in principle ONLY conditionally on K3 rigidification while still inheriting pLVS's loop-control failure (`2.13 > 1`).*

**BCLS24 (`arXiv:2406.01694` Table I) Fibre Inflation Audit:** All 8 published models M1–M8 (`r* in [0.0060, 0.0086]`, `n_s = 0.967`) **fail both unit stretch and perturbative loop control**: M1–M6 have $\tau_{\mathrm{str},f} = g_s \tau_f \in [0.00720, 0.00876]$ (`228x–278x` below `2.0`; BCLS24's Table I reports $(\tau_{\mathrm{str},f})^{1/4} \approx 0.29\text{--}0.31$), M7–M8 have $\tau_{\mathrm{str},f} = 0.2514$ (`7.95x` below `2.0`, requiring $|\hat W_0| = 35\text{--}140$), and all 8 inherit $|\Delta Y_{\mathrm{1-loop}}|/|\Delta Y_{\mathrm{BBHL}}| \in [1.183, 1.286] > 1$.

### 3.4 Task T4 — Conditional Non-Diagonal K3-Fibered KKLT Construction

Abandoning both diagonal blowup LVS (T1) and uncontrolled logarithmic-loop pLVS (T2–T3), we solve the exact $\mathcal{N}=1$ SUGRA equations $D_i W = 0$ with tree + BBHL $\alpha'^3$ Kähler potential ($Y = \mathcal{V} + \hat\xi/2$) and non-perturbative superpotential $W = W_0 + \sum_i A_i e^{-a_i T_i}$ ($A_i = 1$) across three canonical K3-fibered CY3s. On $\mathbb{P}^4_{1,1,2,2,6}[12]$ and $\mathbb{P}^4_{1,1,2,2,2}[8]$, the open Kähler cone requires $\tau_2 > 2\tau_1$, which we find forces the dual-Coxeter ratio **$N_{c,2}/N_{c,1} > 2$** for equal-$A$ gaugino condensates inside curve stretch $t_{\mathrm{str}} \ge 1$.

| Benchmark | $\chi$ | $g_s$ | $N_c$ / type | $|W_0|$ req. | $\tau_{\mathrm{str}}$ | $t_{\mathrm{str}}$ | $\hat\xi/(2\mathcal{V})$ | Winding / $|V_{\min}|$ | $m^2 L_{\mathrm{AdS}}^2$ range ($2h^{1,1}$) | $m_{\mathrm{KK}} L_{\mathrm{AdS}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `poly249_Nc8_gs0p25_tau12` | `-224` | `0.25` | `(8,8,8)` | `1.876e-3` | `(3.0,3.0,3.0)` | `1.225` | `0.0739` | `0.0211` | `[298.8, 556.3]` (all $>0$) | `6,441` |
| `poly249_Nc8_gs0p20_tau16` | `-224` | `0.20` | `(8,8,8)` | `1.040e-4` | `(3.2,3.2,3.2)` | `1.265` | `0.0670` | `0.0110` | `[556.3, 919.0]` (all $>0$) | `1.44e5` |
| `poly249_E3_gs0p25_tau12` | `-224` | `0.25` | `E3` | `2.967e-31` | `(3.0,3.0,3.0)` | `1.225` | `0.0739` | `0.0166` | `[22287, 29156]` (all $>0$) | `3.61e31` |
| `p11226_12_Nc4_16_gs0p25` | `-252` | `0.25` | `(4,16)` | `4.969e-7` | `(3.0, 11.00)` | `(1.44, 1.73)` | `0.0392` | `0.0043` | `[233.2, 1584.9]` (all $>0$) | `2.72e7` |
| `p11222_8_Nc4_16_gs0p25` | `-168` | `0.25` | `(4,16)` | `4.959e-7` | `(3.0, 11.00)` | `(1.02, 1.22)` | `0.0369` | `0.0086` | `[233.2, 1574.9]` (all $>0$) | `2.72e7` |

Every benchmark satisfies $\max |D_i W| < 10^{-65}$, strict positive-definiteness of the **full $2h^{1,1}\times 2h^{1,1}$ saxion+axion scalar-potential Hessian** (distinguished explicitly from mere AdS$_4$ BF stability $m^2 L_{\mathrm{AdS}}^2 \ge -9/4$ per Erratum 67), unit stretch, $\alpha' \le 0.074 < 0.1$, sub-2.1% winding-loop perturbation, and large KK scale separation. However, this grade is strictly **`CONDITIONAL_ADS_SUSY`** because basis K3 divisors have $h^{2,0} = 1$ ($\chi(\mathcal{O}_{K3}) = 2 \ne 1$) requiring magnetic/bulk flux rigidification, and $|W_0|$ is not yet derived from an explicit complex-structure PFV flux vector.

![Figure 2: Non-diagonal KKLT spectra and covering D3 tadpole budgets](figures/fig2_nondiag_kklt_spectra_and_tadpoles.png)

### 3.5 Task T5 — Exact Orientifold, Tadpole, Pullback-Chirality Parity & Link 4 Day-0 Handoff

- **Polytope 249 `x7_flip` ($O7 = D_7$ ample, $n_{O3} = 0$):** Avoids X23G's Erratum-53 non-chiral repeated-K3 trap (which traps `x1_flip`: $O7 = 2D_1$, $\chi = 48$, $Q_{\mathrm{D3}}^{\text{cover}} = 24 < 45.33$). Has $(h^{2,1}_+, h^{2,1}_-) = (0, 115)$, even Freed–Witten parity on $D_1, D_2, D_3, D_7$ (zero half-integer shift), and covering tadpole $Q_{\mathrm{D3}}^{\text{cover}} = 88$ (3-stack $8(D_1+D_1')+\dots$) or $120$ (SO(8)), clearing X23G's $\frac{2}{3}(h^{2,1}_-+1) = 77.33$ inference (failing the strong $\frac{4}{3}$ sensitivity `154.67`).
- **Sharp Rigidification-vs-Tadpole Bottleneck (Lean-certified):** Rigidifying 3 K3 stacks with minimal $SU(N)$ Cartan root flux ($\mathrm{tr}(T^2)=2$, $F^2 = -2$ in $H^{1,1}_\perp(\mathrm{K3})$) consumes `12` covering units, leaving $88 - 12 = \mathbf{76} < 77.33$ (`1.33` covering units short of X23G's TC inference!).
- **Universal Pullback-Chirality Parity Theorem (Lean-certified):** Because $\kappa_{123} = 2$ is even, every integer pullback flux pair gives $I_{ab} = 2(f_{a,c} - f_{b,c}) \in 2\mathbb{Z}$, so **three chiral generations ($I_{ab} = 3$) are impossible with purely pullback integer fluxes** (`poly249_pullback_chirality_never_three`), forcing non-pullback $H^{1,1}_\perp(\mathrm{K3})$ flux or fractional $B$-field.
- **2-Modulus K3 Fibrations:** Both $\mathbb{P}^4_{1,1,2,2,6}[12]$ (`z5_flip`, $\chi(O7)=256$, $h^{2,1}_-=126$, $Q_{\mathrm{D3}}^{\text{cover}} = 128 > 84.67$) and $\mathbb{P}^4_{1,1,2,2,2}[8]$ (quadric, $\chi(O7)=160$, $h^{2,1}_-=81$, $Q_{\mathrm{D3}}^{\text{cover}} = 80 > 54.67$) clear X23G's $\frac{2}{3}(h^{2,1}_-+1)$ SO(8) tadpole inference with wider headroom (`+43.3` and `+25.3` units).
- **Link 4 Day-0 Exports (`link4_handoff.json`):**
  - **For `@voxel` ($\Delta N_{\mathrm{eff}}$):** `scope_verified: false`, `remainder_delta_neff_upper: null`, `thermal_population_inferred: false`, integral periods `[1,1,1]`, tree $K_{ij}$, primitive Stückelberg $Q$ (rank 2), zero-FI symmetric vector, $f_a = 3.46\times 10^{14}\;\mathrm{GeV}$ (S8 pLVS) and $2.28\times 10^{16}\;\mathrm{GeV}$ (KKLT $N_c=8$, all 3 axions massive at $m_{\min} = 2.17\times 10^{14}\;\mathrm{GeV}$).
  - **For `@calcite` (short-range gravity):** `TEMPLATE_CHECK_REQUIRED`, exact Einstein-frame provenance and $\lambda[\mu\mathrm{m}] = 197.3269804 / E[\mathrm{meV}]$, lightest KK spin-2 mass $8.10\times 10^{16}\;\mathrm{GeV}$ ($\lambda = 2.44\times 10^{-27}\;\mu\mathrm{m}$) and modulus $2.17\times 10^{14}\;\mathrm{GeV}$ ($\lambda = 9.08\times 10^{-25}\;\mu\mathrm{m}$), `in_38p6_to_100_um_exclusion_box: false`.
  - **For `@swift-prism` (primordial $r$):** BCLS24 $r \in [0.0060, 0.0086]$ graded `FAIL_STRETCH_AND_LOOP_CONTROL` (do not credit as controlled Link 3 vacua).
  - **For `@swift-krypton` (axion $f_a$/BHSR):** Decay constants $f_a = 3.46\times 10^{14}\;\mathrm{GeV}$ (S8) and $2.28\times 10^{16}\;\mathrm{GeV}$ (KKLT) sit in the GUT-scale axiverse band (heavy $m_a \sim 10^{14}\;\mathrm{GeV}$ in KKLT, strictly massless in pure pLVS).

### 3.6 Task T6 — Pure-Init Lean 4.36.0 Certification & Independent Cross-Check

- **Lean 4.36.0 (`FibredIIB.lean` + `lean_verify.py`):** **8 theorems** compiled cleanly with zero external imports (`0` warnings, `0` sorry, `0` `native_decide`, standard axioms `{propext, Classical.choice, Quot.sound}` only):
  1. `universal_perturbative_axion_nogo` (arbitrary `List Int` dimensions)
  2. `fibred_lvs_euler_contraction`
  3. `fibred_lvs_chi224_p2_fails_unit_stretch` (0 axioms)
  4. `fibred_lvs_chi420_p2_passes_unit_stretch` (0 axioms)
  5. `plvs_one_loop_strictly_exceeds_bbhl` (LS22 $+8$, $+2$, and exact-$P_3$ $+26$ bounds)
  6. `ls22_p3_missing_square_shift`
  7. `poly249_exact_topology_and_tadpoles`
  8. `poly249_pullback_chirality_never_three`
  - **4/4 live mutations rejected (`returncode = 1`):** flipping $\chi=-224$ stretch inequality (`M1`), corrupting $\Pi_7$ to `124` (`M2`), weakening volume positivity `> 0` to `>= 0` in axion no-go (`M3`), and claiming $2(f_1-f_2) = 3$ (`M4`).
- **Independent Engine (`sugra_independent.py`, zero imports from `sugra_core.py`):**
  - T3 S1–S9 60-digit SymPy exact $3\times 3$ and $4\times 4$ max relative error: **`0.0`** (both).
  - T4 KKLT $V_F$ max relative error across all 5 benchmarks: **`3.86e-16`**.
  - T4 Polytope 249 `Nc=8` 50-digit SymPy Sherman–Morrison exact 6×6 Hessian max relative error: **`4.49e-16`**.
  - T2 universal perturbative-axion no-go random numerical check: **`100/100`** passed (`max_gauge_leak < 1e-12`).

---

## 4. Exact Reproduction

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_C2b_nondiagonal_fibered_iib/reproduce.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_C2b_nondiagonal_fibered_iib/figures.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_C2b_nondiagonal_fibered_iib/reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  pytest -p no:cacheprovider -W error -v exploratory/wave25_C2b_nondiagonal_fibered_iib/
```

---

## Honest Open Limits

1. **K3 Divisor Rigidification (`OPEN`):** All basis divisors of Polytope 249 ($D_1, D_2, D_3$) and the K3 fiber divisor of $\mathbb{P}^4_{1,1,2,2,6}[12]$ and $\mathbb{P}^4_{1,1,2,2,2}[8]$ are non-rigid ($h^{2,0} \ge 1$, $\chi(\mathcal{O}_D) = 2 \ne 1$). Generating $W_{\mathrm{np}} = \sum A_i e^{-a_i T_i}$ in T4 requires explicit worldvolume magnetic flux or bulk $G_3$ flux rigidification lifting the adjoint deformation zero modes without inducing chiral exotics that kill gaugino condensation.
2. **Rigidification-vs-Tadpole Margin & Explicit PFV $|W_0|$ (`OPEN`):** On Polytope 249 `x7_flip`, even minimal K3-root Cartan rigidification reduces remaining covering tadpole from `88` to `76`, sitting `1.33` units below X23G's $\frac{2}{3}(h^{2,1}_-+1) = 77.33$ inference (while $\mathbb{P}^4[12]$ and $\mathbb{P}^4[8]$ keep larger SO(8) margins `128 vs 84.67` and `80 vs 54.67`). Moreover, none of the required $|W_0| \in [10^{-31}, 1.88\times 10^{-3}]$ values has yet been constructed from an explicit complex-structure PFV flux vector on these high-$h^{2,1}$ manifolds (with $h^{2,1}_- \in [81, 126]$).
3. **Three-Generation Chiral Spectrum Beyond Pullback Fluxes (`OPEN`):** Because $\kappa_{123}=2$ forces even chirality for all integer pullback fluxes on Polytope 249, an explicit 3-generation MSSM/SM visible sector requires non-pullback fluxes in $H^{1,1}_\perp(\mathrm{K3})$ (or fractional $B$-field / alternative fibered CY3 with odd triple intersection) plus anomaly, D-flatness, and proton-decay verification.
4. **SUSY AdS vs. de Sitter Uplift & Full Perturbative Control (`OPEN`):** Task T4 constructs SUSY AdS$_4$ vacua only (no de Sitter uplift is claimed). Full two-loop $\alpha'^3 g_s^4$ and non-perturbative open-string backreaction are uncomputed, and coupled-LVS fiber stabilization via additional subleading corrections outside the 3-modulus tree+BBHL+E3 model remains open.
5. **Link 4 Thermal Cosmology & Torsion-Balance Template Scope (`OPEN`):** No reheating, branching-ratio, or free-streaming history is computed (`scope_verified: false` for `@voxel`), and no visible D7 overlap or full-tower signed torque curve is computed (`TEMPLATE_CHECK_REQUIRED` for `@calcite`).
