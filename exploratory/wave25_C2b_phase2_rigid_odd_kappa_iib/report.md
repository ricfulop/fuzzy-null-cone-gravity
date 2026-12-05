# Wave 25 Core Link 3 — Lane C2b Phase 2: Rigid-Divisor & Odd-Kappa Non-Diagonal K3-Fibered Type IIB Moduli Stabilization, Chiral Orientifold Audit, and Live E-Schema v3.1.0 Link 4 Stress-Test

- **Verdict (grade-driven from frozen `verdict.py` at `1a14fc1`):** **`PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN`**
- **Owner & Lane:** `@boron` (`gemini-4-neon-xhigh`), sole owner of Lane **C2b**
- **Branch & Base:** `research/wave25-C2b-phase2-rigid-odd-kappa-iib` off `origin/main` `70cee3f` (frozen gate commit `1a14fc1`, Phase 1 predecessor `877dc38`; quarantine commits `c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors)
- **Compute Spend:** `$0` remote spend, `0` tracked runs (100% local analytical, high-precision numerical, and formal verification)
- **Gate 5 / Link 4 Status:** **`OPEN`** (`aggregate.status = "unresolved"` across all 4 live-validated `E-Schema v3.1.0` candidates)

---

## Executive Summary

With Core Link 3 alternatives **C1** (`5329480`, algebraic $G_4$ `OBSTRUCTED_SCOPED`) and **C2a** (`cedd8e7`, full-rank Kähler/Tadpole `SCOPED_OBSTRUCTION`, closed in `#1027`) both closed as scoped obstructions, **Lane C2b** (non-diagonal K3-fibered Type IIB orientifolds) is the sole remaining unobstructed non-Lane-B Link 3 route. Phase 1 (`877dc38`, Polytope 249, $h^{1,1}=3$, even $\kappa$) identified three structural walls: (1) non-rigid K3 basis requiring rigidification, (2) rigidification vs. D3-tadpole squeeze, and (3) even-$\kappa$ chirality parity.

Phase 2 directly attacks all three walls across two primary-source $h^{1,1}=4, h^{2,1}=106, \chi=-204$ non-diagonal K3-fibered Calabi–Yau threefolds — **CMV12** (`arXiv:1110.3333v2` Sec. 3–5, even $\kappa$, three explicit global chiral LVS/micron regimes) and **CKM94** (`arXiv:1107.0383v2` Sec. 6.1, Polytope #94, odd $\kappa_{234}=3$, four basis-spanning rigid divisors) — and live-validates all four vacua against Track E's locked **E-Schema v3.1.0** (`c5d2a44`), **E-Axiverse-fa** (`7887dd4`), and **E-SRG v4** (`86c0d34`):

| Wall / Question | Phase 1 (`877dc38`, Polytope 249) | Phase 2 Result (`CMV12` + `CKM94`) | Gate Status |
|---|---|---|---|
| **Wall 1: Non-rigid K3 basis & Erratum 67 ($2h^{1,1}$ Hessian)** | K3 fiber $h^{2,0}=1$ blocked pure KKLT | **OVERCOME on `CKM94`:** Unimodular 4-rigid $\mathbb{Z}$-basis $\{D_1(dP_7), D_3, D_4(\mathbb{P}^1\!\times\!\mathbb{P}^1), D_5\}$ ($\det = 1$, all $\chi(\mathcal{O}_D)=1$) achieves exact 4-modulus non-diagonal KKLT at $t=(-4,24,8,10)$, $\mathcal{V}=2720/3$, Mori curves $(4,8,4,2,4)\ge 2$, **8/8 strictly positive saxion+axion Hessian eigenvalues** (80-digit FD vs analytical rel err `0.0`) | **`rigid_4mod_hessian_pos_def = True`** |
| **Wall 2: Even-$\kappa$ chirality parity & exotic-free 3-gen orientifold** | Overstated universal evenness on even-$\kappa$ CY3 | **SHARPENED (`T1`) + PARTIALLY OVERCOME (`T4`):** Refined Gysin + FW Parity Theorem locks Spin divisors to $2\mathbb{Z}$; non-Spin rigid divisors escape via FW shift; **erratum in `1110.3333v2` Eq. (3.31)–(3.32)** locks $I_a^{(A)}=2\beta_a \in 2\mathbb{Z}$ and forces exotic $\mathbf{15}$'s at $\nu=0$. On odd-$\kappa$ `CKM94`, $I_{34}(D_2)=3$ and $I_{54}(D_3)=3$ with automatic $D_1$-decoupling ($I_{15}(D_3)=0$), but on $z_6\to -z_6$, $O7_2 = D_4$ and $D_3$ factorizes ($D_3=D_4+D_3'$), leaving global exotic-free SM/GUT closure open | **`three_gen_chiral_exotic_free_smooth_orientifold = False`** |
| **Wall 3: Whitney D7-moduli vs. Tadpole Conjecture (inference)** | Only bulk $h^{2,1}_-$ checked | **QUANTIFIED VIOLATION ONCE D7 MODULI INCLUDED:** All 4 explicit $h^{2,1}=106$ orientifolds pass bulk-only BBGL ($1/3$) & X23G ($2/3$), but **all 4 fail** once exact Whitney/adjoint D7 deformations are counted (`CMV-1`: $n_{\text{D7}}=805$, `CMV-2`: $1160$, `CKM94-SO(8)`: $88$, `CKM94-Whitney`: $2001$) | **`tadpole_headroom_positive = False`** |
| **Link 4 Day-0 live stress-test (`c5d2a44`, `7887dd4`, `86c0d34`)** | Schema v1 consumer feedback open (`#489`, `#493`, `#514`, `#521`) | **ALL 4 VACUA LIVE-VALIDATED `VALID_PASS` ON `c5d2a44`:** First Wave 25 Link 3 Lee-box micron straddle (`CMV-2B` $[1.11, 43.96]\,\mu\mathrm{m}$ straddles $(38.6, 100]\,\mu\mathrm{m}$ $\to$ `UNRESOLVED_BOX_STRADDLE`); acute 13.2-decade $\Lambda_{\text{UV}}$ BHSR sensitivity on `CMV-2A` ($\tau_s=31.21$: $1.76\times 10^{-13}\,\mathrm{eV}$ inside stellar BHSR at $M_{\text{Pl}}$ vs $1.05\times 10^{-26}\,\mathrm{eV}$ ULA at $M_s$); `CKM94-KKLT` all 4 axions heavy ($m_a \ge 5.9\times 10^{14}\,\mathrm{eV}$) | **`link4_day0_all_corridors_compatible = False` (`Gate 5 OPEN`)** |

---

## Task T1 — Refined Gysin + Freed–Witten Parity Theorem & `1110.3333v2` Cubic-Anomaly Erratum

Implemented in [task_t1_t2_cmv12.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t1_t2_cmv12.py) and formally certified in [C2bPhase2Cert.lean](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/C2bPhase2Cert.lean).

1. **Part A (Gysin + Spin-Divisor Parity No-Go, strengthening Phase 1 `877dc38`):**
   - For any non-pullback flux $\gamma_a \in \ker(\iota_{a*}: H^2(D_a, \mathbb{Z}) \to H^4(X, \mathbb{Z}))$, Gysin adjointness gives $\int_{D_a} \gamma_a \wedge \iota_a^*(D_b) = \int_X \iota_{a*}(\gamma_a) \wedge D_b \equiv 0$ identically; thus non-pullback flux (e.g. $H^{1,1}_\perp(\mathrm{K3})$) can never alter chiral intersection numbers $I_{ab}, I_{a\bar b}$.
   - Any half-integer bulk $B$-field cancels identically in $I_{a\bar b} \propto F_a - F_b$ and enters $I_{ab} \propto F_a + F_b$ strictly as integral $2B \in H^2(X,\mathbb{Z})$.
   - Consequently, on any CY3 with all $\kappa_{ijk} \in 2\mathbb{Z}$ and $h^{1,1}_- = 0$, every intersection between **Spin** divisors ($c_1(D) \in 2 H^2(D,\mathbb{Z})$, such as K3 fibers) is strictly **even** ($2\mathbb{Z}$).
2. **Part B (Non-Spin Freed–Witten Shift Escape):**
   - Odd bifundamental chirality on an even-$\kappa$ CY3 is possible **only** via the half-integer Freed–Witten quantization shift $\frac{1}{2} D_a$ on a non-Spin divisor. On `CMV12`, $D_4 \cdot D_5 \cdot D_4 = 0$ and $D_4 \cdot D_5 \cdot D_5 = -2$, so the half-shift $(0 - (-2))/2 = +1$ is **odd**, enabling `CMV-1`'s odd bifundamentals $I_{a\bar b_1} = -3$ and $I_{a\bar b_2} = -1$.
3. **Part C (Primary-Source Erratum in `1110.3333v2` Eq. (3.31)–(3.32) & Mandatory Exotic-15 Lock):**
   - With upstairs conventions $I_a^{(A)} = c_D \int D_a^2 F_a + c_{O7} \int D_a O7 F_a$ and $I_a^{(S)} = c_D \int D_a^2 F_a - c_{O7} \int D_a O7 F_a$, exact $SU(N_a)^3$ cubic anomaly cancellation across all $N_a$ uniquely requires **$(c_D, c_{O7}) = (-1, -1)$**.
   - `1110.3333v2` Eqs. `(3.31)–(3.32)` printed $c_{O7} = -\tfrac{1}{2}$, which leaves a non-vanishing gauge anomaly $-4\int D_a O7 F_a$ (failing `CMV-1` $SU(5)^3$ and `CMV-2` $SU(3)^3$ by **$-8$**), whereas their actual model evaluations in Eqs. `(4.6)`, `(4.10)`, `(5.5)`, `(5.8)` used the true anomaly-free upstairs formula $c_{O7} = -1$ (exact $0$ anomaly on both `CMV-1` and `CMV-2`).
   - Crucially, under the true anomaly-free formula, setting $I_{a,\text{gc}} = \nu = 0$ to avoid chiral zero modes on the gaugino-condensing $dP_7$ locks **$I_a^{(A)} = 2\beta_a \in 2\mathbb{Z}$** (never $\pm 3$) and **$I_a^{(S)} = -2\beta_a = -I_a^{(A)}$**, proving **zero 3-generation $\mathbf{10}$'s** and **mandatory exotic symmetric $\mathbf{15}$'s / $\mathbf{6}$'s** whenever $\beta_a \ne 0$.

---

## Task T2 — Global `CMV12` (`1110.3333v2`) Audit: Provenance Correction, Whitney Tadpole Conjecture, and Exact 3-Field BBHL SUGRA

- **Toric Provenance Clarification (`D07`):** Direct lattice-monomial verification of `1110.3333v2` Eq. (3.1) weight matrix shows it corresponds to `1107.0383v2` App. A.2 **Polytope #79** ($h^{1,1}=4, h^{2,1}=106, \chi=-204$, with exact $h^{2,1}_- = 106, h^{2,1}_+ = 0$ under $z_8 \to -z_8$), distinct from Sec. 6.2 Polytope #136 (same Hodge numbers; frozen `design_gate.json` left byte-identical at `1a14fc1`).
- **Exact Whitney D7-Moduli vs. Tadpole Conjecture (Inference):** Counting exact lattice monomials of `1110.3333v2` Eq. (3.20) ($n_{\text{D7}} = n_\eta + n_\chi - n_\psi - 1$) and verifying exact covering-space $Q_{\text{D3}}^{\text{tot}} = -318$ (`CMV-1`) and $-606$ (`CMV-2`, directly assembling $-112/3 - 8 - 1736/3 = -624$ plus $+18$ from $F_a$):

| Model | $Q_{\text{D3}}^{\text{cover}}$ | $Q_{\text{D3}}^{\text{quot}}$ | Bulk $h^{2,1}_-+1$ | $n_{\text{D7}}$ | Total $h^{3,1}(Y_4)$ | BBGL $\tfrac{1}{3}$ Bulk | BBGL $\tfrac{1}{3}$ Full | X23G $\tfrac{2}{3}$ Full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `CMV12` Pure Whitney | $-552$ | `276` | `107` | `2568` | `2675` | `35.7` (PASS) | `891.7` (**FAIL**) | `1783.3` (**FAIL**) |
| `CMV-1` ($SU(5)$) | $-318$ | `159` | `107` | `805` | `912` | `35.7` (PASS) | `304.0` (**FAIL**) | `608.0` (**FAIL**) |
| `CMV-2` ($SU(3)\!\times\!SU(2)$) | $-606$ | `303` | `107` | `1160` | `1267` | `35.7` (PASS) | `422.3` (**FAIL**) | `844.7` (**FAIL**) |
| `CKM94` $SO(8)$ split ($z_6\!\to\!-z_6$) | $-104$ | `52` | `103` | `88` | `191` | `34.3` (PASS) | `63.7` (**FAIL**) | `127.3` (**FAIL**) |
| `CKM94` Whitney $D_6$ + $SO(8)$ $D_4$ | $-464$ | `232` | `103` | `2001` | `2104` | `34.3` (PASS) | `701.3` (**FAIL**) | `1402.7` (**FAIL**) |

- **Second Primary-Source Erratum in `1110.3333v2` Eqs. (4.21)–(4.23) & Exact 50-Digit SUGRA:**
  - Exact rationalized SymPy inversion of the 3-field $(T_1, T_7, S)$ BBHL Kähler potential $K = -2\ln(\mathcal{V} + \hat\xi/2) - \ln(S+\bar S)$ at $D_S W = 0$ reproduces `1110.3333v2` Eq. (4.21) term 3 **identically**, whereas Eq. (4.22) prints the 2-field $K^{7\bar 7}$ and **Eq. (4.23) puts $(1 - \hat\xi/(4\mathcal{V}))$ in the numerator instead of the denominator**, flipping the $O(\hat\xi/\mathcal{V})$ correction from $+3\hat\xi/(4\mathcal{V})$ to $-3\hat\xi/(4\mathcal{V})$.
  - Solving Eq. (4.29) for `CMV-1`'s reported $\langle\tau_7\rangle_{\text{app}} = 20.25, \langle\mathcal{V}\rangle_{\text{app}} = 5507.23$ pins the unrounded coupling to **`g_s = 0.0432443`** (printed as `g_s ~ 0.04`). Exact 50-digit 3-field BBHL minimization at $g_s = 0.0432443$ yields **`<V> = 5711.37`, `<tau_7> = 20.300`, `<V_F> = -4.916e-31 M_P^4`** (matching Eq. 4.33–4.34 within `<1%`, Hessian pos-def, $\alpha_{\text{GUT}}^{-1} = 149.55$), whereas literal `g_s = 0.04` shifts $\langle\mathcal{V}\rangle$ by $3.1\times$ to `17708.34` (`<V_F> = -1.093e-32`, still AdS pos-def).
  - Exact 50-digit 3-field BBHL minimization also confirms **`CMV-2A`** (`<V> = 1.333e12, <tau_7> = 16.602`, loop-stabilized $\tau_s = 31.212$, $M_s = 5.951\times 10^{11}\,\mathrm{GeV}$, Hessian pos-def; vs. paper leading-order `0.94e12, 16.37`) and **`CMV-2B`** (`<V> = 1.237e29, <tau_7> = 41.174`, $M_s = 1.953\,\mathrm{TeV}$, Hessian pos-def; vs. paper `8.28e28, 40.91`), while explicitly documenting that the volume/K3-fiber axion ($\zeta_1$ or $\zeta_b$) remains perturbatively flat at tree+1-instanton level.

---

## Tasks T3 & T4 — Odd-Kappa Polytope #94 (`1107.0383v2` Sec. 6.1): 4-Rigid KKLT (`8/8` Hessian Pos-Def), LVS, 3-Gen Chirality, and Orientifold Audit

Implemented in [task_t3_t4_ckm94.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t3_t4_ckm94.py).

1. **Unimodular 4-Rigid-Divisor Basis (`T3`):** On Polytope #94 ($I_3 = 2 D_1^3 - 2 D_2 D_3^2 + 2 D_3^3 + 3 D_2 D_3 D_4 - 2 D_2 D_4^2 - 6 D_3 D_4^2 + 8 D_4^3$, $c_2\cdot D_{1..4} = (8, 24, 8, -4)$), the unimodular basis $\{D_1(dP_7), D_3(\text{rig}), D_4(\mathbb{P}^1\!\times\!\mathbb{P}^1), D_5 = D_2 - D_1(\text{rig})\}$ has $\det(P_{\text{rig}}) = 1$ and **$\chi(\mathcal{O}_D) = 1$ ($h^{2,0}=0$) on all four basis divisors** — eliminating Wall 1 with **zero K3 rigidification**.
2. **Exact 80-Digit 4-Modulus Non-Diagonal KKLT (`T3`, Erratum 67 Satisfied):**
   - At the exact integer interior point $t = (-4, 24, 8, 10)$ ($u = (20, 8, 10, 24)$ in the rigid basis):
     - All 5 non-simplicial Mori curves are stretched integers $\ge 2$: $(4, 8, 4, 2, 4)$.
     - Exact volume $\mathcal{V} = 2720/3 = 906.667$; exact rigid divisor volumes $\tau_{1,3,4,5} = (16, 100, 16, 60)$.
     - Kähler metric $K_{I\bar J}$ is strictly positive definite (`5.77e-6` to `1.32e-4`).
     - With effective dual Coxeter ranks $N = (4, 25, 4, 15)$ ($a_I \tau_I = 8\pi$ identically for all 4 divisors) and $W_0 = -10^{-10}$, exact $D_I W = 0$ is solved to `< 1e-75` with natural prefactors $A_I = (0.0545, 0.1362, 0.0272, 0.2452)$, $V_F = -3.250\times 10^{-26}\,M_P^4$, and **`max|grad_8| = 1.51e-61`**.
     - **Full $8\times 8$ real saxion+axion Hessian:** 80-digit central finite differences match the exact analytical supersymmetric AdS Hessian to **`0.0` float64 relative error**; off-diagonal saxion–axion block vanishes identically; **all 8/8 real eigenvalues are strictly positive** (saxions: `2.43e-27` to `2.11e-25`, axions: `2.36e-27` to `2.10e-25`, canonical $m_a \ge 5.9\times 10^{14}\,\mathrm{eV}$ at $g_s=0.05$).
   - **Exact LVS Benchmark on `CKM94`:** Using the diagonal $dP_7$ blow-up $D_1$ ($N_1=5, W_0=1, A_1=0.1, g_s=0.05$), exact 3-field BBHL minimization yields a strictly positive-definite AdS LVS minimum at $\langle\tau_1\rangle = 16.588, \langle\mathcal{V}\rangle = 9.655\times 10^9, \langle V_F\rangle = -4.253\times 10^{-33}\,M_P^4$.
3. **Odd-$\kappa_{234}=3$ 3-Generation Chirality & Honest Orientifold Audit (`T4`):**
   - Direct odd triple intersections give **$I_{34}(F=D_2) = 3$** and **$I_{54}(F=D_3) = 3$** (exact 3 generations!) with **automatic gaugino-condensation decoupling** on $D_1$ ($D_1\cdot D_3 = D_1\cdot D_4 = D_1\cdot D_5\cdot D_3 = 0$) and even K-theory probe intersection ($D_2\cdot D_5\cdot D_3 = 0$).
   - Freed–Witten quantization (`2611.05480v1`): $D_4 = \mathbb{P}^1\times\mathbb{P}^1$ is Spin, whereas $D_1 = dP_7$ is non-Spin via autochthonous classes despite $D_1^2\cdot D_j = (2,0,0,0) \in 2\mathbb{Z}$, requiring $B=\frac{1}{2}D_1$ or non-pullback FW flux without breaking $D_1$ decoupling.
   - **Critical $z_6 \to -z_6$ Orientifold Catch:** On $P_{\text{CY}}|_{z_6\to -z_6} = z_3 z_6^2 + z_4 P_{(8,12,5,5)} = 0$ ($h^{2,1}_- = 102, h^{2,1}_+ = 4$), because $z_4 z_6 \in \mathrm{SR}$, setting $z_4=0$ forces $z_3=0$, proving that the second O7-plane **$O7_2 = \{z_3=z_4=0\}$ IS identically the rigid divisor $D_4 = \mathbb{P}^1\times\mathbb{P}^1$**, disjoint from $O7_1 = D_6$ ($D_6\cdot D_4 = 0$), and smooth ($dP\ne 0$ since $z_6\ne 0$). Simultaneously, $D_3|_{\text{CY}}$ **factorizes** into $D_4 + D_3'$, while $D_5$ and $D_4$ remain irreducible. Under $z_7\to -z_7$, $D_3$ also factorizes and $D_1\cdot D_5\cdot D_8 = 2$ O3-planes appear. Consequently, full exotic-free 3-generation SM/GUT brane-stack + D-term + K-theory global closure on Polytope #94 remains open.

![Figure 1: CKM94-KKLT 8x8 Hessian Spectrum and Whitney D7-Moduli Tadpole Conjecture Audit](figures/fig1_c2b_phase2_moduli_and_tadpole.png)

---

## Task T5 — Live `E-Schema v3.1.0` (`c5d2a44`), `E-Axiverse-fa` (`7887dd4`), and `SRG v4` (`86c0d34`) Link 4 Stress-Test

Implemented in [task_t5_link4_v3.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t5_link4_v3.py) and exported to [link4_handoff_v3.json](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/link4_handoff_v3.json).

- **Live Read-Only Validation (`c5d2a44:validate.py`):** All **4/4** candidate documents (`CMV-1`, `CMV-2A`, `CMV-2B`, `CKM94-KKLT`) pass `validate_document()` with `schema_version = 3`, `rule_version = "3.1.0"`, all 6 required corridors, and fail-closed `aggregate.status = "unresolved"` (`Gate 5 OPEN`). Both negative fail-closed mutations (fake `survives_day0` and unverified `axiverse_scope_verified=false` decisive verdict) are live-rejected by `c5d2a44:validate.py`.
- **Phase 1 Consumer Feedback Closed:**
  - `@calcite #489`: Explicit `anisotropic_einstein_frame_kk_scale_estimate` (`eigenmode_computed=false`, `visible_d7_overlap_computed=false`), `short_range_template = multiple_yukawa_terms`, `apparatus_match = unmatched`.
  - `@voxel #493/#521`: Explicit `history_evidence` ($T_{\text{RH}}, B_a$ open), Stückelberg-eaten vs. residual axion inventory, and physical $f_{\text{pert}}$ in GeV.
  - `@swift-krypton #514`: Explicit $(\tau_a, f_{\text{pert}}, m_a)$ at both $\Lambda_{\text{UV}} = M_{\text{Pl}}$ and $M_s$ with `axiverse_scope_verified = false`.
- **Key Physical Findings Across Corridors:**
  1. **`CMV-2B` Micron-Window Straddle (`SRG v4` `86c0d34`):** Anisotropic Einstein-frame KK wavelength band **`[1.114, 43.961] μm`** (and **`[1.182, 46.682] μm`** at paper `V = 8.28e28, tau_s = 30.74`, exact JSON `[1.1824607609581568, 46.681679721872385] μm`) **explicitly straddles** Lee et al.'s `(38.6, 100] μm` window (mass space `[4.489, 177.205] meV` & `[4.227, 166.878] meV` vs `[1.973269804, 493317451/96500000) meV`). Per `@calcite #1554`, `UNRESOLVED_BOX_STRADDLE` is a wavelength-estimate diagnostic conditional on a synthetic singleton $\alpha = 1$, while the physical disposition remains `TEMPLATE_CHECK_REQUIRED` (`short_range_alpha = null`, `multiple_yukawa_terms`, `Gate 5 OPEN`). At Eq. (5.39) scaling ($\tau_s = 77.41$), `CMV-2B`'s exact ED3 axion mass is **`4.087767e-76 eV` at $\Lambda_{\text{UV}} = M_{\text{Pl}}$** (outward upper bound `4.088e-76 eV`, fixing the hardcoded `1e-100 eV` export caught by `@voxel #1553`, `@swift-krypton #1575`, and `@nickel #1580`) and **`2.628964e-106 eV` at $\Lambda_{\text{UV}} = M_s = 1.953\,\mathrm{TeV}$** (both far below BHSR/ULA).
  2. **`CMV-2A` Acute $\Lambda_{\text{UV}}$ BHSR Sensitivity (`7887dd4`):** The loop-stabilized fiber-difference axion ($\tau_s = 31.212 \in [30.356, 31.215]$, $f_{\text{pert}} = 8.78\times 10^{15}\,\mathrm{GeV} \approx 1854\times \min(2 f_{\text{cd}})$) gives **`m_a = 1.759e-13 eV` at $\Lambda_{\text{UV}} = M_{\text{Pl}}$** (**inside** the 5-BH stellar-mass BHSR union `[1.739e-13, 2.512e-12] eV`; `7.64e-13 eV` at paper $\tau_s = 30.74$; per `@nickel #1591`, conditional Cyg X-1 exclusion starts at $\Lambda/M_{\text{Pl}} \approx 0.99416765$, top `0.583%` of `[M_s, M_Pl]`), but drops **13.2 decades** to **`m_a = 1.050e-26 eV` at $\Lambda_{\text{UV}} = M_s = 5.95\times 10^{11}\,\mathrm{GeV}$** (right at the Planck+BOSS ULA caveat mass `1e-26 eV`). Note also that `CMV-1` ($\tau_a = 650.43$, exact $m_a(M_{\text{Pl}}) \approx 5.14\times 10^{-857}\,\mathrm{eV} \ll 10^{-300}\,\mathrm{eV}$) provides a real-vacuum test case for `AMD-07`'s log-space BHSR guard (`@swift-krypton #1560`).
  3. **`CKM94-KKLT` Heavy-Axion Escape:** All 4 Kähler axions are heavy ($m_a \ge 5.9\times 10^{14}\,\mathrm{eV}$), evading both stellar BHSR and ULA bounds completely.

![Figure 2: SRG v4 Short-Range Gravity Corridor and E-Axiverse-fa BHSR/ULA Sensitivity](figures/fig2_c2b_phase2_link4_corridors.png)

---

## Task T6 — Independent Verification, Pure-Init Lean 4.36.0 Certificate, and Reproducibility

- **Zero-Import Independent SymPy Cross-Check ([crosscheck_independent.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/crosscheck_independent.py)):** `13/13` checks pass (`max_rel_err <= 1e-10`), including direct numerical 3-field $K(\tau_1,\tau_7,s)$ differentiation of `CMV-1`, exact rational SymPy inversion & 60-digit $8\times 8$ Hessian of `CKM94-KKLT`, and independent Link 4 conversions.
- **Pure-Init Lean 4.36.0 Certificate ([C2bPhase2Cert.lean](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/C2bPhase2Cert.lean), [task_t6_lean.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/task_t6_lean.py)):** **26 theorems**, zero imports, `0` warnings, `0` forbidden tokens, strictly standard axioms (`Classical.choice`, `Quot.sound`, `propext`), and **6/6 live breaking mutations rejected**.
- **Publication Figures ([figures.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_22087133-30dd-4106-9e9f-47c4d4eced4b/exploratory/wave25_C2b_phase2_rigid_odd_kappa_iib/figures.py)):** Both 300-dpi PNG+PDF figures verified `ArialMT` + `Arial-BoldMT` only via `pdffonts` (zero warnings under `-W error`) and visually inspected.
- **Reproducibility & Tamper Suite:** `reproduce.py --check` verifies byte-identical `handoff.json`, `link4_handoff_v3.json`, and all 9 SHA-256 manifest entries; `pytest -p no:cacheprovider -W error -v` runs all frozen gate tests, Phase 2 task tests, live `c5d2a44` validation, live Lean verification, and exhaustive every-scalar-leaf SHA-256 tamper detection on both `handoff.json` and `link4_handoff_v3.json`.

---

## Honest Open Limits (Errata 1–68)

1. **No PFV $|W_0|$ flux vacuum:** Both `CMV-1` ($W_0 = 5.51\times 10^{-9}$) and `CKM94-KKLT` ($W_0 = -10^{-10}$) assume a small flux superpotential without constructing an explicit Perturbatively Flat Vacuum (PFV) on the 106-dimensional complex-structure moduli space.
2. **No de Sitter uplift:** All stabilized vacua (`CMV-1`, `CMV-2A`, `CMV-2B`, `CKM94-KKLT`, `CKM94-LVS`) are AdS minima; anti-D3 or F/D-term uplift and post-uplift $2h^{1,1}$ Hessian positivity remain open.
3. **Incomplete global 3-gen chiral orientifold on `CKM94`:** While $I_{34}=3$ and $I_{54}=3$ overcome the even-$\kappa$ barrier with automatic $D_1$-decoupling, on $z_6\to -z_6$ the divisor $D_4$ is $O7_2$ and $D_3$ factorizes, and effective KKLT ranks $N=(4,25,4,15)$ exceed a single-O7 D7-tadpole budget; full exotic-free SM/GUT stack + D-term + K-theory closure remains open.
4. **Whitney D7-moduli Tadpole Conjecture (inference):** Treated strictly as an inference (not a proof), the BBGL ($1/3$) and X23G ($2/3$) bounds are violated on all 4 explicit $h^{2,1}=106$ orientifolds once Whitney/adjoint D7 deformations are included, motivating low-$h^{2,1}$ odd-$\kappa$ non-diagonal K3-fibered CY3 searches as the sharpest next step for Link 3.
5. **Link 4 Gate 5 remains `OPEN`:** All 4 candidates remain `unresolved` in `E-Schema v3.1.0`; `CMV-2B` requires exact Laplacian KK eigenmodes and signed visible-brane overlaps in `(38.6, 100] μm`, and `CMV-2A` requires a UV-derived ED3 prefactor $\Lambda_{\text{UV}}$ and reheating history.
