# Wave 25 Lane C2c — Non-Class-3 Asymmetric Heterotic Orbifold Preflight

- **Lane ID:** `wave25_C2c_nonclass3_asym_orbifold`
- **Branch:** `research/wave25-C2c-nonclass3-asym-orbifold`
- **Core Link:** Link 3(c) — Compact SM-plus-gravity vacuum preflight (asymmetric heterotic orbifolds, strictly disjoint from Wave 23B excluded Class 3 / Erratum 49, Wave 25 X-C2a KT $SU(5)_3$, and Wave 25 C1b F-theory bisection lanes)
- **Primary Candidate:** `BKK_Z3_L30_1603_08313` — zero-geometric-modulus, $\mathcal{N}=1$, 3-generation SM Narain $\mathbb{Z}_3$ asymmetric orbifold (`arXiv:1603.08313v1`, `arXiv:1304.5621v1`, `arXiv:1311.4687v1`)
- **Comparison Benchmarks:** `arXiv:2604.07950v2` (Detraux–Faraggi–Percival) non-Class-3 free-fermionic $\mathbb{Z}_2\times\mathbb{Z}_2$ Pati–Salam models (`Class 0` Sec. 8, `Class 1b` Sec. 9, `Class 2a` Sec. 10)
- **Final Guarded Verdict:** **`C2C_OBSTRUCTED_SCOPED_BOTH_C1_AND_C2C4`**
- **Scope Ceiling:** `link3_full_pass_granted = false` (scoped obstruction on `BKK_Z3_L30_1603_08313` + documented limitations on `DFP` Classes 0, 1b, 2a; NOT a claim of full Link 3 closure or a universal no-go across all asymmetric orbifold constructions)
- **Frozen Task-0 Custody (`3869d89d`, 0-byte untouched):**
  - `design_gate.json` (`6c2214a1593786b7554b70b96d344e691a083b5fb1523e3fafeaf71b4ae7af42`)
  - `verdict.py` (`972037cb5089721404ad7f0dd4916944dce9c9cb7a7f3a6e8052ba6ef1f555f0`)
  - `test_gate.py` (`cd960daf84e3b59c3c8d73f338fd7180e6e9531d7c8df6acc7528686df44c59d`)
  - `provenance_record.json` (`4434d6c73219ce3e90707516f16943541cc4dd38cfdf73ff7b94f279d57ca018`)

---

## 1. Executive Summary of Probe Grades

| Probe | Grade | Witness / Key Exact Certificate |
|---|---|---|
| `P1_narain_spectrum_and_rigidity` | **`VERIFIED_PASS`** | Exact `768`-element glue group of $(22,6)$ even self-dual lattice `#30` ($|G|^2 = 4^7 \cdot 12 \cdot 3 = 589824$), $3 V_L^2 = 8 \in 2\mathbb{Z}$ (`V_bad` gives $28/3$ rejected), `48/48` Table 1 rows (`12 U + 36 T`, $D=3$, `3` net SM generations, `13/13` Eq. (13) superpotential invariants), **`0` untwisted geometric moduli**, **`0` non-standard neutral marginal currents**. |
| `P2_gs_anomalies_and_ky_unification` | **`OBSTRUCTED_SCOPED`** (`NONCANONICAL_KY_11_OVER_3`) | Witness `results/witness_p2_ky.json`: all `7/7` non-Abelian cubic/Witten & GS traces and **`220/220`** Abelian cubic $U(1)_i U(1)_j U(1)_k$ GS traces pass identically; hidden $SU(4)$ hadrons have integral electric charge. **Obstruction:** exact hypercharge Kac–Moody level is **`k_Y = 11/3`** (from both lattice norm $2|q_Y|^2$ and GS anomaly ratio), giving tree-level **`sin^2(theta_W)(M_s) = 3/14 = 0.2143 < 0.2312`**, running down to `0.1669` (pure MSSM) or `0.1533` (full Table 2). Also notes Eq. (8) prints $\frac{1}{2}\sqrt{5/3}$ ($\delta_{\mathrm{GS}}^2 = 5/12$) omitting uniform degeneracy $D=3$; full $D=3$ value is $\frac{3}{2}\sqrt{5/3}$ ($\delta_{\mathrm{GS}}^2 = 15/4$). |
| `P3_dflat_fflat_and_discrete_parity` | **`OBSTRUCTED_SCOPED`** (`UNBROKEN_NONANOMALOUS_U1X_AND_NO_DISCRETE_PARITY`) | Witness `results/witness_p3_u1x_parity.json`: Eq. (11) satisfies exact Abelian D-flatness ($D_a / \alpha_{A,a} = -10$ across all `9` active $U(1)$s, $D_{10}=0$), non-Abelian $SU(2)_a\times SU(2)_b$ D-flatness ($2-1-1=0$), and Eq. (13) tree F-flatness. **Obstructions:** (i) The `9` populated Eq. (11) VEV weights (uniquely forced up to $SU(2)_a\times SU(2)_b$ gauge by $M_{a,b} = 2v^2 I_2$) have exact Cartan rank **`7`** in `12D` (`rank(M_pop + FI) = 7`), leaving **`5` unbroken non-anomalous continuous Cartan $U(1)$s** (`U(1)_Y` + **`4` extra**: $Q_X, Q_Z, Q_a, Q_b$, contradicting Eq. 12); (ii) **universal $U(1)_X$ singlet D-flatness no-go on SM-neutral & hidden-color-singlet multiplets** (`13` rows trivial under $SU(3)_C\times SU(2)_L\times U(1)_Y \times SU(3)_1\times SU(3)_2\times SU(4)$: $\xi_X = 0$, $Q_X(f_2) = +1$, `12` others have $Q_X = 0$, **`0` have $Q_X < 0$** $\implies \langle f_2 \rangle = 0$; the `25` SM-only-neutral rows additionally include `12` hidden-color multiplets with `6` $Q_X<0$ fields whose VEVs would break $SU(3)_1\times SU(3)_2$); (iii) exact Smith Normal Form of the `9` populated weights is **`[1]^7`** (**`0` discrete matter parity**, even after adjoining primitive $10\alpha_A$), leaving RPV dim-4 operators `Q_48 L_10 Dbar_12`, `Q_48 L_41 Dbar_12`, `Q_48 L_42 Dbar_44`, and `L_10 L_42 Ebar_6` neutral under all `5` unbroken Cartan $U(1)$s. |
| `P4_holomorphic_masses_and_dilaton_racetrack` | **`OBSTRUCTED_SCOPED`** (`HOLOMORPHIC_SU3_2_PROTECTION_AND_STRONG_COUPLING_GS_GE_1`) | Witness `results/witness_p4_dilaton_holomorphic.json`: (i) On Eq. (11), hidden $SU(3)_2$ flavors `f_28`, `f_8`, `f_31` carry nonzero $(Q_X, Q_Z)$ and have **zero allowed holomorphic mass partners at all orders** (and Table 2 swaps $SU(3)_1$ [`6` remaining flavors] with $SU(3)_2$ [`9` remaining] relative to Table 1 + Eq. 13); (ii) 60-digit 4D $\mathcal{N}=1$ SUGRA high-precision numerical stationary points (IVT sign-change bracketed to $\pm 10^{-50}$, $|D_S W|/|W| < 1.5\times 10^{-58}$) and closed-form 60-digit analytic $2\times 2$ real Hessians ($H_{s\theta} \equiv 0$, $H_{ss}, H_{\theta\theta} > 0$, cross-checked against 60-digit FD to $<10^{-20}$) hold on all `6/6` Table 3 benchmarks, **yet all `6/6` TeV-scale uplift rows sit at $\operatorname{Re}(S) \in [0.4944, 1.0378]$, i.e., $g_s = 1/\sqrt{\operatorname{Re}(S)} \in [0.9816, 1.4222]$** (order-one/strong coupling, leaving nonperturbative Kähler corrections uncontrolled; at weak coupling $\operatorname{Re}(S)\approx 2$, Sec. 3.2 admits ISS $\Lambda_d$ and $m_{3/2}$ collapse). |
| `P5_lean_formalization` | **`VERIFIED_PASS`** | Lean `4.36.0` Pure-`Init` (`lean/C2cCert.lean`, `0` imports, `0` warnings): **`26/26` theorems** verified (`25` with zero axioms, `thm25` with `[propext]` only; `0` `Classical.choice`, `0` `Quot.sound`, `0` `sorryAx`) and **`12/12` live mutations killed**. |
| `P6_repro_hygiene_and_handoff` | **`VERIFIED_PASS`** | `reproduce.py --check` PASS; `100%` strict RFC-8259 JSON, `0` C0 bytes, `0` banned tokens, `0` hardcoded host paths; pure-ASCII ISO 32000 Arial-only PDF (`GOFYPY+Arial-BoldMT`, `GOFYPY+ArialMT`) + UTF-8 SVG; `diff -rq = 0` against `.git`-less mirror; `link3_full_pass_granted = false`. |

---

## 2. Exact First-Principles Findings on `BKK-Z3-L30` (`arXiv:1603.08313v1`)

### 2.1 Narain Lattice `#30`, Modular Invariance, and True Geometric Rigidity (`P1`)
- Base lattice $A_3^7 \oplus U(1)_{12} \oplus \overline{E_6}$ has discriminant $|\det| = 4^7 \cdot 12 \cdot 3 = 589824$. The explicit `5` glue generators of `arXiv:1304.5621v1` generate an exact **`768`-element** glue group with $|G|^2 = 589824$, all glue norms even, and all pairwise Lorentzian inner products integral — certifying an even self-dual $(22,6)$ Narain lattice.
- The $\mathbb{Z}_3$ shift $V_L$ of Eqs. (3)–(4) satisfies $V_L^2 = 8/3 \implies 3 V_L^2 = 8 \in 2\mathbb{Z}$ and $3 V_L \in \Gamma_{22,6}$, while the negative control $V_{\mathrm{bad}}$ gives $3 V_{\mathrm{bad}}^2 = 28/3 \notin 2\mathbb{Z}$ and is rejected.
- The right-moving twist $t_R = (0, 1/3, 1/3, -2/3)$ acts non-trivially on all three complex right-moving planes ($1/3, 1/3, -2/3 \not\equiv 0 \pmod 1$), projecting out all $22 \times 6$ untwisted current–current bilinears $J_L^I J_R^a$: **`0` untwisted geometric moduli** and **`0` non-standard neutral marginal currents**.
- All `48/48` chiral multiplet rows of Table 1 (`12 U + 36 T`, uniform degeneracy $D=3$, `144` multiplets total, `3` net SM generations) and all `13/13` trilinear superpotential terms of Eq. (13) are reconstructed directly from the weight lattice with exact zero sum on all `10` $U(1)$ charges.

### 2.2 Green–Schwarz Anomaly Universality & Exact $k_Y = 11/3$ Obstruction (`P2`)
- All `7/7` non-Abelian factors ($SU(3)_C, SU(2)_L, SU(3)_1, SU(3)_2, SU(4), SU(2)_a, SU(2)_b$) satisfy exact cubic/Witten anomaly cancellation and universal GS trace $\operatorname{Tr}(T_G Q_A^{\mathrm{eq7}}) = 1/2 = \operatorname{Tr}(Q_A^{\mathrm{eq7}})/24$.
- All **`220/220`** unordered triples of the `10` $U(1)$s satisfy the exact Abelian cubic GS universality identities, and $Q_Y \cdot Q_A = 0$ identically.
- Confined $SU(4)$ baryons built from $Y=\pm 1/2$ fundamentals carry strictly integral electric charge (verified symbolically and in Lean `thm15`).
- **Exact Obstruction (`NONCANONICAL_KY_11_OVER_3`):** Both the orthonormal lattice norm $2|q_Y|^2 = 22/6$ and the GS ratio $\operatorname{Tr}(Q_Y^2 Q_A)/\operatorname{Tr}_{SU(3)_C}(T Q_A)$ yield exact **`k_Y = 11/3`** (not canonical $SU(5)$ `5/3`), fixing the string-scale tree boundary value to $\sin^2\theta_W(M_s) = 1/(1 + 11/3) = 3/14 \approx 0.2143$ (vs $3/8 = 0.3750$ for canonical $k_Y = 5/3$). Scoped to the three tested 1-loop RG light-spectrum/threshold scenarios down to $M_Z$ (target `0.23122`), running yields `0.1669` (pure MSSM below $M_s$) or `0.1533` (full Table 2 light spectrum), while keeping only the `6` vector-like $L+\bar{L}$ pairs light raises $\sin^2\theta_W(M_Z)$ to `0.2441` at the cost of severely underpredicting $\alpha_{\mathrm{em}}^{-1}(M_Z) \approx 238.0$ (vs `127.95`).

### 2.3 Universal $U(1)_X$ Singlet No-Go and Absence of Discrete Parity (`P3`)
- The Eq. (11) VEV assignment (`f_4, f_7, f_15, f_17, f_18, f_20, f_21, f_22, f_23`) cancels the Fayet–Iliopoulos D-term exactly ($D_a / \alpha_{A,a} = -10$ across all `9` active $U(1)$s, $D_{10} = 0$), satisfies exact $SU(2)_a \times SU(2)_b$ D-flatness ($2 - 1 - 1 = 0$), and satisfies Eq. (13) tree F-flatness.
- **Exact Obstruction 1 (Five Unbroken Non-Anomalous Cartan $U(1)$s + Universal Singlet No-Go):** Because $|f_7|^2 = 2v^2, |f_{22}|^2 = |f_{23}|^2 = v^2$, $SU(2)_a$ D-flatness $M_a = \sum \phi\phi^\dagger = 2 v^2 I_2$ fixes $f_7 = (\sqrt{2}v, 0)^T$ and uniquely forces $(f_{22})_1 = (f_{23})_1 = 0$ (identically for $SU(2)_b$ on $f_4, f_{20}, f_{21}$). In the 12-dimensional Cartan space (`10` $U(1)$s + $T_3(SU(2)_a)$ + $T_3(SU(2)_b)$), the `9` populated Eq. (11) weights span exact rank **`7`** (adjoining the Green–Schwarz/FI direction leaves rank `7`, since $D_{12} = -10 \alpha_A$ already lies in the populated span), leaving **`5` unbroken strictly non-anomalous continuous Cartan symmetries**: $U(1)_Y$, plus **`4` extra** symmetries $U(1)_X, U(1)_Z, U(1)_a, U(1)_b$ (all `5` satisfy $Q \cdot Q_A = 0$ and $\operatorname{Tr} Q = 0 \implies \xi = 0$):
  $$Q_X = -\tfrac{1}{3}(Q_1 + Q_2 + Q_3) - \tfrac{1}{2}Q_6 + Q_7, \qquad Q_Z = -\tfrac{2}{3}Q_1 + \tfrac{4}{3}Q_2 - Q_6 + Q_{10},$$
  $$Q_a = -\tfrac{1}{3}Q_1 + \tfrac{1}{3}Q_2 - \tfrac{2}{3}Q_3 - \tfrac{1}{2}Q_4 + T_{3a}, \qquad Q_b = -\tfrac{1}{3}Q_1 - \tfrac{2}{3}Q_2 + \tfrac{1}{3}Q_3 + \tfrac{1}{2}Q_8 + T_{3b}.$$
  $U(1)_X$ couples directly to SM quarks ($Q_X(Q_{48}) = +1/3$, $Q_X(\bar{U}_{45}) = -1/3$, $Q_X(\bar{D}_{12,44}) = -1/3$). Across all `13` multiplets that are **SM-neutral ($SU(3)_C\times SU(2)_L\times U(1)_Y$ trivial) and singlet under hidden color $SU(3)_1\times SU(3)_2\times SU(4)$** (allowing $SU(2)_{a,b}$ doublets):
  - `f_2` has **$Q_X = +1$**;
  - the remaining `12` singlets (`f_4, f_7, f_14..f_23`) have **$Q_X = 0$**;
  - **`0` have $Q_X < 0$**.
  Since $\xi_X = 0$, the D-term is $D_X = |f_2|^2 = 0$, forcing $\langle f_2 \rangle = 0$ on **every** D-flat vacuum populated only by SM-neutral and $SU(3)_1\times SU(3)_2\times SU(4)$-singlet fields (with frozen Lean `thm20` certifying the 1-variable D-term implication from this `13`-multiplet domain hypothesis). *(Scope note: broadening to all `25` SM-only-neutral rows adds `12` hidden-color multiplets, including `6` with $Q_X < 0$ — `f_29, f_30, f_31` under $SU(3)_2$ and `f_34, f_35, f_36` under $SU(3)_1$. Independent cross-family follow-up constructed explicit SM-preserving, hidden-color-breaking D- and cubic-F-flat branches — including `8`-, `15`-, and `17`-row supports — that break $U(1)_X$ while necessarily Higgsing at least one of $SU(3)_1$ [ISS uplift] or $SU(3)_2$ [second racetrack condensate], with exact degree-`3`/`4` row-deletion support obstructions and degree-`3`/`4`/`5` preserved-$SU(3)$ mass-rank ceilings `6/9/9`; higher-order F-flatness, copy-space cancellations, and string selection rules remain open.)*
- **Exact Obstruction 2 (Zero Discrete Matter Parity & Dim-4 RPV):** The integer Smith Normal Form of the `9` populated Eq. (11) weights in the full 12D particle charge lattice (with $SU(2)_{a,b}$ roots, and unchanged when adjoining primitive $10\alpha_A$) is **`[1, 1, 1, 1, 1, 1, 1]`** (quotient $\mathbb{Z}^5$, surviving discrete parity order `1`). The dim-4 RPV operators `Q_48 L_10 Dbar_12`, `Q_48 L_41 Dbar_12` ($T_{3b}=+1/2$), `Q_48 L_42 Dbar_44` ($T_{3a}=-1/2$), and `L_10 L_42 Ebar_6` ($T_{3a}=\pm 1/2, \mp 1/2$) all have zero charge under **all `5`** unbroken Cartan $U(1)$s (and `(Q_Y, Q_X, Q_Z) = (0, 0, 0)` in Lean `thm22`).
- **Known C3 Yukawa Caveat Logged:** The $\mathbb{Z}_3$ orbifold symmetry yields degenerate charm/top mass scales ($m_c \sim m_t$) as noted in Sec. 4 of `arXiv:1603.08313v1`.

### 2.4 Holomorphic $SU(3)_2$ Mass Protection & 60-Digit SUGRA Racetrack Audit (`P4`)
- **Holomorphic $SU(3)_2$ Obstruction:** On Eq. (11) VEVs, the $SU(3)_2$ hidden flavors `f_28` ($3$), `f_8` ($\bar{3}$), and `f_31` ($\bar{3}$) carry nonzero $(Q_X, Q_Z)$ and have **zero allowed holomorphic mass partners at all orders** (Lean `thm23`). Even if $U(1)_Z$ were broken by `f_14, f_16, f_19`, `f_28` still cannot pair with `f_8` or `f_32` because $Q_X$ remains unbroken. Additionally, Table 2 of `1603.08313v1` swaps $SU(3)_1$ (`6` remaining flavors) and $SU(3)_2$ (`9` remaining flavors) relative to Table 1 + Eq. (13).
- **60-Digit High-Precision 4D $\mathcal{N}=1$ SUGRA Racetrack Audit (`mpmath` `dps = 60`):** High-precision numerical root-finding on $D_S W = 0$ with $K = -\ln(S + \bar{S})$ (supported by 60-digit numerical sign-change checks at $\pm 10^{-50}$ and residuals $|D_S W|/|W| < 1.5\times 10^{-58}$; numerical brackets, not formal directed interval certificates) combined with exact closed-form analytic $2\times 2$ real Hessians ($H_{s\theta} \equiv 0$, $H_{ss}, H_{\theta\theta} > 0$, cross-checked against 60-digit `h = 1e-18` finite differences to relative error $<10^{-20}$) confirms AdS minima and $m_2, m' > \Lambda_c$ on all `6/6` Table 3 rows:

| Row | Printed $\operatorname{Re}(S)$ | 60-digit $\operatorname{Re}(S)$ | $g_s = 1/\sqrt{\operatorname{Re}(S)}$ | $\alpha_s = g_s^2/(4\pi)$ | $|D_S W|/|W|$ | Analytic $H_{ss}, H_{\theta\theta} > 0$ (FD err) | $\log_{10}(\Lambda_c/M_P)$ |
|---:|---:|---:|---:|---:|---:|:---:|---:|
| T3-1 | `1.0` | `1.02030` | `0.9900` | `0.0780` | `9.15e-59` | Yes (`<1e-20`) | `-6.312` |
| T3-2 | `1.0` | `1.03781` | `0.9816` | `0.0767` | `9.25e-59` | Yes (`<1e-20`) | `-6.712` |
| T3-3 | `0.8` | `0.79257` | `1.1233` | `0.1004` | `1.43e-58` | Yes (`<1e-20`) | `-5.312` |
| T3-4 | `0.8` | `0.77505` | `1.1359` | `0.1027` | `9.64e-60` | Yes (`<1e-20`) | `-5.912` |
| T3-5 | `0.5` | `0.52955` | `1.3742` | `0.1503` | `6.78e-59` | Yes (`<1e-20`) | `-4.112` |
| T3-6 | `0.5` | `0.49443` | `1.4222` | `0.1609` | `6.93e-59` | Yes (`<1e-20`) | `-4.312` |

- **Strong-Coupling / Kähler Control Obstruction:** Every single TeV-scale uplift benchmark sits at $\operatorname{Re}(S) \in [0.4944, 1.0378]$, i.e., **$g_s \in [0.9816, 1.4222]$** (far below the weak-coupling MSSM band $\operatorname{Re}(S) \approx 2$), leaving nonperturbative corrections to $K(S,\bar{S}) = -\ln(S+\bar{S})$ uncontrolled; at $\operatorname{Re}(S)\approx 2$, Sec. 3.2 notes that ISS $\Lambda_d$ and $m_{3/2}$ collapse.

---

## 3. Non-Class-3 Comparison Benchmarks (`arXiv:2604.07950v2`, Detraux–Faraggi–Percival)

Strictly disjoint from Wave 23B (`a1c112b0`, excluded Class 3 Eq. 11.5 / Erratum 49):

| Non-Class-3 Model Class | Real Moduli | $N=1$ Heavy Higgs | $N=0$ Status | Structural Limitation |
|---|---:|---:|---|---|
| **DFP Class 0** (Sec. 8, Table 8, $10^9$ sample) | `12` `(4,4,4)` | `38` unique exophobic | `138` unique exophobic (`75` vac. energies) | Zero asymmetric twist; all `12` real geometric moduli remain unstabilized. |
| **DFP Class 1b** (Sec. 9, Tables 9–10, $10^9$ sample) | `8` `(2,2,4)` | **`0`** | `26,147` no-fermionic-exotic, `0` exophobic; Table 10 has `9` vac. energies (`10,000` total, `6` pos / `3` neg); Eq. (9.15) distinct from `-0.0282 M^4` row | Zero $\mathcal{N}=1$ Heavy-Higgs vacua; $\mathcal{N}=0$ vacua have $O(10^{-2}) M^4$ cosmological constant, dilaton runaway, bosonic exotics, and `8` unstabilized real moduli. |
| **DFP Class 2a** (Sec. 10, Table 12, $10^9$ sample) | `4` `(0,0,4)` | **`0`** | **`0`** fermionic-exotic-free | Zero $\mathcal{N}=1$ Heavy-Higgs vacua and zero $\mathcal{N}=0$ fermionic-exotic-free vacua (Eq. 10.22 obstruction). |
| **BKK-Z3-L30** (`1603.08313v1`, primary) | **`0`** | $\mathcal{N}=1$, `3` gen SM | N/A ($\mathcal{N}=1$ + ISS uplift) | Achieves `0` geometric moduli, **but obstructed** by exact $k_Y = 11/3$, universal $U(1)_X$ singlet no-go (SM+hidden-color singlets), populated rank `7` / SNF `[1]^7` (`4` extra $U(1)$s, `0` discrete parity), $SU(3)_2$ holomorphic mass protection, and $g_s \in [0.98, 1.42]$ racetrack coupling. |

---

## 4. Formal Verification (`P5`) and Summary Figure (`P6`)

- **Pure-`Init` Lean 4.36.0 (`lean/C2cCert.lean`):**
  - `26/26` theorems (`thm01`..`thm26`) compile cleanly with **`0` imports**, **`0` warnings**, **`25/26` zero axioms**, and `thm25` using **`[propext]` only** (`0` `Classical.choice`, `0` `Quot.sound`, `0` `sorryAx`).
  - **`12/12` live mutations (`M01`–`M12`) killed** by `lean` in isolated temp dirs (`p5_lean_formalization.py`).
- **Summary Figure:** `figures/c2c_nonclass3_asym_orbifold_summary.pdf` (pure-ASCII ISO 32000 `/ASCIIHexDecode`, verified via `pdffonts` as 100% Arial TrueType: `GOFYPY+Arial-BoldMT`, `GOFYPY+ArialMT`) and `figures/c2c_nonclass3_asym_orbifold_summary.svg`. *(Note: Panel (a) juxtaposes string-scale $M_s$ tree values with $M_Z$-scale values as distinguished by its bar labels, not as a same-scale comparison.)*

---

## Honest Open Limits

1. **Link 3 Scope Ceiling (`link3_full_pass_granted = false`):** This preflight certifies scoped obstructions on `BKK_Z3_L30_1603_08313` (`arXiv:1603.08313v1`) alongside literature-pinned comparison limitations on non-Class-3 `DFP` Classes `0`, `1b`, and `2a` (`arXiv:2604.07950v2`). It does **not** grant Link 3 closure and is **not** a universal no-go across all asymmetric heterotic orbifold constructions.
2. **`P1` Control & Rigidity Scope:** In `p1_narain_spectrum.py`, `dfp_nonclass3_controls_verified` is a hard-coded paper-table transcription and frequency-sum sanity check against `arXiv:2604.07950v2`, not an independent GGSO scan (independent DFP Class 0 GGSO replay is tracked separately on sibling branch `e3e181b9`). The zero untwisted geometric moduli and zero non-standard neutral marginal current counts encode the analytic right-moving twist projection $t_R = (0, 1/3, 1/3, -2/3)$ (`thm08`) directly as constants.
3. **`P2` Threshold Scope & Stale Code Comment:** The 1-loop RG weak-mixing-angle exclusions are scoped to the three tested light-spectrum/threshold scenarios (`pure_MSSM_below_Ms`, `full_Table2_light_to_MZ`, `Table2_only_6_L_Lbar_light`), not a threshold-independent impossibility proof. Comments in frozen-code `p2_gs_anomalies.py:233–236` retain historical rounded values (`.1653` / `184.4`), whereas the executed computation and `results/P2_gs_anomalies_and_ky_unification.json` report the exact scenario outputs (`.16692` / `182.854`).
4. **`P3` Hidden-Color-Breaking Branches & `thm20` Citation Scope:** The exact $D_X$ no-go holds strictly on the `13` SM-neutral and hidden-color-singlet ($SU(3)_1\times SU(3)_2\times SU(4)$ trivial) multiplets; frozen `lean/C2cCert.lean:125` `thm20` proves the 1-variable D-term implication while `P3` supplies the `13`-multiplet hypothesis. On the broader `25`-row SM-only-neutral domain, hidden-color-breaking D- and cubic-F-flat branches exist (necessitating breaking at least one of $SU(3)_1$ or $SU(3)_2$); higher-order F-flatness, copy-space cancellations, and string selection rules remain open.
5. **`P4` Numerical Root Bracketing, Kähler Control, and Yukawa Hierarchy:** The 60-digit `mpmath` root solutions and $\pm 10^{-50}$ sign-change checks on $D_S W$ constitute high-precision numerical evidence rather than formal directed interval arithmetic certificates. Nonperturbative corrections to the canonical dilaton Kähler potential $K = -\ln(S+\bar{S})$, higher-order superpotential coefficients, and the known $\mathbb{Z}_3$ charm/top mass degeneracy ($m_c \sim m_t$, Sec. 4 of `arXiv:1603.08313v1`) remain explicitly open.

---

## 5. Independent Reproduction Commands

Required Python packages: **`pytest`**, **`sympy`**, **`mpmath`**, **`matplotlib`** (plus Lean `4.36.0` and `pdffonts` on `PATH` or `~/.elan/bin/lean`). From inside `exploratory/wave25_C2c_nonclass3_asym_orbifold/` (or its `.git`-less mirror):

```bash
# Fast end-to-end check (frozen custody, hygiene, manifest/witness SHAs, live P1-P4, live Lean 26 thms, Arial PDF, handoff):
ELAN_OFFLINE=1 python3 -B reproduce.py --check

# Full live 12-mutation Lean sweep included:
ELAN_OFFLINE=1 python3 -B reproduce.py --check --full-muts

# Full pytest suite (0 skipped in both git worktree and .git-less mirror):
ELAN_OFFLINE=1 python3 -I -B -m pytest -W error -p no:cacheprovider -v

# Equivalent isolated uv invocation (declaring all 4 Python dependencies explicitly):
ELAN_OFFLINE=1 uv run --no-project --with pytest --with sympy --with mpmath --with matplotlib python3 -B -m pytest -W error -p no:cacheprovider -v
```
