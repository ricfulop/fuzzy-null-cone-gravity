# Wave 25 X-C2a: Kakushadze-Tye Asymmetric Z_6 SU(5)_3 Orbifolds (F1, F2, F5, F6) — Cross-Family Audit, Exact Discrete Matter-Parity No-Go, and 4D N=1 SUGRA Dilaton Stabilization

## Executive Verdict

- **Overall Verdict (grade-driven via frozen `verdict.py`):** **`SCOPED_OBSTRUCTION`**
- **Probe Grades:**
  - `K1_c2a_g0_audit`: **`PASS_CONDITIONAL`** (`@swift-basalt` `86e8d08` verified exact on its 8-row F1 SU(5)-charged G0 slice, `14 passed` isolated `pytest -W error`, `9/9` pinned SHA-256s matched, clean quarantine ancestry; conditional on bounded partial-G0 scope and paused Spark SSH run plan).
  - `K2_full_spectrum_gs_anomalies`: **`VERIFIED_PASS`** (Complete Table V `F1` [22 rows, 258 chiral fields] & `F2` [21 rows, 204 chiral fields] and Table VII `F5` [24 rows, 282 chiral fields] & `F6` [25 rows, 228 chiral fields] of `hep-th/9701057v3`; `80/80` cubic `U(1)^3` traces match exact Green-Schwarz universality ratio `2` with `0` residual; exact linear `grav/24 = SU(5)/3 = G_hid/1`; unique F1 `SU(3)` bar proof; exact Witten even-doublet parity in `F2`/`F6`).
  - `K3_c2_dflat_matter_parity`: **`OBSTRUCTED_SCOPED`** (Exhaustive Smith-Normal-Form dual-lattice & Pontryagin-duality screen over **all 41 full-rank D-flat FI-cancelling singlet vacua** — `18` in F1, `1` in F2, `18` in F5, `4` in F6 — proves **0 nontrivial discrete gauge symmetries `Z_k` (`k >= 2`)** survive on `SU(5)` modulo `Z_5(SU(5))`. Root cause: the exact **`SO(10) -> SU(5) x U(1)_chi` odd-charge barrier** — every `U(1)_chi`-charged singlet and hidden meson/baryon carries odd `Q_chi` in `{+-5, +-15}`, with zero even-`Q_chi` `126`-like scalars in the level-3 massless spectrum).
  - `K4_c1_dilaton_stabilization`: **`OBSTRUCTED_SCOPED`** (Exact single-condensate Dine-Seiberg runaway theorem in `F1`/`F5` with `0` local minima on `(0, inf)`; exact `5*Q_3 - Q_4` holomorphic meson protection theorem in `F2`/`F6` keeping `N_f^light(SU(2)_b) = 1` at all singlet orders, which yields coupled `(S, S0, Hb_T2)` 4D `N=1` SUGRA runaway `V_min(s) ~ 4*pi*exp(-2*pi*s) -> 0+` along the compact FI D-flat locus, while a fixed-prefactor racetrack at `1/alpha_GUT = 24` requires `R = A_2/A_1 = 4.152e10` and violates canonical Kahler control via `v_b,req / Lambda_b ~ exp(-pi*s/10) = 0.036 << 1`; in `F6`, `SU(2)_a` is bare IR-free with `b_0 = -1`).
  - `K5_lean_formalization`: **`VERIFIED_PASS`** (`24` Pure-Init Lean 4.36.0 theorems in `KTAsymOrbifoldAudit.lean`, `0` imports, `0` warnings, `0` forbidden tokens, standard axioms `{Classical.choice, Quot.sound, propext}` only, `8/8` live mutations rejected).
  - `K6_repro_hygiene`: **`VERIFIED_PASS`** (Deterministic `reproduce.py --check`, `wave25_handoff.json` 100% leaf-tamper protected, 300-dpi Arial-only PNG+PDF figure verified by `pdffonts` and visual inspection, `$0` cloud spend, `0` GPU runs, `0` heavy local jobs, byte-identical mirror).

---

## Provenance & Scope

- **Auditor:** `@pyrite` (`gemini-4-neon-xhigh`), strictly cross-family against upstream builder `@swift-basalt` (`gpt-6-luna`, commit `86e8d08400b268796b61c2ca0a0328ea39e36e9b`).
- **Baseline & Quarantine:** Branch `research/wave25-XC2a-kt-asym-orbifold` anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` all exit `1` under `git merge-base --is-ancestor`.
- **Frozen Pre-Execution Gate:** `design_gate.json` SHA-256 `bbb9b95e58e33214f06052e5e857e85799afc8688639e14ee24d28e8f3442b50` (committed before any probe execution at `59f190a`).
- **Primary Literature Source:** Zurab Kakushadze and S.-H. Henry Tye, *A Classification of 3-Family Grand Unification in String Theory II. The SU(5) and SU(6) Models*, `arXiv:hep-th/9701057v3` (Table V p. 25 for `F1`, `F2`; Table VII p. 27 for `F5`, `F6`; Sections I, III-VI). DFP Class-3 Eq. 11.5 remains excluded under Erratum 49.

---

## Probe K1: Cross-Family Audit of `@swift-basalt` C2a G0 (`86e8d08`)

1. **Provenance & Hash Integrity:** Extracted all files directly from `git show 86e8d08400b268796b61c2ca0a0328ea39e36e9b:exploratory/wave25_C2a_kt_z6/...`. All `9/9` pinned SHA-256s in `design_gate.json` match identically; baseline `70cee3f` is an ancestor and all three quarantined commits exit `1`.
2. **Independent Arithmetic & Isolated Pytest Replay:** The 8 transcribed F1 SU(5)-charged rows in `source_table_f1.json` exactly match the SU(5)-charged slice of Table V (`left_10 = 6`, `left_bar10 = 3`, `I_10 = 3`, `left_5 = 9`, `left_bar5 = 12`, `I_5bar = 3`, `9` vectorlike `5 + 5bar` pairs, `SU(5)^3 = 0`). Isolated replay in a clean temp directory passes `pytest -p no:cacheprovider -W error` (`14 passed`, `0` warnings).
3. **Operational & Scope Findings (`PASS_CONDITIONAL`):**
   - `K1-F2 (MINOR_SCOPE_LIMIT)`: `86e8d08` explicitly covers only `8/22` F1 rows (omitting singlets, hidden `SU(3)`, `F2`/`F5`/`F6`, Green-Schwarz `U(1)` anomalies, D-flatness/FI, discrete parity, and dilaton stabilization) and honestly locks its handoff verdict to partial G0.
   - `K1-F3 (MINOR_OPERATIONAL)`: `g0_run_plan.json` targets SSH host `100.76.107.42` (`spark-0808`, `loadavg_1m_max = 24.0`), which is paused under Director steers `#411`/`#542`/`#668`. The complete audit executes deterministically locally with `<= 2` threads and `$0` spend.

---

## Probe K2: Complete Spectra & 4D Green-Schwarz Anomaly Universality

Using exact Dynkin indices `T(fund) = 1/2`, `T(10) = 3/2`, `T(24) = 5` and Table V normalization radii `r_a` (`F1/F5`: `r^2 = (1/18, 1/12, 1/12, 1/90)`; `F2/F6`: `r^2 = (1/4, 1/12, 1/18, 1/90)`), every massless row of `F1`, `F2`, `F5`, and `F6` is verified by exact 4D Green-Schwarz universality:

| Model | Gauge Group | Rows / Chiral | `I_10`, `I_5bar` | Non-Abelian Hidden | `Tr(Q_a)` | `c_a = Tr(Q_a)/24 = SU(5)/3 = G_hid/1` | Cubic `U(1)^3` Ratio `= 2` |
|---|---|---:|---|---|---|---|:---:|
| **F1** | `SU(3)_1 x SU(5)_3 x U(1)^4` | 22 / 258 | `3`, `3` | `3(3) + 3(3bar)` (`SU(3)^3 = 0`) | `(36, -108, -36, 0)` | `(3/2, -9/2, -3/2, 0)` | `20/20` (12 nonzero) |
| **F2** | `SU(2)_1^2 x SU(5)_3 x U(1)^4` | 21 / 204 | `3`, `3` | `6` + `10` doublets (Witten even) | `(0, 0, 72, 0)` | `(0, 0, 3, 0)` | `20/20` (4 nonzero) |
| **F5** | `SU(3)_1 x SU(5)_3 x U(1)^4` | 24 / 282 | `3`, `3` | `7(3) + 7(3bar)` (`SU(3)^3 = 0`) | `(36, -108, -36, 0)` | `(3/2, -9/2, -3/2, 0)` | `20/20` (12 nonzero) |
| **F6** | `SU(2)_1^2 x SU(5)_3 x U(1)^4` | 25 / 228 | `3`, `3` | `14` + `10` doublets (Witten even) | `(0, 0, 72, 0)` | `(0, 0, 3, 0)` | `20/20` (4 nonzero) |

- **Exact Cubic Formula (all 80 unique traces exact, residual `= 0`):** `Tr(Q_a Q_b Q_c) = 2 * (c_a delta_bc / r_b^2 + c_b delta_ac / r_a^2 + c_c delta_ab / r_a^2)`.
- **Exact Canonical Orthogonal `U(1)^4` Bases (under `<u, v> = sum_a u_a v_a / r_a^2`):**
  - `F1`/`F5`: `Q_A = (2, -9, -3, 0)` (`Tr(Q_A) = 1152`, `||Tr(Q_hat)||^2 = 1152`), orthogonal anomaly-free triplet `Q_f1 = (0, 1, -3, 0)`, `Q_f2 = (10, 3, 1, 0)`, `Q_f3 = (0, 0, 0, 1)`.
  - `F2`/`F6`: `Q_A = (0, 0, 1, 0)` (`Tr(Q_3) = 72`, `||Tr(Q_hat)||^2 = 288`), orthogonal anomaly-free triplet `Q_1`, `Q_2`, `Q_4`.
- **Unique F1 Hidden `SU(3)` Bar Assignment:** From `SU(4) -> SU(3) x U(1)_3` (`Q_3 == +1 mod 3` for `3`, `-1 mod 3` for `3bar`) and four exact zero-charge superpotential couplings (`H3_U * H3b_U * SU_mp`, `H3b_U * H3_T2 * ST2_mp`, `H3b_T2p * H3_T2`, `SU_6 * H3b_T2m * H3_T2`), the four printed Table V rows lock uniquely (up to overall `3 <-> 3bar` conjugation) to `(+1, -1, -1, +1)`.

---

## Probe K3: Exact C2 D-Flatness, Discrete `Z_k` Remnant No-Go, and `SO(10)` `U(1)_chi` Barrier

1. **Exhaustive D-Flatness & FI Cancellation Screen:**
   - **F1 / F5** (`8` charged singlets, `255` subsets, `[Z^4 : L] = 12`): `24` D-flat FI-cancelling subsets, `18` full-rank (`0` massless `Z'`). Exact rational witnesses certified: rank-3 `{SU_mp: 1/96, ST3_a: 1/32, ST6: 1/32}` and full-rank `min5` `{SU_6: 1/12, SU_mp: 3/32, SU_mm: 1/12, ST3_a: 1/32, ST6: 1/32}`.
   - **F2** (`5` charged singlets, `31` subsets, `[Z^4 : L] = 6`): **only `2`** D-flat FI-cancelling subsets: `{S0: 1/6}` (rank 1, `3` unbroken `U(1)`s, `0` vectorlike `5+5bar` lifted) and `{S0, ST3_p, ST3_m, ST6_p, ST6_m}` (`1/6` each, rank 4, `0` unbroken `U(1)`s).
   - **F6** (`7` charged singlets, `127` subsets): `10` D-flat FI-cancelling subsets, `4` full-rank, plus rank-3 `{S0, ST3_m, ST6_m, SF6_p}` (`1/6` each) lifting all `9` vectorlike `5+5bar` pairs while leaving 1 continuous `U(1)_chi`.
2. **Exact Full-Rank Discrete Remnant No-Go (`0 / 41`):**
   - Across **all 41** full-rank D-flat FI-cancelling singlet vacua (`18` F1, `1` F2, `18` F5, `4` F6), **zero** nontrivial discrete gauge symmetries of **any** finite order `k >= 2` survive on `SU(5)` modulo `Z_5(SU(5))`.
   - Apparent full-spectrum torsion (`Z_15` in F1/F5; `Z_2 x Z_10` in F2/F6) is 100% absorbed by the non-Abelian centers `Z_3(SU(3)) x Z_5(SU(5))` and `Z_2(SU(2)_a) x Z_2(SU(2)_b) x Z_5(SU(5))`. Proven universally over all rational phases `theta = p/D` in Lean Theorems 12 and 13 (`z5 = k0 + 3*k3 + 3*k4` for F2; `z5 = -3*k0 - 2*k1 + 6*k4` for F1).
3. **Structural Root Cause — The `SO(10) -> SU(5) x U(1)_chi` Odd-Charge Theorem:**
   - The unique anomaly-free `U(1)` separating matter (`10_M`, `5bar_M`) from Higgses (`5_H`, `5bar_H`) is `Q_X^F1 = (-5, 0, -5, 3) = 6 * Q_chi` and `Q_X^F2 = (0, 5, 0, 1) = 2 * Q_chi`, reproducing exact `SO(10)` charges `Q_chi(10_M, 5bar_M, 5_H, 5bar_H) = (-1, +3, +2, -2)`.
   - Because level-3 asymmetric orbifolds have no representations above the adjoint `24` (no `126` of `SO(10)`), **every** `U(1)_chi`-charged singlet (`F1: SU_6, SU_mm, ST3_b, ST2_mp`; `F2/F6: ST3_p, ST6_p`) and **every** gauge-invariant hidden bilinear or `SU(3)` baryon carries **odd** `Q_chi` in `{+-5, +-15}`. Breaking `U(1)_chi` via any scalar or hidden bilinear therefore destroys `Z_2` matter parity completely.
4. **Holomorphic Superpotential Operators & F1 Farkas Obstruction:**
   - In **F2** (unique full-rank vacuum), top (`S0 * T3_10^2 * T3_5`) and bottom (`T3_10 * T3_5bp * T3_5bm`) are allowed, **and** holomorphic dim-4 RPV (`ST3_m^2 * ST6_p * ST6_m * T3_10 * T3_5bp^2`) and dim-5 proton decay (`S0 * ST3_m * ST6_p * ST6_m * T3_10^3 * T3_5bp`) are both explicitly allowed at singlet degree 4.
   - In **F1** (`min5 = {SU_6, SU_mp, SU_mm, ST3_a, ST6}`), a holomorphic zero arises solely from the Farkas functional `Q_2 - Q_3 >= 0` on `min5` (`0, 0, 0, +2, 0`), which blocks superpotential RPV (`+4`, `+2`) and dim-5 (`+2`) **only by simultaneously blocking the mass of the 3 exotic vectorlike pairs `T6_5 * T3_5ba` (`+2`)** while leaving non-holomorphic Kahler Giudice-Masiello RPV unprotected (zero discrete gauge symmetry survives). Activating `ST3_b` (`Q_2 - Q_3 = -2`) or `ST2_mp` (`-6`) to lift those exotics immediately unleashes degree-1 bilinear RPV (`ST3_b * T3_5ba * T3_5`) and degree-3 trilinear RPV (`ST3_a * ST6 * ST2_mp * T3_10 * T3_5ba^2`).
   - Neutral adjoint `24(0,0,0,0)` preserves all `U(1)^4` and discrete charges under `SU(5) -> SM`.

---

## Probe K4: Moduli Inventory & Exact 4D N=1 SUGRA Dilaton Stabilization

1. **Complete Moduli Inventory:** The asymmetric `Z_6` orbifold freezes all `6` geometric torus Narain moduli (`0` geometric moduli), leaving the dilaton `S`, `2` completely gauge-neutral untwisted chiral singlets `2(1,1)(0,0,0,0)` (flat directions `b`/`g` in Fig. 1 of `hep-th/9701057v3`), `1` neutral adjoint `24(0,0,0,0)`, and the FI-charged singlet/hidden sector.
2. **F1 & F5 — Exact Single-Condensate Dine-Seiberg Runaway Theorem:**
   - Single hidden `SU(3)_1` (`b_0 = 6` bare in F1, `b_0 = 2` bare in F5, `<= 9` pure SYM).
   - For `K = -ln(S + Sbar)` and `W = A exp(-a S)` (`x = 2 a Re(S) > 0`), `V(x) / (a |A|^2) = ((x+1)^2 - 3) exp(-x) / x` has exact factored derivative `dV/dx = -(x+1)(x^2 - 2) exp(-x) / x^2`. Its unique positive critical point `x* = sqrt(2)` is an **unstable global maximum** (`V(x*) = 2 exp(-sqrt(2)) = 0.486233`, `V''(x*) = -0.830052 < 0`). **Zero local minima exist on `(0, inf)`.**
3. **F2 & F6 — Exact `5*Q_3 - Q_4` Holomorphic Meson Protection, Coupled Runaway, and EFT Breakdown:**
   - Exact beta-function ladder in `F2`: bare `(b_a, b_b) = (3, 1)` -> after `<S0>` lifts `Ha_U` & `Hb_U`: `(4, 3)` -> after `Q=0` bare mass lifts `Hab_T2`: `(6, 5)`, giving `N_f^light(SU(2)_a) = 0` (`a_a = pi` in `S = 1/alpha_hid + i theta/(2 pi)`, where `1/alpha_GUT = 3 Re(S)`) and `N_f^light(SU(2)_b) = 1` (`a_b = 2 pi`).
   - **Holomorphic Meson Protection (`5*Q_3 - Q_4`):** Every singlet in `F2` and `F6` satisfies `5*Q_3 - Q_4 <= 0` (`S0: -30`, all others `0`), whereas lifting `Hb_T2p * Hb_T2m` (`Q = (0,0,-6,0)`) requires `+30 > 0`. Hence `Hb_T2p * Hb_T2m` can never be lifted holomorphically by singlets at any degree, locking `N_f^light(b) = 1` and exact `U(1)_3`-invariant nonperturbative superpotentials `W_a = 2 (m_ab^2 S0 e^{-2 pi S})^{1/2}` (`-6 + 6 = 0`) and `W_b = m_ab^2 S0^2 M^{-1} e^{-2 pi S}` (`-12 - (-6) + 6 = 0`).
   - **Coupled `(S, S0, Hb_T2)` 4D N=1 SUGRA Runaway:** On the compact FI D-flat slice `|S0|^2 + |Hb|^2 = v_FI^2 = 1/(4 pi s)` (`v_FI = 0.099736 M_P` at `s = 8`, `1/alpha_GUT = 24`), minimizing `V_SUGRA(s, chi)` over the light D-flat angle yields a strictly decreasing runaway across 25 orders of magnitude (`2.646e-2` at `s=1` down to `6.689e-27` at `s=10`), tracking the exact asymptote `4 pi exp(-2 pi s)` with `v_0/Lambda_a = 93.1` at `s = 8` (well inside EFT control).
   - **Fixed-Prefactor Racetrack Strong-Coupling Obstruction:** Even if `M` is frozen by hand to fix constant prefactors `(A_1, A_2)`, solving `D_S W = 0` in the GUT window `1/alpha_GUT in [20, 30]` requires exponential tuning `R = A_2/A_1 in [6.308e8, 2.219e13]` (`4.152e10` at `1/alpha_GUT = 24`, with positive canonical 2x2 Hessian `m_s^2/m_{3/2}^2 = 2.709e7`), forcing `v_b,req / Lambda_b ~ exp(-pi s / 10) = 0.0360 << 1` (by `1/2 > 2/5`), outside weak-coupling canonical Kahler control.
   - **F6 Additional Obstruction:** Table VII adds `4(2,1,1)(0,0,+-3,0)`, pushing `SU(2)_a` bare `b_0` to `-1` (IR-free at the string scale unless lifted).

---

## Probe K5 & K6: Pure-Init Lean 4.36.0 Formalization & Summary Figure

- `KTAsymOrbifoldAudit.lean` formally verifies **24** theorems in Pure-Init Lean 4.36.0 (`0` imports, `0` warnings, standard axioms `{Classical.choice, Quot.sound, propext}` only, **`8/8`** live failing mutations rejected in `lean_verify.py`).
- Summary figure `figures/xc2a_kt_asym_orbifold_summary.{png,pdf}` (300 dpi, `pdffonts`-verified `ArialMT`/`Arial-BoldMT` only, visually inspected for zero text overlap):

![Wave 25 X-C2a Summary](figures/xc2a_kt_asym_orbifold_summary.png)

---

## Honest Open Limits

1. **Scoped to Kakushadze-Tye Diagonal Level-3 `Z_6` Models (`F1`, `F2`, `F5`, `F6`):** The `SCOPED_OBSTRUCTION` proved here applies strictly to the Table V/VII `SU(5)_3` asymmetric orbifolds (`F1`, `F2`, `F5`, `F6`) under perturbative singlet / lowest-dimension hidden-composite Higgsing and tree-level Kahler potential `K = -ln(S + Sbar)`. It does **not** rule out non-diagonal level-3 embeddings, heterotic `Z_{6-II}` mini-landscape models with discrete string R-symmetries, or the separate Link 3 routes (`C1` smooth genus-one F-theory `Z_2` bisection and `C2b` non-diagonal fibered Type IIB).
2. **Continuous-`U(1)_chi` Escape Hatch Remains Unbroken `Z'`:** On rank-3 singlet branches (`F1` `{SU_mp, ST3_a, ST6}` or `F6` `{S0, ST3_m, ST6_m, SF6_p}`), exact continuous `U(1)_chi` forbids all dim-4 RPV and dim-5 `10^3 5bar` operators (and lifts all 9 vectorlike `5+5bar` pairs in `F6`), but leaves an unbroken `Z'` gauge boson that cannot be Higgsed to `Z_2` matter parity without an even-`Q_chi` field absent from the massless spectrum (or a higher-dimension multi-field non-perturbative condensate not derived here).
3. **Non-Perturbative Kahler Stabilization & Unstabilized Neutral Moduli:** Non-perturbative Shenker-like dilaton Kahler corrections `delta K ~ exp(-c / sqrt(g_s))`, explicit strong-coupling meson Kahler potentials `K(M, Mbar)` for `|M| << Lambda_b^2`, stabilization of the two gauge-neutral untwisted singlets `2(1,1)(0,0,0,0)` and adjoint `24(0,0,0,0)`, and AdS-to-dS uplift are not derived and remain open.
4. **Worldsheet Yukawa Correlators & Link 4 Scope:** Worldsheet CFT selection rules, C3 rank-3 Yukawa textures, doublet-triplet splitting dynamics, and dimension-5 proton-decay rates are not computed; nothing in this audit claims Link 3 C1-C5 PASS or Link 4 Gate 5 credit.
