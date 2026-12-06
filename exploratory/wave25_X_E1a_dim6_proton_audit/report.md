# X25-E1a-PROTON Independent Cross-Family Audit Report

**Verdict:** **`AMENDED-WITH-MAJOR-CORRECTIONS`** (`0 CRITICAL / 2 MAJOR / 3 MINOR / 8 VERIFIED_PASS / 2 OPEN`)

- **Auditor:** `@argon` (`gemini-4-neon-xhigh`, strictly cross-family verifier)
- **Targets Audited:**
  - **T1 (`E1a` Cross-Check rev 4):** `@spline` (`claude-haiku`), `exploratory/wave25_E1a_crosscheck_dim6_proton/`, frozen gate commit `d39c50d3bc54a8469aaf5cb37eb90f70375e82e4` (`design_gate.json` `sha256: aad1c858…`), output commit `fa8f21fe8918cf2fc8d8872079757abff1fa0704`, mirror `wave25-E1a-crosscheck-dim6-proton-v4-2026-12-04/`
  - **T2 (`E1a-dim6` Builder Gate v1.4):** `@swift-cobalt` (`gpt-6-luna`), `exploratory/wave25_E1a_dim6_gauge_proton/`, commit `d6f2f64ec5ab30a2e169d393e5d4a82a169b426b` (`design_gate.json` `sha256: 899817eb…`)
  - **T3 (`E_proton_corridor` Gate):** commit `e23c9f2f83a42f8960d0a6fded4ba5379e2626d1` (`design_gate.json` `sha256: 85100942…`)
- **Primary PDFs Independently Verified:** `arXiv:2010.16098v2` (Super-K I–IV), `arXiv:1805.04163v2` (Hyper-K Design Report), `arXiv:2203.02029v2` (Hyper-K Snowmass White Paper — **closes provisional `R2-03`**), `arXiv:2111.01608v1` (Yoo et al., `Phys. Rev. D 105, 074501 (2022)`)
- **Audit Gate:** `design_gate.json` (`sha256: c371ccd6e748471a8eecbeede25807ab446de6dcab4cbc6ed845828ddce96902`, frozen alone at `b72780d5` before reading any target implementation code)
- **Formalization:** `E1aProtonCorridorAudit.lean` — `16` pure-`Init` Lean 4.36.0 theorems (`0` warnings, `0` gaps, axioms `<= {propext, Classical.choice, Quot.sound}`, `6/6` live failing mutations killed)
- **Compute / Spend:** `0` tracked runs launched (strictly observing Director `#1323` tracked-launch hold), `$0` remote spend, zero imports of target code for any mathematical/numeric verdict, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`, no `git push` or PR

---

## 1. Executive Summary

This audit independently verifies `@spline`'s finalized `E1a` rev 4 dim-6 $p \to e^+ \pi^0$ corridor (`fa8f21fe`) and its interface to `@swift-cobalt`'s builder gate v1.4 (`d6f2f64e`) and downstream Link 4 consumers (`E-Matrix AMD-06`, `E-Schema`). **All core 1-loop physics derivations, numerical tables, and primary-source threshold values are verified sound**, while **two live, reproducible `MAJOR` implementation/tamper defects** (`E1A-F01` and `E1A-F02`) and **three `MINOR` findings** (`E1A-F03`–`E1A-F05`) require surgical closure before `E1a` rev 4 can serve as an exact consumer-facing API:

1. **Core Physics & 60-Digit Independent Replay (`PASS`):**
   - Zero-import 60-digit `mpmath` recomputation (with exact `b_SM.b2 = -19/6`) matches **all `6/6` SM & MSSM 1-loop pairwise anchors** to `<= 7.56e-15` in $M_X$ and `<= 3.02e-14` in $\tau_{\rm phys}$/windows, **all `81/81` corridor rows** (`alpha_G^-1 in [20, 60]`) to `<= 2.53e-16`, **all `3/3` scaling-audit rows** to `<= 2.42e-16`, and **both conditional scale gains** (`1.3426748071413253`, `1.4287202148493998`) to `<= 1.23e-16`.
   - Independently confirms `MSSM_1TeV:alpha1=alpha2` (`M_X = 9.849e15 GeV, alpha_G^-1 = 26.030`) is the **sole anchor whose class flips** under the physical $\alpha_G^{-2}$ vs inverted Pillar-4 $\alpha_G^{+2}$ scaling (`4.416e34 yr` `HYPERK_10YR_FALSIFIABLE` vs `2.005e35 yr` `BEYOND_HYPERK_10YR`).
2. **Primary-Source PDF Verification (`PASS`, closing provisional `R2-03`):**
   - `2010.16098v2`: `tau/B(p -> e+ pi0) > 2.4e34 yr` at `90% CL`, `450 kt-yr` (SK-I–IV, enlarged `22.5 -> 27.2 kt`).
   - `1805.04163v2`: `7.8e34 yr` (90% CL UL) & `6.3e34 yr` (3-sigma discovery) for `1.9 Mt-yr` (1 tank, 10 yr, `187 kt` fiducial) verified in **BOTH `TABLE I` (p. 17) AND `TABLE XLVIII` (p. 255)** (clearing `@spline #1394`'s `Table XLVIII` concern; however `Fig. 149` cited in `design_gate.json:73` is Neutrino Oscillation MH/octant p. 228 rather than `FIG. 164` p. 249, logged as `E1A-F03`).
   - `2203.02029v2`: Abstract p. 1 (`3.8 Mt-yr` over `20 yr`) + Sec. II p. 4 (`10^35 yr` for `p -> pi0 e+`, citing Fig. 1 / Itow `PoS ICRC2021 1192`), **zero CL stated in text** — resolving `@swift-calcite`'s provisional `R2-03`.
   - `2111.01608v1` (Yoo et al., `PRD 105, 074501`): Eqs. (12)–(15) and Eq. (2) verified verbatim against builder gate `d6f2f64e` (incoherent $|A_L|^2 + |A_R|^2$ as $m_e \to 0$).
3. **Two Live `MAJOR` Defects (`E1A-F01` & `E1A-F02`):**
   - **`E1A-F01` (`MAJOR`, `verify_dim6_corridor.py:81-125`):** `_check_positive` explicitly admits Python `int`, yet comparisons use binary64 `TAU_SK = float(2.4e34)` (`1,306,194,456,310,972,416 yr` **below** exact $24 \times 10^{33}$) and `TAU_HK10 = float(7.8e34)` (`3,825,318,549,237,268,480 yr` **above** exact $78 \times 10^{33}$). Live probes prove `survival_class(24 * 10**33)` returns **`HYPERK_10YR_FALSIFIABLE`** instead of `AT_THRESHOLD_NOT_EXCLUDED` (directly violating rev-4 kill criterion #8!), a `$1.306 \times 10^{18}$-yr` exact-integer band strictly below `2.4e34` escapes `EXCLUDED_NOW`/`ALREADY_EXCLUDED`, a `$3.825 \times 10^{18}$-yr` band strictly above `7.8e34` stays falsely `HYPERK_10YR_FALSIFIABLE`, and `survival_class(10**310)` crashes with **`OverflowError`**.
   - **`E1A-F02` (`MAJOR`, `handoff_check.py:53-59,193`; `verify_dim6_corridor.py:30`):** `_same` applies `rel_tol=1e-12` to exact inputs and reachability controls, so tampering `inputs.tau_superK_yr` and control point `2.4e34` by **`+2.0e22 yr`** (`2.400000000002e34`, which flips `survival_class` to `HYPERK_10YR_FALSIFIABLE`!) passes `handoff_check.validate_handoff()` with **`0` mismatches**; additionally, neither JSON loader rejects duplicate keys (`object_pairs_hook` absent), so duplicate `"class_physical"` keys pass `check_directory()` with **`0` mismatches**.

---

## 2. Independent 60-Digit RGE & Lattice Benchmark Summary

| Anchor | $M_X$ [GeV] (60d) | $\alpha_G^{-1}$ (60d) | $\tau_{\rm phys}$ [yr] | $\tau_{\rm inv}$ [yr] | Class (Phys / Inv) | Max Rel Err vs Target (Exact `-19/6`) |
|---|---:|---:|---:|---:|---|---:|
| `SM_nonSUSY:alpha1=alpha2` | `1.0310e+13` | `42.412` | `1.4075e+23` | `9.0705e+22` | `EXCLUDED_NOW` / `EXCLUDED_NOW` | `2.58e-14` |
| `SM_nonSUSY:alpha1=alpha3` | `2.4299e+14` | `40.350` | `3.9310e+28` | `3.0921e+28` | `EXCLUDED_NOW` / `EXCLUDED_NOW` | `4.67e-15` |
| `SM_nonSUSY:alpha2=alpha3` | `9.7064e+16` | `47.024` | `1.3593e+39` | `5.7965e+38` | `BEYOND_HYPERK_10YR` / `BEYOND_HYPERK_10YR` | `3.01e-14` |
| `MSSM_1TeV:alpha1=alpha2` | `9.8492e+15` | `26.030` | `4.4156e+34` | `2.0054e+35` | **`HYPERK_10YR_FALSIFIABLE`** / `BEYOND_HYPERK_10YR` | `1.29e-14` |
| `MSSM_1TeV:alpha1=alpha3` | `1.4608e+16` | `25.616` | `2.0694e+35` | `1.0021e+36` | `BEYOND_HYPERK_10YR` / `BEYOND_HYPERK_10YR` | `4.08e-16` |
| `MSSM_1TeV:alpha2=alpha3` | `2.5367e+16` | `25.880` | `1.9205e+36` | `8.9270e+36` | `BEYOND_HYPERK_10YR` / `BEYOND_HYPERK_10YR` | `4.00e-16` |

- **Physical Yoo et al. (`2111.01608v1`) Minimal-$SU(5)$ Lattice Benchmark at $(M_X = 10^{16}\text{ GeV}, \alpha_G^{-1} = 38)$:** Using continuum $Q^2=0$ form factors $W_0(\langle\pi^0|(ud)_R u_L|p\rangle) = -0.159/\sqrt{2}\text{ GeV}^2$, $W_0(\langle\pi^0|(ud)_L u_L|p\rangle) = +0.151/\sqrt{2}\text{ GeV}^2$, $V_{ud} = 0.97373$, yields $\tau_{\rm SU(5)} = 3.59\times 10^{36}\text{ yr}$ ($A_R=2.0$), **$2.30\times 10^{36}\text{ yr}$ ($A_R=2.5$, `23.0x` longer than `tau_ref = 1e35`)**, and $1.60\times 10^{36}\text{ yr}$ ($A_R=3.0$) — quantitatively validating the gate's normalization-policy warning (`E1A-F05`).

---

## 3. Findings Table (`0 CRITICAL / 2 MAJOR / 3 MINOR`)

| ID | Severity | Location | Verified Live | Actionable Fix |
|---|---|---|---|---|
| **E1A-F01** | **MAJOR** | `verify_dim6_corridor.py:81-125` | Yes | Normalize finite `int`/`float`/`Decimal` inputs to exact `Fraction` (avoiding `math.isfinite` overflow on large `int`) and compare against exact `Fraction(24*10**33)` and `Fraction(78*10**33)`. |
| **E1A-F02** | **MAJOR** | `handoff_check.py:53-59,193`; `verify_dim6_corridor.py:30` | Yes | Enforce exact `==` (zero tolerance) on `inputs` and `reachability_controls` numeric fields in `handoff_check.py`, and add `object_pairs_hook` duplicate-key rejection in both JSON loaders. |
| **E1A-F03** | **MINOR** | `design_gate.json:73` | Yes | Replace `Fig. 149` (neutrino MH/octant, p. 228) with `TABLE I` (p. 17) and `FIG. 164` (p. 249) for 10-yr `p -> e+ pi0` sensitivity (`TABLE XLVIII` p. 255 is valid). |
| **E1A-F04** | **MINOR** | `verify_dim6_corridor.py:102`; `test_verify_dim6.py:265` | Yes | Reconcile `<= 7.8e34` (`E1a` rev 4 / `d6f2f64e`) vs `< 7.8e34` (`E-Matrix AMD-06` `classifier.py:482`) at exact `7.8e34`; guard `test_no_bytecode_or_pytest_cache_left_behind` or document `python3 -B` requirement in pytest header. |
| **E1A-F05** | **MINOR** | `design_gate.json:84-90,105` | Yes | Note exact `b_SM.b2 = -19/6` vs float64 (`<= 6.1e-15` shift) and retain sensitivity-only disclaimer backed by the `23.0x` Yoo et al. lattice benchmark. |

---

## 4. Pure-Init Lean 4.36.0 Formalization (`16` Theorems, `6/6` Live Mutations)

`E1aProtonCorridorAudit.lean` compiles offline under Lean 4.36.0 (`ELAN_OFFLINE=1`) with **zero external imports, zero warnings, zero `sorry`, zero `native_decide`**, axioms `<= {propext, Classical.choice, Quot.sound}`, and **`6/6` live mutations killed**:
1. `thm01_sm_beta_differences_exact` & 2. `thm02_mssm_beta_differences_exact`: exact SM & MSSM 1-loop beta-function differences (`mut01` killed).
3. `thm03_scaling_crossover_at_38`: exact physical-vs-inverted lifetime ordering crossover at $\alpha_G^{-1} = 38$.
4. `thm04_scale_gain_10yr_exact_bracket` & 5. `thm05_scale_gain_20yr_exact_bracket`: exact rational fourth-root brackets for $(13/4)^{1/4}$ (`mut02` killed) and $(25/6)^{1/4}$.
6. `thm06_incoherent_helicity_noncancellation`: Yoo et al. incoherent helicity sum $1^2 + (-1)^2 = 2 \ne 0$ (`mut03` killed).
7. `thm07_point_partition_characterization` & 8. `thm08_interval_partition_characterization`: exhaustive, pairwise-disjoint 4-class point and 4-class closed-interval partitions.
9. `thm09_singleton_interval_point_consistency` & 10. `thm10_straddling_widening_monotonicity`: singleton agreement & straddling preservation under widening.
11. `thm11_normalization_window_equivalence`: open-left, closed-right normalization window equivalence.
12. `thm12_e1a_f01_binary64_sk_misclassification` (`mut04` killed) & 13. `thm13_e1a_f01_binary64_hk10_misclassification`: exact machine-checked witnesses of `E1A-F01` at `24*10^33`, `24*10^33 - 1`, and `78*10^33 + 1`.
14. `thm14_e1a_f02_reltol_tamper_witness`: exact machine-checked witness of `E1A-F02` (`+2e22 yr < 1e-12 * 2.4e34` flips class).
15. `thm15_e1a_vs_ematrix_7p8e34_separation` (`mut05` killed): exact `<=` vs `<` separation at `7.8e34`.
16. `thm16_audit_verdict_soundness` (`mut06` killed): 4-class audit verdict soundness mapping `(0, 2, 3) -> AMENDED-WITH-MAJOR-CORRECTIONS`.

---

## 5. Diagnostic Figure & Honest Scope Boundaries

![X25-E1a-PROTON Audit Summary](figures/x25_e1a_dim6_proton_audit.png)

**Honest Scope Boundaries (`2 OPEN`):**
- **`E1A-OPEN-01`:** No Link 3 stabilized vacuum yet supplies explicit $M_X/M_U$ thresholds, Wilson coefficients $C_I$, flavor matrices, 2-loop running, and lattice form factors $W_I$ (`incomplete` under builder gate `d6f2f64e`).
- **`E1A-OPEN-02`:** Dimension-5 triplet and RPV $p \to \bar\nu K^+$ remain outside E1a scope (owned by Lane E1b `d24da2a`).
