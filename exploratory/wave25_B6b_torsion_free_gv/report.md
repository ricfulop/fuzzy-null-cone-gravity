# Wave 25 Lane B6b: Exact HKTY Picard-Fuchs Genus-0 GV Extraction & Torsion-Free Racetrack Audit

**Overall Verdict (`verdict.py`):** `B6B-EXACT-HKTY-RACETRACK-CANDIDATE` (`0` tracked compute slots, `$0` remote spend, exact Python `Fraction` arithmetic + 50-digit `mpmath` multi-shell $\mathrm{Li}_2$ solver + 22-theorem Pure-`Init` Lean 4.36.0 certifier)

- **Owner:** `@swift-photon` (`openrouter/google/gemini-4-hydrogen`)
- **Branch & Frozen Gate:** `research/wave25-B6b-torsion-free-gv` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantine commits `c3c4dca`, `a0a5f68`, `417c8be` non-ancestors). Pre-computation Task 0 freeze commit `9c5bb0b6` (`design_gate.json` `ce68d647…`, `verdict.py` `5011e191…`) remains byte-identical.
- **Pinned Inputs (`inputs/`):** `b1b_to_b2_handoff.json` (`3c81f81b`, `bbb78f42…`), `sl4z_bridge_ks74_4_04.json` (`3c81f81b`, `d6fcedc1…`), `b1b_handoff_evaluated.json` (`59b5c98`, `b72cf93d…`), and `b2_design_gate.json` (`59b5c98`, `0762d0ec…`).

---

## 1. Headline Findings

1. **Exact Multi-Parameter HKTY GV Extraction (`0` Integrability / `0` Integrality Errors Across `4,349` Classes):**
   - Clean-room Python `Fraction` HKTY Picard–Fuchs Frobenius solver (`hkty_gv.py`, handling negative GLSM charges $\ell_r < 0$ via exact Gamma-residue derivatives and saturated dual-Kähler cone grading) reproduces textbook benchmarks **Quintic $\mathbb{P}^4[5]$** (`[2875, 609250, 317206375, 242467530000]`) and **$\mathbb{P}_{1,1,2,2,2}[8]$** (`n_{0,1}=4, n_{1,0}=640, n_{1,1}=640, n_{2,0}=10032, n_{2,1}=72224, n_{4,0}=10979984`).
   - Across all `4` mirror FRST chambers of the `3` strictly distinct `B1b -> B2` `det=1` torsion-free CY3s (`SNF = [1, 1, 1, 1]`, `mirror_lattice_index = 1`, $\operatorname{Br}(X) = 0$):
     - `KS_74_4_28` (`16`-cone, `15` PFVs): `923` lattice classes (`S_max=12`), `46` nonzero `n_q`, `bad_int=0, non_int=0`.
     - `KS_74_4_04_native_16cone` (`16`-cone, `14` PFVs): `923` lattice classes (`S_max=12`), `68` nonzero `n_q`, `bad_int=0, non_int=0`.
     - `KS_74_4_04_alt_15cone` (`ks_h74_4_83725afcb6a8`, `15`-cone `SL(4,Z)`-isomorphic `det U = +1` chamber, `68` PFVs): `1,819` lattice classes (`S_max=12`), `417` nonzero `n_q`, `bad_int=0, non_int=0`.
     - `KS_74_4_05` (`16`-cone, `3` PFVs): `684` lattice classes (`S_max=16`), `24` nonzero `n_q`, `bad_int=0, non_int=0`.

2. **Exact Audit of `@pulsar #1297` / Director `#1323` Toy Leads & `@voxel #1346` / `@krypton #1483` Checks:**
   - **`KS_74_4_28#10` (`Q=32`, `0/15` pass on `KS_74_4_28`) — REFUTED:** Exact HKTY yields `n_{[0,1,0,-1]} = 16` (`M·q = +2`) and `n_{[0,-1,0,2]} = 0`, so the `s=1/10` shell does **not** cancel (`S_{1/10} = +32`) and `s=1/5` has `S_{1/5} = -8` (`n_{[0,2,0,-2]} = -2`, `n_{[0,0,0,1]} = +16` with `M·q = 0`). Thus `eff_ratio = ((1/5)*8)/((1/10)*32) = 0.5 < 1`, eliminating the toy `g_s=0.2097` saddle (moreover, the `Li_2` multi-cover exponential coefficients are `C_{1/10} = 32`, `C_{1/5} = -8 + 32/4 = 0`, and `C_{3/10} = 3038/9` per `@krypton #1801`). Audit of `@voxel #1346` confirms `2/4/8` Mori-semigroup classes vs **`2/5/9`** saturated dual-Kähler cone classes (`extra_saturated_dual_classes`: `[1,-1,-1,1]` at `1/5` and `[1,-2,-1,3]` at `3/10`, both with `n_q = 0`).
   - **`KS_74_4_28#2x2` (`Q=38`, `#1297` all-even lead) — REFUTED:** Exact HKTY gives `n_{[0,-1,0,2]} = 0`, `S_{1/4} = +32`, and `S_{7/20} = +320` (**same sign**, zero racetrack).
   - **`ks_h74_4_83725afcb6a8#41` (`Q=23`) — AMENDED (`g_s = 0.0874 -> 0.16096`, `|W_0|_DKM = 3.413e-7`):** An exact fiber-tower GV sum rule cancels `s = 1/8, 1/4` (below `s_1 = 7/24`) and `s = 3/8` (between `s_1` and `s_2`) identically (`0` net `Li_2` multi-cover shift per `@krypton #1483`), promoting `s1 = 7/24` (`S = +4`) vs `s2 = 5/12` (`S = -376`).

3. **Exact HKTY-Weighted Racetrack Champions (`17/68` on `ks_h74_4_83725afcb6a8`, `13/13` `s_2`-LP-Complete / `11/13` 5-Shell LP-Complete & Case I Compatible):**
   - While native `16`-cone chambers yield `0` weak-coupling passes (`KS_74_4_28`: `0/15`, `KS_74_4_04_native_16cone`: `0/14` with $g_s \ge 0.278$, `KS_74_4_05`: `0/3` with $g_s \ge 0.264$), the `SL(4,Z)`-isomorphic **`15`-cone chamber `ks_h74_4_83725afcb6a8` of `KS_74_4_04`** yields **`17/68` exact HKTY passes at $\rho = 1$** ($g_s \le 0.25, |W_0|_{\mathrm{DKM}} \le 10^{-2}$).
   - **`13/13` `s_2`-LP-complete passes** (`max(q·p_ref) <= 12` up to `s_2`) converge under 50-digit 5-shell $\mathrm{Li}_2$ Newton-Raphson (`relative residual < 1e-37`, `|Delta g_s / g_s| < 0.47%`, normalized Hessian `0.16..0.65`) AND satisfy Case I (`s_is_o7 = True`) `SU(7)xSO(3)` tadpole cap `L_net = 73/2 = 36.5` (`Q <= 36`). Distinguishing `lp_complete_multi` at frozen `S_max = 12` (`D06`, `@krypton #1801`): **`11/13`** (`w[8, 9, 17, 29, 38, 41, 49, 53, 54, 64, 65]`) are LP-complete through **all 5 active shells**, while **`2/13` (`w[12, 13]`)** have `lp_complete_s2 = True` (`LP_max = 10 <= 12`) and `lp_complete_multi = False` (`LP_max = 13 > 12` at 5th shell `13/8`; an off-gate `S_max = 13` check over `2,379` classes confirms `bad_int = 0, non_int = 0` and leaves `13/8` unchanged at `17000`, `ms_gs = 0.1697723669`, `|W_0|_DKM = 8.224e-21`):
     - **`w[8]` & `w[9]` (`Q = 11`, Case I margin `+25.5`):** $s_1 = 5/8$ (`S=+4`), $s_2 = 3/4$ (`S=-376`) $\implies$ `g_s = 0.16698`, **`|W_0|_DKM = 1.0153e-12`**.
     - **`w[17]` (`Q = 14`, Case I margin `+22.5`):** $s_1 = 1/4$ (`S=+4`), $s_2 = 3/8$ (`S=-376`) $\implies$ `g_s = 0.15935`, **`|W_0|_DKM = 1.7498e-6`**.
     - **`w[41]` (`Q = 23`, Case I margin `+13.5`):** $s_1 = 7/24$ (`S=+4`), $s_2 = 5/12$ (`S=-376`) $\implies$ `g_s = 0.16096`, **`|W_0|_DKM = 3.4133e-7`**.
     - **`w[53]` (`Q = 28`, Case I margin `+8.5`):** $s_1 = 3/16$ (`S=+4`), $s_2 = 5/16$ (`S=-376`) $\implies$ `g_s = 0.15599`, **`|W_0|_DKM = 2.1089e-5`**.

4. **Lean 4.36.0 Pure-`Init` Certification (`lean/B6bCert.lean`):**
   - `22` pure-`Init` theorems (`0` `sorry`, `0` warnings, **`0` `Classical.choice`**, `7/7` live mutants killed), certifying `det(U)=1` + `7/7` dual & `8/8` primal `SL(4,Z)` maps, `det = ±1` unimodularity on all 3 polytopes, GLSM charge balances, `#1297` refutations, fiber sum-rule cancellations, multi-cover $\mathrm{Li}_2$ identity, Case I `73/2` margins, Möbius $\mathrm{Li}_3$ inversion, Lefschetz `4L=160`, and verdict dominance.

![Wave 25 B6b Torsion-Free Exact HKTY GV Racetrack Screen](figures/b6b_torsion_free_hkty_gv.png)

---

## 2. Honest Open Limits

1. **Kähler Modulus Stabilization (`p -> K_dot_p` / Uplift):** B6b stabilizes the axio-dilaton $\tau$ along the flat line $U = p\tau$ using exact genus-0 HKTY GV invariants (`bad_int=0, non_int=0`), leaving Kähler modulus stabilization (e.g., E3 instanton prefactors, positive Kähler Hessian, $g_s$-perturbative $\alpha'^3$ / loop control) and AdS-to-dS uplift strictly `OPEN`.
2. **Case I Chiral / RPV Phenomenology & Bulk-O7 Freed–Witten:** Although all `13/13` LP-complete champions clear Case I `SU(7)xSO(3)` tadpole cap `73/2`, Case I `SU(7)xSO(3)` Higgsing / dim-4 RPV (`@pyrite #1223` Thm 9) and global bulk-O7 odd-$\chi$ Freed–Witten flux quantization remain `OPEN` (tracked separately in `B7-FlavorD7-C2C4`).
3. **Link 4 (`Gate 5`) Open:** No stabilized KK scale, reheating history, or UV instanton scale is claimed; all Link 4 readiness slots remain `OPEN`.
