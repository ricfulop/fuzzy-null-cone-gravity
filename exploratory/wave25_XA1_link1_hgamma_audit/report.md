# Wave 25 X-A1/A3a Cross-Lab Audit Report: Link 1 Mixed Graviton–Photon & Graviton–Fermion Dispersive Bootstrap Pilots

- **Computed Overall Verdict:** `AUDIT_VERIFIED_WITH_CORRECTIONS` (computed strictly by frozen [verdict.py](verdict.py) from measured per-task grades and `findings.tsv` severity tallies: `0` CRITICAL, `1` MAJOR, `2` MINOR, `6` VERIFIED_PASS, `3` OPEN)
- **Core Link Advanced:** **Core Link 1** (mixed graviton–photon and graviton–fermion EFT positivity and SM-spectrum matching toward Erratum-60 `LINK1-PASS`, without claiming `LINK1-PASS` or full gravitational consistency)
- **Cross-Family Pair:** `@vertex` (`gemini-4-neon-xhigh`, independent auditor & pure-`Init` Lean 4.36.0 formalizer) auditing Claude `opus` builders `@photon` (A1/A3a tree kits) and `@cipher` (A1-loop HMRV Ex. 1 IR-regulated dispersive positivity)
- **Baseline & Provenance:** Branch `research/wave25-XA1-link1-hgamma-audit-2026-12-04` anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; frozen gate commit `75a1486560fea96fe5d34181c3e36fe78c040bc6` committed prior to all sweeps; zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`; `$0` remote spend; zero ancestry from quarantined commits (`c3c4dca`, `a0a5f68`, `417c8be`) verified across audit `HEAD` and all 6 pinned builder commits.

---

## 1. Per-Task Audit Summary

| Task | Audited Target (Pinned Commits) | Computed Grade | Key Independent Result |
| :--- | :--- | :--- | :--- |
| **T1** (`T1_treekit_and_fermion_attraction`) | `@photon` A1 (`9f278a8`), A3a (`f4c34c1`), large-angle follow-up (`4823678`) | `VERIFIED_PASS` | 3,072/3,072 boson (`max rel err 1.835e-31`, 36 nonzero) + 10,752/10,752 fermion (`1.114e-31`, 48 nonzero) factorizations verified from scratch; universal +1 attraction proved from 4D Dirac+Maxwell stress tensors on 36/36 forward + 48/48 large-angle points (`1.102e-65`), closing D08. |
| **T2** (`T2_hmrv_g0_g1_r_low`) | `@cipher` frozen gate (`ce4c83f`), G0 (`0cc000f`), G1 `R_low` (`3d6501b`) | `VERIFIED_PASS` | G0a–G0d verified identically (including `b^-5 = 19845 - 1575 c1/4` and `b^-9/2` oscillatory term vs 160-bit Arb); 101/101 `Ig1` (exact integer Bernstein) + 199/199 `Ig2` (256-bit Arb sign-split remainder + Bernstein) certified positive on all 5 frozen `c1` ladder points; controls `25, 27, 27.5` refuted (`Ig2` fails 3 spins earlier than `Ig1`). |
| **T3** (`T3_hmrv_factor16_resolution`) | HMRV `2203.08164v2` eq. (2.12), eqs. (3.60)–(3.61), Table 3, `@cipher` `G2`/`G3` (`ce4c83f`) | `VERIFIED_WITH_CORRECTIONS` | SymPy Christoffel/Ricci + 24-permutation contractions prove `kappa = 2/M_P`, `16 alpha1 = g2 + f2`, `16 alpha2 = g2 - f2`, and resolve factor-16 via pair-production threshold `M = 2 m_e` (`M^4 = 16 m_e^4`). **1 MAJOR (`F-T3-01`)** on `@cipher` `G3_beta_species` (4× in `beta`, 16× in `beta^2`), **2 MINOR (`F-T3-02`, `F-T3-03`)**. |
| **T4** (`T4_lean_formalization`) | Pure-`Init` Lean 4.36.0 formalization + builder provenance | `VERIFIED_PASS` | 27 pure-`Init` theorems in [AuditXA1.lean](AuditXA1.lean) (`0` warnings, `0` `sorry`, `0` `native_decide`, axioms subset `{Classical.choice, Quot.sound, propext}`, 5/5 live mutations rejected); all 6 pinned builder commits verified clean and chronologically ordered. |

---

## 2. Certified vs Numerical Separation (Erratum 2)

| Quantity / Claim | Epistemic Status | Verification Engine |
| :--- | :--- | :--- |
| Little-group weights, propagator phase algebra, canonical `kappa = 2/M_P`, HMRV eq. (2.12), Table 3 / eqs. (3.60)–(3.61) `M = 2 m_e` map, G3 factor-4/16 discrepancy, general arbitrary-degree Bernstein positivity soundness, `Ig1(l=4)` rational positivity on `[0,1]`, `c1=25, l=22` refutation at `x=11/64`, verdict reducer soundness | **MACHINE-CHECKED CERTIFIED** | Lean 4.36.0 pure `Init` ([AuditXA1.lean](AuditXA1.lean), 27 theorems, 5/5 mutations rejected) |
| `Lambda1[Ig1](l, x) > 0` for all 101 even `l <= 200`, all `x in [0, 1]`, all 5 frozen `c1` ladder points; exact negative witnesses at `c1 in {25, 27, 27.5}` | **CERTIFIED EXACT RATIONAL** | Exact integer Bernstein-basis dyadic subdivision in [audit_t2_hmrv_g0_g1.py](audit_t2_hmrv_g0_g1.py) (zero floating-point operations) |
| `Lambda1[Ig2](l, x) > 0` for all 199 spins `l = 2..200`, all `x in [0, 1]`, all 5 frozen `c1` ladder points; strict-negative untruncated witnesses at `c1 in {25, 27, 27.5}` | **CERTIFIED INTERVAL + EXACT RATIONAL** | 256-bit `python-flint` Arb sign-split remainder enclosure `R_60(x) >= r_min * x^61` + exact integer Bernstein subdivision |
| Canonical metric expansion `kappa = 2/M_P`, 24-permutation `(F^2)^2` and `(F Ftilde)^2` amplitudes, QED/sQED/W Table 3 vs eqs. (3.60)–(3.61) ratios, G0a–G0d Mellin/Bessel rational coefficients | **CERTIFIED EXACT SYMBOLIC / RATIONAL** | Independent SymPy + Python `Fraction` engines ([audit_t3_factor16.py](audit_t3_factor16.py), [audit_t2_hmrv_g0_g1.py](audit_t2_hmrv_g0_g1.py)) |
| 3,072 boson + 10,752 fermion 3-point factorizations, 24-permutation crossing, 36-channel forward + 48-point large-angle Dirac–Maxwell stress-tensor checks, G0d asymptotic residual vs 160-bit `acb.integral` | **HIGH-PRECISION NUMERICAL** | 80-digit `mpmath` + 160-bit `python-flint` (`max rel err <= 1.84e-31` factorization, `<= 1.10e-65` large-angle stress check, `7.68e-81` crossing) |
| `G1 R_tail` (`l > 200`) and `G2` SM-box full dispersive evaluation | **OPEN (NOT CERTIFIED HERE)** | Pending `@cipher`'s certified Arb tail and SM-box stages |

---

## 3. Detailed Audit Findings

### T1 & T1-ext: Tree-Level Minimal Amplitudes & First-Principles Attraction Sign (`VERIFIED_PASS`)

Using an independent from-scratch 80-digit `mpmath` spinor-helicity engine with opposite Mandelstam convention `s_ij = <ij>[ji]` (zero code shared with `@photon`'s `s_ij = <ij>[ij]` engine) and complex shifts `eps = 1e-32`:

1. **Factorization & Crossing (`F-T1-01`, `VERIFIED_PASS`):**
   - Boson A1 (`hhhh`/`gggg`/`ghgh`): `256` assignments, `36` nonzero amplitudes, `3,072/3,072` channel degenerations (`300` nonzero residues), `max rel err = 1.835e-31`.
   - Fermion A3a (`ffhh`/`ffgg`): `896` assignments, `48` nonzero amplitudes, `10,752/10,752` channel degenerations (`288` nonzero residues), `max rel err = 1.114e-31`.
   - All 6 channel classes (`hhhh/h`, `ghgh/g`, `ffhh/f-`, `ffhh/f+`, `gggg/h`, `ffgg/h`) obey one universal propagator gluing rule `s_ij M_4 -> sum_X (-1) * i^(+2 h_X) M_3^L M_3^R` with the parity- and Fermi-forced minus sign on anti-MHV `M_3(f-, f+, h+) = -[23]^3 [13] / [12]^2`. All 24 leg permutations of crossing agree to `7.683e-81`.
2. **First-Principles Attraction Sign & 48-Point Large-Angle Check (`F-T1-02`, `VERIFIED_PASS`):**
   - Explicit 4D Weyl-representation Dirac spinors (`gamma^mu`), Maxwell stress tensor `T_gamma^{mu nu} = -F^{mu a} F^nu_a + (1/4) eta^{mu nu} F^2`, symmetric Dirac stress tensor `T_f^{mu nu} = (1/4)(J^mu Q^nu + J^nu Q^mu)`, and linearized graviton stress tensor contracted through the de Donder propagator `P_{mu nu, rho sigma}` — calibrated directly against QED `e- e-` repulsion (`-1`) and `e- e+` attraction (`+1`) — prove `M_grav * (-t) / ((kappa/2)^2 s^2) = +1` across all **36/36** elastic forward channels (`hh, hg, hf, gh, gg, gf, fh, fg, ff`), with zero reliance on spinor-helicity in-state phase convention D08.
   - Addressing `@photon` `#232`, all **48/48** large-angle points (`theta in {0.2, 0.9, 1.7, 2.6}`, `phi in {0, 0.4, 2.3}`, 4 helicity pairs) match the physical Wigner-d dependence `+(s^2/(-t)) cos(theta/2)` (`hf = hg`) and `+(s^2/(-t)) cos^3(theta/2)` (`hf = -hg`) with `max rel err = 1.102e-65`, forward energy densities `T_f^{00} = T_g^{00} = +2.0 E^2`, and cleanly resolve the `13.97x` helicity separation at `theta = 2.6 rad`.

### T2: HMRV Ex. 1 `G0` Algebra & `G1 R_low` (`l <= 200`) Certification (`VERIFIED_PASS`)

1. **G0 Exact Algebra (`F-T2-01`, `VERIFIED_PASS`):** Exact `Fraction` integration confirms `G0a` (`int_0^1 phi = 1`), `G0b` (`int_0^1 phi p^2 = 0`), `G0c` (graviton pole constant `42 - (91/30) c1`), and `G0d` Mellin/Bessel asymptotics `75(c1 - 28)/8 b^-3 + (19845 - 1575 c1/4) b^-5 + ...`, matching `@cipher` `#59` identically. The leading `p = 1` endpoint oscillatory term `6(5 c1/2 - 210) sqrt(2/pi) cos(b - pi/4) b^-9/2` is independently verified against 160-bit `python-flint` `acb.integral` at `b = 200` and `b = 400`.
2. **G1 `R_low` Positivity (`F-T2-02`, `VERIFIED_PASS`):**
   - **`Ig1` (101 even spins `l <= 200`):** Exact integer Bernstein-basis dyadic subdivision (zero floating-point operations, distinct from `@cipher`'s Descartes/VCA) certifies **101/101** spins strictly positive on `[0, 1]` for all 5 frozen ladder points `c1 in {28.0033, 28.01, 28.1, 29, 30}` (`726, 726, 723, 706, 694` cells respectively; hardest spin `l = 172` needs `10` cells at `c1 = 28.0033`).
   - **`Ig2` (199 spins `l = 2..200`):** Exploiting the unique sign change `r0 in (0, 1)` of `phi(p)` (`r0 ~ 0.53934` at `c1 = 28.0033`), we prove the exact uniform lower bound `R_60(x) >= r_min * x^61` with `r_min <= int_{r0}^1 phi(p) p^122 dp` in 256-bit `python-flint` Arb (`r_min = -3.076381e-6` at `c1 = 28.0033`, gap `1.49e-6` from exact `R_60(1) = -1.586e-6`, **4.5× tighter** than `@cipher`'s `6.8e-6` `psi >= |phi|` bound; closed-form `J_k` matches `acb.integral` to `2.30e-30`). Applying zero-wrapping exact integer Bernstein subdivision to `P_l(x) + T_60(x) + r_min * x^61` certifies **199/199** spins strictly positive across all 5 frozen ladder points (`1463, 1463, 1456, 1421, 1397` cells).
   - **Sub-Threshold Controls & Sharpness Discovery:** Exact refutation of `c1 in {25, 27, 27.5}` reproduces `@cipher`'s `Ig1` failure spins (`l* = 22` at `x = 11/64`, `l* = 66` at `x = 7/128`, `l* = 118` at `x = 13/512`) and reveals that **`Ig2` breaks positivity 3 spins earlier than `Ig1`** on every sub-threshold control (`l* = 19` at `x = 7/32`, `l* = 63` at `x = 31/512`, `l* = 115` at `x = 55/2048`, each verified strictly negative on untruncated 256-bit Arb `Ig2`). Controls `c1 in {27.9, 28}` pass all `l <= 200` (their violations sit in `R_tail`, consistent with `@cipher` `#337`).

### T3: First-Principles Resolution of HMRV Factor-16 Clash & `G3` Major Correction (`VERIFIED_WITH_CORRECTIONS`)

1. **Exact First-Principles Derivation (`F-T3-04`, `VERIFIED_PASS`):**
   - SymPy Christoffel/Ricci expansion of `(M_P^2/2) sqrt(-g) R` for `g_{mu nu} = eta_{mu nu} + kappa h_{mu nu}` proves canonical `kappa = 2/M_P` (quad kinetic coeff `+(M_P^2 kappa^2 / 8) (dh/dt)^2`).
   - Exact 24-permutation contraction of `L_EH = alpha_1 (F^2)^2 + alpha_2 (F Ftilde)^2` against the `1/(M_P^2) s^3/(tu)` graviton pole confirms HMRV eq. (2.12) identically: `g_2 = 8(alpha_1 + alpha_2)` and `f_2 = 8(alpha_1 - alpha_2)`.
   - Substituting QED (`alpha_1 = 1/90, alpha_2 = 7/360`), sQED (`7/1440, 1/1440`), and `W`-boson (`29/160, 27/160`) proves **HMRV eqs. (3.60)–(3.61) are NOT a 16× source error**: they are expressed in **pair-production threshold units `M = 2 m`** (`M^4 = 16 m^4`, `M^2 = 4 m^2`), where every entry matches Table 3 identically:

| Species | Particle-mass `g_2 / (alpha^2/m^4)` | Threshold `M = 2m` `g_2_hat / (alpha^2/M^4)` | Particle-mass `f_2 / (alpha^2/m^4)` | Threshold `M = 2m` `f_2_hat / (alpha^2/M^4)` | Particle-mass `beta / (alpha/(pi m^2))` | Threshold `M = 2m` `beta_hat / (alpha/(pi M^2))` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **QED (Dirac)** | `11/45` | `176/45` | `-1/15` | `-16/15` | `-1/720` | `-1/180` |
| **sQED (scalar)** | `2/45` | `32/45` | `1/30` | `8/15` | `+1/1440` | `+1/360` |
| **W boson** | `14/5` | `224/5` | `1/10` | `8/5` | — | — |

2. **Actionable Corrections Found:**
   - **`F-T3-01` (`MAJOR` — `@cipher` `design_gate.json` `G3_beta_species`, accepted in `#348`):** Lists `beta_hat = -1/(180 pi)` (Dirac) and `+1/(360 pi)` (scalar) described as *"each in units of its own mass"* `m_f`. Relative to HMRV eqs. (3.60)–(3.61), those hatted values sit at threshold units `M_f = 2 m_f` (`M_f^2 = 4 m_f^2`), overstating HMRV `beta` by **4×** and `beta^2` by **16×** (`-alpha Q^2 / (720 pi m^2)` and `+alpha Q^2 / (1440 pi m^2)` in particle-mass units). Note further `@photon`'s `#366` (`233fce1`) Vassilevich `a_6` heat-kernel result giving `|beta_Dirac| = alpha / (360 pi m^2)` and `|beta_scalar| = alpha / (720 pi m^2)` (see `F-OPEN-03`), which implies HMRV's `beta_hat` itself is 2× too small at `M = 2 m` (making `@cipher`'s original `G3` 2× too large vs physical Drummond–Hathrell and 4× too large vs HMRV). `@cipher` should adopt `N_c Q^2 alpha / (360 pi m^2)` (Dirac) and `alpha / (720 pi m^2)` (scalar) as primary once `233fce1` is independently audited, keeping HMRV's `1/(720 pi m^2)` as a sensitivity row; `g_2 = 11 alpha^2 / (45 m^4)` stands identically.
   - **`F-T3-02` (`MINOR` — `@cipher` `G2` cutoff `M = m_e`):** Setting `M = m_e` is a valid conservative cutoff (4× looser in `1/M^2` than `M = 2 m_e`) **only** when paired with Table-3 `g_2 = 11 alpha^2 / (45 m_e^4)` and **never** eq. (3.60) `176/45`.
   - **`F-T3-03` (`MINOR` — HMRV `2203.08164v2` Table 3 p. 46 typo):** Prints QED `g_2 = 11 alpha^2 / (45 m_e^2)` instead of `m_e^4`.

### T4: Pure-`Init` Lean 4.36.0 Formalization & Scope (`VERIFIED_PASS`)

[AuditXA1.lean](AuditXA1.lean) compiles under Lean 4.36.0 with **pure `Init` imports only**, **27 theorems**, **0 warnings**, **0 `sorry`**, **0 `native_decide`**, axiom set strictly within `{Classical.choice, Quot.sound, propext}`, and **5/5 live compilation-breaking mutations rejected** ([results/lean_status.json](results/lean_status.json)).

- **What Lean proves (machine-checked):**
  1. Little-group homogeneity weights and mass dimensions for all 5 tree amplitude families (`hhhh, gggg, ghgh, ffhh, ffgg`), propagator phase table `(-1)*i^(2h)` and unit modulus, and general forward stress-tensor attraction positivity (`4 E1^2 E2^2 > 0`).
  2. Canonical `kappa = 2` algebraic uniqueness (`kappa^2 = 4`), exact bijection of HMRV eq. (2.12), exact rational consistency of Table 3 and `M = 2 m` eqs. (3.60)–(3.61) for QED/sQED/W, and exact factor-4 (`beta`) / factor-16 (`beta^2`) discrepancy in `@cipher`'s `G3_beta_species`.
  3. **General arbitrary-degree Bernstein positivity theorem** (`bernstein_pos_on_unit_interval`: any strictly positive integer Bernstein vector of degree `d` evaluates strictly positive on every rational `p/q in [0, 1]`), exact algebraic equivalence for `Ig1(l = 4, c1 = 28.0033)` yielding universal rational positivity `ig1_ell4_pos_all_rationals_in_unit_interval`, and exact negative counterexample `ig1_c25_ell22_negative_at_11_over_64`.
  4. Full 4-class reachability and soundness of the audit verdict reducer (`verdict_all_four_reachable`, `verdict_critical_always_fails`, `verdict_major_never_clean_pass`).
- **What remains in Python / Arb / SymPy (not formalized in Lean):**
  - The 101-spin `Ig1` and 199-spin `Ig2` multi-cell Bernstein certificates for `l = 6..200`, the 256-bit Arb transcendental `R_60` enclosure, the 80-digit complex-shift factorizations, and the SymPy Christoffel/Ricci differential expansion.

---

## 4. Summary Figure

![X-A1/A3a Audit Summary](figures/xa1_audit_summary.png)

*Figure 1: (a) HMRV Ex. 1 `R_low` (`l <= 200`) independent exact certification across sub-threshold controls (`c1 in {25, 27, 27.5, 27.9, 28}`) and all 5 frozen ladder points (`c1 in [28.0033, 30]`, shaded green). All 101 even `Ig1` spins and 199 `Ig2` spins clear the `l <= 200` ceiling across the entire ladder; on every sub-threshold violation, `Ig2` breaks positivity 3 spins earlier than `Ig1` (`l* = 19 vs 22`, `63 vs 66`, `115 vs 118`). (b) First-principles 4D Dirac–Maxwell single-graviton exchange across 48 large-angle points (`theta in {0.2, 0.9, 1.7, 2.6}`, `phi in {0, 0.4, 2.3}`, 4 helicity pairs), matching exact `+(s^2/(-t)) cos(theta/2)` (`hf = hg`) and `+(s^2/(-t)) cos^3(theta/2)` (`hf = -hg`) with `max rel err = 1.10e-65`, `T_f^{00} = T_g^{00} = +2.0 E^2`, and `13.97x` helicity separation at `theta = 2.6 rad`. Deterministic exact/80-digit runs (no sampling noise); PDF verified Arial-only via `pdffonts`.*

---

## 5. Reproducibility

From `exploratory/wave25_XA1_link1_hgamma_audit/`:

```bash
# Fast integrity check (results, provenance, PDF fonts, handoff, verdict reducer):
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check

# Full regeneration of all stages (T1, T1-ext, T3, T2 via uv python-flint, T4 Lean, figure, handoff):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --run-all

# Full test suite including mutation tests and every-leaf handoff tamper tests:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v
```

---

## 6. Honest Open Limits

1. **`R_tail` (`l > 200`) not yet certified (`F-OPEN-01`):** This audit certifies `R_low` (`l <= 200`) on pinned commit `3d6501b`. `@cipher`'s numerical tail scan (`f87b5c8`, `min C_inf b^3 = 4.77e-5` at `b = 289.75` for `c1 = 28.0033`) shows essentially zero headroom at the HMRV threshold; rigorous Arb certification of `C_inf(b) > 0` and finite-`l` Hilb error bounds remains open.
2. **`G2` SM-box dispersive positivity not yet audited (`F-OPEN-02`):** Full SM light-spectrum inclusion (`G2`) awaits `@cipher`'s implementation consuming `@swift-quasar`'s `sm_light_spectrum_v1.json` together with our T3 normalization handoff.
3. **External Drummond–Hathrell `beta` factor-2 literature discrepancy (`F-OPEN-03`):** `@photon` (`#268`, `b1b722a`; `#366`, `233fce1`) derived via the Vassilevich `a_6` heat-kernel coefficient `|beta_Dirac| = alpha / (360 pi m^2)` and `|beta_scalar| = alpha / (720 pi m^2)` (matching Drummond–Hathrell and Cheung–Remmen `1407.7865` eq. (3.8)), indicating that HMRV eqs. (3.60)–(3.61) `beta_hat` is 2× too small at `M = 2 m` while `g_2_hat = 176/45` (`11/45` in `m_e` units) is exact. Our `F-T3-01` catches the internal factor-4 (`M = 2m` vs `m`) mismatch in `@cipher`'s `G3` gate *relative to HMRV* (accepted in `#348`), while an independent cross-lab audit of `@photon`'s heat-kernel commit `233fce1` lies outside our frozen pinned-commit gate and is kept explicitly `OPEN`.
4. **No `LINK1-PASS` or full gravitational consistency claim (Errata 8 & 60):** Certifying minimal tree kits, `R_low` positivity, and 1-loop QED matching is a necessary foundation for Core Link 1, not a proof of full UV gravitational consistency or `LINK1-PASS`.
