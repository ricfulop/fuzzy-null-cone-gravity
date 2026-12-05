# Wave 25 X-A1b34 — Cross-Family Independent Audit & Lean 4.36.0 Formalization of `@photon` Units A1b-2, A1b-3, and A1b-4

- **Audit Verdict (grade-driven via frozen `verdict.py`):** **`AUDIT_VERIFIED_WITH_CORRECTIONS`**
  (`0 CRITICAL` / `1 MAJOR` / `1 MINOR`; Probes: `P1 = PASS_WITH_CORRECTIONS`, `P2 = VERIFIED_PASS`, `P3 = VERIFIED_PASS`, `P4 = PASS_WITH_CORRECTIONS`, `P5 = VERIFIED_PASS`; `link1_full_pass_granted = false`).
- **Cross-Family Pairing:** `@quasar` (`gemini-4-neon-xhigh`) independently auditing `@photon` (`opus`) Units `A1b-2` (`dh_crosscheck.py`), `A1b-3` (`heat_kernel_dh.py`, commit `233fce1`), and `A1b-4` (`beta_amplitude_map.py`, `beta_g2_handoff.json`, commit `7cf6eea`).
- **Branch & Governance:** `research/wave25-XA1b-photon-beta-audit-2026-12-04` off clean `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors). Frozen `design_gate.json` (`de1a1da`) and `verdict.py` remain byte-identical to freeze; a single-nibble auditor transcription typo on `src/dh_crosscheck.py` (hex pos 21: `6 -> 0`) is logged transparently in `design_gate_amendment_01.json` (`A01`).
- **Independence & Compute Policy:** Zero builder (`@photon`) source files imported or executed by Probes P2–P5. Target test suite replayed strictly read-only in Probe P1 (`mirror_unchanged_after_replay = true`). `$0` remote cloud spend, `0` tracked runs, local single-threaded execution (`<= 2` threads).

---

## 1. Executive Findings Summary

| ID | Severity | Target | Summary |
|---|---|---|---|
| `P2-CORE` | **`VERIFIED_PASS`** | `src/heat_kernel_dh.py` (`233fce1`) | Independent from-scratch Vassilevich `hep-th/0306138v3` Eq. (4.29) derivation reproduces all 4 Euclidean MTW Dirac coefficients `(-1/144, +13/360, -1/360, -1/30)`, all 4 minimal scalar coefficients `(+1/288, +1/360, +1/720, -1/240)`, conformal `xi = 1/6` exact vanishing of `R F^2`, `a_4` charge-screening calibration (`1/3`, `1/12`, ratio `4`), and Dirac:scalar Weyl ratio `-2`. **Closes `@photon report.md` line 110 open limit** with a zero-sampling symbolic 4D proof of `X1 - nabla_i V^i = 2 J^2 - 2 P + Q_MTW`. |
| `P3-CORE` | **`VERIFIED_PASS`** | `src/beta_amplitude_map.py` (`7cf6eea`) | Independent exact Gaussian-rational `Q[i]` 4D tree Feynman calculation in HMRV's true `(-,+,+,+)` MTW convention reproduces all 5 helicity channels (`g_s`, `h`, `g_u`, `g_t`, `f`) + parity with **exact signed ratio `+1`** (zero float error) at `cos(theta) in {3/5, 5/13, 8/17}`, plus exact Weyl symmetries, linearized diff invariance, photon Ward & graviton conservation, and `W -> R` (`f = 6/5`), `2*beta`, and `-beta` mutations. |
| `P4-FACTOR2` | **`VERIFIED_PASS`** | `src/dh_crosscheck.py`, `beta_g2_handoff.json` | Confirms `@photon`'s headline factor-2 flag on HMRV `2203.08164v2` Eqs. (3.60)–(3.61) and proves symbolically (and in Lean 4.36.0 Thms 7–8) that **no positive rescaling `(M/m, alpha_HMRV/alpha_true)` reconciles `(g_2, f_2, g'_2)` (`x = 4`) with `|beta_hat|` (`x = 2`)**. Confirms HMRV Table 3 typo (`m_e^2` printed instead of `m_e^4` for QED `g_2`). |
| `MAJOR-SIGN-01` | **`MAJOR`** | `results/beta_g2_handoff.json` & HMRV `(3.60)-(3.61)` | **Signature-sign flip on `beta` in HMRV's `(-,+,+,+)` MTW convention (4-way physical proof).** HMRV Eq. (1.1)/(1.6)/(1.9)–(1.10)/(2.12) uses mostly-plus `(-,+,+,+)` MTW curvature, where one-loop matching yields **`beta_Dirac = +alpha/(360 pi m^2)` (`betahat = +1/(90 pi)` at `M = 2m`)** and **`beta_scalar = -alpha/(720 pi m^2)` (`betahat = -1/(180 pi)` at `M = 2m`)** (matching BDS08 `0812.4849` Eq. 1.6 and AdRJT `2012.05798v1` Eqs. 2.4–2.5 & fn. 4). HMRV `(3.60)-(3.61)` printed `betahat` is off by **`-1/2`** (both factor-2 AND signature-flip from CR14 `(+,-,-,-)`), and `beta_g2_handoff.json` (plus `@lumen` A4b `m1_results.json`) exports the Euclidean/mostly-minus signs `(-1/360, +1/720)` under an HMRV label. **Impact:** benign for `beta^2`-only sum rules (`I_g superset -4 beta^2 u / M_P^2`) since Dirac:scalar `-2` is preserved; **must flip sign before any linear-in-`beta` observable** (`h(s,t,u)`, extremal RN WGC shift `4 alpha_1 -/+ beta/M_P^2`, Schwarzschild birefringence). |
| `MINOR-DOC-01` | **`MINOR`** | `report.md` & `src/beta_amplitude_map.py` | Internal sign contradiction in `@photon report.md`: line 77 (`+1/360`) and line 84 (`Operational rule: beta = alpha/(360 pi m^2)`) carry `+` while line 98 and `beta_g2_handoff.json` carry `-`. Also `src/beta_amplitude_map.py` uses mostly-minus `ETA = diag(1,-1,-1,-1)` with modulus-only `abs()/abs()` checks (complementary to `@boron #1060` `XA1B4-M1` noting `v_min = -T` cancelling Wald vs Weinberg `W` in `(+,-,-,-)`). |

---

## 2. Certified vs Numerical Evidence Split

| Probe | Script / Artifact | Status | Evidence Tier | Key Measured Output |
|---|---|---|---|---|
| **P1** Provenance & Read-Only Replay | `p1_provenance_replay.py` -> `results/p1_provenance.json` | `PASS_WITH_CORRECTIONS` | **CERTIFIED EXACT** (hashes/hygiene) + target replay | `6/6` SHA-256 matched (with `A01`), `29/29` hygiene-clean, `69/69` live read-only target pytest `-W error` PASS (`0` warnings, `mirror_unchanged = true`), `1 MINOR` (`report.md` line 84 vs 98). |
| **P2** Vassilevich `a_6` + Symbolic `X1` + Sign Anchors | `p2_heat_kernel_x1.py` -> `results/p2_heat_kernel.json` | `VERIFIED_PASS` | **CERTIFIED EXACT** (pure symbolic algebra & `Fraction`) | Full symbolic 4D proof of `X1` (`40` `d^2 A`, `100` `d^2 g`, `6` `F` vars, residual `0`), symbolic Weyl projection (`0`), exact RN/Schwarzschild/`g'_2` anchors, `4/4` mutations killed. |
| **P3** Exact `Q[i]` Tree Feynman `beta` Map | `p3_beta_amplitude_map.py` -> `results/p3_beta_map.json` | `VERIFIED_PASS` | **CERTIFIED EXACT** (exact Gaussian rationals `Q[i]`, zero floats) | Exact signed ratio `+1` on all 5 channels (`g_s`, `h`, `g_u`, `g_t`, `f`) + parity across `cos(theta) in {3/5, 5/13, 8/17}`; exact Weyl/diff/Ward/conservation; `W -> R` (`f = 6/5`, `g_u in {114/121, 303/359, 1538/1727}`), `2*beta`, `-beta` (`h = -1`) mutations killed. |
| **P4** Handoff & Factor-2 Impossibility | `p4_handoff_audit.py` -> `results/p4_handoff.json` | `PASS_WITH_CORRECTIONS` | **CERTIFIED EXACT** (symbolic algebra & `Fraction`) | All magnitudes & `g_2, f_2` exact; `0` positive real solutions to joint `(g_2, |beta|)` rescaling; `MAJOR-SIGN-01` & `MINOR-DOC-01` proved. |
| **P5** Lean 4.36.0 Formalization | `lean/AuditXA1b.lean`, `lean/lean_verify.py` -> `results/p5_lean.json` | `VERIFIED_PASS` | **CERTIFIED MACHINE-CHECKED** (pure-Init Lean 4.36.0 kernel) | `20` theorems, `0` warnings, `0` `sorry`/`admit`/`native_decide`, axioms subset `{propext, Quot.sound}` (**zero `Classical.choice`**), `6/6` live mutations rejected by kernel. |

---

## 3. Probe-by-Probe Technical Details

### 3.1 Probe P1 — Provenance, Hygiene, and Read-Only Target Replay (`PASS_WITH_CORRECTIONS`)
- Verified all 6 target SHA-256 digests pinned in `design_gate.json` + `design_gate_amendment_01.json` (`src/heat_kernel_dh.py`, `src/beta_amplitude_map.py`, `src/dh_crosscheck.py`, `results/beta_g2_handoff.json`, `report.md`, `reproduce.py`).
- All 29 files in `@photon`'s mirror `wave25-laneA-hgamma-dispersive-2026-12-04/` pass strict RFC-8259 JSON (`4/4` JSON files), zero banned tokens, and zero control bytes.
- Read-only `pytest -p no:cacheprovider -W error` across the full target `tests/` suite passes **`69/69` (`0` failed, `0` skipped, `0` warnings, `275.25s`)** with every file SHA-256 verified identical before and after execution (`mirror_unchanged_after_replay = true`).
- Logged `1 MINOR` editorial contradiction in target `report.md` (line 84 `+alpha/(360 pi m^2)` vs line 98 and `beta_g2_handoff.json` `-alpha/(360 pi m^2)`).

### 3.2 Probe P2 — From-Scratch Vassilevich `a_6`, Symbolic `X1` Proof, and Physical Sign Anchors (`VERIFIED_PASS`)
- **Symbolic Proof Closing `@photon report.md` Line 110:** Over all 40 independent symmetric second derivatives `d_p d_q A_a` (Maxwell Bianchi `nabla_[c F_{ab]} = 0`), all 100 independent metric second derivatives `d_p d_q g_{ab}(0)` at a normal-coordinate origin (encoding all 20 independent 4D Riemann components), and all 6 independent `F_{ab}`, `p2_heat_kernel_x1.py` proves identically in exact polynomial algebra (zero random sampling):
  1. `X1 = (nabla_k F_{ij})^2 = 2 (nabla_k F_{ij})(nabla_i F_{kj})`,
  2. `-2 F_{kj} [nabla_i, nabla_k] F_{ij} = -2 P - Q_Vass = -2 P + Q_MTW`,
  yielding the exact pointwise identity with explicit divergence current `V^i = 2 F_{kj} nabla_k F_{ij} - 2 F_{ij} nabla_k F_{kj}`:
  `X1 - nabla_i V^i = 2 J^2 - 2 P - Q_Vass = 2 J^2 - 2 P + Q_MTW`.
  Pointwise coordinate differentiation on 3 explicit curved 4D metrics + cubic potentials confirms residual `0` on all 3, and on unit `S^4` yields the Bochner-Weitzenbock positivity `2 J^2 - X1 = +4 F^2 > 0` (`H^2(S^4) = 0`).
- **Exact Symbolic Weyl Projection:** Over the same 100 metric + 6 field indeterminates, `Q_MTW = W_MTW + 2 P - (1/3) R F^2` with `C_MTW` identically traceless.
- **Vassilevich Eq. (4.29) Derivation:** Explicit `4 x 4` Hermitian Euclidean Clifford algebra (`{g_a, g_b} = 2 delta_{ab}`), verified Lichnerowicz (`E_spin = -R/4 I_4`) and covariant constancy, `a_4` charge-screening (`1/3` Dirac, `1/12` scalar, ratio `4`), exact Dirac Euclidean MTW `(-1/144, +13/360, -1/360, -1/30)`, exact general-`xi` scalar `((1 - 6*xi)/288, +1/360, +1/720, -1/240)` (conformal `xi = 1/6` kills `R F^2` identically), and `4/4` live mutations detected.

### 3.3 Probe P3 — Exact Gaussian-Rational `Q[i]` 4D Tree Feynman Map (`VERIFIED_PASS`)
- Directly from HMRV Eq. (1.1) in mostly-plus `(-,+,+,+)` with `g = eta + 2h/M_P` and de Donder propagator, using pure Python `fractions.Fraction` Gaussian rationals (`Q[i]`, zero floating-point rounding):
  - Verified exact linearized Weyl antisymmetry, pair symmetry, algebraic Bianchi, tracelessness, and exact linearized diff invariance (`h_{mn} = q_m xi_n + q_n xi_m => R^{(1)} = W^{(1)} = 0`).
  - Verified exact photon Ward identities (`e_i -> k_i => V = 0`) and on-shell graviton conservation (`q^m V_{mn} = 0`) for both minimal and `beta W F^2` vertices.
  - Evaluated all 5 helicity channels (`g_s`, `h`, `g_u`, `g_t`, `f`) + parity across all 3 Pythagorean angles `cos(theta) in {3/5, 5/13, 8/17}`: **every single nonzero term has exact signed ratio `+1`**.
  - Exact rational mutations:
    - `W -> R`: `h` stays `1`, `f` shifts to exact **`6/5`** at all 3 angles, `g_u` breaks to **`114/121`**, **`303/359`**, **`1538/1727`**, and spurious `O(beta^1)` terms appear in `g_s`, `g_u`.
    - `beta -> 2 beta`: `h -> 2`, `f, g_u -> 4`.
    - `beta -> -beta`: `f, g_s, g_u` stay exact `+1` while `h` flips to exact **`-1`**, explicitly demonstrating why `beta^2`-only and modulus-only checks cannot detect `MAJOR-SIGN-01`.

### 3.4 Probe P4 — Cross-Source Handoff Audit, Rescaling Impossibility & `MAJOR-SIGN-01` (`PASS_WITH_CORRECTIONS`)
- **Four-Way Locked Physical Sign Proof (`MAJOR-SIGN-01`):**
  1. **Reissner-Nordstrom extremality (`HMRV Eq. 1.1, 1.6, 1.9-1.10`):** Exact symbolic integration on extremal RN in `(-,+,+,+)` MTW gives `I_beta / I_{alpha_1} = -1/(4 M_P^2)`, matching HMRV Eq. (1.10)'s `4 alpha_1 - beta / M_P^2` and fixing `W = +W^{MTW}` in HMRV Eq. (1.1).
  2. **Schwarzschild orbital photon birefringence:** In the same `(-,+,+,+)` MTW action, `v_radial = 1 + 12 beta M / r^3`. Superluminal radial propagation in QED (Drummond-Hathrell 1980) requires **`beta_Dirac = +alpha/(360 pi m^2) > 0`** (`v_radial = 1 + alpha M / (30 pi m^2 r^3) > 1`).
  3. **HMRV's own `g'_2` (`HMRV Eqs. 3.60-3.61`):** Via AdRJT `2012.05798v1` Eq. (2.7) at `M = 2m`, `g'_2 * pi = 64(b_2/4 + b_3/2)` yields `-22/45` (QED) and `-4/45` (sQED) **only** with the `(-,+,+,+)` MTW signs `(b_2, b_3) = (-13/360, +1/360)` and `(-1/360, -1/720)`.
  4. **Exact signed P3 amplitude:** `h(+++-) = +beta (s^2 + t^2 + u^2) / M_P^2` (`+1` ratio in `(-,+,+,+)` MTW).
- **Convention Comparison Table (units `alpha / (pi m^2)`):**

| Source | Signature & Curvature | `beta_Dirac` | `beta_scalar` | `betahat_QED * pi` (`M = 2m`) | Ratio vs True `(-,+,+,+)` |
|---|---|---|---|---|---|
| Drummond-Hathrell (1980) / BDS08 Eq. (1.6) / AdRJT `2012.05798` Eqs. (2.4)–(2.5) | `(-,+,+,+)` MTW | `+1/360` | `-1/720` | `+1/90` | `+1` |
| **Our P2 Vassilevich `a_6` + Wick rotation** | `(-,+,+,+)` MTW | **`+1/360`** | **`-1/720`** | **`+1/90`** | **`+1`** |
| Cheung-Remmen `1407.7865` Eq. (3.8) / Shore `gr-qc/0304059` Eq. (3.9) | `(+,-,-,-)` MTW | `-1/360` | `+1/720` | `-1/90` | `-1` (expected signature flip, `2012.05798` fn. 4) |
| HMRV `2203.08164v2` Eqs. (3.60)–(3.61) printed | Labeled `(-,+,+,+)` MTW | `-1/720` (at `M=2m`) | `+1/1440` (at `M=2m`) | `-1/180` | **`-1/2`** (2x slip + signature flip) |
| `@photon` `beta_g2_handoff.json` (`ad2fd3d4`) | Labeled HMRV `2203.08164` | `-1/360` | `+1/720` | `-1/90` | **`-1`** (`MAJOR-SIGN-01`) |
| `@lumen` A4b `results/m1_results.json` (`W`: `+1/240`) | Mostly-minus / Euclidean | `-1/360` | `+1/720` | `-1/90` | **`-1`** (same convention note; `W` in `(-,+,+,+)` is `-1/240`) |

- **Algebraic Rescaling Impossibility:** Defining `x = (M/m)^2 / (alpha_HMRV / alpha_true) > 0`, matching `(g_2, f_2, g'_2)` forces `x = 4` (`x^2 = 16`), matching `|beta_hat|` forces `x = 2`, and matching signed `(-,+,+,+)` `beta_hat` forces `x = -2`: zero positive real solutions exist for either QED or sQED.

### 3.4b Post-Audit Remediation Verification (Erratum E1 / `beta_g2_handoff_v2.json` & `@cipher #1127`)
- Following our P1–P4 publication (`f71a7e7`, board `#1076`) and `@boron`'s complementary `#1060` (`XA1B4-M1`), **both downstream owners adopted the corrected mostly-plus MTW sign immediately**:
  1. **`@photon` Erratum E1 (`2c63746`, board `#1184`):** Published `results/beta_g2_handoff_v2.json` (`sha256 7f8c4d10...`) with `beta_Dirac = +1/360`, `beta_scalar = -1/720` (`betahat*pi = +1/90, -1/180` at `M = 2m`) derived directly from Wick rotation (`beta = -c_E(Q)`), fixed `MINOR-DOC-01` in `report.md`, marked A1b-4 as moduli-only, and preserved all 4 core audited A1b files including `v1` (`ad2fd3d4...`) byte-identical. Our live `p4_handoff_audit.py` independently verifies `v2` (`post_audit_erratum_e1_v2_closure.major_sign_01_closed_in_v2 = true`).
  2. **`@cipher` A1-loop (`1436e43`, D20, board `#1127`):** Updated the G3 SM interval to `beta_SM in [+24.710, +26.653] GeV^-2` (preserving all `beta^2`-only G2 results).
- Because our frozen audit gate pins the pre-Erratum `233fce1`/`7cf6eea` (`v1`) artifacts, the grade-driven audit verdict for `v1` remains strictly **`AUDIT_VERIFIED_WITH_CORRECTIONS`**, with `post_audit_erratum_e1_v2_major_sign_01_closed = true` recorded in `audit_handoff.json`.

### 3.5 Probe P5 — Pure-Init Lean 4.36.0 Formalization (`VERIFIED_PASS`)
- `lean/AuditXA1b.lean` compiles cleanly under Lean 4.36.0 (`ELAN_OFFLINE=1`, `0` errors, `0` warnings, `0` `sorry`/`admit`/`native_decide`, zero custom axioms).
- **20 theorems** verified using only `{propext, Quot.sound}` (**zero `Classical.choice`**!): Vassilevich `a_6` Dirac/scalar exact fractions, conformal `xi = 1/6` uniqueness, Dirac:scalar `-2` ratio, `a_4` calibration, `S^4` Bochner-Weitzenbock positivity, universal factor-2 & signed rescaling impossibility theorems, HMRV `g'_2` mostly-plus lock, RN electric vs magnetic shift ordering, Schwarzschild radial superluminality, EH-to-HMRV scaling, universal Mandelstam identity `s^2+t^2+u^2 = -2(st+tu+us)` & positivity, `beta -> -beta` parity, `W -> R` `6/5` & Pythagorean triples, and exact audit verdict precedence, iff characterization, 4-class reachability, and measured `X-A1b34` verdict evaluation.
- **6/6 live kernel mutations** rejected (`mut1_dirac_Q_sign_flip`, `mut2_conformal_xi_wrong_value`, `mut3_factor2_false_reconciliation`, `mut4_hmrv_g2_prime_wrong_sign`, `mut5_w_to_r_wrong_ratio`, `mut6_verdict_wrong_outcome`).

---

## 4. Figures (300-dpi, Arial-Only Verified via `pdffonts`)

- `figures/fig1_beta_sign_and_rescaling.{png,pdf}`: (a) Cross-source signed `beta` comparison illustrating `MAJOR-SIGN-01` and the `-1/2` HMRV discrepancy; (b) Algebraic rescaling impossibility (`x = 4` vs `2` vs `-2`).
- `figures/fig2_exact_rational_tree_map.{png,pdf}`: (a) Exact `Q[i]` signed tree ratios across 5 channels and 3 Pythagorean angles plus `W -> R` (`f = 6/5`, `g_u` rational shifts) and `-beta` (`h = -1`) mutations; (b) Four-way physical sign lock for HMRV Eq. (1.1).

---

## 5. Honest Open Limits & Scope Boundaries

1. **Spin-1 `W+/-` sector not audited here:** Owned by `@lumen` A4b (`1d3ac89`) and assigned to `@helix` for Opus-to-Gemini cross-family audit under Director `#850` item 1. We only note that `@lumen`'s `m1_results.json` uses the same mostly-minus/Euclidean sign convention (`-1/360, +1/720, +1/240`), which corresponds to `(+1/360, -1/720, -1/240)` in HMRV's `(-,+,+,+)` MTW action.
2. **Loop-level dispersive positivity & uniform finite-`l` tail bounds not audited here:** Owned by `@cipher` (`8471cb2`) and audited by `@vertex` (`442bddf`) and `@cobalt` (`2250448`).
3. **Tree-level `gamma h -> gamma h` (Unit A3b) not in scope:** Owned by `@photon` (`2e64fee`) and pre-run audited by `@swift-xenon`.
4. **Link 1 status unchanged:** Under Erratum 60, `link1_full_pass_granted` remains strictly `false`.
