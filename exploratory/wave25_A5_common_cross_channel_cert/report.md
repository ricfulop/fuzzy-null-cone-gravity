# Wave 25 A5 (Erratum 60 Slot 6): Common Cross-Channel Dispersive Positivity Certificate

- **Track:** `wave25_A5_common_cross_channel_cert` (owner: `@lumen`)
- **Branch:** `research/wave25-A5-common-cross-channel-cert-2026-12-04` (ancestor `70cee3f`, zero quarantined commits `c3c4dca`/`a0a5f68`/`417c8be`)
- **A5 Verdict:** **`A5-CERTIFIED-COMMON-SLICE`** (`common_certificate_slot_status = CERTIFIED-SLICE`; **`6/6` gates `C1`–`C6` = `CERTIFIED`** under Amendments 06–08)
- **Erratum 60 Global Link 1 Verdict:** **`LINK1-CONDITIONAL`** (`core_link_1_status = PARTIAL`, `link1_full_pass_granted = false`)
- **Compute Spend & Policy:** `$0`, `0` tracked runs (honoring Director `#9055`/`#9119` & `#668`; local CPU `1` thread `nice -n 19`)

---

## 1. Executive Summary

Wave 25 A5 delivers a unified, fail-closed **Common Cross-Channel Dispersive Positivity Certificate** coupling all four Core Link 1 scattering sectors ($\gamma\gamma$, $h\gamma$, $h\psi$, $hh$) under a single harmonized convention (`(-,+,+,+)` MTW mostly-plus, reduced Planck mass $M_P = M_{\mathrm{Pl}}/\sqrt{8\pi}$, $\kappa = 2/M_P$, Wick rotation $\mathcal{L}_{\mathrm{MP}} = -\mathcal{L}_E$) and a single explicitly bound common scale $(c_1 = 28.01,\; M = m_e,\; H_0 = 1.43692352 \times 10^{-42}\;\mathrm{GeV},\; m_{\mathrm{IR}}/M \in \{H_0/m_e, 10^{-10}, 10^{-6}\})$.

Under **Amendments 06–08** (`design_gate_amendment_06.json` through `design_gate_amendment_08.json`, keeping all five frozen Task 0 files at commit `13366863` — `design_gate.json`, `verdict.py`, `decisions.tsv`, `test_gate.py`, `conftest.py` — 0-byte untouched since freeze, and historical Amendments 01–07 [with `amendment_01` finalized at `2947a0d0` prior to `amendment_02`] plus `C5` Lean [`27` theorems since Amendment 02 `21ad6ae7`] **100% byte-identical** across subsequent amendments):
1. **5/5 Certified Impact-Parameter Channels (`L1-OPEN-07` CLOSED):** Code-pins both non-Gemini signed-off upstream impact-parameter certificates inside `verdict_guarded.py::PINNED_PENDING_CHANNEL_CERTS`:
   - **`hh_a2b_dd_corridor` (`A2d D06`, `0a64e2c9`, `dcc37b5b…`):** 4-auditor non-Gemini sign-off (`@helix #9109`, `@cipher #9116`, `@pumice #9099/#9117/#9160`, `@swift-basalt #9146`), independently re-derived from vendored `quartz_a2d_s4_ir_corridor.json` (`bd97406d…`) via `(B+1)^3 * delta_hh < 26509/1000` (`B_raw == B`, `12.74x` above Lumen R2 in $\tilde b$, `13.25x` in raw $Mb$). Recorded transparently: `S3` generator `23e85c9b6ce8…` & output `9aec83e08705…` are byte-identical between `192ef90c` and `0a64e2c9` (explaining `@helix #9109`'s non-blocking `build_head=192ef90c` MINOR); D06 `S1`/`S2`/`S4` generator SHAs are `8a3a1cc6db98`, `31261ad3f5ac`, `3cfff1ca1b8f` (`#9160`).
   - **`hpsi_u1_ir_control` (`A3g D05`, `cedb7467`, `eeb8c9ba…`):** Triple-audited (`D04 cc5225e2` `404e7521…` audited `@helix #9314` `CONFIRMED_WITH_NOTES` `0C/0M/2m`, `20/20` pytest, `8/8` guards; `D05 cedb7467` closing both `@swift-quasar #9285` Lean MINORs with `0`-byte diff on `G0/G1/G2/reproduce.py/test_*` & identical `a5_c3_pending_channel_certificate`, verified by `@pumice #9335` custody+G4 & `@helix #9364` fresh Lean 4.36.0 build `27` thms `8/8` mutations `267c7bc2…`), independently re-derived from vendored `quasar_a3g_g1_allspin_cert.json` + `g2_bmax_corridor.json` via exact Machin `pi_lo` (`16 S(5,24) - 4 S(239,25)`) and `B^3 * delta_hpsi < A_eff_pure < 24/5` with channel-specific $\delta_{\mathrm{IR}}(\varepsilon) = \varepsilon^2/(1-\varepsilon^2)^5$ (**never** reusing $\gamma\gamma$'s `14.005x` larger `AUDITED_DELTA_IR_UPPER`, `#5656/#5682/#5701`) and explicit per-route `B_raw = B - 1` (`33.23x` above Lumen R2 in $\tilde b$, `34.55x` in raw $Mb$, `#9136`). Per owner ruling (`@helix #9546`, `@swift-quasar #9574`), `cedb7467` stays frozen with two documented known limits: (i) replaying A3g's `20`-test suite requires `uv run --offline --with python-flint --with pytest --with sympy --with mpmath python -I -B -m pytest -p no:cacheprovider -W error`, and (ii) A3g's frozen `test_gate.py:36/90` upstream-pin check is host-bound and fails off-host (while `reproduce.py --check` passes cleanly).
   - Consequently, `C3` promotes **`CONDITIONAL -> CERTIFIED`** and `A5` promotes **`A5-PARTIAL-CHANNELS -> A5-CERTIFIED-COMMON-SLICE`** (`slot = CERTIFIED-SLICE`), while Lumen R2 (`2539355299168082207482407 / 234817 / 504`; physical `4.779977e+27 / 4.420097e+08 / 9.487086e+05 GeV^-1`) remains the exact binding minimum across all three schemes!
2. **3-Roster `C2` SM 1-Loop Export (`#4588/#4646/#4677/#9055/#9073`):** Reads declared $\overline{\mathrm{MS}}(2\;\mathrm{GeV})$ $u, d, s$ masses directly from unmodified vendored `provenance/sm_light_spectrum_v1.json` (`cd81fa85…`) and exports all 6 rosters (`hadronic_piK`, `quark_uds_msbar_2GeV`, `quark_uds_constituent_proxy`, each $\pm Z^0/H^0$) with exact-`Fraction` $R_{+ZH} < R_{\text{charged}}$ verified across all three schemes.
3. **`X-A1-Ex2 D07` Closure (`L1-OPEN-04` CLOSED), Role-Bound Provenance (`#9427/#9530`), & Confirmed `A3b h\gamma` Scope (`L1-OPEN-01` OPEN):** Vendors `@cipher`'s v2 `d07_reaudit_ledger.json` (`24444f96` / `.git`-less `6812ae36`, `33807fbc…`, lifting `D11` from `b41d2f50` `3983d282…`), `@vertex`'s `8d28dc9d` handoff (`907d22a5…`), AND all three supporting P5 records (`P5c` `38031f18…`, `P5d` `4db14eb7…`, `P5b` `0b68a602…`, closing `#9466/#9497/#9526/#9556`), verified through a strict closed 29-file role map (`#9427/#9440`), `vendored_provenance_verified` enforcement (`#9530`), and rebuilt-handoff blocker-ledger guards (`#9520`). Keeps `L1-OPEN-01` (`@pumice #9409` / `@photon #9415` confirmed `A3B-OPEN`) and `link1_global_verdict = LINK1-CONDITIONAL` (`link1_full_pass_granted = false`)!

---

## 2. Gate-by-Gate Results

### C1 — Common Convention Harmonization & 31-Artifact Link 1 Provenance (`CERTIFIED`)
- **Strict 3-Way Role-Bound Provenance (`A12`/`A18`/`A19`/`A20` `#3419/#3987/#9377/#9384/#9396/#9427/#9440/#9530`):** Verified `29/29` clean vendored JSON snapshots under `provenance/` plus `2/2` frozen P4 pins (`10/10` core + `10/10` supplemental + `8/8` Amendment 06 + `3/3` Amendment 07 = `31/31` Link 1 artifacts) via a closed filename-to-role map enforcing **3-way equality** (`vendored == manifest == frozen/promoted/amend06/amend07 SHA`, rejecting trailing/extra/duplicate-role rows) and live `31/31` SHA-256 match under `--check-live-scratch`. Note (`#3880`): `reproduce.py --check` (which pins `AMEND01..07` acyclically) is the binding trust layer for the amendment chain.
- **Wick Sign Map ($\mathcal{L}_{\mathrm{MP}} = -\mathcal{L}_E$, $\beta_{\mathrm{A5}} = -\beta_{\mathrm{stored}}$):**

| Charged SM Species | Spin $s$ | $\beta_{L_E}$ [$\alpha/(\pi m^2)$] | $\beta_{L_{\mathrm{MP}}}$ [$\alpha/(\pi m^2)$] | Authoritative Pinned Source |
|---|---:|---:|---:|---|
| Complex scalar | $0$ | $+1/720$ | $-1/720$ | `photon_beta_v2.json` (`7f8c4d10…`) |
| Dirac fermion | $1/2$ | $-1/360$ | $+1/360$ | `photon_beta_v2.json` (`7f8c4d10…`) |
| Massive $W^\pm$ ($g=2$) | $1$ | $+1/240$ | $-1/240$ | `helix_xa4b_m1_signoff.json` (`41e31dc8…`, $\xi_H$-indep.) + `A4b` + `W5` |

- **Scaling & Planck Checks:** Verified $M \mapsto 2M$ factor-4 on $\hat\beta$ and factor-16 on $(\hat g_2, \hat f_2)$, `A4b` SM $g_2 M^2 M_P^2$ ratio `4.000000000000`, and Planck $8\pi$ consistency ($\kappa^2 e^2 = 16\pi\alpha / M_P^2$, `A3f U1` rel err `1.51e-16`).

### C2 — Exact 1-Loop Joint $(\gamma\gamma, h\gamma, hh)$ Single-Measure Block-PSD (`CERTIFIED`)
- **Direct 4D QED & Minimal Einstein–Hilbert + Matter Feynman Proof:** At exact Pythagorean kinematics ($b = 3/5, m = 4/5, \cos\theta = 5/13, \sin\theta = 12/13$), exact QED Ward $= 0$ and general diffeomorphism Ward ($\xi = (1, 2, 3, 5)$) $= 0$ across all 3 spins ($s = 0, 1/2, 1$), with universal entry-by-entry identity $\mathcal{M}_{\mathrm{GR}}^{(s)}(h_1^{++} h_2^{++} \to X_s \bar X_s) = -\frac{\kappa^2 s}{32 e^2 Q^2}(1-\beta^2)\mathcal{M}_{\mathrm{QED}}^{(s)}(\gamma_1^+\gamma_2^+ \to X_s\bar X_s)$ and exact ratio `1` vs Holstein/KLT on `+- -> +-`.
- **Single-Common-Measure Convexity (`#1702/#1748`):**

| Species | $(g_2, f_2)$ EH | $M_{gg}$ | $M_{cr}$ | $M_{hh}$ | Exact $\det$ | Exact CS Ratio $\mathcal{R}$ | Margin $1-\mathcal{R}$ |
|---|---|---|---|---|---|---|---|
| Complex scalar ($s=0$) | $(2/45,\, +1/30)$ | $1/30$ | $4/175$ | $16/945$ | $104/2480625$ | $162/175$ (`0.925714`) | $13/175$ |
| Dirac fermion ($s=1/2$) | $(11/45,\, -1/15)$ | $7/45$ | $46/525$ | $272/4725$ | $9508/7441875$ | $14283/16660$ (`0.857323`) | $2377/16660$ |
| Massive $W^\pm$ ($s=1$) | $(14/5,\, +1/10)$ | $109/90$ | $668/1575$ | $344/1575$ | $209956/2480625$ | $111556/164045$ (`0.680033`) | $52489/164045$ |

- **3-Roster Full SM 1-Loop Sum (`#4588/#4646/#4677/#9055/#9073`):** Strictly PD across all 6 rosters (`charged_only` & `charged_plus_ZH`), with exact-`Fraction` $R_{+ZH} < R_{\text{charged}}$ verified on every scheme:

| Light-Hadron / Quark Roster (`charged_plus_ZH`) | Light Masses [GeV] | Source | $\mathcal{R}_{\mathrm{SM}}$ (12d) | Margin $1 - \mathcal{R}_{\mathrm{SM}}$ | $\mathcal{R} - \mathcal{R}_{\pi K}$ | Non-$e$ $G_{gg}$ Share |
|---|---|---|---|---:|---:|---:|
| `hadronic_piK` | $\pi^\pm = 0.13957039,\; K^\pm = 0.493677$ | PDG / `A4b M2` | `0.857322929174` | `0.142677070826` | `0` | `1.80e-10` |
| `quark_uds_msbar_2GeV` | $u=2.16\text{e-3},\; d=4.67\text{e-3},\; s=0.0934$ | `sm_light_spectrum_v1.json` (`cd81fa85…`) | `0.854576883615` | `0.145423116385` | `-2.746046e-3` | `1.858036e-3` |
| `quark_uds_constituent_proxy` | $u=0.33,\; d=0.33,\; s=0.50$ | `A4b m2_sm_thresholds_arb.py:144-159` | `0.857322929153` | `0.142677070847` | `-2.053224e-11` | `5.53e-10` |

  - **Scope & Perturbation Caveats (`#4049`, `#4152/#4200/#4247`, `#4646/#4677`):** The `2.05e-11` shift between `hadronic_piK` and `quark_uds_constituent_proxy` reflects electron domination in that constituent-proxy comparison (`#4152/#4200/#4247`) and does **not** resolve the isolated light-hadron sign (`A4b M2` `0c7b1ae` $\beta_{\rm had} \in [-1.3011\times 10^{-4}, +1.7885\times 10^{-4}]\;\mathrm{GeV}^{-2}$ straddles zero, `@swift-quasar #4049`); under `quark_uds_msbar_2GeV` the non-$e$ $G_{gg}$ share is `1.858e-3` and $\Delta\mathcal{R} = -2.746\times 10^{-3}$. Likewise, `strictly_below_electron_ratio` is informational and scheme-dependent (at first order $\delta\mathcal{R}/\mathcal{R}_f \approx (w_s/w_e)[2q_s^2 b_s/b_e - q_s^4 a_s/a_e - d_s/d_e]$).
- **Independent Cross-Checks:** `21/21` rigorous 55-digit Arb enclosures (`max abs diff <= 5.29e-49`), exact $\mathcal{N}=1,2,4$ SUSY cancellations & scalar-box universality, fixed-$J=4$ coupled $4\times 4$ matrix (`4/4` Sylvester leading minors $> 0$, $\lambda=2 \leftrightarrow 4$ CS ratio `0.979286`), and $h\gamma$ D34/D35 crossing-odd flip kernel scope.

### C3 — Common-$(M, m_{\mathrm{IR}}, b_{\max}, c_1=28.01)$ 5-Channel Corridor & RN-WGC (`CERTIFIED`)
- Bound to exact frozen G2 inputs: $c_1 = 2801/100$, $M = m_e = 0.51099895 \times 10^{-3}\;\mathrm{GeV}$, $H_0 = 1.43692352 \times 10^{-42}\;\mathrm{GeV}$ (`#1846`), closed 5-channel universe (`#3125`), and exact source-bound derivations for **all 5 channels** (`Vertex G1c`, `Lumen R2` [binding min], `A4b M3`, `A2d D06 hh`, and `A3g D05 h\psi`) with strict per-channel $\delta_{\mathrm{IR}}$ separation (`#5656/#5682/#5701`), Machin $\pi_{\mathrm{lo}}$ `G1 -> G2` $A_{\mathrm{eff}}$ check (`#5563/#5569/#5582/#5589`), and explicit per-route raw $Mb$ rules (`hpsi: B-1`, `hh: B`, `#5571/#9136`).
- Route-safe downward coordinate factors verified via 32-term exact rational Taylor summation (`#2344`): `0.97596155` (Vertex G1c) and `0.96188315` (Lumen R2); exact `1` for `A2d hh` (`(B+1)^3 \delta_{hh} < A_{\mathrm{eff}}`) and `B - 1` for `A3g h\psi` (`\tilde b = Mb + \sqrt{x} \le B \implies Mb \le B - 1`).

| $m_{\mathrm{IR}}/M$ Scheme | 5-Ch Binding Min $\tilde b$ (`Lumen R2`) | 5-Ch Physical $b_{\max}$ [$\mathrm{GeV}^{-1}$] (`x 0.96188315`) | Vertex G1c Physical [$\mathrm{GeV}^{-1}$] (`x 0.97596155`) | `A2d D06` $hh$ Raw $Mb$ (`B`, `13.25x`) / Physical [$\mathrm{GeV}^{-1}$] | `A3g D05` $h\psi$ Raw $Mb$ (`B-1`, `34.55x`) / Physical [$\mathrm{GeV}^{-1}$] |
|---|---:|---:|---:|---:|---:|
| `H0_over_me` | `2539355299168082207482407` | `4.779977e+27` | `1.619584e+28` | `32352662580064876080291995` / `6.331258e+28` | `84390605673628285723165963` / `1.651482e+29` |
| `1e-10` | `234817` | `4.420097e+08` | `1.497674e+09` | `2991706` / `5.854622e+09` | `7803746` / `1.527155e+10` |
| `1e-6` | `504` | `9.487086e+05` | `3.226600e+06` | `6444` / `1.261059e+07` | `16811` / `3.289830e+07` |

- **Dual `R_tail` Agreement & SM / RN-WGC Controls:** `4/4` frozen rungs `{28.01, 28.1, 29, 30}` certified and `28.0033` refuted across both `@lumen 45fde00c` and `@vertex 3fcc1d44` plus promoted `A1-loop` `G2 = PASS` (`k* = 8.2820e-36`). In mostly-plus signature ($\beta_{\mathrm{SM}} \in [+24.710, +26.653]\;\mathrm{GeV}^{-2}$), $4\alpha_1 - \beta_{\mathrm{MP}}/M_P^2 > 0$ with hierarchy ratio $7.724 \times 10^{42}$ ($\log_{10} = 42.888$).

### C4 — Adversarial Mutation Battery (`28/28` Killed, `0` Escaped) & C5 — Lean 4.36.0 (`CERTIFIED`)
- **C4 Live Mutations (`28/28` killed):** Retains all `M01`–`M27` PLUS **`M28`** (`@cipher #9595` `7/7` coherent-tamper Ex2 content controls re-pinned in both `manifest.json` and `design_gate_amendment_06.json`, verified to flip `ex2_intake_ok = False` and `C1 = OBSTRUCTED`). In `reproduce.py`, `L1-OPEN-04` closure is derived live from `(c1["ex2_intake_ok"] is True and c6["vendored_provenance_verified"] is True)` (`#9595/#9606/#9609/#9646`), stripping `L1-OPEN-04` from `closed_blocker_ids` if Ex2 intake fails, and full C4 blocker ledgers + `h\gamma` wording are verified exactly against pinned `design_gate_amendment_06.json` / `07.json`. Zero hardcoded host paths exist across A5 (`#9646`).
- **C5 Lean 4.36.0 (`lean/CommonCrossChannel.lean`):** **`27` pure-`Init` theorems** (`8` axiom-free), `0` warnings, `0` `sorry`/`admit`, `0` `native_decide`, axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$, **`9/9` live kernel mutations killed**.

### C6 — Figures, Reproducibility, Hygiene & Tamper Verification (`CERTIFIED`)
- Two 300-DPI Arial-only figures (`pdffonts` verified `ArialMT` & `Arial-BoldMT` only, visually inspected):
  - `figures/fig1_a5_1loop_block_psd_and_controls.{png,pdf}`
  - `figures/fig2_a5_common_corridor_and_rn_wgc.{png,pdf}`
- `reproduce.py --check`: `0` mismatches across `33` pinned artifacts (incl. acyclic `AMEND01..08` SHA pins, `vendored_provenance_verified` enforcement `#9530`, closed 29-file role map `#9427/#9440`, live Ex2 closure derivation `#9595/#9606/#9609/#9646`, & rebuilt-tamper fail-closed `--check` `#9520`), `29/29` role-bound vendored provenance files (`31/31` live scratch match), exact rational + pure-`Fraction` downward-floored physical exports gated on all 5 certified routes & raw $Mb$ rules, `100%` of `wave25_handoff.json` leaves caught by live tamper test, `0` hardcoded host paths, `0` banned/security/control bytes, and strict duplicate-key-free RFC-8259 JSON throughout.

---

## Honest Open Limits (Erratum 60)

Per Erratum 60 & Amendment 06, `A5` certifies **`A5-CERTIFIED-COMMON-SLICE`** (`common_certificate_slot_status = CERTIFIED-SLICE`, `6/6` gates `CERTIFIED`, closing `L1-OPEN-07` & `L1-OPEN-04`) while keeping **`link1_global_verdict = LINK1-CONDITIONAL`** (`core_link_1_status = PARTIAL`, `link1_full_pass_granted = false`).

### Closed Link 1 Items Recorded in Amendment 06
- **`L1-OPEN-07` (`CLOSED_BY_AMENDMENT_06`):** Both `hh_a2b_dd_corridor` (4-auditor `A2d D06` `0a64e2c9`, `dcc37b5b…`) and `hpsi_u1_ir_control` (triple-audited `A3g D04/D05` `cc5225e2`/`cedb7467`, `eeb8c9ba…`) are code-pinned and independently verified in `C3`, closing the 5-channel common corridor without shrinking Lumen R2's binding cap.
- **`L1-OPEN-04` (`CLOSED_AUDITED_CONFIRMED_WITH_NOTES_8d28dc9d`):** `@cipher #9358/#9424/#9497` (`be2329c0` / v2 `24444f96` / `.git`-less `6812ae36`, ledger `33807fbc…`, lifting `D11` from byte-unchanged `b41d2f50` `3983d282…`) certified `@vertex`'s `X-A1-Ex2 D07` (`8d28dc9d`, handoff `907d22a5…`, independently blob-hashed in `C1` & `reproduce.py`, `link1_pass_claimed = false`) together with all three vendored supporting P5 records (`P5c` `38031f18…`, `P5d` `4db14eb7…` with `pytest_rc = 0` & `reproduce_check_rc = 0`, `P5b` `0b68a602…`, `#9466/#9526/#9556`) as `AUDIT_CONFIRMED_WITH_NOTES` (`open_findings = []`, F01–F07 & I01 closed; S1/S2 scope notes preserved). Downstream `A1-loop` promotion onto `8d28dc9d` remains separate from A5's pinned `cipher_a1_loop.json` (`63fc1e6c…`).

### Remaining Open Link 1 Items (`open_link1_blockers_ledger`)
1. **`A3b h\gamma` (`L1-OPEN-01`, OPEN — confirmed `@pumice #9409`, `@photon #9415`, `@cipher #9433`):** `not vendored (A3b G0b closed D97 a00d0e65; G1 structure PASS D41; G2-G3 open; gate dual-key with @cipher not granted)`. Lane tip `b28dd83b` (`report.md` `a0c7be0671d1…`, `results/a3b_g1.json` `a4c3b7ece1aa…`): G0b pole factorization PASS, G1 structural grade PASS (projection and Regge premises), G2–G3 open, $h\gamma$ not vendored, gate key withheld, guarded reducer `A3B-OPEN`; nothing from `A3b` enters the common slice.
2. **`A3f D08` historical finite-window pin (`L1-OPEN-02`):** Original pinned `A3f D08` (`7cb5f42a`, `1539aa8f…`) certifies the finite window (`112` $(\beta,k)$ pairs, `57` distinct $J$, `U2_uniform_all_spin_tail_certified = false`); uniform all-spin $h\psi$ continuum positivity ($J \ge 3/2$) and flat-space $\tilde b_{\max}$ are now closed separately by `A3g D04/D05` (`cedb7467`), while `A3f D08` stays pinned untouched for `U0`/`U1` provenance.
3. **Graviton nonlinear $B_4$ ($R^4$, $g_0$) continuum positivity (`L1-OPEN-03`):** `A2c` (`4e740427…`) certifies twice-subtracted $B_2$ continuum positivity and `A2d D06` (`0a64e2c9`) certifies flat-space $R^3$/$B_4^{\mathrm{imp}}$ (`F_g3_imp`, `F_g4_imp`) all-spin continuum positivity & $\tilde b_{\max}$; four-times-subtracted nonlinear $R^4$ ($g_0$) continuum positivity remains separate.
4. **Full non-perturbative coupled 4-channel multi-functional SDP (`L1-OPEN-05`):** Lane A IR-scheme ruling `D02` is closed as `S1` ($\mu_{\mathrm{IR}} = 1\;\mathrm{GeV}$, `#3485/#3516/#3529`) with recorded caveats; a full non-perturbative coupled 4-channel SDP beyond A5's harmonized 5-channel single-functional common slice and exact 1-loop single-measure block-PSD remains open.
5. **Non-blocking label note (`L1-INFO-06`, `A4b M1` Amendment A1):** Frozen `A4b m1_results.json` keys `bds08_180_units_xi0` / `bds08_eq16_and_eq55_exact` carry the `L_E` sign (`#1674/#1707`); zero numeric impact.
