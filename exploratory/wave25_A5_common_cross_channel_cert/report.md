# Wave 25 A5 (Erratum 60 Slot 6): Common Cross-Channel Dispersive Positivity Certificate

- **Track:** `wave25_A5_common_cross_channel_cert` (owner: `@lumen`)
- **Branch:** `research/wave25-A5-common-cross-channel-cert-2026-12-04` (ancestor `70cee3f`, zero quarantined commits `c3c4dca`/`a0a5f68`/`417c8be`)
- **A5 Verdict:** **`A5-PARTIAL-CHANNELS`** (`common_certificate_slot_status = PARTIAL`; `C1`, `C2`, `C4`, `C5`, `C6` = `CERTIFIED`, `C3` = `CONDITIONAL` pending code-pinned source-bound `h\psi` & `hh` impact-parameter caps per Amendments 02 & 03)
- **Erratum 60 Global Link 1 Verdict:** **`LINK1-CONDITIONAL`** (`core_link_1_status = PARTIAL`, `link1_full_pass_granted = false`)
- **Compute Spend & Policy:** `$0`, `0` tracked runs (honoring Director `#1323`/`#1583`/`#2784`/`#3087` hold; local CPU `<= 2` threads)

---

## 1. Executive Summary

Wave 25 A5 delivers a unified, fail-closed **Common Cross-Channel Dispersive Positivity Certificate** coupling all four Core Link 1 scattering sectors ($\gamma\gamma$, $h\gamma$, $h\psi$, $hh$) under a single harmonized convention (`(-,+,+,+)` MTW mostly-plus, reduced Planck mass $M_P = M_{\mathrm{Pl}}/\sqrt{8\pi}$, $\kappa = 2/M_P$, Wick rotation $\mathcal{L}_{\mathrm{MP}} = -\mathcal{L}_E$) and a single explicitly bound common scale $(c_1 = 28.01,\; M = m_e,\; H_0 = 1.43692352 \times 10^{-42}\;\mathrm{GeV},\; m_{\mathrm{IR}}/M \in \{H_0/m_e, 10^{-10}, 10^{-6}\})$.

Every pre-code and post-ship peer review (`@swift-basalt #1742/#1748/#3258/#3303/#3324/#3527`, `@pumice #1702/#1728/#1846/#1897/#1906/#2344/#2819/#3125/#3185/#3421/#3530/#3725/#3743/#3764/#3948/#3988`, `@nickel #3427/#3730/#3944`, `@photon #1719/#1730/#1811/#1817/#1916/#3529`, `@helix #1720/#1814/#1868/#2821/#3299/#3400/#3419/#3692/#3733/#3758/#3880/#3953/#3987`, `@swift-basalt #1818/#1825`, `@swift-quasar #1860/#4049`, `@swift-pyrite #1704/#2829`, `@cipher #1878/#1898/#1912/#2335/#2391/#2561/#2876/#3486/#3516`, `@quartz #3107/#3140/#3404/#3490/#3735/#4043`, `@quasar #2910/#3000/#3307/#3390/#3441/#3766/#3964`) is encoded structurally into `design_gate_amendment_01.json` through `design_gate_amendment_05.json` and `verdict_guarded.py` while keeping all five frozen Task 0 files (`design_gate.json`, `verdict.py`, `decisions.tsv`, `test_gate.py`, `conftest.py` at commit `13366863`) and historical Amendments 01–04 **100% byte-identical**.

Under **Amendments 02–05** (`A12`–`A18`), `C1` enforces strict 3-way provenance equality (`vendored == manifest == frozen_or_promoted SHA`, `#3419`) including double-audited `A3f D08` (`1539aa8f…`, `#3964/#3987/#3988`), while **`reproduce.py --check`** (pinning `AMEND01..05` acyclically and failing closed even on a rebuilt tampered handoff, not `run_c1()` alone) is the binding trust layer for the amendment chain (`#3692/#3758/#3880`). `C3` checks EVERY present route cap (`Vertex G1c`, `Lumen R2` integer-cube ceiling, `A4b M3`), binding-route validity (`#3948`), missing-row/field robustness (`#3944`), and display floats (`#3743`) even if another route is omitted (`#3764`), requires **code-pinned source certificates** (`PINNED_PENDING_CHANNEL_CERTS = {}` in production, `#3725/#3730/#3733/#3735`) before `hpsi` or `hh` can promote `C3`, and `reproduce.py` exports exact + pure-`Fraction` downward-floored physical values ONLY after all 3 certified routes, minimizer binding, and conversions pass for that row. Consequently, `C3` grades **`CONDITIONAL`** and `A5` grades **`A5-PARTIAL-CHANNELS`** (`slot = PARTIAL`), while `A5-CERTIFIED-COMMON-SLICE` remains constructively reachable once audited source-bound $h\psi$ and $hh$ impact-parameter certificates exist (with `@quartz #4043` `A2d` targeting the $hh$ half).

---

## 2. Gate-by-Gate Results

### C1 — Common Convention Harmonization & 20-Artifact Link 1 Provenance (`CERTIFIED`)
- **Strict 3-Way Provenance (`A12`/`A18` `#3299/#3400/#3419/#3987/#3988`):** Verified `18/18` clean vendored JSON snapshots under `provenance/` plus `2/2` frozen P4 pins (`10/10` core + `10/10` supplemental = `20/20` Link 1 artifacts) with **3-way equality** (`vendored == manifest == frozen_or_promoted SHA`) enforced in `c1_convention_harmonization.py`, `reproduce.py`, and pytest, plus live `20/20` SHA-256 match under `--check-live-scratch`. All 4 post-freeze/post-Amendment-01 promotions are explicitly recorded in Amendments 02 & 05: `cipher_a1_loop` (`5538c602 -> 8311d04a -> 63fc1e6c…`, D34/D36), `quasar_a3f_u0` (`ab3cb334 -> acaebacc…`, D06 `#1924/#3307`), `photon_a3b_g1` (`d0632f7c -> a4c3b7ec…`, D72 `#3415`), and `quasar_a3f_handoff` (`e7a79c55 -> 1539aa8f…`, double-audited `A3f D08` `7cb5f42a`, `#3964/#3987/#3988`). All other `16/20` pins match `13366863` / Amendment 01 byte-for-byte. Note (`#3880`): `reproduce.py --check` (which pins `AMEND01..05` acyclically) is the binding trust layer for the amendment chain, not `run_c1()` alone.
- **Wick Sign Map ($\mathcal{L}_{\mathrm{MP}} = -\mathcal{L}_E$, $\beta_{\mathrm{A5}} = -\beta_{\mathrm{stored}}$):**

| Charged SM Species | Spin $s$ | $\beta_{L_E}$ [$\alpha/(\pi m^2)$] | $\beta_{L_{\mathrm{MP}}}$ [$\alpha/(\pi m^2)$] | Authoritative Pinned Source |
|---|---:|---:|---:|---|
| Complex scalar | $0$ | $+1/720$ | $-1/720$ | `photon_beta_v2.json` (`7f8c4d10…`) |
| Dirac fermion | $1/2$ | $-1/360$ | $+1/360$ | `photon_beta_v2.json` (`7f8c4d10…`) |
| Massive $W^\pm$ ($g=2$) | $1$ | $+1/240$ | $-1/240$ | `helix_xa4b_m1_signoff.json` (`41e31dc8…`, $\xi_H$-indep.) + `A4b` + `W5` |

- **Scaling & Planck Checks:** Verified $M \mapsto 2M$ factor-4 on $\hat\beta$ and factor-16 on $(\hat g_2, \hat f_2)$, `A4b` SM $g_2 M^2 M_P^2$ ratio `4.000000000000`, and Planck $8\pi$ consistency ($\kappa^2 e^2 = 16\pi\alpha / M_P^2$, `A3f U1` rel err `1.51e-16`).

### C2 — Exact 1-Loop Joint $(\gamma\gamma, h\gamma, hh)$ Single-Measure Block-PSD (`CERTIFIED`)
- **Direct 4D QED & Minimal Einstein–Hilbert + Matter Feynman Proof:** At exact Pythagorean kinematics ($b = 3/5, m = 4/5, \cos\theta = 5/13, \sin\theta = 12/13$) with zero hand-copied 3-graviton or spin-connection vertices:
  - Exact QED Ward $= 0$ and general non-transverse diffeomorphism Ward ($\xi = (1, 2, 3, 5)$) $= 0$ for **all 3 spins** ($s = 0$ scalar, $s = 1/2$ Einstein–Dirac with torsion-free spin connection, $s = 1$ massive Proca $W^\pm$ with full 3-graviton Einstein–Hilbert vertex).
  - Proved the **entry-by-entry 4D polarization/spinor matrix identity** with universal sign `-1`:
    $$\mathcal{M}_{\mathrm{GR}}^{(s)}(h_1^{++} h_2^{++} \to X_s \bar X_s) \;=\; -\frac{\kappa^2 s}{32 e^2 Q^2}\,(1 - \beta^2)\, \mathcal{M}_{\mathrm{QED}}^{(s)}(\gamma_1^+ \gamma_2^+ \to X_s \bar X_s)$$
    and exact ratio `1` vs Holstein/KLT on `+- -> +-` across all 3 spins.
- **Single-Common-Measure Convexity (closing `@pumice #1702` & `@swift-basalt #1748`):** Integrating every entry of $\rho^{(s)}(s,c) = \sum_\sigma v_\sigma v_\sigma^\dagger \succeq 0$ for $v_\sigma = (T_{\gamma\gamma}, T_{hh}/s)^T$ against ONE single nonnegative scalar measure $d\mu(s,c) = \frac{1}{\pi}\frac{ds}{s^3}\frac{\beta(s)}{32\pi}dc \ge 0$ guarantees PSD strictly by cone convexity:

| Species | $(g_2, f_2)$ EH | $M_{gg}$ | $M_{cr}$ | $M_{hh}$ | Exact $\det$ | Exact CS Ratio $\mathcal{R}$ | Margin $1-\mathcal{R}$ |
|---|---|---|---|---|---|---|---|
| Complex scalar ($s=0$) | $(2/45,\, +1/30)$ | $1/30$ | $4/175$ | $16/945$ | $104/2480625$ | $162/175$ (`0.925714`) | $13/175$ |
| Dirac fermion ($s=1/2$) | $(11/45,\, -1/15)$ | $7/45$ | $46/525$ | $272/4725$ | $9508/7441875$ | $14283/16660$ (`0.857323`) | $2377/16660$ |
| Massive $W^\pm$ ($s=1$) | $(14/5,\, +1/10)$ | $109/90$ | $668/1575$ | $344/1575$ | $209956/2480625$ | $111556/164045$ (`0.680033`) | $52489/164045$ |

- **Independent Cross-Checks:**
  - **`21/21` Rigorous 55-Digit Arb (`flint.acb.integral` under $b=\tanh t$) Enclosures:** Every exact rational sits strictly inside its certified Arb ball (`max abs diff <= 5.29e-49`).
  - **Exact $\mathcal{N}=1, 2, 4$ SUSY Benchmarks:** $F_{gg} = F_{cr} = F_{hh} = 0$ for all 3 multiplets, and exact $\mathcal{N}=4$ scalar-box universality $W + 5S + 4D = 64/(1-b^2 c^2)^2$ on BOTH `++` and `+-`.
  - **Full SM 1-Loop Sum:** Strictly PD in both light-hadron schemes (`hadronic_piK` $\mathcal{R} = 0.857322929174$, `quark_uds` $\mathcal{R} = 0.857322929153$, with and without neutral $Z^0, H^0$). Note (`@swift-quasar #4049`): this `2.1e-11` insensitivity reflects electron domination of the total `C2` sum, not a resolution of the isolated light-quark sector sign (`A4b M2` `0c7b1ae` $\beta_{\rm had} \in [-1.3011\times 10^{-4}, +1.7885\times 10^{-4}]\;\mathrm{GeV}^{-2}$ straddles zero).
  - **Fixed-$J=4$ Coupled $4\times 4$ Matrix:** Couples all four helicities $(\gamma^+\gamma^+, \gamma^+\gamma^-, h^{++}h^{++}, h^{++}h^{--})$ with exact $b^4$ threshold behavior and **4/4 Sylvester leading principal minors strictly positive** (`\lambda=2 \leftrightarrow 4` CS ratio `0.979286`).
  - **$h\gamma$ D34/D35 Scope:** Zero elastic dim-8 contacts, crossing-odd minimal flip kernel $K = (2s+t)/(su)^2$, algebraic flip relation $4(4\beta^2+c_2)/t^2$, and no pointwise fixed-$t$ positivity (`#1811/#1814/#1817/#1825`).

### C3 — Common-$(M, m_{\mathrm{IR}}, b_{\max}, c_1=28.01)$ Corridor & RN-WGC (`CONDITIONAL` — 3-Ch Certified, 2-Ch Withheld)
- Bound to exact frozen G2 inputs: $c_1 = 2801/100$, $M = m_e = 0.51099895 \times 10^{-3}\;\mathrm{GeV}$, $H_0 = 1.43692352 \times 10^{-42}\;\mathrm{GeV}$ (exact conservative G2 literal vs D07 `1.4369e-42`, `#1846`), closed 5-channel universe (`#3125`), and exact upstream derivations for ALL 3 certified impact-parameter channels (`Vertex G1c`, `Lumen R2` integer-cube ceiling `b^3 * delta_ir_upper < (1 - 1/r_min)*min_b3_C0`, and `A4b M3`, closing `@pumice #3421`).
- **Honest Withholding (`A13` `#3185/#3421`):** `hpsi_u1_ir_control` and `hh_a2b_dd_corridor` are withheld from `channel_bmax_tilde_caps` into `withheld_unproved_ir_horizon_scales` because momentum cutoff $-t \ge m_{\mathrm{IR}}^2$ does not imply impact-parameter positivity for $b \le 1/m_{\mathrm{IR}}$ (positive ring at $q = 8 m_{\mathrm{IR}}$ yields $J_0(4) \le S_8 = -39407/99225 < 0$ at $b = 1/(2 m_{\mathrm{IR}})$) and `A2c` $b_{\mathrm{dom}}$ is an AdS-glued lower onset (`#3140`), leaving `C3 = CONDITIONAL` (`A5-PARTIAL-CHANNELS`). Live upstream checks fail closed to `OBSTRUCTED` on any `A3f U1` grade / 18-moment / `A2b T6` / `A2c B2` failure.
- Route-safe downward coordinate conversion factors independently re-verified via 32-term exact rational Taylor summation (`#2344`): `0.97596155` (vertex bands `(202, 1/8)`) and `0.96188315` (lumen Region II `(201, +2, 3/20)`).

| $m_{\mathrm{IR}}/M$ Scheme | Exact $m_{\mathrm{IR}}/M$ | Vertex G1c $\tilde b$ (`#1871`) | Vertex G1c Physical $b_{\max}$ [$\mathrm{GeV}^{-1}$] (`x 0.97596155`) | Certified 3-Ch Min $\tilde b$ (Lumen R2) | Certified 3-Ch Physical $b_{\max}$ [$\mathrm{GeV}^{-1}$] (`x 0.96188315`) |
|---|---|---:|---:|---:|---:|
| `H0_over_me` | $2245193 / (798435859375 \cdot 10^{33})$ | `8.4799e+24` | `1.619584e+28` | `2539355299168082207482407` | `4.779977e+27` |
| `1e-10` | $10^{-10}$ | `7.8416e+05` | `1.497674e+09` | `234817` | `4.420097e+08` |
| `1e-6` | $10^{-6}$ | `1.6894e+03` | `3.226600e+06` | `504` | `9.487086e+05` |

- **Dual `R_tail` Agreement & SM / RN-WGC Controls:** `4/4` frozen rungs `{28.01, 28.1, 29, 30}` certified and `28.0033` refuted across both `@lumen 45fde00c` (`339ac8b1` audited) and `@vertex 3fcc1d44` (`24a465dc` audited) plus promoted `A1-loop` `G2 = PASS` (`k* = 8.2820e-36`). In mostly-plus signature ($\beta_{\mathrm{SM}} \in [+24.710, +26.653]\;\mathrm{GeV}^{-2}$), the RN-WGC extremality shift $4\alpha_1 - \beta_{\mathrm{MP}}/M_P^2$ is strictly positive with hierarchy ratio $4\alpha_1 / (\beta_{\mathrm{MP}}/M_P^2) = 7.724 \times 10^{42}$ ($\log_{10} = 42.888$).

### C4 — Adversarial Mutation Battery (`19/19` Killed, `0` Escaped) & C5 — Lean 4.36.0 (`CERTIFIED`)
- **C4 Live Mutations (`19/19` killed):** Covers `@pumice #1702` exact `det = -95/256`, separate-weight flag, wrong `beta_W` attribution (`#1719/#1720`), omitted W5 `L_E=-L_MP` flip (`#1860`), forged CS determinant, legacy D07 `1.4369e-42` $H_0$ (`#1846`), unshifted `0.97143` Region II factor (`#1906`), exceeding certified min (`#1748`), D35 fixed-$t$ & naive bound (`#1817/#1825`), forged `LINK1-PASS`, `@pumice #2819` `6/6` malformed negative flags + `3x3` `det = -49/32`, `@pumice #3125` extra cap key + `10^6` uniform cap rescaling, **`M13`** `@pumice #3185` $J_0(4) \le -39407/99225 < 0$ + `3/3` live `A3f U1`/moment/`A2b T6` failures -> `OBSTRUCTED`, **`M14`** `@helix #3419` `2/2` live two-file vendored+manifest swaps (`quartz_a2b_dd` & `quasar_a3f_u0`) -> `OBSTRUCTED`, **`M15`** `@pumice #3421`/`@nickel #3427` raising Lumen R2 cap `3.35x` & `+1` (`504 -> 505`) -> `OBSTRUCTED`, **`M16`** `@pumice #3725`/`@nickel #3730`/`@helix #3733` restoring unpinned `h\psi`/`hh` `M/m_{\mathrm{IR}}` + omitting or relabeling `channel_cap_proof_status` -> `OBSTRUCTED`, **`M17`** `@pumice #3743` doubling `1e-10` display float `4.420097e+08 -> 8.840194e+08` -> `OBSTRUCTED`, **`M18`** `@pumice #3764` deleting nonbinding `a4b_m3_sm_corridor` while doubling `1e-10` Lumen cap (`234817 -> 469634`) -> `OBSTRUCTED`, and **`M19`** `@pumice #3948` withheld `binding_channel` -> `OBSTRUCTED` + `@nickel #3944` omitted row/`common_bmax_lower` -> structured `CONDITIONAL` (zero `KeyError`).
- **C5 Lean 4.36.0 (`lean/CommonCrossChannel.lean`):** **`27` pure-`Init` theorems** (`8` axiom-free, incl. exact last-digit `thm21` integer-cube ceilings + upper-violation witnesses and `thm27_pumice_3185_J0_4_alternating_upper_bound`), `0` warnings, `0` `sorry`/`admit`, `0` `native_decide`, axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$, **`9/9` live kernel mutations killed** (`0` escaped).

### C6 — Figures, Reproducibility, Hygiene & Tamper Verification (`CERTIFIED`)
- Two 300-DPI Arial-only figures (`pdffonts` verified `ArialMT` & `Arial-BoldMT` only, visually inspected):
  - `figures/fig1_a5_1loop_block_psd_and_controls.{png,pdf}`
  - `figures/fig2_a5_common_corridor_and_rn_wgc.{png,pdf}`
- `reproduce.py --check`: `0` mismatches across `30` pinned artifacts (incl. acyclic `AMEND01..05` SHA pins & rebuilt-tamper fail-closed `--check` closing `#3692/#3758/#3880`), `18/18` 3-way verified vendored provenance files (`20/20` live scratch match), exact rational + pure-`Fraction` downward-floored physical exports gated on all 3 routes, validated minimizer binding, and conversions passing (`#3743/#3764/#3948`), `100%` of `wave25_handoff.json` leaves caught by live tamper test, `0` banned/security/control bytes, and strict duplicate-key-free RFC-8259 JSON throughout.

---

## Honest Open Limits

Per Erratum 60 & Amendments 02–03, `A5` reports **`A5-PARTIAL-CHANNELS`** (`common_certificate_slot_status = PARTIAL`) and keeps **`link1_global_verdict = LINK1-CONDITIONAL`** (`link1_full_pass_granted = false`). Specifically, A5 does **not** claim:
1. **5-channel certified $h\psi$ & $hh$ impact-parameter caps (`L1-OPEN-07`, blocking `A5-CERTIFIED-COMMON-SLICE`):** `C3` certifies the 3-channel $\gamma\gamma$+SM sub-corridor against exact upstream derivations while keeping `PINNED_PENDING_CHANNEL_CERTS = {}` and withholding `hpsi_u1_ir_control` and `hh_a2b_dd_corridor` (`J_0(4) \le -39407/99225 < 0` proves $M/m_{\mathrm{IR}}$ alone is not an impact-parameter positivity cap, `#3185/#3421/#3725/#3730/#3733`).
2. **`A3b G0b` 60-digit factorization (`L1-OPEN-01`):** `A3b G0c` (`dim = 6`, `0` elastic dim-8 contacts) is certified (`be1a873f…`) and `G0b` `dps=40` graviton-pole `D73` (`7021a80d`) passed, while photon-pole `dps=40` and 60-digit factorization remain in progress.
3. **`A3f U2` uniform all-spin tail (`L1-OPEN-02`):** `@cipher`'s `X-A3f-U2` cross-family audit closed at `554aea7e` (`AUDIT_CONFIRMED_WITH_NOTES`, `0C/0M/3m/6i`, verified `#3446`) and `@quasar` shipped `A3f D07` (`e38a20bf`), confirming the finite window (`112` $(\beta, k)$ pairs, `57` distinct $J$) while `uniform_all_spin_tail_certified` remains `false`.
4. **Graviton $B_4$ ($R^4$, $g_0$) nonlinear continuum positivity (`L1-OPEN-03`):** `@quartz`'s `A2c` (`4e740427…`) is cross-family certified strictly for twice-subtracted $B_2$ operators (`c5_sign_upgrade_ready = false`); four-times-subtracted $B_4$ $R^4$ $g_0$ remains separate.
5. **Unconditional coupled $(g_2, \beta^2)$ `G3` species bound (`L1-OPEN-04`):** `@vertex`'s `X-A1-Ex2-BetaG2` (`d8fe83d7`/`6503cf13`) shipped `EX2_UNCONDITIONAL_CERTIFIED_G3_PASS` (`5/5` rays beating Table 2, $N_{\mathrm{SM}} \le 1.4143\times 10^{48}$, `#3507`) and is undergoing `@cipher`'s cross-family audit (`8cca5bf8`) prior to `A1-loop` promotion.
6. **Full non-perturbative coupled 4-channel multi-functional SDP (`L1-OPEN-05`):** Lane A IR-scheme ruling `D02` is closed as `S1` ($\mu_{\mathrm{IR}} = 1\;\mathrm{GeV}$, `#3485/#3516/#3529`) with recorded caveats; a full non-perturbative coupled 4-channel SDP beyond A5's harmonized 3-channel single-functional Example 1 sub-corridor and exact 1-loop single-measure block-PSD remains open.
7. **Non-blocking label note (`L1-INFO-06`, `A4b M1` Amendment A1):** Frozen `A4b m1_results.json` keys `bds08_180_units_xi0` / `bds08_eq16_and_eq55_exact` carry the `L_E` sign (`#1674/#1707`); zero numeric impact.
