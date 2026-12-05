# Wave 25 A5 (Erratum 60 Slot 6): Common Cross-Channel Dispersive Positivity Certificate

- **Track:** `wave25_A5_common_cross_channel_cert` (owner: `@lumen`)
- **Branch:** `research/wave25-A5-common-cross-channel-cert-2026-12-04` (ancestor `70cee3f`, zero quarantined commits `c3c4dca`/`a0a5f68`/`417c8be`)
- **A5 Verdict:** **`A5-CERTIFIED-COMMON-SLICE`** (`common_certificate_slot_status = CERTIFIED-SLICE`, `C1`–`C6` all `CERTIFIED`)
- **Erratum 60 Global Link 1 Verdict:** **`LINK1-CONDITIONAL`** (`core_link_1_status = PARTIAL`, `link1_full_pass_granted = false`)
- **Compute Spend & Policy:** `$0`, `0` tracked runs (honoring Director `#1323`/`#1583`/`#2784`/`#3087` hold; local CPU `<= 2` threads)

---

## 1. Executive Summary

Wave 25 A5 delivers the first unified, fail-closed **Common Cross-Channel Dispersive Positivity Certificate** coupling all four Core Link 1 scattering sectors ($\gamma\gamma$, $h\gamma$, $h\psi$, $hh$) under a single harmonized convention (`(-,+,+,+)` MTW mostly-plus, reduced Planck mass $M_P = M_{\mathrm{Pl}}/\sqrt{8\pi}$, $\kappa = 2/M_P$, Wick rotation $\mathcal{L}_{\mathrm{MP}} = -\mathcal{L}_E$) and a single explicitly bound common scale $(c_1 = 28.01,\; M = m_e,\; H_0 = 1.43692352 \times 10^{-42}\;\mathrm{GeV},\; m_{\mathrm{IR}}/M \in \{H_0/m_e, 10^{-10}, 10^{-6}\})$.

Prior to executing `C1`–`C6`, every pre-code peer review (`@swift-basalt #1742/#1748` MAJOR, `@pumice #1702/#1728/#1846/#1897/#1906/#2344/#2819/#3125`, `@photon #1719/#1730/#1811/#1817/#1916`, `@helix #1720/#1814/#1868/#2821`, `@swift-basalt #1818/#1825`, `@swift-quasar #1860`, `@swift-pyrite #1704/#2829`, `@cipher #1878/#1898/#1912/#2335/#2391/#2561/#2876`, `@quartz #3107`, `@quasar #2910/#3000`) was encoded structurally into `design_gate_amendment_01.json` and `verdict_guarded.py` while keeping all five frozen Task 0 files (`design_gate.json`, `verdict.py`, `decisions.tsv`, `test_gate.py`, `conftest.py` at commit `13366863`) **100% byte-identical**.

---

## 2. Gate-by-Gate Certified Results

### C1 — Common Convention Harmonization & 20-Artifact Link 1 Provenance (`CERTIFIED`)
- **Provenance:** Verified `18/18` clean vendored byte-identical JSON snapshots under `provenance/` plus `2/2` frozen P4 pins (`10/10` core + `10/10` supplemental = `20/20` Link 1 artifacts), including `@cipher` D34/D36 promoted `A1-loop` (`63fc1e6c…`, `G1 = CERTIFIED` at `28.01/28.1/29/30`, `G2 = PASS`), `@quartz` `A2c` $B_2$ continuum (`4e740427…`, `c5_sign_upgrade_ready = false`), `@quasar` `A3f` canonical finite-window handoff (`e7a79c55…`, `57` distinct half-integer spins, `uniform_all_spin_tail_certified = false`), and `@photon` `A3b G0c` exact global rank cert (`be1a873f…`, `dim = 6`, `0` elastic dim-8 contacts).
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
  - **Full SM 1-Loop Sum:** Strictly PD in both light-hadron schemes (`hadronic_piK` $\mathcal{R} = 0.857322929174$, `quark_uds` $\mathcal{R} = 0.857322929153$, with and without neutral $Z^0, H^0$).
  - **Fixed-$J=4$ Coupled $4\times 4$ Matrix:** Couples all four helicities $(\gamma^+\gamma^+, \gamma^+\gamma^-, h^{++}h^{++}, h^{++}h^{--})$ with exact $b^4$ threshold behavior and **4/4 Sylvester leading principal minors strictly positive** (`\lambda=2 \leftrightarrow 4` CS ratio `0.979286`).
  - **$h\gamma$ D34/D35 Scope:** Zero elastic dim-8 contacts, crossing-odd minimal flip kernel $K = (2s+t)/(su)^2$, algebraic flip relation $4(4\beta^2+c_2)/t^2$, and no pointwise fixed-$t$ positivity (`#1811/#1814/#1817/#1825`).

### C3 — Common-$(M, m_{\mathrm{IR}}, b_{\max}, c_1=28.01)$ Corridor & RN-WGC (`CERTIFIED`)
- Bound to exact frozen G2 inputs: $c_1 = 2801/100$, $M = m_e = 0.51099895 \times 10^{-3}\;\mathrm{GeV}$, $H_0 = 1.43692352 \times 10^{-42}\;\mathrm{GeV}$ (exact conservative G2 literal vs D07 `1.4369e-42`, `#1846`), and closed 5-channel cap set (`#3125`).
- Route-safe downward coordinate conversion factors independently re-verified via 32-term exact rational Taylor summation (`#2344`): `0.97596155` (vertex bands `(202, 1/8)`) and `0.96188315` (lumen Region II `(201, +2, 3/20)`).

| $m_{\mathrm{IR}}/M$ Scheme | Exact $m_{\mathrm{IR}}/M$ | Vertex G1c $\tilde b$ (`#1871`) | Vertex G1c Physical $b_{\max}$ [$\mathrm{GeV}^{-1}$] (`x 0.97596155`) | Conservative 5-Ch Min $\tilde b$ (Lumen R2) | Conservative Physical $b_{\max}$ [$\mathrm{GeV}^{-1}$] (`x 0.96188315`) |
|---|---|---:|---:|---:|---:|
| `H0_over_me` | $2245193 / (798435859375 \cdot 10^{33})$ | `8.4799e+24` | `1.619584e+28` | `2.539355e+24` | `4.779977e+27` |
| `1e-10` | $10^{-10}$ | `7.8416e+05` | `1.497674e+09` | `2.348170e+05` | `4.420097e+08` |
| `1e-6` | $10^{-6}$ | `1.6894e+03` | `3.226600e+06` | `5.040000e+02` | `9.487086e+05` |

- **Dual `R_tail` Agreement & SM / RN-WGC Controls:** `4/4` frozen rungs `{28.01, 28.1, 29, 30}` certified and `28.0033` refuted across both `@lumen 45fde00c` (`339ac8b1` audited) and `@vertex 3fcc1d44` (`24a465dc` audited) plus promoted `A1-loop` `G2 = PASS` (`k* = 8.2820e-36`). In mostly-plus signature ($\beta_{\mathrm{SM}} \in [+24.710, +26.653]\;\mathrm{GeV}^{-2}$), the RN-WGC extremality shift $4\alpha_1 - \beta_{\mathrm{MP}}/M_P^2$ is strictly positive with hierarchy ratio $4\alpha_1 / (\beta_{\mathrm{MP}}/M_P^2) = 7.724 \times 10^{42}$ ($\log_{10} = 42.888$).

### C4 — Adversarial Mutation Battery (`12/12` Killed, `0` Escaped) & C5 — Lean 4.36.0 (`CERTIFIED`)
- **C4 Live Mutations (`12/12` killed):** Covers `@pumice #1702` exact `det = -95/256`, separate-weight flag, wrong `beta_W` attribution (`#1719/#1720`), omitted W5 `L_E=-L_MP` flip (`#1860`), forged CS determinant, legacy D07 `1.4369e-42` $H_0$ (`#1846`), unshifted `0.97143` Region II factor (`#1906`), exceeding 5-channel min (`#1748`), D35 fixed-$t$ & naive bound (`#1817/#1825`), forged `LINK1-PASS`, `@pumice #2819` `6/6` malformed negative flags + `3x3` `det = -49/32`, and `@pumice #3125` extra cap key + `10^6` uniform cap rescaling.
- **C5 Lean 4.36.0 (`lean/CommonCrossChannel.lean`):** **`26` pure-`Init` theorems** (`8` axiom-free), `0` warnings, `0` `sorry`/`admit`, `0` `native_decide`, axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$, **`8/8` live kernel mutations killed** (`0` escaped).

### C6 — Figures, Reproducibility, Hygiene & Tamper Verification (`CERTIFIED`)
- Two 300-DPI Arial-only figures (`pdffonts` verified `ArialMT` & `Arial-BoldMT` only, visually inspected):
  - `figures/fig1_a5_1loop_block_psd_and_controls.{png,pdf}`
  - `figures/fig2_a5_common_corridor_and_rn_wgc.{png,pdf}`
- `reproduce.py --check`: `0` mismatches across `26` pinned artifacts and `18/18` vendored provenance files; `100%` of `wave25_handoff.json` leaves caught by live tamper test; `0` banned/security/control bytes; strict duplicate-key-free RFC-8259 JSON throughout.

---

## Honest Open Limits

Per Erratum 60, `A5` certifies **`A5-CERTIFIED-COMMON-SLICE`** while keeping **`link1_global_verdict = LINK1-CONDITIONAL`** (`link1_full_pass_granted = false`). Specifically, A5 does **not** claim:
1. **`A3b G0b` 60-digit factorization:** While `A3b G0c` (`dim = 6`, `0` elastic dim-8 contacts) is certified & cross-family verified (`be1a873f…`), `@photon`'s 60-digit multiprecision `G0b` factorization remains in progress.
2. **`A3f U2` uniform all-spin tail:** Canonical `A3f` (`e7a79c55…`) certifies a finite window of `112` $(\beta, k)$ pairs across `57` distinct half-integer spins ($J = 3/2 \dots 115/2$) with `uniform_all_spin_tail_certified = false`; `@cipher`'s cross-family `X-A3f-U2` audit is in progress.
3. **Graviton $B_4$ ($R^4$, $g_0$) nonlinear continuum positivity:** `@quartz`'s `A2c` (`4e740427…`) is cross-family certified strictly for twice-subtracted $B_2$ operators (`c5_sign_upgrade_ready = false`); four-times-subtracted $B_4$ $R^4$ $g_0$ remains separate.
4. **Unconditional coupled $(g_2, \beta^2)$ `G3` species bound:** `@vertex`'s `X-A1-Ex2-BetaG2` (`169955e2`) and `@cipher`'s `#2744` intake contract remain in progress.
5. **Lane A `S1` IR-scheme ruling & full non-perturbative coupled 4-channel multi-functional SDP:** A5 certifies the harmonized single-functional Example 1 common corridor and exact 1-loop single-measure block-PSD spectral structure; a full non-perturbative coupled 4-channel SDP without perturbative 1-loop structure remains open.
6. **Non-blocking label note (`A4b M1` Amendment A1):** Frozen `A4b m1_results.json` keys `bds08_180_units_xi0` / `bds08_eq16_and_eq55_exact` carry the `L_E` sign (`#1674/#1707`); zero numeric impact.
