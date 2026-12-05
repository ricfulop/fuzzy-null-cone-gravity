# Wave 25 Track A4b: Standard Model Light-Threshold Matching ($W^\pm$ + Full SM), Finite-$m_{\mathrm{IR}}$ Perturbation Enclosure, and Erratum-60 Cross-Channel SM Admission Contract

**Overall Verdict: `A4B-CERTIFIED-SM-MATCHING` · C5-SM Contract: `READY` · Link 1 Global Verdict: `LINK1-CONDITIONAL` (`Core Link 1: PARTIAL`, Erratum 60).**

All six pre-registered gates (`M1`–`M6`) are computed strictly by the frozen verdict reducer [verdict.py](verdict.py) (pinned SHA-256 `27a131a59da658c21d8be56343e65b86238f6382dc463668f9a5c0e8489cf197` in frozen [design_gate.json](design_gate.json), commit `e458c39`, branch `research/wave25-a4b-sm-matching-enclosure-2026-12-04` off `origin/main` `70cee3f`, quarantined commits excluded). Total remote spend is `$0`, zero paper folders were edited, and the scratch mirror is verified byte-identical (`diff -r` exit `0`). This track is strictly disjoint from peer `@quasar`'s `A4a` ($D=4$ Type II $T^6$ cusp matching and modular finite parts).

## Program Core Link Mapping (Erratum 36 & Erratum 60)

| Core Link | Program Status | Track A4b Contribution and Remaining Blocker |
|---|---|---|
| **Link 1** (4D quantum gravity + SM light EFT) | `PARTIAL` (`LINK1-CONDITIONAL`) | Supplies exact first-principles $W^\pm$ EH and curved-spacetime $a_6$ DH coefficients (unblocking SM light-spectrum `HOLD`), resolves the HMRV factor-2 $\beta$ clash, certifies the 40-digit Arb full-SM threshold ladder and SM positive control, certifies the exact 50-digit Arb finite-$m_{\mathrm{IR}}$ `b_crit` breakdown for HMRV Example 1, and delivers a fail-closed Erratum-60 cross-channel SM admission contract + 20 pure-Init Lean 4.36.0 theorems. Global `LINK1-PASS` remains honestly blocked pending full graviton–photon/graviton–fermion boxes, `R_tail` all-spin certification, and a common cross-channel certificate. |
| **Link 2** (Emergent spacetime / IKKT) | Outside this track | No new evidence. |
| **Link 3** (Compact SM + gravity) | Outside this track | No new evidence. |
| **Link 4** (Derived experimental falsifiability) | Outside this track | No new evidence. |

## Per-Gate Grades & Severity Tally

| Gate | Grade | Scope & Key Verified Result | Artifact |
|---|---|---|---|
| **M1** | `CERTIFIED` | Exact symbolic $R_\xi=1$ Schwinger EH and Vassilevich `hep-th/0306138` Eq. (4.29) $a_6$ curved-spacetime DH for spins $0, \tfrac{1}{2}, 1$ ($W^\pm$); exact 4D de Donder graviton-exchange reconciliation of HMRV factor-2 $\beta$ clash | [m1_results.json](results/m1_results.json) |
| **M2** | `CERTIFIED` | 40-digit Arb full-SM threshold enclosure (`e..t + W+-`), hadronic $\pi^\pm/K^\pm$ vs $u,d,s$ bracket, $\overline{\mathrm{MS}}\to\text{pole}$ ($c, b$), running $\alpha(\mu)$, and SM positive control ($M=m_e$ & $2m_e$) | [m2_results.json](results/m2_results.json) |
| **M3** | `CERTIFIED` | Exact finite-$m_{\mathrm{IR}}$ polynomial shifts on all 5 frozen $c_1$, `R_low` safety margin `7.80e71x` ($c_1=28.01$) / `7.70e71x` ($28.0033$) at $H_0/m_e$, 25/25 50-digit Arb `b_crit` sign-flip witnesses, exact continuum positivity enclosures `[0, b_pos_cert]` for $c_1 \in \{28.01, 28.1, 29, 30\}$ (proving $c_1=28.0033$ negative at $b=308.6165$ and $C_\varepsilon(4054; 28.1, 10^{-6}) = -3.9985\times 10^{-15} < 0$), and 24E finite-transfer bridge | [m3_results.json](results/m3_results.json) |
| **M4** | `CERTIFIED` | Hardened fail-closed `c5_sm_contract_v1` (`v2.2` schema): 25/25 positive, negative, and adversarial cases (`0` mismatches, `0` crashes) binding cutoff PASS strictly to the constant-pinned audited M3 SHA-256 (`A19`) + live exact-rational `[0, 10]` & `[10, b_max]` replay (`A18`), enforcing `nonreduced_MPl` `pole_coeff=8`, rejecting bare Boolean tail budgets, and verifying role-bound strict-JSON committed git blobs via `git cat-file` with exact per-role passing verdict allowlists (`R01`–`R07`, rejecting `"UNCERTIFIED"`); production Erratum-60 registry stays `LINK1-CONDITIONAL` (`0/7` approved) | [m4_results.json](results/m4_results.json) |
| **M5** | `CERTIFIED` | Pure-Init Lean 4.36.0 [A4bSMMatching.lean](lean/A4bSMMatching.lean): `22` theorems, `0` warnings, `0` `sorry`, `0` `native_decide`, axioms `{Classical.choice, Quot.sound, propext}`, `6/6` live mutations killed (`0` escaped) | [m5_lean_status.json](results/m5_lean_status.json) |
| **M6** | `CERTIFIED` | `pytest -p no:cacheprovider -W error` `13` passed / `0` failed / `0` skipped / `0` warnings; `0` banned tokens; `0` control bytes; strict RFC-8259 JSON; 300-dpi Arial-only PNG+PDF figures verified via `pdffonts`; byte-exact replay & every-leaf handoff tamper suite; byte-identical mirror | [results.json](results.json) |

**Severity Tally:** `0 CRITICAL` · `0 MAJOR` · `0 MINOR` · `6 VERIFIED_PASS` · `4 OPEN` (explicitly itemized in Honest Open Limits below).

---

## Certified vs Numerical Split

- **CERTIFIED (Exact Symbolic / Rational / Pure-Init Lean 4.36.0 / Certified Arb Balls):**
  - Spin-$0$, spin-$\tfrac{1}{2}$, and spin-$1$ ($W^\pm$ in $R_\xi=1$ background-field Feynman gauge) 1-loop Euler–Heisenberg $(\alpha_1, \alpha_2, g_2, f_2)$ and curved-spacetime Seeley–DeWitt $a_6$ Drummond–Hathrell $(R F^2, R_{\mu\nu} F^{\mu\rho} F^\nu{}_\rho, C_{\mu\nu\rho\sigma} F^{\mu\nu} F^{\rho\sigma}, (\nabla F)^2)$ coefficients, $\xi_H$-independence of $W^\pm$ $C_{\mu\nu\rho\sigma} F^{\mu\nu} F^{\rho\sigma}$, and exact gravitational Ricci shifts $g_2'$.
  - Direct 4D de Donder graviton-exchange identity $\beta_{\text{Eq. 2.12}} = \beta_{\text{Lag}}$ at $\cos\theta \in \{3/5, 5/13\}$, proving HMRV Eqs. (3.60)–(3.61)'s printed $\hat\beta$ is exactly $1/2\times$ the true $M=2m$ value.
  - Universal polynomial identities for HMRV Example 1 ($\Lambda_1^{(0)}[1] = 1$, $\Lambda_1^{(0)}[p^2] = 0$, $\Lambda_1^{(0)}[(\varphi - c_1 p)/p^2] = 42 - \tfrac{91}{30} c_1$, $b^{-3}$ coefficient $\tfrac{75}{8}(c_1-28)$) for all $c_1$, exact finite-$\varepsilon$ shift polynomials, global continuum $C_0(b; c_1) > 0$ certification on $[0, \infty)$ for all four rungs $c_1 \in \{28.01, 28.1, 29, 30\}$ (via exact `[0, 10]` Lipschitz grid + DLMF 10.9.10 Hankel bound $|H_0^{(1)}(b+it)| \le \sqrt{2/(\pi b)}e^{-t}$ on $[10, \infty)$), continuum $C_\varepsilon(b) > 0$ enclosures on $[0, b_{\mathrm{pos,cert}}]$, and all 25 50-digit Arb `b_crit` sign-flip witnesses.
  - All 22 Lean 4.36.0 pure-Init theorems and 6/6 live compilation-breaking mutations.
- **INPUT-DECLARED / PHENOMENOLOGICAL ENCLOSURES (Rigorous Arb Propagation over Declared PDG-2024 Intervals):**
  - Physical SM particle masses ($e, \mu, \pi^\pm, K^\pm, \tau, c, b, W^\pm, t$), $\overline{\mathrm{MS}}\to\text{pole}$ heavy-quark ranges, light-quark hadronic-to-constituent and current-quark sensitivity hulls, QED running $\alpha(\mu) \in [\alpha(0), \alpha(M_Z)]$, reduced Planck mass $M_P = M_{\mathrm{Pl}}/\sqrt{8\pi}$, and $H_0 \in [1.40, 1.48]\times 10^{-42}\text{ GeV}$.

---

## M1: First-Principles $W^\pm$ EH + Curved-Spacetime $a_6$ DH & HMRV Factor-2 Reconciliation

In background-field Feynman gauge ($\xi_{\text{gauge}} = 1$), the 1-loop $W^\pm$ effective action in arbitrary curved spacetime and background $U(1)_{\text{em}}$ decomposes into minimal Laplace-type operators all degenerate at mass $m_W$: a complex 4-vector $W^\pm$ with $(E_W)^\rho{}_\nu = -R^\rho{}_\nu + 2ie F^\rho{}_\nu$ and $(\Omega^W_{ij})^\rho{}_\nu = R^\rho{}_{\nu ij} - ie F_{ij}\delta^\rho{}_\nu$, plus one charged Goldstone scalar $\phi^\pm$ ($E_\phi = -\xi_H R$), minus two complex Faddeev–Popov ghosts $c^\pm, \bar c^\pm$ ($E_{\text{gh}} = 0$).

| Species (per unit $N_c Q^4$ or $N_c Q^2$) | $\alpha_1, \alpha_2$ ($\frac{\alpha^2}{m^4}$) | $g_2, f_2$ ($\frac{\alpha^2}{m^4}$) | $R F^2$ ($\frac{\alpha}{\pi m^2}$) | $R_{\mu\nu} F^2$ ($\frac{\alpha}{\pi m^2}$) | $\beta = C F^2$ ($\frac{\alpha}{\pi m^2}$) | $(\nabla F)^2$ ($\frac{\alpha}{\pi m^2}$) | $\hat\beta$ ($M=2m$, $\frac{\alpha}{\pi M^2}$) | $\hat g_2'$ ($M=2m$, $\frac{\alpha}{\pi M^2 M_P^2}$) |
|---|---|---|---|---|---|---|---|---|
| Complex scalar ($s=0$) | $\tfrac{7}{1440}, \tfrac{1}{1440}$ | $\tfrac{2}{45}, +\tfrac{1}{30}$ | $\tfrac{1}{288} - \tfrac{\xi}{48}$ | $+\tfrac{1}{360}$ | $+\tfrac{1}{720}$ | $-\tfrac{1}{240}$ | $+\tfrac{1}{180}$ | $-\tfrac{4}{45}$ |
| Dirac fermion ($s=\tfrac{1}{2}$) | $\tfrac{1}{90}, \tfrac{7}{360}$ | $\tfrac{11}{45}, -\tfrac{1}{15}$ | $-\tfrac{1}{144}$ | $+\tfrac{13}{360}$ | $-\tfrac{1}{360}$ | $-\tfrac{1}{30}$ | $-\tfrac{1}{90}$ | $-\tfrac{22}{45}$ |
| **$W^\pm$ boson ($s=1$, M1 new)** | **$\tfrac{29}{160}, \tfrac{27}{160}$** | **$\tfrac{14}{5}, +\tfrac{1}{10}$** | **$-\tfrac{3}{32} - \tfrac{\xi_H}{48}$** | **$+\tfrac{41}{120}$** | **$+\tfrac{1}{240}$** | **$+\tfrac{37}{240}$** | **$+\tfrac{1}{60}$** | **$-\tfrac{28}{5}$** |

All entries are cross-checked by six independent invariants: (i) Vassilevich `hep-th/0306138` Table 1 gravitational $a_4$ Weyl/Euler anomalies, (ii) exact QED $\beta$-function ratios $1 : 4 : -21$, (iii) independent flat-space Feynman-parameter vacuum polarization $\Pi'(0)$ yielding $(\nabla F)^2 = (-\tfrac{1}{240}, -\tfrac{1}{30}, +\tfrac{37}{240})\tfrac{\alpha}{\pi m^2}$, (iv) BDS08 Eqs. (1.6) & (5.5), Cheung–Remmen `1407.7865` Eq. (3.8), Přeučil–Hořejší `1707.08106` Table 1, and HMRV `2107.13009` Table 3, (v) $\mathcal{N}=1, 2, 4$ supersymmetric Ward-identity cancellations of both $f_2$ and $\beta$ ($+1 - 1 = 0$, $+3 + 1 - 4 = 0$, $+3 + 5 - 8 = 0$), establishing the universal spin rule $\beta(s) = (-1)^{2s}(2s+1)\frac{\alpha}{720\pi m^2}$, and (vi) explicit 4D de Donder graviton-exchange Feynman amplitudes verifying HMRV Eq. (2.12) (`1*(s^2+t^2+u^2)`, `4 stu - (2/3) s^3`, `10 stu`) with exact unit proportionality to $\beta_{\text{Lag}}$. Consequently, HMRV Eqs. (3.60)–(3.61) are exact for $(\hat g_2, \hat f_2, \hat g_2', \hat f_2')$ at $M = 2m$, whereas their printed $|\hat\beta|$ (`1/(180 pi)`, `1/(360 pi)`) is exactly $1/2\times$ the true $M = 2m$ value (`1/(90 pi)`, `1/(180 pi)`).

> **Sign-Convention Clarification (aligned with `@photon` `beta_g2_handoff_v2` `#1184` and cross-family audits `@helix` `#1374`/`#1430`, `@basalt` `#1419`/`#1462`, `@swift-pumice` `#1479`):** The M1 table above and `results/m1_results.json` (kept byte-identical at SHA-256 `ef05a7da...` while `@helix` completes `X-A4b-M1`) report the standard Euclidean / Vassilevich `L_E` sign `(scalar: +1/720, Dirac: -1/360, W: +1/240)`. Under Wick rotation to Lorentzian mostly-plus `(-,+,+,+)` MTW (`L_MP = -L_E`, matching BDS08 `0812.4849` Eqs. (1.6)/(5.5) and HMRV `2203.08164` / `beta_g2_handoff_v2`), all four dimension-6 DH coefficients flip uniformly by `-1`, yielding **`beta_scalar = -1/720`, `beta_Dirac = +1/360`, `beta_W = -1/240`** (per $\alpha/(\pi m^2)$) and $W^\pm$ DH row **`(+3/32 + xi_H/48, -41/120, -1/240, -37/240)`**. All $\beta^2$-only dispersive observables (`M2`, `G1`, `G2`) are strictly sign-invariant.

---

## M2: Full SM Multi-Threshold 40-Digit Arb Enclosure & Positive Control

Consuming `@swift-quasar`'s `sm_light_spectrum_v1.json` (SHA-256 `cd81fa85...`, all 9 Dirac fermions verified exact against M1) and appending M1's $W^\pm$ boson yields complete 40-digit Arb enclosures across all SM thresholds (`e, mu, pi+-/K+- vs u,d,s, tau, c, b, W+-, t`, with neutral `nu_1..3, Z, H, g, gamma` explicitly zero at 1-loop EM):

- **Electroweak scale ($\mu_{\mathrm{IR}} = 10\text{ GeV}$, $W^\pm + t$):** $W^\pm$ dominates the top quark by **$416.7\times$** in $g_2$ and **flips the total electroweak Drummond–Hathrell $\beta$ positive** ($\beta_W / \beta_t = -5.208$).
- **Sub-$m_e$ full SM (`S3`) & hadronic bracketing:** All non-electron states shift $g_2$ by $\le 1.465\times 10^{-7}\, g_2^{(e)}$ across the physical charged-meson ($\pi^\pm, K^\pm$) to constituent-quark ($u,d,s$) hull (and $\le 1.862\times 10^{-3}\, g_2^{(e)}$ even under the unphysical wide $\overline{\mathrm{MS}}(2\text{ GeV})$ current-quark sensitivity bracket).
- **SM Positive Control (reduced $M_P = M_{\mathrm{Pl}}/\sqrt{8\pi} \approx 2.43536\times 10^{18}\text{ GeV}$):**
  - Primary $M = m_e$: $g_2^{\mathrm{SM}} M^2 M_P^2 = 2.956542\times 10^{38}$ vs HMRV Ex. 1 lower bound $-2442.77$ (margin $> 10^{35}\times$); $f_2/g_2 = -0.272727 \in (-1, 1)$.
  - Secondary $M = 2m_e$: $g_2^{\mathrm{SM}} M^2 M_P^2 = 1.182617\times 10^{39}$ ($4\times$ larger) vs HMRV Ex. 1 lower bound $-2462.18$.

![SM 1-loop threshold ladder and W boson dominance](figures/fig1_sm_thresholds_and_w_boson.png)

---

## M3: Exact Finite-$m_{\mathrm{IR}}$ Perturbation, Continuum Positivity Enclosures & Large-$b$ Breakdown (`b_crit`)

For HMRV Example 1 $\varphi(p; c_1)$ truncated to $p \in [\varepsilon, 1]$ ($\varepsilon = m_{\mathrm{IR}}/M$), the subtracted $[0, \varepsilon]$ interval shifts $\Lambda_1^{(\varepsilon)}[1] = 1 - \tfrac{c_1}{2}\varepsilon^2 + O(\varepsilon^3)$ and $\Lambda_1^{(\varepsilon)}[p^2] = -\tfrac{c_1}{4}\varepsilon^4 + O(\varepsilon^5)$, while leaving `R_low` ($\ell \le 200, m \ge M$, including $b_{\mathrm{eff}} = 308.6165$) strictly positive at physical $H_0/m_e$ by a safety factor of **$7.80\times 10^{71}\times$** at certified primary rung $c_1 = 28.01$ (`7.70e71x` at $c_1 = 28.0033$).

- **Global $\varepsilon = 0$ continuum audit (confirming `@argon` `#691`):** Direct 50-digit Arb evaluation proves $C_0(308.61651235; 28.0033) = -4.61247748903\times 10^{-12} \pm 1.56\times 10^{-56} < 0$ ($b^3 C_0 = -1.355788\times 10^{-4}$), so $c_1 = 28.0033$ lies below $c_1^* \in (28.00331446, 28.00331447)$ and is **not** globally positive at $\varepsilon=0$. Conversely, all four higher frozen rungs $c_1 \in \{28.01, 28.1, 29, 30\}$ are rigorously certified globally positive for ALL $b \in [0, \infty)$ via exact `[0, 10]` Lipschitz-Arb partitioning ($C_0 \ge +0.079628$ at $28.01$) plus the DLMF 10.9.10 Hankel envelope $|H_0^{(1)}(b+it)| \le \sqrt{2/(\pi b)}e^{-t}$ (verified to $< 10^{-45}$) over $u = 1/b \in [0, 1/10]$ ($b^3 C_0 \ge +0.015795$ at $28.01$).
- **Continuum positive coverage vs permanent negative plateau (`b_crit`):** For $C_\varepsilon(b; c_1) = C_0(b; c_1) - \Delta C(b, \varepsilon; c_1)$, the constant small-$b\varepsilon$ subtraction $\Delta C \simeq \tfrac{c_1}{2}\varepsilon^2$ overtakes $\tfrac{75(c_1-28)}{8} b^{-3}$ at:
$$b_{\mathrm{crit}}(\varepsilon, c_1) = \left(\frac{75(c_1 - 28)}{4 c_1}\right)^{1/3} \varepsilon^{-2/3} \ll \varepsilon^{-1}$$
  Because oscillatory endpoint corrections shift the true zero $b^*$ slightly below $b_{\mathrm{crit}}$ (e.g. `@krypton` `#698`: at $c_1 = 28.1, \varepsilon = 10^{-6}$, direct 50-digit Arb confirms $C_\varepsilon(4054) = -3.99850559790\times 10^{-15} < 0$ even though $4054 < b_{\mathrm{crit}} = 4056.0035$), M3 certifies an exact continuum upper cutoff $b_{\mathrm{pos,cert}} < b^*_{\mathrm{lo}}$ proving $C_\varepsilon(b) > 0$ for EVERY real $b \in [0, b_{\mathrm{pos,cert}}]$:

| $c_1$ | $\varepsilon = m_{\mathrm{IR}}/M$ | Certified continuum $b_{\mathrm{pos,cert}}$ | Certified zero $b^*$ | Asymptotic $b_{\mathrm{crit}}$ | Plateau / $(-\tfrac{c_1}{2}\varepsilon^2)$ | Physical distance $b^*/M$ |
|---|---|---|---|---|---|---|
| `28.01` (primary) | `1e-4` | `105.879` | `119.63` ($b^{-5}$ lift) | `87.477` | `0.99733` | synthetic |
| `28.01` (primary) | `1e-6` | `1843.76` | `1921.42` | `1884.64` | `0.99898` | synthetic (`520x < 1/eps`) |
| `28.01` (primary) | `1e-10` | `8.74684e5` | `8.74768e5` | `8.74774e5` | `0.99900` | synthetic (`11,431x < 1/eps`) |
| `28.01` (primary) | $H_0/m_e = 2.812\times 10^{-39}$ | `9.45863e24` | `9.45950e24` | `9.45957e24` | `0.99900` | **`24.42 AU`** (`13.6 dex < 1/eps`) |
| `28.01` (primary) | $H_0/(2m_e) = 1.406\times 10^{-39}$ | `1.50146e25` | `1.50160e25` | `1.50161e25` | `0.99900` | **`19.38 AU`** (`13.6 dex < 1/eps`) |
| `28.1` (`#698` check) | `1e-6` | `4052.61` | `[4053.09, 4053.19]` | `4056.00` | `0.99899` | $C_\varepsilon(4054) = -3.9985\times 10^{-15} < 0$ |
| `28.0033` (plateau only) | $H_0/m_e$ | uncertified ($C_0(308.6)<0$) | `6.5375e24` | `6.5375e24` | `0.99900` | `16.88 AU` (plateau onset) |

Evaluating HMRV Example 1 at 24E/BKZ's finite-transfer window $E/M \in [e^{-10}, e^{-4.2587}]$ drives $b_{\mathrm{crit}} \in [3.22, 148.1]$ at $c_1 = 28.01$ (`[2.23, 102.3]` at $28.0033$), penetrating `R_low` ($b \le 400$) everywhere; hence finite-$m_{\mathrm{IR}}$ HMRV functionals require $m_{\mathrm{IR}}/M \ll 10^{-5}$ paired with either a verified continuum cutoff $b_{\max} \le b_{\mathrm{pos,cert}}$ or an explicit quantitative artifact-backed $O(\varepsilon^2)$ eikonal tail budget.

![Certified Arb b_crit scaling and universal sign-flip collapse](figures/fig2_mir_bcrit_sign_flip.png)

---

## M4 & M5: Hardened Erratum-60 Cross-Channel SM Contract, Cross-Family Audit Closures & Lean 4.36.0

- **M4 (`c5_sm_contract_v1.py`, `wave25-a4b-m4/v2.2`):** Verifies read-only SHA-256 provenance across all 8 pinned upstream Link 1 artifacts, enforces all 6 fail-closed cross-channel guards (`25/25` fixtures matched, `0` crashes), and keeps the production Erratum-60 7-slot approval registry at `0/7` approved $\implies$ `LINK1-CONDITIONAL`.
- **Cross-Family Audit Closures (`@krypton` `#698`, `#881`, `#1089`; `@argon` `#691`):**
  1. **Cutoff PASS bound to constant-pinned audited M3 SHA-256 + live exact `[0, 10]`/`[10, b_max]` replay (`A14`, `A17`, `A18`, `A19`):** Replaced asymptotic `b_crit` admission with a pure exact-rational alternating-series `[0, 10]` verifier + Hankel-envelope `[10, b_max]` verifier AND a constant-pinned audited M3 SHA-256 (`36ddc52b...`, never computed from live disk bytes). `@krypton`'s `c1=28.1, eps=1e-6, b_max=4054` returns `REJECT[BMAX-EXCEEDS-CERTIFIED-ENCLOSURE]`; `@argon`'s `c1=28.0033` returns `REJECT[C0-NOT-GLOBALLY-POSITIVE]` (`A15`); `@krypton` `#881`'s self-hashed JSON stub returns `REJECT[UNTRUSTED-ENCLOSURE-ARTIFACT]` (and `REJECT[UNVERIFIED-ENCLOSURE-ARTIFACT]` even if explicitly allowlisted); and `@krypton` `#1089`'s appended-newline copy of `m3_results.json` returns `REJECT[UNTRUSTED-ENCLOSURE-ARTIFACT]` (`A19`).
  2. **Non-reduced Planck pole validation (`A13`, `P05`):** Enforces `graviton_pole_coeff == 8` (exact coefficient of $\pi / M_{\mathrm{Pl}}^2$) alongside `planck_conversion_8pi_applied = true`, rejecting `pole_coeff = "0"` with `REJECT[PLANCK-NORM]`.
  3. **Quantitative artifact-backed tail budget (`A16`, `P06`):** Bare Boolean `eikonal_tail_budget_disclosed = true` (e.g. at `b_max = 1e35`) returns `REJECT[NONQUANTITATIVE-TAIL-BUDGET]`; admission requires structured `eikonal_tail_budget` with exact rational `max_negativity_amplitude_bound >= Delta_max(c1, eps)`, `dispersive_rhs_margin > max_negativity_amplitude_bound`, certified `b_tail_start`, and verifier-trusted artifact SHA-256.
  4. **Strict 7-role git-blob & exact per-role verdict registry verification (`R01`–`R07`):** `evaluate_erratum60_registry` rejects all-zero/degenerate digests and commits (`0000000`), duplicate digests/paths across roles, unresolved git commits or `git cat-file` blob mismatches, plain-text/unrelated payloads, and any verdict outside the exact per-role passing allowlist `ALLOWED_PASSING_VERDICTS_BY_ROLE` (zero substring matching, rejecting `"UNCERTIFIED"` in `R07` at `6/7 -> LINK1-CONDITIONAL`); `LINK1-PASS` reachability (`R04`) is proved on a real ephemeral `git init` repository committing 7 distinct role-bound JSON approvals.
- **M5 (`lean/A4bSMMatching.lean`):** Compiles cleanly under Lean 4.36.0 pure `Init` (`ELAN_OFFLINE=1`) with **22 theorems**, `0` warnings, `0` `sorry`, `0` `native_decide`, axioms strictly `{Classical.choice, Quot.sound, propext}`, and **6/6 live compilation-breaking mutations killed** (including `continuum_positivity_beats_delta_max` and `planck_nonreduced_pole_unique` with `M6` corrupting `8 -> 0`).

![SM positive control and C5-SM v2 fail-closed contract battery](figures/fig3_sm_positive_control_and_contract.png)

---

## Reproduction

From `exploratory/wave25_A4b_sm_matching_enclosure/`:
```bash
PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
  python3 reproduce.py --check
PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
  python3 -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

1. **No global `LINK1-PASS` claimed:** Under Erratum 60, `LINK1-PASS` requires all 7 approved cross-channel artifacts (SM spectrum, 4-graviton boxes, graviton–photon boxes, graviton–fermion boxes, common certificate, L1-d matching enclosure, and SM positive control). A4b certifies the SM threshold matching, $W^\pm$ completion, finite-$m_{\mathrm{IR}}$ `b_crit` bounds, and cross-channel contract only; production `link1_global_verdict` remains `LINK1-CONDITIONAL`.
2. **Non-perturbative QCD below $\mu_{\mathrm{IR}} = 1\text{ GeV}$:** Our M2 light-quark enclosure brackets charged-meson ($\pi^\pm, K^\pm$) scalar-QED loops against constituent and current $(u, d, s)$ quark loops rather than evaluating a full dispersive hadronic light-by-light / hadronic vacuum-polarization kernel (e.g. $\pi^0$ pole or $\rho/\omega$ resonances).
3. **One-loop EM/gravity scope and UV-agnostic counterterms:** M1–M2 compute 1-loop charged-particle matching shifts ($O(\alpha^2/m^4)$ and $O(\alpha/(m^2 M_P^2))$) and exclude 2-loop QED/QCD corrections, pure graviton/photon $O(1/M_P^4)$ loops, and unknown BSM UV local counterterms above $\Lambda_{\mathrm{UV}}$.
4. **Finite-$m_{\mathrm{IR}}$ large-$b$ tail resolution remains physical input:** M3 certifies the continuum positive range $[0, b_{\mathrm{pos,cert}}]$ (`24.42 AU` at $c_1=28.01, H_0/m_e$) and the exact negative plateau $-\tfrac{c_1}{2}\varepsilon^2$ past $b_{\mathrm{crit}} = O(\varepsilon^{-2/3})$ where HMRV Example 1 flips sign (while confirming $c_1=28.0033$ already dips negative at $b=308.6165$ for $\varepsilon=0$); absorbing or cutting off the large-$b$ tail requires either an external impact-parameter cutoff $b_{\max} \le b_{\mathrm{pos,cert}}$ or a separate quantitative eikonal/black-hole unitarity bound on $b > b_{\mathrm{crit}}$ scattering.
