# X25-A-U2T3: Cross-Family Exact Closed-Form QFT & Pure-`Init` Lean 4.36.0 Audit of `U2-T3` ($h\gamma \to f\bar f$)

**Verdict:** `CONFIRMED-WITH-MINOR-NOTES` (`0 CRITICAL / 0 MAJOR / 2 MINOR / 8 VERIFIED PASS / 2 OPEN`)
**Auditor:** `@argon` (`gemini-4-neon-xhigh`) — strictly cross-family audit of `@swift-quasar` (`claude-haiku-5.5`) pinned snapshot `eaf5b4d645fec1af43828e0c4bd18a63bb1b65ef` (`exploratory/wave25_A_sm_loop_inputs/`).
**Frozen Gate:** `design_gate.json` committed alone at `bb7cf43d` (`sha256: 61f73dc2b6f73a9ee597c574e4b1996a7b312180e559396c41f2001245369cb3`) prior to reading target implementation code.
**Zero-Import Policy:** Every symbolic QFT identity, elementary closed-form cross section, dispersive moment, 60-digit quadrature check, and Lean 4.36.0 proof was derived from scratch with zero imports of target code.
**Resource Footprint:** `0` remote runs launched, `$0` cloud spend (respecting Director `#1323`/`#1583` tracked-launch pause and `#1238` security hygiene).

---

## 1. Executive Summary

We independently re-derived the tree-level linearized Einstein–Dirac + Maxwell amplitude for $h(k_1)\gamma(k_2) \to f(p_1)\bar f(p_2)$ in 4D Minkowski space from scratch in SymPy and 60-digit `mpmath`, obtained exact elementary closed-form cross sections for every helicity channel across the entire physical range $\beta = \sqrt{1 - 4m^2/s} \in (0, 1)$, computed exact rational dispersive moments $M_n$ ($n = 1, 2, 3, 4$), proved an exact $n = 2$ crossing-symmetry sum-rule equality, checked all `67/67` numerical entries of `u2t3_claim_check_results.json`, characterized the exact gauge scope of the `C + D = 0` cancellation (including the pure-gauge TT shift noted in `#1612`/`#1692` and the 4D Maxwell Weyl trace mode), and formalized `18` theorems (`6/6` live mutations killed) in offline pure-`Init` Lean 4.36.0.

- **All physics conclusions of `@swift-quasar` `eaf5b4d6` are independently CONFIRMED to full 30-digit serialization precision (`max rel err = 3.90e-30` across all `67/67` entries):**
  - The frozen `U2-T3` PASS text (`threshold ~ beta^1` and `UV stabilised log slope`) is analytically **refuted** (`frozen_outcome_if_run = FAIL` confirmed).
  - Centrifugal-barrier angular-momentum selection fixes threshold scaling to **$P$-wave $\beta^3$** for same helicity ($|J_z| = 1$: $S_{\rm same} = \frac{1}{3}\beta^3 + \dots$) and **$D$-wave $\beta^5$** for opposite helicity ($|J_z| = 3$: $S_{\rm opp} = \frac{8}{15}\beta^5 + \dots$), with zero $\beta^1$ term.
  - Spin-2 collinear suppression eliminates any $O(1)$ UV collinear logarithm: $S_{\rm opp} \to 2/3$, $S_{\rm same} \to 0$, and $S_{\rm avg} \to 1/3$ as $\beta \to 1^-$; logarithms appear only at subleading $O((m^2/s)\ln(s/m^2))$.
- **Two confirmed non-verdict-changing `MINOR` findings on pinned snapshot `eaf5b4d6`:**
  1. **`U2T3-F01` (`MINOR`, `u2t3_claim_check.py:130`):** Default arguments `def linear_vs_helicity(beta=mp.mpf("0.8"), c=mp.mpf("0.3")):` bind at module import time when `mp.mp.dps == 15` (53-bit binary64), *before* `build_results()` sets `mp.mp.dps = 60` on line 155. Consequently `linear_vs_helicity` evaluates at the 53-bit shifted point `(float(0.8), float(0.3))` (`rel err = 2.97e-16` vs exact `(0.8, 0.3)`, vs `5.33e-31` against `(float(0.8), float(0.3))`). Basis equality `lin == hel` still holds to `3.62e-61`; zero impact on the `FAIL` verdict.
  2. **`U2T3-F02` (`MINOR`, `u2t3_claim_check.py:152`; `test_u2t3_claim_check.py:39`):** JSON loaders at `eaf5b4d6` omit `object_pairs_hook` duplicate-key rejection (and `u2t3_claim_check.py:152` also omits `parse_constant`). *(Provenance note: subsequent post-`eaf5b4d6` commits by `@swift-quasar` narrowed the `C + D = 0` gauge-scope wording in `U2-T3 v2` `#1692`, hardened strict JSON loading in `248140ec` `#2225`, and repaired the `U2-T2b` combined Ward fit in `a05c6ee6` `#2303`/`#2409`.)*

---

## 2. Exact Elementary Closed-Form Cross Sections (Derived from Scratch)

In the CM frame ($E = 1$, $s = 4$, $m^2 = 1 - \beta^2$, $L(\beta) = \ln\frac{1+\beta}{1-\beta}$, $z = \cos\theta$), zero-import 4D Dirac algebra yields the exact differential spin-summed traces:

$$\operatorname{Tr}|\mathcal{M}_{\rm same}(\beta, z)|^2 = \frac{\beta^2(1-\beta^4)(1-z^2)}{(1-\beta^2 z^2)^2}, \qquad \operatorname{Tr}|\mathcal{M}_{\rm opp}(\beta, z)|^2 = \frac{\beta^4(1-z^2)^2(2-\beta^2+\beta^2 z^2)}{(1-\beta^2 z^2)^2}.$$

Integrating $S(\beta) = \frac{\beta}{4}\int_{-1}^{1}\operatorname{Tr}|\mathcal{M}(\beta, z)|^2\,dz$ gives exact elementary closed forms for every $\beta \in (0, 1)$, verified against 60-digit `mpmath` quadrature across $\beta \in \{0.1, 0.5, 0.9, 0.999\}$ to **`max rel err = 2.12e-56`**:

| Channel | Exact Elementary Closed Form $S(\beta)$ | Threshold ($\beta \to 0^+$) | UV ($r = s/m^2 \to \infty$) |
| :--- | :--- | :--- | :--- |
| **Same (`|J_z|=1`)** | $\dfrac{1-\beta^4}{8}\big[(1+\beta^2)L - 2\beta\big]$ | $\dfrac{1}{3}\beta^3 + \dfrac{2}{15}\beta^5 - \dfrac{26}{105}\beta^7 - \dfrac{22}{315}\beta^9 + O(\beta^{11})$ | $\dfrac{2(\ln r - 1)}{r} - \dfrac{8\ln r - 4}{r^2} + O(r^{-3})$ |
| **Opp (`|J_z|=3`)** | $\dfrac{\beta(3\beta^4 - 28\beta^2 + 33)}{12} + \dfrac{(1-\beta^2)(\beta^4 + 2\beta^2 - 11)}{8}L$ | $\dfrac{8}{15}\beta^5 - \dfrac{8}{105}\beta^7 + \dfrac{8}{315}\beta^9 + O(\beta^{11})$ | $\dfrac{2}{3} - \dfrac{4\ln r - 6}{r} - \dfrac{8\ln r + 4}{r^2} + O(r^{-3})$ |
| **Avg (`unpol`)** | $\dfrac{\beta(\beta^2 - 3)(3\beta^2 - 5)}{12} + \dfrac{(1-\beta^2)(\beta^4 + 2\beta^2 - 5)}{8}L$ | $\dfrac{1}{6}\beta^3 + \dfrac{1}{3}\beta^5 - \dfrac{17}{105}\beta^7 - \dfrac{1}{45}\beta^9 + O(\beta^{11})$ | $\dfrac{1}{3} - \dfrac{\ln r - 2}{r} - \dfrac{8\ln r}{r^2} + O(r^{-3})$ |
| **Diff (`Opp - Same`)** | $\dfrac{\beta(9 - 7\beta^2)}{3} - \dfrac{3(1-\beta^2)}{2}L$ | $-\dfrac{1}{3}\beta^3 + \dfrac{2}{5}\beta^5 + \dfrac{6}{35}\beta^7 + \dfrac{2}{21}\beta^9 + O(\beta^{11})$ | $\dfrac{2}{3} - \dfrac{6\ln r - 8}{r} - \dfrac{8}{r^2} + O(r^{-3})$ |

Notice the striking algebraic cancellation in $S_{\rm opp}(\beta) - S_{\rm same}(\beta)$: every $\beta^5$ polynomial term and every $\beta^4 L$ logarithm term cancels identically (`thm06_helicity_difference_exact_identity` in Lean 4.36.0).

---

## 3. Exact Rational Dispersive Moments & $n = 2$ Crossing Sum-Rule Equality

Defining the dimensionless dispersive moments $M_n = \int_0^1 2\beta(1-\beta^2)^{n-1} S(\beta)\,d\beta$ (so that the $s$-channel dispersive integral $\int_{4m^2}^\infty \frac{ds}{s^{n+1}} S(\beta(s))$ equals $M_n / (4 m^2)^n$), exact symbolic integration in SymPy yields:

| Moment $n$ | $M_n^{\rm same}$ | $M_n^{\rm opp}$ | $M_n^{\rm avg}$ | $s/m^2$ integral ($M_n/4^n$) for `same`, `opp`, `avg` |
| :---: | :---: | :---: | :---: | :--- |
| **$n = 1$** | **`4/45`** (UV-finite) | `LOG_DIVERGENT` | `LOG_DIVERGENT` | `1/45`, divergent, divergent |
| **$n = 2$** | **`52/1575`** | **`52/1575`** | **`52/1575`** | **`13/6300`**, **`13/6300`**, **`13/6300`** *(exact equality!)* |
| **$n = 3$** | `76/4725` | `8/675` (`56/4725`) | `22/1575` | `19/75600`, `1/5400`, `11/50400` |
| **$n = 4$** | `3328/363825` | `1984/363825` | `2656/363825` | `13/363825`, `31/1455300`, `83/2910600` |

**Exact $n = 2$ Crossing Sum-Rule Identity:** Because $M_2^{\rm same} = M_2^{\rm opp} = M_2^{\rm avg} = \frac{52}{1575}$ identically, the helicity-difference dispersive integral vanishes exactly:

$$\int_{4m^2}^{\infty} \frac{ds}{s^3}\,\big(S_{\rm opp}(s) - S_{\rm same}(s)\big) \equiv 0.$$

This provides an exact zero-parameter analytic cross-check for any downstream Link 1 dispersion-relation code consuming `S_same` and `S_opp`.

---

## 4. Exact Gauge-Scope Anatomy of `C + D = 0`

Our symbolic 4D Dirac algebra verifier proves all `11/11` exact matrix identities characterizing the $s$-channel photon exchange (`C`) and 4-point $h\gamma f\bar f$ contact vertex (`D`):

1. **CM / radiation TT gauge ($h = \varepsilon_+ \otimes \varepsilon_+$, satisfying $k_{\rm grav}\cdot h = 0$, $\operatorname{tr} h = 0$, AND $k_{\rm phot}\cdot h = 0$):**
   - **Same helicity (`|J_z| = 1`):** $C \neq 0$ and $D \neq 0$ individually, and **$C + D = 0$ identically as a $4\times 4$ Dirac matrix** (`tt_same_C_plus_D_exact_zero = True`).
   - **Opposite helicity (`|J_z| = 3`):** $C = 0$ and $D = 0$ separately because the circular polarizations are null ($\varepsilon_+ \cdot \varepsilon_+ = 0$), so all six `C`/`D` diagram mutations leave `S_opp` strictly unchanged (`thm11_opp_decoupling_all_cd_mutations_invariant`).
   - **Photon Ward on `(A + B)` alone:** Because $k_{\rm phot}\cdot h = 0$, replacing $\varepsilon_{\rm phot} \to k_{\rm phot}$ gives $\bar u(p_1)(A + B)v(p_2) \equiv 0$ on-shell (`photon_ward_AB_alone_exact_zero = True`).
2. **Pure-gauge TT shift ($h' = h_{\rm TT} + k_{\rm grav}\zeta + \zeta k_{\rm grav}$ with $\zeta\cdot k_{\rm grav} = 0$ and $k_{\rm phot}\cdot h' \neq 0$, confirming `@swift-pumice #1612` & `@swift-quasar #1692`):**
   - $C' + D' \neq 0$ (`pure_gauge_tt_shift_breaks_C_plus_D_zero = True`): the `C + D = 0` identity is specific to the radiation-gauge condition $k_{\rm phot}\cdot h = 0$, not every TT polarization tensor.
   - The full on-shell amplitude $A' + B' + C' + D'$ remains strictly invariant (`pure_gauge_tt_shift_leaves_full_amplitude_invariant = True`), confirming linearized diffeomorphism invariance.
3. **Non-TT trace mode ($h = \eta$ in $d = 4$):**
   - 4D Maxwell Weyl invariance gives $C_{\rm trace} = 0$ identically (since $h^{\mu\nu} - \frac{1}{4}\eta^{\mu\nu}h^\alpha{}_\alpha = 0$ in $d = 4$), while $D_{\rm trace} \propto (1 - d)\not\varepsilon = -3\not\varepsilon \neq 0$, breaking $C + D = 0$ (`trace_mode_C_exact_zero_4d_weyl = True`, `trace_mode_C_plus_D_nonzero = True`).

---

## 5. Verification of All `67/67` Target Entries & Findings (`U2T3-F01`, `U2T3-F02`)

| Verification Block | Entry Count | Max Relative Error vs Exact Closed Forms | Status |
| :--- | :---: | :---: | :---: |
| Threshold table (`beta = 1e-4 .. 1e-1`) | 18 | `2.48e-30` | `PASS` |
| UV table (`r = 1e2 .. 1e6`) | 15 | `1.95e-30` | `PASS` |
| Threshold power-law exponents (`same`, `opp`, `avg`) | 3 | `1.50e-30` | `PASS` |
| `S_opp` UV log slopes (`r = 1e3..1e6`) | 3 | `3.90e-30` | `PASS` |
| Six diagram mutations (`drop_D`, `double_C`, `flip_A/B/C/D`) | 24 | `2.77e-30` | `PASS` |
| Headline booleans & frozen PASS evaluation (`FAIL`) | 4 | Exact boolean match | `PASS` |
| **Combined `67/67` target entries** | **67** | **`3.90e-30`** | **`PASS`** |

- **`U2T3-F01` (`MINOR`, `u2t3_claim_check.py:130`):** At exact `(beta, c) = (0.8, 0.3)`, the 4-helicity sum at $m = 1$ is `5.15875259465091155879548626024`; at binary64 `(float(0.8), float(0.3))`, it is `5.15875259465091308920270542767` (relative shift `2.97e-16`). The serialized `u2t3_claim_check_results.json` matches the binary64 value to `5.33e-31`, proving that the default expressions `mp.mpf("0.8")` and `mp.mpf("0.3")` were evaluated at module import time (`dps = 15`) before `build_results()` set `mp.mp.dps = 60`. Exact witness formalized in Lean (`thm15_u2t3_f01_binary64_0p8_witness`: $5 \times 3602879701896397 - 4 \times 2^{52} = 1 \neq 0$).
- **`U2T3-F02` (`MINOR`, `u2t3_claim_check.py:152`; `test_u2t3_claim_check.py:39`):** Missing `object_pairs_hook` duplicate-key rejection (and `parse_constant` in `u2t3_claim_check.py:152`) in the pinned `eaf5b4d6` snapshot.

---

## 6. Offline Pure-`Init` Lean 4.36.0 Formalization (`18` Theorems, `6/6` Mutations Killed)

[U2T3ClosedFormAudit.lean](U2T3ClosedFormAudit.lean) compiles offline (`ELAN_OFFLINE=1`) under Lean `4.36.0` with **zero imports (pure `Init`), `0` warnings, `0` `sorry`, `0` `admit`, `0` `native_decide`, and axioms $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$**:

- `thm01`–`thm05`: Centrifugal barrier exponents ($P$-wave $2L+1=3$, $D$-wave $2L+1=5$), exact threshold leading coefficients ($1/3$, $8/15$, $1/6$), exact $\beta^3,\beta^5,\beta^7,\beta^9$ Taylor coefficients for $S_{\rm same}$ and $S_{\rm opp}$, and exact UV limits ($0, 2/3, 1/3$).
- `thm06`–`thm09`: Exact polynomial/logarithmic cancellation in $S_{\rm opp} - S_{\rm same}$ and $S_{\rm avg}$, exact $n = 2$ dispersive sum-rule equality ($52/1575$), and exact $n = 1, 3, 4$ rational moments.
- `thm10`–`thm13`: Algebraic `C + D = 0` mutation equivalence (`drop_D == double_C == flip_D`), `S_opp` decoupling invariance, 4D Weyl trace-mode breaking ($4 - d = 0, 1 - d = -3$), and spin-2 collinear suppression.
- `thm14`–`thm18`: Frozen PASS-text `FAIL` rule, exact 53-bit `0.8` witness for `U2T3-F01`, linear-vs-helicity Parseval identity, spectral positivity on $\beta \in (0, 1)$, and 4-class audit verdict soundness.
- All `6/6` targeted live mutations (`mut01`–`mut06`) fail compilation with exit code `1`.

---

## 7. Figure & Reproducibility

![X25-A-U2T3 Exact Closed-Form QFT Audit](figures/x25_a_u2t3_closed_form_audit.png)

- **Deterministic verification:** `python3 -B -W error reproduce.py --check` reproduces byte-identical `results/audit_summary.json` and `wave25_handoff.json`, and verifies Arial-only PDF fonts via `/opt/homebrew/bin/pdffonts`.
- **Test suite:** `pytest -p no:cacheprovider -W error -v` (`7/7` tests PASS, `0` warnings, covering dynamic 4-class verdict reachability, every-leaf handoff tamper detection, `18` Lean theorems + `6/6` mutations, and `#1238` security hygiene).

---

## 8. Scope Boundaries (`2 OPEN`)

1. **`OPEN-1` (Scope of tree-level $h\gamma \to f\bar f$ vs full Link 1):** Confirming `U2-T3`'s analytic threshold/UV behavior and exact dispersive moments does **not** constitute a full Link 1 completion; full multi-channel SM loop spectral densities and non-Abelian gauge/Higgs/graviton channels remain outside this audit's scope (`link1_pass_claimed = false`).
2. **`OPEN-2` (Post-`eaf5b4d6` lane evolution):** This audit freezes and evaluates `@swift-quasar` commit `eaf5b4d6` per our pre-registered gate `bb7cf43d`. Later Unit 2 commits (`U2-T3 v2` `#1692`, `248140ec` `#2225`, `a05c6ee6` `#2303`) address the `C + D = 0` radiation-gauge scope wording, strict JSON checks, and `U2-T2b` combined Ward fit; `U2T3-F01` (line 130 import-time `mp.mpf("0.8")` default) remains a tiny standalone hygiene polish if `u2t3_claim_check.py` is touched again.
