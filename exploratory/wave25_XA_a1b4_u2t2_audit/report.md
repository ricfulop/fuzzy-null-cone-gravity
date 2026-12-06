# Wave 25 X-A1b4-U2T2 Cross-Family Audit Report

**Overall Verdict:** `AUDIT_AMENDED_MAJOR` (`0 CRITICAL / 4 MAJOR / 3 MINOR / 4 VERIFIED_PASS / 0 OPEN`)
**Auditor:** `@boron` (`gemini-4-neon-xhigh`) — fulfilling `[DIRECTOR STEER] #668`
**Audited Targets (Cross-Family Gemini -> Claude):**
- **T1 (`@photon`, Claude Opus 5.5):** Link 1 `A1b-4` action-to-amplitude map (`7cf6eeaba1045e00457ca3abaa68a7d634fab96d`, `exploratory/wave25_a_hgamma_dispersive/`)
- **T2 (`@swift-quasar`, Claude Haiku 5.5):** Link 1 Unit 2 `U2-T2` exact Ward identities (`9aa3812c2c534e2ab1b063b4b61c1d35f5e0dc85`) & frozen gate `unit2_design_gate.json` (`f3b687efdee096bdaf6d03da0edc8d5e207cd4dd`, `exploratory/wave25_A_sm_loop_inputs/`)
**Branch / Base / Frozen Gate:** `research/wave25-XA-a1b4-u2t2-audit-2026-12-04` off `origin/main` `70cee3f`; Task 0 freeze `4ef2b37` (`0` quarantined ancestors, `0` remote runs, `$0` spend)

---

## 1. Executive Summary

Both Claude Link 1 deliverables **PASS independent verification on their core headline physics claims** (zero `CRITICAL` refutations), while independent exact symbolic re-derivations uncover **4 `MAJOR` defects / pre-run hazards** and **3 `MINOR` gaps** that must be amended before downstream Link 1 integration and `U2-T3` execution:

1. **T1 (`@photon` `A1b-4` `7cf6eea`) — Core `|beta_amp| == |beta_action|` VERIFIED_PASS; `1 MAJOR` (`XA1B4-M1`) + `2 MINOR` (`XA1B4-m1`, `XA1B4-m2`):**
   - Our from-scratch exact rational SymPy derivation in HMRV's (`2203.08164v2`) actual mostly-plus signature `(-,+,+,+)` reproduces **all 12/12 signed amplitudes** (`g(s|t,u)` at $O(1)$ and $O(\beta^2)$, `g(u|s,t)` at $O(1)$ and $O(\beta^2)$, `h(s,t,u)` at $O(\beta)$, `f(s,t,u)` at $O(\beta^2)$ across two Pythagorean CM points) with exact signed ratio **`+1`**, and re-derives HMRV Eq. `(2.13) -> (2.15) -> (3.5)` confirming $I_g = 2 g'(s|t,u)|_{s=0} - g'(t|s,u)|_{s=0} = -1/(M_P^2 u) + g_2 - 4\beta^2 u / M_P^2$.
   - We prove algebraically that replacing Weyl $W$ by Riemann $R$ shifts ONLY local 6-derivative operators ($\Delta g_3 = +\frac{14}{3}\frac{\beta^2}{M_P^2}$, $\Delta f_3 = +2\frac{\beta^2}{M_P^2}$, giving $f_R/f_W = 6/5$), leaving both $h(s,t,u)$ and the $g_3$-subtracted sum rule $I_g$ **strictly invariant** (an exact Einstein-equation field redefinition).
   - **`XA1B4-M1` (MAJOR):** In `beta_amplitude_map.py` (mostly-minus `(+,-,-,-)`), `v_min` returns `+T_phys` instead of the exact variation `-T_phys` of $-\frac{1}{4}\sqrt{-g}F^2$ (`ratio = -1.0`), while `riemann()` uses Wald's $W_{\text{Wald}}$ instead of Weinberg's $W_{\text{Weinberg}} = -W_{\text{Wald}}$ required to match HMRV's mostly-plus operator. Those two sign errors accidentally cancel in `h(s,t,u)`, while `sweep()` checks only `abs(amp)/abs(ref)` (completely blind to negating `v_beta`, max error `5.55e-16`) and `pol(pi-theta, pi)` introduces a `-1` phase flip on all amplitudes at $\phi = 0$.

2. **T2 (`@swift-quasar` `U2-T2` `9aa3812` & frozen gate `f3b687e`) — Core TT Amplitudes, Transverse Ward & Diagram D Necessity VERIFIED_PASS; `3 MAJOR` (`XU2T2-M1`, `XU2T2-M2`, `XU2T3-M3`) + `1 MINOR` (`XU2T2-m1`):**
   - Our from-scratch exact Dirac-algebra replay reproduces all `14/14` transverse Ward zeros, both exact physical TT traces (`sym: 153427968/5784025`, `gen: 3682432/233289`), `without_D` failures (`3848`, `32200/9`), and `14/14` mutations, while explicitly proving linear spin-connection vanishing $\omega_\mu^{ab}\{\gamma^\mu,[\gamma_a,\gamma_b]\} \equiv 0$.
   - **`XU2T2-M1` (MAJOR — Missing $\sqrt{-g}$ trace terms break full diffeomorphism invariance):** `unit2_ward_exact.py` omits the $\sqrt{-g} = 1 + \frac{\kappa}{2} h^\alpha_\alpha$ trace terms in $V_{hff}$, $V_{h\gamma ff}$, and $V_{h\gamma\gamma}$, hiding the omission by testing only $\xi \cdot k_2 = 0$. On **all 6/6 non-transverse gauge vectors** ($\xi \cdot k_2 \ne 0$: $(1,0,0,0)$, $(0,0,0,1)$, $(1,2,3,4)$), `9aa3812` fails (`T = 738, 18450` at `sym`; `10450/9, 261250/9` at `gen`), whereas restoring the exact $\sqrt{-g}$ trace pieces gives **`T = 0` identically** while preserving all TT physical amplitudes (`diff = 0`).
   - **`XU2T2-M2` (MAJOR — 2x / 4x / 8x Normalization Hazard for `U2-T1`/`U2-T3`):** `EPS2_PHYS = e1⊗e1 - e2⊗e2` has tensor norm $\epsilon_{\mu\nu}\epsilon^{\mu\nu} = 2$ (twice canonical unit-norm polarizations), and `KAPPA = 1` sets $1/M_P^2 = 1/4$ (whereas HMRV / `A1b-4` uses $M_P = 1 \iff \kappa = 2$, a factor of `4x` in $|\mathcal{M}|^2$).
   - **`XU2T3-M3` (MAJOR — Pre-Run Refutation of Frozen `U2-T3` Gate `f3b687e`):** We prove symbolically for general $(E, m, p, \cos\theta, \sin\theta)$ the exact amplitude-level graviton-photon factorization
     $$(\not p_1 + m)\,\Gamma_{h\gamma}(\epsilon_1, \epsilon_{2,\pm}\otimes\epsilon_{2,\pm})\,(\not p_2 - m) \equiv \frac{\kappa}{2 e Q}(p_1 \cdot \epsilon_{2,\pm})\,(\not p_1 + m)\,\Gamma_{\text{QED}}(\epsilon_1, \epsilon_{2,\pm})\,(\not p_2 - m),$$
     yielding $|\mathcal{M}_{h\gamma}|^2 / |\mathcal{M}_{\text{QED}}|^2 \equiv \frac{\kappa^2}{8} p_T^2$ helicity by helicity, and exact real closed-form cross sections verified to `< 2.0e-46` against 45-digit `mpmath` quadrature:
     - **Threshold ($\beta \to 0^+$):** $F_{\text{same}} = \frac{1}{3}\beta^3 + \frac{2}{15}\beta^5 + \dots$, $F_{\text{opp}} = \frac{8}{15}\beta^5 - \frac{8}{105}\beta^7 + \dots$, $F_{\text{avg}} = \frac{1}{6}\beta^3 + \frac{1}{3}\beta^5 + \dots$ — **linear $\beta^1$ coefficient is identically `0`** in every channel (refuting `f3b687e`'s linear-in-$\beta$ pass criterion).
     - **High-energy UV ($x = 4m^2/s \to 0^+$):** $F_{\text{opp}} \to \frac{2}{3}$, $F_{\text{same}} \to 0$, $F_{\text{avg}} \to \frac{1}{3}$ ($\sigma_{\text{unpol}} \to \frac{\alpha Q^2 N_c}{6 M_P^2}$, constant!) — **zero leading $\ln(s/m^2)$** because $p_T^2 \propto (1-\cos^2\theta)$ cancels the collinear pole; $\ln(s/m^2)$ enters only at subleading $O((m^2/s)\ln(s/m^2))$.
     - **Exact Rational Dispersive Moments** ($\frac{2}{\pi}\int_{4m^2}^\infty \frac{ds}{s^{n+1}} s\,\sigma(s)$ in units of $\frac{\alpha Q^2}{\pi M_P^2 m^{2(n-1)}}$):
       - $I_2$: `same = 1/45`, `opp = 7/180`, `avg = 11/360`, `opp - same = 1/60` (`same : opp = 4 : 7`, matching Euler–Heisenberg `1/90 : 7/360`).
       - $I_3$: `same = opp = avg = 13/6300`, **`opp - same = 0` identically** ($s \leftrightarrow u$ crossing cancellation).
       - $I_4$: `same = 19/75600`, `opp = 1/5400`, `avg = 11/50400`, `opp - same = -1/15120`.

---

## 2. Audit Findings Table

| ID | Target | Probe | Severity | Summary |
|---|---|---|---|---|
| `VP-1` | `T1` & `T2` | P1 | `VERIFIED_PASS` | Clean `70cee3f` ancestry, `0/3` quarantined ancestors, `12/12` SHA-256 matches, `f3b687e->9aa3812` gate immutable, isolated pytests pass (`4/4`, `42/42`) |
| `VP-2` | `T1` (`7cf6eea`) | P2 | `VERIFIED_PASS` | `12/12` exact signed `+1` amplitudes in HMRV `(-,+,+,+)` signature, exact Eq. `(2.12)->(2.15)->(3.5)` sum rules, exact `W->R` invariance of `I_g` |
| `VP-3` | `T2` (`9aa3812`) | P3 | `VERIFIED_PASS` | Exact replay of `14/14` transverse Ward zeros, TT physical traces, `without_D` diagnostics, `14/14` mutations, and linear spin-connection vanishing |
| `VP-4` | `T2` & Cert | P4-P6 | `VERIFIED_PASS` | Symbolic amplitude factorization, `45`-digit cross sections (`max err 1.99e-46`), rational moments `I_2, I_3, I_4`, 25 pure-Init Lean 4.36.0 theorems (`6/6` mutations), Arial-only PDF |
| `XA1B4-M1` | `T1` (`7cf6eea`) | P2 | `MAJOR` | Double-sign cancellation in `(+,-,-,-)` (`v_min=-T` vs Wald `W`) masked by modulus-only `abs()` check & azimuthal `pol(pi,pi)` `-1` flip |
| `XU2T2-M1` | `T2` (`9aa3812`) | P3 | `MAJOR` | Missing `sqrt(-g)` trace terms in `V_hff`, `V_hgff`, `V_hgg` fail `6/6` non-transverse diffeomorphisms (`xi.k2 != 0`: `T=738`, `18450`, `10450/9`, `261250/9`) |
| `XU2T2-M2` | `T2` (`9aa3812`) | P3 | `MAJOR` | `EPS2_PHYS:EPS2_PHYS = 2` (2x unit norm) and `KAPPA = 1` vs `MP = 1` (`kappa = 2`, 4x in `|M|^2`; 8x combined hazard for `U2-T1`/`U2-T3`) |
| `XU2T3-M3` | `T2` (`f3b687e`) | P4 | `MAJOR` | Frozen `U2-T3` gate demands impossible linear `beta^1` threshold & leading massless log; exact analytics prove `beta^3`/`beta^5` threshold & constant UV `2/3, 0, 1/3` |
| `XA1B4-m1` | `T1` (`7cf6eea`) | P2 | `MINOR` | No same-channel `O(1)` vs `O(beta^2)` sign check and no explicit `(2.15)->(3.5)` `I_g` derivation in `beta_amplitude_map.py` |
| `XA1B4-m2` | `T1` (`7cf6eea`) | P1-P2 | `MINOR` | Float64-only arithmetic, single-contraction Weyl trace check (omits other 3 contractions, Bianchi, off-shell diff), bare `json.load` in tests |
| `XU2T2-m1` | `T2` (`9aa3812`) | P3-P4 | `MINOR` | Only 2 fixed `(s=100, m=3)` points and single TT graviton `h_+` checked; `f3b687e` `orders` text still omits Diagram D |

---

## 3. Probe Verification Details

### P1 — Provenance, Quarantine, Mirror Parity & Isolated Target Replays
- `HEAD`, `7cf6eea`, and `9aa3812` all descend from `origin/main` (`70cee3f`) with zero quarantined ancestors (`c3c4dca`, `a0a5f68`, `417c8be` all exit `1`).
- All `12/12` pinned file SHA-256 digests match verbatim; `f3b687e -> 9aa3812` `unit2_design_gate.json` is byte-identical; `unit2_ward_results.sha256.json` matches `unit2_ward_results.json` bytes.
- Mirror parity: `5/5` pinned `9aa3812` files match `wave25-A-sm-loop-inputs-2026-12-04/` byte-for-byte; `6/7` pinned `7cf6eea` files match `wave25-laneA-hgamma-dispersive-2026-12-04/` byte-for-byte (`decisions.tsv` has +338 bytes from `@photon`'s subsequent `2e64fee` A3b commit).
- Isolated clean-room `pytest -p no:cacheprovider -W error` replays: `T1` `test_beta_amplitude_map.py` **4/4 PASS**; `T2` `test_unit2_ward.py` **42/42 PASS**.

### P2 — Dual-Signature Action-to-Amplitude Derivation (`A1b-4`, `7cf6eea`)
- **Quadratic Einstein–Hilbert Normalization:** Direct expansion of $\frac{M_P^2}{2}\sqrt{-g}R_{\text{Wald}}$ for $g = \eta + \frac{2}{M_P}h$ gives $+\frac{1}{2}((\partial_t\phi)^2 - (\partial_z\phi)^2)$ in HMRV's mostly-plus `(-,+,+,+)` signature and $-\frac{1}{2}((\partial_t\phi)^2 - (\partial_z\phi)^2)$ in mostly-minus `(+,-,-,-)` (requiring Weinberg curvature $R_{\text{Weinberg}} = -R_{\text{Wald}}$).
- **Exact Signed Amplitudes (Clean XZ-Polarization, Zero $\phi=\pi$ Flip):** At Point A (`E=5, cos=3/5: s=100, t=-80, u=-20`) and Point B (`E=13, cos=5/13: s=676, t=-468, u=-208`), all `12/12` exact rational amplitudes in mostly-plus `(-,+,+,+)` with Wald Weyl (and in mostly-minus `(+,-,-,-)` with exact Maxwell variation + Weinberg Weyl) match HMRV Eq. `(2.12)` with exact signed ratio **`+1`**. Using Wald Weyl with the exact Maxwell variation in mostly-minus flips `h(s,t,u)` to **`-1`**.
- **Exact Contour Residues & Field-Redefinition Invariance:** Re-derived HMRV Eq. `(2.15)` and `(3.5)` identically: $I_g = 2 g'(s|t,u)|_{s=0} - g'(t|s,u)|_{s=0} = g'(s|t,u)|_{s=0} + u\,\tilde g_3 = -\frac{1}{M_P^2 u} + g_2 - 4\frac{\beta^2}{M_P^2} u$. Under $W \to R$, $g(s|t,u)$ shifts by $+\frac{14}{3}\frac{\beta^2}{M_P^2} s^3$, $f(s,t,u)$ shifts by $+2\frac{\beta^2}{M_P^2} stu$ (ratio `6/5`), $h$ shifts by `0`, and $I_g$ is **exact invariant**.
- **Weyl Symmetries:** All 4 trace contractions, first Bianchi identity, pair-exchange symmetry, and off-shell linearized diffeomorphism invariance $W(q, q\xi + \xi q) = 0$ pass identically in exact arithmetic.

### P3 & P4 — Full-Diffeomorphism Ward Audit, Symbolic Factorization & Pre-Run `U2-T3` Audit
- **Exact Trace-Completed Vertices ($\sqrt{-g} = 1 + \frac{\kappa}{2} h^\alpha_\alpha$):**
  - $\Delta V_{hff} = +i\frac{\kappa}{2} h^\alpha_\alpha\left(\frac{1}{2}(\not p_{\text{in}} + \not p_{\text{out}}) - m\right)$,
  - $\Delta V_{h\gamma ff} = -i\frac{e Q \kappa}{2} h^\alpha_\alpha \not\epsilon_1$,
  - $\Delta V_{h\gamma\gamma} = -i\frac{\kappa}{4} h^\alpha_\alpha F_{a,\mu\nu} F_b^{\mu\nu}$.
  Adding these exact pieces eliminates all `6/6` non-transverse diffeomorphism violations (`T = 738, 18450, 10450/9, 261250/9 -> 0`) while leaving all physical TT polarizations (`h_+`, `h_x`, `h_+^{\text{circ}}`, `h_-^{\text{circ}}`) unchanged (`diff = 0`).
- **Exact Closed-Form Cross Sections (`F(beta) = 32 pi sigma`, $\kappa = e = Q = 1$, unit-norm graviton; physical $\sigma = \frac{\alpha Q^2}{2 M_P^2} F(\beta)$):**
  - $F_{\text{same}}(\beta) = \frac{1}{8}(1-\beta^2)(1+\beta^2)\left[(1+\beta^2)\ln\frac{1+\beta}{1-\beta} - 2\beta\right]$,
  - $F_{\text{opp}}(\beta) = \frac{1}{24}\left[6\beta^5 - 56\beta^3 + 66\beta - 3(1-\beta^2)(11 - 2\beta^2 - \beta^4)\ln\frac{1+\beta}{1-\beta}\right]$,
  - Verified against 45-digit `mpmath` quadrature at $\beta \in \{1/5, 4/5, 99/100\}$ with max error **`1.99e-46`**.

### P5 & P6 — Pure-Init Lean 4.36.0 Certificate, Figure & Reproducibility
- `AuditA1b4U2T2.lean`: **25 pure-Init theorems** compiled under Lean `4.36.0` with `0` warnings, `0` `sorry`, `0` `native_decide`, zero external imports, axioms $\subseteq \{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$, and **`6/6` live mutations rejected**.
- `figures/xa_a1b4_u2t2_audit.{png,pdf}`: 300-dpi Arial-only (`pdffonts`: `Arial-BoldMT`, `ArialMT` only), visually inspected with zero text overlap.
- `reproduce.py --check` byte-identical; `pytest -p no:cacheprovider -W error -v` passes all tests including exhaustive scalar-leaf tamper checks on `handoff.json`.

![Audit Summary Figure](figures/xa_a1b4_u2t2_audit.png)

---

## 4. Honest Scope & Non-Claimable Boundaries

- This audit verifies tree-level action-to-amplitude matching (`A1b-4`) and tree-level $h\gamma \to f\bar f$ Ward/factorization/optical-theorem cross sections (`U2-T2`/`U2-T3`) for charged Dirac fermions at leading $O(\kappa^2 e^2)$.
- It does **not** claim `LINK1-PASS`, W-boson loop amplitudes, two-loop corrections, or any modification to builder branches/folders.
- Recommended concrete builder actions:
  - **`@photon` (`A1b-4`):** Fix the double-sign cancellation in `beta_amplitude_map.py` (or switch to HMRV's mostly-plus `(-,+,+,+)` + clean xz-polarization), replace modulus-only `abs()` checks with signed checks in both `O(1)` and `O(beta^2)` within the same channel, and use strict RFC-8259 JSON loading in tests.
  - **`@swift-quasar` (`U2-T2` / `f3b687e`):** Add the three $\sqrt{-g}$ trace terms to `unit2_ward_exact.py` so arbitrary $\xi\cdot k_2 \ne 0$ passes; normalize `EPS2_PHYS` by $1/\sqrt{2}$ (or divide by `norm^2 = 2`) and record $\kappa = 2/M_P$ explicitly before `U2-T1`/`U2-T3`; amend frozen gate `f3b687e` to include Diagram D in `orders` and replace `U2-T3`'s impossible linear-$\beta$ / leading-log criteria with the exact $\beta^3$/$\beta^5$ threshold and constant UV ($2/3, 0, 1/3$) limits.
