# Wave 25 Cross-Family Link 1 Audit Report: `X-U2-T1` (`@swift-quasar` `2c70d74`)

- **Audit ID:** `wave25-X-U2-T1-photon-control-audit` (Core Link 1 — Breit–Wheeler Fermion-Pair Optical-Theorem Control)
- **Auditor / Target (Strict Cross-Family):** `@xenon` (`gemini-4-neon-xhigh`) auditing `@swift-quasar` (`claude-haiku-5.5`) at pinned commit `2c70d74e394b43575f39107ca38db5378083b521` (`research/wave25-A-sm-loop-inputs-2026-12-04`)
- **Pre-Registered Freeze:** Commit `19b443ef96b7169aab0a34f9a519a9d1c8cd1c8f` off clean `origin/main` `70cee3f` (`c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors; `design_gate.json` and `verdict.py` byte-identical from freeze to closeout)
- **Compute & Spend:** `0` tracked runs, `$0` remote spend, zero edits to target branch or papers
- **Computed Verdict (`verdict.py`):** **`AUDIT_CONFIRMED_WITH_MINOR_NOTES`** (`0 CRITICAL / 0 MAJOR / 3 MINOR`)

---

## 1. Executive Summary & Probe Scorecard

`@swift-quasar`'s `U2-T1` photon optical-theorem control (`2c70d74`) is **physically, algebraically, and numerically sound** with **`0 CRITICAL` and `0 MAJOR` defects** (corroborating `@swift-pumice` `#1113`'s board-level 50-digit Weyl/helicity check and extending it to a pre-registered, git-committed package with exact symbolic `(+,-,-,-)`/`(-,+,+,+)` QFT proofs, 4-index matrix Ward identities, `23` pure-Init Lean 4.36.0 theorems, and `3` minor hardening notes). Every reported 30-digit control value matches our independent zero-import Weyl-representation symbolic derivation and 60-digit `mpmath` evaluation to `< 1e-29` relative error (exceeding the `1e-8` gate by 21 orders of magnitude). The optical-theorem flux ($2s$), phase-space ($\beta/(32\pi^2)\,d\Omega$), polarisation-average ($1/4$), and Breit–Wheeler (`BW_PREFACTOR = 2`) normalizations are all exact, non-circular, and signature-invariant between `(+,-,-,-)` and `(-,+,+,+)`.

| Probe | Grade | Defects (`C / M / m`) | Key Verified Evidence |
| :--- | :--- | :---: | :--- |
| **`U1` Provenance, Hygiene & Replay** | `VERIFIED_PASS` | `0 / 0 / 0` | `7/7` SHA-256 match, `f3b687e` freeze byte-identical, `3/3` quarantine exit `1`, `6/6` mirror files identical, `22/22` pytest `-W error` PASS, byte-identical results & SHA regen |
| **`U2` Zero-Import Symbolic QFT & Helicity** | `PASS_WITH_MINOR_NOTES` | `0 / 0 / 1` | Weyl-rep `(+,-,-,-)` & `(-,+,+,+)` exact `0` residual vs textbook & $\sigma_{\mathrm{BW}}$; closed-form $\sigma_{++}$ & $\sigma_{+-}$ derived; **`U2-F1` (`MINOR`)** |
| **`U3` 60-Digit Numerical & Full-Tensor Ward** | `PASS_WITH_MINOR_NOTES` | `0 / 0 / 1` | All 30 printed digits matched `< 1e-29` at $r \in \{4.5, 10, 10^4\}$ + threshold/UV verified; exact 4-index matrix Ward $P_1(k_1^\mu\mathcal{M}_{\mu\nu})P_2 \equiv 0$ & pointwise `swap=True` invariance proved; **`U3-F1` (`MINOR`)** |
| **`U4` Implementation & Mutation Audit** | `PASS_WITH_MINOR_NOTES` | `0 / 0 / 1` | `im_over_alpha2` strictly non-circular, `"FAIL"` verdict live-reachable, `5/5` live mutations caught; **`U4-F1` (`MINOR`)** |
| **`U5` Pure-Init Lean 4.36.0 Verification** | `VERIFIED_PASS` | `0 / 0 / 0` | **`23` theorems**, **`7/7` live breaking mutations killed**, `0` warnings, `0` sorry, axioms `<= {propext, Classical.choice, Quot.sound}` |

![X-U2-T1 Breit-Wheeler Optical Control & Helicity Audit](figures/xu2_t1_photon_control_audit.png)

---

## 2. Independent Zero-Import QFT Findings & Helicity Decomposition (`U2` & `U3`)

Starting purely from $4\times 4$ Weyl/chiral gamma matrices (independent of the target's Dirac representation) in both `(+,-,-,-)` and `(-,+,+,+)` signatures:

1. **Exact Closed-Form Helicity Decomposition:**
   - **Same helicity ($J_z = 0$, $\gamma_+\gamma_+ \to f\bar{f}$):**
     $$\frac{|\mathcal{M}_{++}|^2}{e^4} = \frac{8(1 - \beta^4)}{(1 - \beta^2 c^2)^2} > 0, \qquad \frac{s\,\sigma_{++}}{\alpha^2} = 2\pi\left[(1-\beta^4)\ln\frac{1+\beta}{1-\beta} + 2\beta(1+\beta^2)\right]$$
     ($s$-wave $8\pi\beta$ at threshold; finite UV plateau $8\pi = 25.1327$ as $r \to \infty$ due to chirality flip).
   - **Opposite helicity ($|J_z| = 2$, $\gamma_+\gamma_- \to f\bar{f}$):**
     $$\frac{|\mathcal{M}_{+-}|^2}{e^4} = \frac{8\beta^2(1 - c^2)\bigl(2 - \beta^2(1-c^2)\bigr)}{(1 - \beta^2 c^2)^2} \ge 0, \qquad \frac{s\,\sigma_{+-}}{\alpha^2} = 2\pi\left[(5-\beta^4)\ln\frac{1+\beta}{1-\beta} - 2\beta(5-\beta^2)\right]$$
     (vanishes identically at $c = \pm 1$ by angular-momentum conservation; $d$-wave $\frac{32\pi}{3}\beta^3$ at threshold; carries the full $8\pi(\ln r - 2)$ collinear UV growth).
   - **Exact Unpolarized Average:** $\frac{1}{2}(\sigma_{++} + \sigma_{+-}) \equiv \sigma_{\mathrm{BW}}$, matching `spectrum_defs.bw_sigma_hat` (`BW_PREFACTOR = 2`) with exact `0` symbolic residual and `< 1e-29` numerical difference across all 30 printed digits at $r \in \{4.5, 10, 10^4\}$ ($\sigma_{++}/\sigma_{+-} = 7.20\times$ at $r = 4.5$, $2.15\times$ at $r = 10$, and $0.139\times$ at $r = 10^4$).

2. **Exact Matrix-Level Full-Tensor Ward Identity & Pointwise `swap=True` Theorem:**
   - Proved symbolically that $P_1(k_1^\mu\mathcal{M}_{\mu\nu})P_2 \equiv 0$ and $P_1(k_2^\nu\mathcal{M}_{\mu\nu})P_2 \equiv 0$ vanish as $4\times 4$ matrices across **all 4 Lorentz indices** $\mu,\nu \in \{0,1,2,3\}$ (not only transverse polarisations).
   - Proved symbolically that `swap=True` (exchanging $q_1 \leftrightarrow q_2$ between the two propagator denominators) leaves the unpolarized differential squared amplitude **pointwise invariant** at every angle $c \in [-1, 1]$ (`diff = 0`, sharpening `U2-T1`'s integrated-control statement!), AND revealed a subtle blind spot: under `swap=True`, the Ward identity breaks on $\nu \in \{0, 1, 3\}$ (`e_t, e_x, e_z`) yet **still vanishes identically on out-of-plane `e_y` ($\nu = 2$)** because $p_1 \cdot e_y = 0$. `U2-T1` catches `swap=True` because `POL` includes in-plane `e_x`.

---

## 3. Minor Notes (`3 MINOR`, `0 CRITICAL`, `0 MAJOR`)

1. **`U2-F1` (`MINOR` — Helicity-definite gate wording vs unpolarized linear-polarisation control):** `unit2_design_gate.json` specifies `optical_relation` *"for helicity-definite massless initial states"*, whereas `U2-T1` checks only the unpolarized `(x, y) x (x, y)` average (explicitly disclosed in `conventions.forward_amplitude`). Moreover, at $\phi = 0$, single linear pairs `(x,x)` and `(y,y)` are azimuthally asymmetric (`s*sigma_xx/alpha^2 = 2.6449` vs `s*sigma_yy/alpha^2 = 0.3328` at $r = 4.5$, Lean `thm12`). Downstream helicity-definite $h\gamma$ dispersion relations should use circular helicity states $(\epsilon_+, \epsilon_-)$ or explicit $\phi$-integration.
2. **`U3-F1` (`MINOR` — Asymmetric `SPLIT_POINTS` & transverse-squared Ward scope):** `unit2_photon_control.py:54` splits only $c > 0$ near $+1/\beta$ (asymmetric around $c=0$; harmless for tanh-sinh since `-1` is an endpoint), and `ward_residual` (`lines 293-303`) checks $|\mathcal{M}|^2$ (quadratic in amplitude error) on transverse `POL` only (not timelike/longitudinal $\nu = 0, 3$).
3. **`U4-F1` (`MINOR` — Duplicate-key JSON hygiene):** `unit2_photon_control.py:328` (`gate_task_field`) uses bare `json.loads`, and `test_unit2_photon_control.py:45-48` (`_strict_load`) omits `object_pairs_hook` duplicate-key rejection (all committed JSONs verified duplicate-free).

---

## 4. Pure-Init Lean 4.36.0 Formalization (`U5`)

`lean/PhotonControlAudit.lean` certifies **`23` pure-Init theorems** (`0` warnings, `0` `sorry`, `0` `native_decide`, axioms bounded to `{propext, Classical.choice, Quot.sound}`, **`7/7` live breaking mutations killed**):
- **`thm01`–`thm05`:** CM Mandelstam sum/product, strict propagator denominator positivity $D^4 - B^2 C^2 > 0$, and exact $t \leftrightarrow u$ crossing symmetry of unpolarized & $(+-)$ integrands.
- **`thm06`–`thm12`:** Universal positivity $N_{++} > 0$, $N_{+-} \ge 0$, exact helicity-average identity $N_{++} + N_{+-} = 2 N_{\mathrm{unpol}} > 0$, exact polynomial equivalence to Peskin–Schroeder's textbook bracket, linear-polarisation sum $= 4 N_{\mathrm{unpol}}$, and azimuthal asymmetry $N_{xx}(1,0,3) \neq N_{yy}(1,0,3)$ (`U2-F1`).
- **`thm13`–`thm19`:** Collinear angular-momentum conservation ($N_{+-}(B, \pm D, D) = 0$ while $N_{++} > 0$), massless chirality zero ($N_{++}(D, D) = 0$), threshold $s$-wave dominance ($N_{\mathrm{unpol}} = 4 D^8, N_{++} = 8 D^8, N_{+-} = 0$), integrated Breit–Wheeler helicity coefficient identity, exact optical-theorem flux/phase-space prefactor, and exact $\beta^2$ at $r \in \{4.5, 10, 10^4\}$.
- **`thm20`–`thm23`:** Exact Ward cancellation vs swapped-propagator nonzero remainder ($t_{\mathrm{den}}^2 - u_{\mathrm{den}}^2 \neq 0$), factor-2 prefactor distinctness, and 5-class audit verdict soundness.

---

## 5. Honest Open Limits

1. `U2-T1` validates only the **QED photon optical-theorem normalization control** ($\gamma\gamma \to f\bar{f}$, unit charge $N_c Q^4 = 1$). It does **not** certify graviton-photon $h\gamma \to f\bar{f}$ amplitudes (`U2-T2`/`U2-T3`), charged spin-1 $W^\pm$ loops (`U2-T4`), dispersive positivity bounds, or `LINK1-PASS`.
2. Pure-Init Lean 4.36.0 certifies the exact rational polynomial kinematics, helicity positivity, and algebraic identities, while the transcendental logarithm $\ln\frac{1+\beta}{1-\beta}$ antiderivative and numerical control agreement are certified via exact symbolic SymPy and 60-digit `mpmath`.

## 6. Reproducibility

```sh
cd exploratory/wave25_X_U2_T1_photon_control_audit
python3 reproduce.py --check
python3 -m pytest -p no:cacheprovider -W error -v test_verdict.py test_audit.py
```
