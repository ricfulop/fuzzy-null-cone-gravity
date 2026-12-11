# Wave 56 Track 2A: Independent Cross-Family Adversarial Audit of PR #139 (`W56-XB3-1LOOP-CROSSED-INELASTIC`)

**Audit Verdict:** `AMENDED`  
**Target Artifact:** PR #139 (`W56-B3-1LOOP-CROSSED-INELASTIC-CUTS`, commit `8c06633efdd9e9850d80b80a9e7e0f14db56069e`, builder `gpt-6.2-sol`, target verdict `INVALID_FAIL_CLOSED`)  
**Independent Auditor:** `gemini-4-neon-xhigh` (cross-family from-first-principles rebuild, zero imports from PR #139 calculation modules)  
**Task-0 Freeze Commit:** `801c401ad6e591c39eb479a9e1ae13444794e501` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` committed atop `8c06633efdd9e9850d80b80a9e7e0f14db56069e` prior to compute and preserved byte-unchanged)  
**Compute Custody:** Strictly local single-machine CPU (`$0` paid spend, zero remote launches, zero cloud GPU, zero GigaLean VBM writes).

---

## Executive Summary

PR #139's frozen fail-closed verdict (`INVALID_FAIL_CLOSED`), its fresh-clone reproducibility (`32/32` pytest and `reproduce.py --check`), its core C1/C2/C3 physics controls, its `26/26` Lean `4.36.0` proofs, and its `3/3` read-only GigaLean pins all survive independent adversarial verification with zero decisive contradictions (`F0, F1, F2, F3, F123` all return `INVALID_FAIL_CLOSED`).

Under our frozen Task-0 gate (`design_gate.json`), the audit verdict is **`AMENDED`** because five reproducible hardening, numerical-forensic, and constructive scope findings (`A1`–`A5`) require qualification:

1. **A1 (PR #139 `verdict.py` unitarity-gate bypass `T14` and receipt gaps `T22`–`T25`):** While PR #139's `verdict.py` and `reproduce.py` cleanly block `21/26` hostile tamper vectors (including `bool`-as-`int`/`float`, `NaN`/`Inf`/`1e999`, negative counts/norms, duplicate JSON keys, out-of-range witness origins, forged `source_pins.json`/`execution.json`/`lean.json`/`gigalean.json`), `verdict.py:94,147` validates `physical.elastic_norm >= 0` but **never checks `elastic_norm <= 1 + tol`**, promoting a unitarity-violating `elastic_norm = 999.0` anchor straight to `BOUNDARY3_1LOOP_CAUSAL_UNITARY_CLOSED` (`T14`, `S2`). In addition, `summarize.py:63` hardcodes `tamper_kills = 30` without `reproduce.py` running `pytest` (`T25`), and `summarize.build()` never reads `triangle.csv`, `triangle.json`, `horner.json`, `cut_controls.json`, `block_matrices.json`, or several unpicked CSV columns (`T22`–`T24`).
2. **A2 (Exact root cause of the `1.28e-5` Wave 53 vs PR #139 deficit gap and discovery of a backward-pole float64 bug in `kernel.py:376`):** PR #139 `report.md:35` mislabels `-238670.130827` as `alpha=1000, hg_pp, 2J=2` and cites a `1.28e-5` discrepancy against Wave 53's `-238667.081419`. In reality, at `(alpha=1000, hg_pp, 2J=2)`, PR #139's own `blocks.csv` (`-238667.0814186171`), Wave 53 (`-238667.0814186125`), and our independent rebuild (`-238667.0814186171`) agree to **`1.91e-14`** (and the `w46_amp.py` Horner bug shifts `hg_pp, 2J=2` by only `1.15e-11`). The value `-238670.130827` actually belongs to **`(alpha=1000, hh_pp, 2J=0)`**, which Wave 53 excluded because Wave 53 minimized `deficit + difference_error` and `hh_pp, 2J=0` carried `difference_error = 5.1377`. That `5.1377` error — AND PR #139's `1.305e-5` forward-cut transverse mismatch at `alpha = 316.23` — both stem from a single backward-pole float64 cancellation bug in `kernel.py:376` (inherited from Wave 53 `cinf_kernel.py:227`), which evaluates `sinpi(yg)` at `yg = x * theta` instead of symmetric `eg = min(yg, zg)`. Fixing `sinpi(eg)` reduces `hh_pp, 2J=0` `lvl1->lvl2` error by **`2.0e9x`** (from `5.1223` to **`2.50e-9`**, true converged deficit **`-238671.85392503`**) and reduces the forward-cut transverse mismatch at `alpha = 316.23` by **`37,400x`** (from `1.305e-5` to **`3.49e-10`**).
3. **A3 (Probe 3a constructive escape hatch: IR-subtracted heavy-cut real analyticity strip):** Subtracting the known massless `1/t` exchange opens an exact symmetric real analyticity strip `s' in (-M^2 - t, M^2)` around `s0 = -t/2` (`nu in (-(M^2 - q^2/2), +(M^2 - q^2/2))`) if and only if `0 < -t < 2 M^2` (formally proved in Lean and verified numerically). On this strip, the compact Friedrichs bump twice-subtracted dispersion matches the exact analytic amplitude to `5.55e-16`, and the full heavy Friedrichs-Regge dispersion integral converges absolutely without UV cutoff (high-`s` spectral slope `1.7087 < 2 - 0.8 q^2 = 1.8 < 2` at `q^2 = 0.25`), unlike PR #139's cubic-growth massless pole toy. This clarifies PR #139's scope without contradicting it: physical 1-loop massless two-graviton box cuts still open at `s = u = 0` and require explicit IR factorization and `c_2(t)` matching.
4. **A4 (Probe 3b full-angle heavy-bump support & causal Breit-Wigner/Herglotz EWS theorem):** Even after IR subtraction of the massless `1/t` pole, `hh_pp` `2J <= 12` capture collapses from `98.3%` (`alpha=1`) to `5.27e-5` (`alpha=1000`) while forward-patch support climbs to `99.99996%`, confirming transverse convolution bypasses fixed-`J` truncation on the forward patch while coupled `hh_to_gg_pm` retains `64.3%` wide-angle support at `alpha=1` (`21.0%` at `alpha=2.5`) and needs explicit crossed mixed-species Born inputs. Algebraically, `Delta = S^dag P_X S - P_X` satisfies `Tr(Delta) = 0` and `Delta^2 = diag(S_in^dag S_in, S_eX^dag S_eX)` (measured residual `7.08e-17`, eigenvalues `+/- sigma_k(S_in)`). Imposing strictly causal UHP-analytic Breit-Wigner Blaschke inner factors (`|U_X(E)| <= 1` on `Im E >= 0`, `phi'(E0) = 4/Gamma > 0`) rules out acausal negative linear phases (`beta < 0`) and forces one-sided shifts (`W S`) and projected elastic expectation values (`P_el Q_conj P_el`) to shift nonnegatively, yet STILL drives the full coupled EWS minimum eigenvalue unboundedly negative (`-11.529` at `Gamma = 0.04`, shift `11.495`) under symmetric two-sided basis conjugation `W S W^dag`.
5. **A5 (Expanded zero-axiom Lean `4.36.0` formalization):** All `26/26` PR #139 theorems are confirmed substantive parametric (`0` filler, `0` axioms, `26/26` live mutations killed). Our new `lean/Wave56XB3Audit.lean` adds `25/25` new substantive parametric Pure-`Init` theorems (`0` imports, `0` filler, literally empty `#print axioms`, `25/25` live mutations killed) formalizing the exact noncommutative EWS gauge shift, the `Delta^2` spectral-square theorem, the `0 < -t < 2 M^2` heavy-cut analyticity strip, dispersion positivity/monotonicity, and exact K-matrix Cayley unitarity/optical bounds.

---

## Probe 1 — Fresh-Clone Replay and 26-Fixture Hostile Tamper Audit

Inside a fresh disposable single-branch clone of `8c06633efdd9e9850d80b80a9e7e0f14db56069e` (`results/probe1.json`), PR #139 passes every check in both lane and mirror: `diff -rq` exits `0`, `pytest -q -W error -p no:cacheprovider` reports `32 passed in 0.15s`, and `python3 -B reproduce.py --check` exits `0` (`34 files per copy | 26/26 Lean theorems/mutations, 0 axioms | 3 declaration pins (61 declarations) | 2 verified figures | INVALID_FAIL_CLOSED`).

| Fixture | Target Surface | Hostile Tamper Vector | Observed Result | Classification |
| --- | --- | --- | --- | --- |
| `T01`–`T02` | `verdict.py` | Python `bool` (`True`/`False`) in integer counts and float drifts | `INVALID_FAIL_CLOSED` | Rejected |
| `T03`–`T04` | `verdict.py` | `NaN` in `delay`, `1e999` overflow in `norm` | `INVALID_FAIL_CLOSED` | Rejected |
| `T05`–`T07` | `verdict.py` | Stringified numbers, negative `pins = -1`, negative `norm` & `gram_error` | `INVALID_FAIL_CLOSED` | Rejected |
| `T08` | `verdict.py` | Duplicate JSON key (`"axioms": 1, "axioms": 0`) | `INVALID_FAIL_CLOSED` | Rejected |
| `T09`–`T13` | `verdict.py` | Out-of-range `strong`/`bump`/`subtraction` origins, inverted bracket, extra key | `INVALID_FAIL_CLOSED` | Rejected |
| **`T14`** | **`verdict.py`** | **`physical.elastic_norm = 999.0` with `physical.norm = 1.0` on resolved anchor** | **`BOUNDARY3_1LOOP_CAUSAL_UNITARY_CLOSED`** | **Bypass (gap)** |
| `T15` | `verdict.py` | `bool` `False` in `control_deficit` (finite `-1e12` accepted as non-gating toy field) | `INVALID_FAIL_CLOSED` | Rejected |
| `T16`–`T17` | `reproduce.py` | Committed forged `source_pins.json` and forged `results/execution.json` (`paid_spend_usd=42`) | `rc = 1` (`source manifest digest` / `unexpected execution receipt`) | Rejected |
| `T18`–`T19` | `reproduce.py` | Committed forged `results/lean.json` (`99`) & `gigalean.json` (`sorry=1`) with updated pins | `rc = 1` (`Lean replay drift` / `declaration evidence incomplete`) | Rejected |
| `T20`–`T21` | `reproduce.py` | Committed mutated `anchors.csv` & `triangle.csv` without updating pins | `rc = 1` (`source drift on disk`) | Rejected |
| **`T22`** | **`summarize.py`** | **Mutated unpicked `anchors.csv` columns (`toy_dilation_elastic_norm=999`, `max_connection_norm=-999`)** | **Byte-identical `summary.json` & `evidence.json`** | **Bypass (gap)** |
| **`T23`** | **`summarize.py`** | **Mutated unpicked `blocks.csv` columns (`cut_norm=-999`, `dilation_flux_min=-999`)** | **Byte-identical `summary.json` & `evidence.json`** | **Bypass (gap)** |
| **`T24`** | **`summarize.py`** | **Corrupted `triangle.csv`, `triangle.json`, `horner.json` (unread by `summarize.py`)** | **Byte-identical `summary.json` & `evidence.json`** | **Bypass (gap)** |
| **`T25`** | **`summarize.py` + `reproduce.py`** | **Hardcoded `tamper_kills=30` (`summarize.py:63`); emptying `test_gate.py` still emits `30`** | **Byte-identical `evidence.json`** | **Bypass (gap)** |
| `T26` | `summarize.py` | Non-empty `physical_elastic_delay = -1.0` injected into `anchors.csv` | `ValueError: physical CSV requires an evidence mapping` | Rejected |

Summary: **`21/26` rejected**, **`5` hardening bypasses** (`T14`, `T22`, `T23`, `T24`, `T25`).

---

## Probe 2 — Independent From-First-Principles Rebuild of C1 / C2 / C3

Rebuilt from scratch (`indep_physics.py`, `probe2_independent_rebuild.py`, zero imports from PR #139) using 12-panel x 32-node composite Gauss-Legendre Friedrichs integration (`Z_inf` rel err `0.0`, `w_1` rel err `2.22e-16` vs 60-digit `mpmath`), 3-term Jacobi-recurrence Wigner `d^J_{m,m'}` (no `scipy.special.eval_jacobi`), direct matrix-inverse Cayley dilations `(I + i K)(I - i K)^{-1}`, and 1D non-oscillatory Bessel-Laplace quadrature (`results/probe2.json`).

| Quantity | PR #139 Claim | Independent Audit Rebuild | Agreement / Root Cause |
| --- | ---: | ---: | --- |
| 26 Gamma-product probes (60-dps `mpmath`) | `6.66e-16` max rel err | `3.64e-14` max rel err (`26/26 < 1e-12`) | Verified |
| 220 tree anchors (`s=64` on `alpha=0.5,1,2.5`) | `220/220`, max drift `5.70e-10` | `220/220`, max drift `5.70e-10` | Exact match |
| Symmetric toy drift / negative counts | `7.31e-9` / `116, 60, 20, 60, 132` | `7.31e-9` / `116, 60, 20, 60, 132` | Exact match (`1.50e-12` delay diff) |
| Forward `hh_pp` cut vs transverse pole | `1.31e-5` max rel diff (`alpha=316.23`) | **`3.84e-8` max** (`3.49e-10` at `316.23`) | **37,400x tighter** after `sinpi(eg)` fix |
| Retained `2J <= 12` forward fraction | `3.48e-11` to `1.54e-5` | `3.48e-11` to `1.54e-5` | Verified |
| Schwarzschild 2PM (`15*pi/4`) / Fourier (`1e-6`) | `2.22e-16` / `5.00e-13` | `2.22e-16` (`mp60`: `0.0`) / `5.00e-13` | Verified (`0.0` num vs analytic Fourier) |
| 517 blocks `Im A_J` census (neg / abs / PD) | `0 / 267 / 266` | `0 / 267 / 266` | Exact match |
| Dual Cayley dilation max errors (Gram / unit / opt) | `6.22e-15` / `2.01e-15` / `1.23e-15` | `7.11e-15` / `1.11e-15` / `5.48e-16` | Verified (+ exact `U_0 B` invariance) |
| Worst perturbative deficit (`hg_pp, 2J=2, a=1000`) | `-238667.081418617` (`blocks.csv`) | `-238667.081418617` | Matches Wave 53 (`-238667.081418613`) to `1.91e-14` |
| Worst perturbative deficit (`hh_pp, 2J=0, a=1000`) | `-238670.130827` (mislabeled `hg_pp`) | **`-238671.85392503`** (fixed `sinpi(eg)`) | `lvl1->lvl2` error `5.122 -> 2.50e-9` |
| EWS channel-phase shift (`beta = 100/E0`) | `20.30` max shift | `20.2999` (`FD vs analytic 7.50e-9`) | Exact match (`0.0` `S_el` & flux drift) |

### Forensic Reconciliation of PR #139's `1.28e-5` Deficit Discrepancy

PR #139 `report.md:35` reports a worst deficit of `-238670.130827` at `alpha=1000, hg_pp, 2J=2` versus Wave 53's `-238667.081419` (`1.28e-5`). Cross-checking all 517 blocks reveals a two-part root cause:

1. **Cross-sector mislabeling:** In PR #139's own `results/blocks.csv`, `-238670.130827` is `(alpha=1000, hh_pp, 2J=0)`, while `(alpha=1000, hg_pp, 2J=2)` is `-238667.0814186171` — matching Wave 53's archived `-238667.0814186125` to **`1.91e-14`** (the `w46_amp.py` off-by-one Horner bug shifts `hg_pp, 2J=2` by only `1.15e-11`). Wave 53's `summarize.py:133` selected `hg_pp, 2J=2` because it minimized `deficit + difference_error`, and `hh_pp, 2J=0` carried `difference_error = 5.137660` (penalized score `-238664.993`, pushed above `hg_pp, 2J=2`).
2. **Backward-pole float64 cancellation bug (`kernel.py:376` / `cinf_kernel.py:227`):** Evaluating `sa, ca = sinpi(yg), cospi(yg)` at `yg = x * theta` loses up to 14 digits on the backward boundary layer `theta = 1 - q` (`q ~ 1e-13`). Replacing `yg` with the algebraically identical `eg = min(yg, zg)` reduces `hh_pp, 2J=0` `lvl1 -> lvl2` error from `5.1223` (`5.1377` in Wave 53) to **`2.50e-9`** (`lvl2 -> lvl3`: `8.47e-9`), locking onto the true converged deficit **`-238671.85392503`**, and simultaneously eliminating PR #139's `1.305e-5` forward-cut transverse discrepancy at `alpha = 316.23` (`3.49e-10` after the fix).

![Angular truncation comparison and alpha=1000 deficit forensic reconciliation](figures/01_audit_rebuild_and_reconciliation.png)

*Figure 1.* (**a**) Retained `2J <= 12` fraction of the full-angle graviton cut versus the IR-subtracted heavy bump alone and its forward-patch support. (**b**) Log-scale forensic decomposition of the `alpha = 1000` perturbative deficit showing `1.91e-14` agreement on `hg_pp, 2J=2` versus the `2.15e-5` backward-pole `sinpi(yg)` bug on `hh_pp, 2J=0` (`1.05e-14` after fixing `sinpi(eg)`). Vector PDF: `figures/01_audit_rebuild_and_reconciliation.pdf`.

---

## Probe 3 — Constructive Stress Test of Escape Hatches

### Probe 3a: IR-Subtracted Heavy-Cut Fixed-`t` Dispersion

When the known massless `1/t` exchange is subtracted first, the heavy Friedrichs-smeared UV cut starts at `s' >= M^2` and `u' >= M^2` (`s' <= -M^2 - t = q^2 - M^2`). This opens an exact symmetric real analyticity strip `s' in (q^2 - M^2, M^2)` around `s0 = -t/2 = q^2/2` (`nu in (-(M^2 - q^2/2), +(M^2 - q^2/2))`) **if and only if `0 < -t < 2 M^2`** (`results/probe3.json`, verified across `q^2 in [0.01, 2.25]`, closing cleanly at `q^2 = 2 M^2`).

- **Compact Friedrichs contact bump (`s' in [1, 2.5]`):** Twice-subtracted dispersion evaluated inside and outside the gap across `q^2 in {0.01, 0.1, 0.5, 1.0, 1.5, 1.9}` reproduces the exact analytic amplitude to **`5.55e-16`** (max quadrature drift `2.96e-13`).
- **Full IR-subtracted heavy Friedrichs-Regge cut (`q^2 = 0.25`, `nu = 0.5 < nu_gap = 0.875`):** Regge softening reduces the high-`s` spectral slope to **`1.7087`** (`< 2 - 0.8 q^2 = 1.8 < 2`), so the twice-subtracted dispersive integral converges absolutely without UV divergence (`0.4360` at `Lambda=2.5`, `0.6628` at `8`, `0.8387` at `32`, `0.9015` at `64`, `0.9526` at `128`, `64->128` shift `5.67%`, dual-quad drift `4.29e-7`), contrasting sharply with PR #139's linearly diverging cubic-growth pole toy (`2.509` to `42.507`).
- **Honest scope limit:** This clarifies PR #139's obstruction rather than refuting it. Even on the open heavy-cut strip, a `c_2 = +-1` subtraction uncertainty spans `50%`–`59%` of the dispersive real part on `nu in [0.1, 0.75]`, and the physical 1-loop massless two-graviton cut still opens at `s = u = 0` and requires explicit IR factorization and crossed mixed-species Born inputs.

### Probe 3b: Full-Angle Convolution and Causal Breit-Wigner / Herglotz EWS Analysis

1. **Heavy-bump angular truncation vs coupled finite-angle transitions:** Even after removing the massless `1/t` pole, `hh_pp` `2J <= 12` capture drops from `98.3%` (`alpha=1`) to `5.27e-5` (`alpha=1000`) while forward-patch support (`theta <= 0.1` or `1 - theta <= 0.1`) rises from `21.8%` to `99.99996%`, confirming transverse convolution bypasses fixed-`J` truncation on the high-energy forward patch. Conversely, `hh_to_gg_pm` retains `64.3%` wide-angle support at `alpha=1` (`21.0%` at `alpha=2.5`) and crosses to ordered mixed-species `h+g+ -> g+h+` transitions requiring explicit crossed Born inputs.
2. **Causal UHP-analytic Breit-Wigner phases vs EWS gauge shift:** For any unitary `S` with inelastic projector `P_X`, the conjugation shift operator `Delta = S^dag P_X S - P_X` is Hermitian, traceless (`Tr(Delta) = -7.63e-16`), and satisfies `Delta^2 = diag(S_in^dag S_in, S_eX^dag S_eX)` (measured residual **`7.08e-17`** on `alpha=10`, coupled `3x3, 2J=8`), giving exact symmetric eigenvalue pairs `+/- sigma_k(S_in) = +/- 0.11633, +/- 0.09941, +/- 0.09630`. Restricting `U_X(E)` to strictly causal, retarded UHP-analytic Breit-Wigner Blaschke factors `U_X(E) = (E - E0 - i Gamma/2)/(E - E0 + i Gamma/2) I_3` (`|U_X(E)| <= 1` on `Im E >= 0`, `phi'(E0) = 4/Gamma > 0`):
   - Rules out acausal negative linear phases (`beta < 0`);
   - Makes one-sided outgoing phase shifts `W S` strictly positive (`Q_left` min eig `+0.233..+0.238`);
   - Makes projected elastic-subspace expectations `P_el Q_conj P_el` shift strictly nonnegatively (`+0.238 -> +1.171`);
   - **Yet under two-sided symmetric basis conjugation `W S W^dag`, STILL drives the full coupled EWS minimum eigenvalue arbitrarily negative** (`-0.044` at `Gamma=10` to **`-11.529`** at `Gamma=0.04`, shift **`11.495`**) at fixed `S_el` (`err = 0.0`) and fixed inelastic flux.

![IR-subtracted heavy-cut dispersion convergence and causal Breit-Wigner EWS ambiguity](figures/02_escape_hatches_dispersion_ews.png)

*Figure 2.* (**a**) UV-endpoint convergence of the IR-subtracted heavy Friedrichs-Regge twice-subtracted dispersive integral on the open analyticity strip (`q^2 = 0.25`, `nu = 0.5`) versus PR #139's diverging cubic-growth massless pole toy. (**b**) Minimum EWS eigenvalues on the `alpha = 10`, coupled `3x3, 2J=8` block under strictly causal UHP-analytic Breit-Wigner inner factors: one-sided (`W S`) and elastic-projected (`P_el Q_conj P_el`) shifts remain nonnegative, while two-sided conjugation (`W S W^dag`) still produces unbounded negative shifts via the `-sigma_max(S_in)` mode of `Delta`. Vector PDF: `figures/02_escape_hatches_dispersion_ews.pdf`.

---

## Probe 4 — Independent Lean `4.36.0` Replay, +25 New Zero-Axiom Theorems, and GigaLean Pins

- **PR #139 Lean replay (`Wave56B3CrossedInelastic.lean`):** Compiles cleanly under `lean +leanprover/lean4:v4.36.0 -j1 -DwarningAsError=true` with `26` public parametric theorems (`0` ground-arithmetic filler, `3` private helpers), `0` axioms, `0` warnings, and **`26/26` live semantic mutations killed**.
- **New audit certificate (`lean/Wave56XB3Audit.lean`):** **`25` new substantive parametric Pure-`Init` theorems** (`16` private constructive helpers, `0` imports, `0` placeholders, `0` warnings, `0` ground filler, literally empty `#print axioms` on all 41 declarations, **`25/25` live semantic mutations killed**) formalizing:
  - Noncommutative `StarDiffRing` EWS one-sided and two-sided conjugation shift formulas, elastic & flux block invariance, and the `Delta^2` block spectral-square theorem (`8` theorems);
  - Constructive signed-integer (`Z`) IR-subtracted heavy-cut analyticity strip theorems for `0 < -t < 2 M^2` and massless overlap contrast (`6` theorems);
  - Twice-subtracted crossing-even dispersion remainder identity, strict positivity, evenness, monotonicity, and `c_2` shift (`5` theorems);
  - Exact K-matrix Cayley dilation unitarity, elastic contraction, strict inelastic contraction, pure-elastic biconditional, column orthogonality, and exact optical theorem `Im T_el = |T_el|^2 + |S_in|^2/4` (`6` theorems).
- **Read-only GigaLean pins (`0` VBM writes, HTTPS GET `https://api.gigalean.org/api/v1/decls`):** All `3/3` pins match PR #139's SHAs and declaration lists identically (`61` declarations total, `0` sorry, `0` axioms):
  - `leanprover-community/mathlib4`: `Mathlib/Algebra/Order/Ring/Defs.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `10` decls);
  - `ricfulop/fuzzy-null-cone-gravity`: `exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean` (`8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`, `15` decls);
  - `ricfulop/fuzzy-null-cone-gravity`: `exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean` (`8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`, `36` decls).

---

## Probe 5 — Counterfactuals, Figures, and Post-Merge Portability

- **Counterfactuals (`results/probe5.json`):** Replaying PR #139's unchanged `verdict.py` across `F0`, `F1` (Probe 2 anchors), `F2` (Probe 2 blocks), `F3` (Probe 4 Lean/pins + Probe 1 tamper kills), and `F123` (combined) returns `INVALID_FAIL_CLOSED` in **`5/5`** cases (`S1` with triangle filled and prerequisites `False` also returns `INVALID_FAIL_CLOSED`; `S2` with `elastic_norm = 999.0` reproduces the `T14` bypass to `BOUNDARY3_1LOOP_CAUSAL_UNITARY_CLOSED`).
- **Figures:** Both vector PDFs contain embedded `ArialMT` only (`pdffonts`), `0` raster image XObjects (`pdfimages -list`), vector `.svg` files, and visually inspected 300-dpi `.png` renders.
- **Custody & Portability:** Lane (`exploratory/wave56_audit_x_b3_1loop_crossed_inelastic/`) and mirror (`artifacts/wave56-audit-x-b3-1loop-crossed-inelastic-2026-12-10/`) are byte-identical (`diff -rq` exit `0`), free of `__pycache__`/`.pyc`, private host paths, forbidden ancestors (`4/4` absent via portable `git cat-file -e` + `git rev-list`), and reserved tokens, and pass `pytest -q -W error -p no:cacheprovider` (`51/51`) and `python3 -B reproduce.py --check` in lane, mirror, and a fresh disposable single-branch simulated squash clone bracketed by unrelated sibling commits before and after the squashed audit commit.
