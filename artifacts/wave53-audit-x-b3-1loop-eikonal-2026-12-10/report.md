# Wave 53 Track 2A — Independent Cross-Family Adversarial Audit of PR #108 (`W53-XB3-1LOOP-EIKONAL`)

**Audit Verdict:** `AMENDED`  
**Target Artifact:** PR #108 (`W53-B3-1LOOP-EIKONAL-A13`, commit `72004ed032c1f4650d3fb2b5a3520958078a9c41`, original builder `gpt-6.2-sol`, target verdict `BOUNDARY3_PARTIALLY_SCOPED`)  
**Independent Auditor:** `gemini-4-neon-xhigh` (cross-family adversarial reconstruction from first principles)  
**Anchor Commit:** `b50525048a8bd52d5964c599cd2cb1967f596fcb` (PR #109)  
**Task-0 Freeze Commit:** `0b6d93fd17dbdb0fd7a11415432460143e048f06` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` frozen prior to compute and preserved byte-unchanged)

---

## Executive Summary

An independent cross-family adversarial audit rebuilt all numerical, formal, and custody components of PR #108 directly from the underlying Wave 49 smeared-kernel equations, positive-argument Euler-reflection polygamma expansions, Jacobi-polynomial Wigner partial-wave projections, 130/160-digit Levin-$u$ hypergeometric evaluation with Clenshaw-Curtis and nested double-exponential tanh-sinh quadrature, and a zero-axiom Pure-`Init` Lean `4.36.0` certificate.

1. **Headline target verdict survives:** Replaying PR #108's unchanged `verdict.py` across the five pre-registered counterfactual substitutions `F0`, `F1`, `F2`, `F3`, and `F123` returns `BOUNDARY3_PARTIALLY_SCOPED` in all five cases (`5/5` unchanged). Every central numerical claim in PR #108's tables (212/220 baseline resolution, 108/52/16/52 negative-delay counts, `||S||_2 = 2493.02`, 188/517 partial-wave optical-deficit blocks, 27,620 Shapiro mass-grid cells with 200 full vs 25,920 subtracted negatives, lowest full-phase bump crossing at $\alpha = 2.07$, $\mu^2/M^2 = 1.991876 \times 10^{-6}$, A13 optical endpoints and crossings, and width-one disk amplitudes across $S \in \{64, 100, 250, 625\}$ within $1.57 \times 10^{-13}$) is independently reproduced. No decisive `REFUTED` contradiction occurred.
2. **Audit verdict is `AMENDED` due to seven material defects and scope corrections (`M1`–`M7`):**
   - **M1 (Post-squash portability defect):** `exploratory/wave53_b3_1loop_eikonal_a13/reproduce.py:49-51` runs `git diff --name-only 5687dc29 HEAD`, which fails immediately at `72004ed0` with `ValueError: Changes outside the allowed lane and mirror` because 182 files from sibling PRs #105–#107 sit between `5687dc29` and `72004ed0` (even though `git diff-tree 72004ed0` itself is strictly scoped to 126 lane+mirror files).
   - **M2 (Verifier & source-pin gaps):** `reproduce.py:68-84` hashes `git show BASE:<upstream_path>` rather than local `phase_source/*` copies, missing that `5/6` local files diverge from `source_pins.json` (`T17`); `verdict.py:31,36-37` suffers Python `bool`-as-`int` type confusion (`T06`, accepting `False` as `0` and promoting forged evidence to `BOUNDARY3_RESOLVED`) and raises an unhandled `TypeError` on string drift (`T07`); `summarize.py:163` hardcodes `certified_tree_order_optical_obstruction = False` (`T15`); and offline `reproduce.py` cannot detect coordinated payload+receipt forgery (`T14`).
   - **M3 (Off-by-one Horner bug in `phase_source/w46_amp.py:199-205` and self-consistent test defect):** `small_eps_coeffs_array` prepends `c_0 = 0`, and `for row in coefficients[::-1]:` runs down to index `0` before multiplying by `ee` a second time (`log_v = acc * ee`). This introduces an extra factor of $\varepsilon$, causing **99.99%–99.9999% relative error** on `vm1_over_xyz` across all 26 probes compared to 60-dps `mpmath` (whereas fixing the Horner slice to `k = 18..1` agrees to $7.41 \times 10^{-12}$, matching our independent Euler-reflection evaluator). PR #108's own `tests/test_replay.py:98-110` repeats the identical off-by-one bug, falsifying `report.md:99`'s claimed `6.46e-27` accuracy. Because the boundary-layer branch $|t| < 10^{-4}$ occupies a tiny measure of the $J=2$ partial-wave integral, the integrated wave shifts by only $1.86 \times 10^{-12}$ to $7.52 \times 10^{-12}$ and the optical root by $1.24 \times 10^{-13}$ to $7.56 \times 10^{-12}$ — **precisely explaining PR #108's $5.81 \times 10^{-12}$ residual at $\alpha = 1000.5$** where our exact solver achieves $7.77 \times 10^{-16}$.
   - **M4 (All 8 unresolved $\alpha = 2.5$ anchors resolve cleanly):** Refining the 8 unresolved anchors (`alpha = 2.5`, `M in {0.45, sqrt(0.4)}`, `b/R_s in {1, 2, 5, 10}`) to `10,176` and `20,352` radial nodes at spectral order `s = 64` resolves `8/8` to $1.68 \times 10^{-14}$. Isolating `r`-refinement (`5088 -> 10176` at fixed `s = 32`: $1.05 \times 10^{-14}$) vs `s`-refinement (`s = 32 -> 64` at fixed `5088`: $2.89 \times 10^{-9}$) proves the `1.885e-6` drift was pure spectral-order truncation (`s = 16 -> 32`), not a pole or cusp. All 220 anchors resolve, updating negative-delay counts from `108/52/16/52/52` to `116/60/20/60/60` and symmetric-prefactor norm excess from `72` to `80`.
   - **M5 (Algebraic A13 level-cutoff tail at low $\alpha$):** Extending level cutoffs to $4\lceil\alpha\rceil, 8\lceil\alpha\rceil, 16\lceil\alpha\rceil$ at $\alpha = 21.895133$ reveals a slowly decaying algebraic truncation tail (`3.9385%` for $1n\to 2n$, `1.2429%` for $2n\to 4n$, `0.4884%` for $4n\to 8n$, `0.2070%` for $8n\to 16n$), verified against 50-dps `mpmath` to $4.01 \times 10^{-13}$ (`c2_n`) and $1.34 \times 10^{-15}$ ($\tau$). For $\alpha \ge 124.83$, all cutoff shifts collapse below $10^{-12}$.
   - **M6 ($S = 1600$ disk probe resolves `[250, 625]` secant overshoots as transients):** Extending the width-one 5-point KLT disk amplitude to $S = 1600$ at 160 dps on displaced contours `-0.15i` (drift $9.77 \times 10^{-18}$) and `-0.20i` (drift $7.77 \times 10^{-21}$, contour agreement `0.00` in float64) shows **all five sectors decay cleanly below secant `2.0`** on `[625, 1600]`: `hhhhh = 1.8003`, `hhh_gg = 1.8176`, `hhh_psipsi = 1.8262`, `hh_g_psipsi = 1.3798`, `hh_g_psipsi_central_fermion = 1.1567`.
   - **M7 (Lean semantic strength):** While all 36 PR #108 theorems compile cleanly with zero axioms and 36/36 live mutations killed, `25/36` are ground arithmetic constants (`15`) or trivial core identities (`10`), leaving `11/36` substantive parametric theorems and zero coverage of the `w46_amp` Horner loop or Hermitian Gram PSD. Our new `Wave53XB3Audit.lean` adds `25/25` substantive parametric zero-axiom Pure-`Init` theorems (`25/25` live mutations killed), including formal proofs of the exact Horner bug.

---

## Probe 1 — Custody, Post-Merge Portability, and 17-Fixture Tamper Audit

### 1.1 Fresh Single-Branch Clone at `72004ed0`

Testing PR #108 inside a clean single-branch clone at `72004ed032c1f4650d3fb2b5a3520958078a9c41` (`results/probe1.json`):

| Check at `72004ed0` | Outcome | Exact Finding |
| --- | --- | --- |
| `reproduce.py --check` | **FAIL** (`rc = 1`) | `exploratory/wave53_b3_1loop_eikonal_a13/reproduce.py:49-51` raises `ValueError: Changes outside the allowed lane and mirror` (4 commits / 182 outside files from PRs #105–#107 sit between `5687dc29` and `72004ed0`) |
| `pytest -W error -p no:cacheprovider` | **PASS** (`rc = 0`) | `30 passed in 1.65s` |
| `git diff-tree 72004ed0` | **PASS** | `126/126` touched files lie strictly inside PR #108's lane and mirror (`0` outside files) |
| Non-diff integrity checks | **PASS** | `62` manifest hashes, mirror parity, `4/4` forbidden ancestors absent, zero banned tokens / private paths / bytecode, `3` Spark run receipts / `10` payloads, `36/36` Lean strict compile + live mutations, `4` Arial embedded vector PDFs (`0` raster images) |
| Isolated `5687dc29`-parented sandbox | **PASS** (`rc = 0`) | `reproduce.py --check` prints `BOUNDARY3_PARTIALLY_SCOPED` once sibling PRs are absent |

### 1.2 Adversarial Tamper and Forgery Matrix (`T01`–`T17`)

| ID | Entry Point | Tamper / Forgery Fixture | Result | Security Interpretation |
| --- | --- | --- | --- | --- |
| `T01` | `verdict.py:classify` | Forged all-true evidence dict | **ACCEPTED** -> `BOUNDARY3_RESOLVED` | Pure decision function trusts caller dict |
| `T02` | `verdict.py:classify` | Forged `certified_tree_order_optical_obstruction=True` | **ACCEPTED** -> `BOUNDARY3_OBSTRUCTED` | Pure decision function trusts caller flag |
| `T03` | `verdict.py:classify` | `disk.worst_mesh_drift = 1e-10` (exact boundary) | **REJECTED** -> `PARTIALLY_SCOPED` | Strict `< 1e-10` enforced |
| `T04` | `verdict.py:classify` | `disk.worst_mesh_drift = -1e-12` (negative drift) | **REJECTED** -> `PARTIALLY_SCOPED` | `0 <= drift` enforced |
| `T05` | `verdict.py:classify` | `disk.worst_mesh_drift = NaN` | **REJECTED** -> `PARTIALLY_SCOPED` | `NaN` comparison evaluates `False` |
| `T06` | `verdict.py:classify` | **`bool` `False` for drift & failure counts** | **ACCEPTED** -> `BOUNDARY3_RESOLVED` | **Type-confusion bug** (`0 <= False < 1e-10` and `False == 0`) |
| `T07` | `verdict.py:classify` | String `"5e-11"` for `worst_mesh_drift` | **CRASH** (`TypeError`) | Unhandled exception instead of `INVALID`/guard |
| `T08` | `verdict.py:classify` | `resolved_negative_delays = -5` on supported loop | Falls back -> `PARTIALLY_SCOPED` | Negative count skips `> 0` obstruction check |
| `T09` | `reproduce.py --check` | Forged `verdict.json` without manifest update | **REJECTED** (`rc = 1`) | Caught by SHA-256 inventory check |
| `T10` | `reproduce.py --check` | Forged `verdict.json` with recomputed manifest | **REJECTED** (`rc = 1`) | Caught by `summarize.build()` replay |
| `T11` | `reproduce.py --check` | Mutated `summary.json` drift + recomputed manifest | **REJECTED** (`rc = 1`) | Caught by `summarize.build()` replay |
| `T12` | `reproduce.py --check` | Forged `lean.json` (`theorem_count=99`) + manifest | **REJECTED** (`rc = 1`) | Caught by live Lean compile & mutation replay |
| `T13` | `reproduce.py --check` | Corrupted Spark completion digest + manifest | **REJECTED** (`rc = 1`) | Caught by receipt-vs-payload SHA-256 check |
| `T14` | `reproduce.py --check` | Coordinated forgery of `disk.json` + receipt + summary + manifest | **ACCEPTED** (`rc = 0`) | Offline trust boundary (requires external compute log) |
| `T15` | `reproduce.py --check` | Coordinated forgery inflating `cuts.json` `tree_im_max = 1e6` | **ACCEPTED** (`rc = 0`) | `summarize.py:163` hardcodes obstruction flag `False` |
| `T16` | `harvest.py:decode` | Corrupted stdout `CHUNK` SHA-256 digest | **REJECTED** (`ValueError`) | Chunk-level transport integrity enforced |
| `T17` | `reproduce.py` pins | Local `phase_source/*` vs `source_pins.json` | **BYPASSED** (`5/6` differ) | `reproduce.py:68-84` hashes `git show BASE:...`, not local copies |

---

## Probe 2 — Independent 1-Loop Cuts, Angular Sewing, and Unresolved-Anchor Stress Test

Using an independent implementation (`indep_kernel.py` + `probe2_eikonal_sewing.py`, built directly from the smeared kernel with interior Clenshaw-Curtis Stieltjes integration, 50-dps `mpmath` Taylor derivatives for `S_box`, and Jacobi-polynomial Wigner $d^J_{m,m'}$ projections, zero imports from PR #108) executed on `spark-0808`:

### 2.1 Baseline `1344/5088` Verification and `10,176/20,352` Unresolved-Anchor Resolution

| Cut Convention | PR #108 (`212/220`) Neg. Delays | Audit (`212/220`) Neg. Delays | Audit Refined (`220/220`) Neg. Delays | PR #108 / Audit (`212`) Norm Excess | Audit Refined (`220`) Norm Excess | Ref. Delay ($\alpha=1000, M=\sqrt{0.4}, b=10 R_s$) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `planar_s_exponent` | 108 | 108 | **116** | 80 / 80 | 80 | `-2149600.423574` |
| `inherited_w50` | 52 | 52 | **60** | 60 / 60 | 60 | `-516.875232` |
| `symmetric_exponent` | 52 | 52 | **60** | 60 / 60 | 60 | `-517.513222` |
| `optical_gram_control` | 52 | 52 | **60** | 0 / 0 | 0 | `-517.513222` |
| `symmetric_prefactor` | 16 | 16 | **20** | 72 / 72 | **80** | `+19.726151` |

- **Unresolved-anchor convergence diagnostic (`alpha = 2.5`, 8 anchors):**
  - `1344 (s=16) -> 5088 (s=32)`: max box drift `1.885176e-6` (`0/8` pass `< 1e-6`, reproducing PR #108's `212/220`).
  - `5088 (s=32) -> 5088 (s=64)` (pure spectral refinement): max box drift `2.893871e-9` (`8/8` pass).
  - `5088 (s=32) -> 10176 (s=32)` (pure radial refinement): max box drift `1.047676e-14` (`8/8` pass).
  - `10176 (s=64) -> 20352 (s=64)` (joint ultra-fine verification): max box drift **`1.679357e-14`** (`8/8` pass).
  - **Diagnosis:** No unlogged pole or cusp exists at $\alpha = 2.5$; the `1.885e-6` drift was solely spectral-order truncation ($s = 16 \to 32$) of the smeared UV spectral integral.

### 2.2 Partial-Wave Sewing and Tree-Order Optical-Obstruction Audit

- **Full-angle partial-wave sewing (`2J <= 12`, `517` blocks):** Independently confirmed `||S||_2 = 2493.0185798162` at the symmetric-prefactor reference point, `188/517` optical-deficit blocks, and worst deficit `-238667.0814186127` at $(\alpha=1000, \text{hg\_pp}, 2J=2)$.
- **Tree-order imaginary sign audit:** Across all `212` baseline anchors (and all `8` refined $\alpha=2.5$ anchors), **`0` anchors have $\operatorname{Im}\delta_0 < 0$** (`min = 0.0`, `max = 1.715176096378`), and across all `517` angular partial-wave blocks, **`0` blocks have $\operatorname{Im} A_J < 0$** (`267/517` strictly positive). The non-zero tree imaginary part is strictly absorptive (heavy smeared-kernel intermediate cuts in an open system), so PR #108's `certified_tree_order_optical_obstruction = False` is physically justified under the open-system convention — though sensitivity counterfactual `S2` confirms that interpreting it in a closed 2-body state space flips PR #108's verdict to `BOUNDARY3_OBSTRUCTED`, and `summarize.py:163` should compute the sign check dynamically instead of hardcoding `False`.

![Unresolved alpha=2.5 convergence ladder and 212 vs 220 negative-delay counts](figures/01_unresolved_anchors_and_sewing.png)

*Figure 1.* (**a**) Independent convergence ladder across the 8 unresolved $\alpha=2.5$ anchors showing pure radial refinement at fixed $s=32$ drops immediately to $1.05\times 10^{-14}$ while joint `10176(s64) -> 20352(s64)` achieves $1.68\times 10^{-14}$. (**b**) Negative-delay counts across the 5 cut conventions comparing PR #108 (`212/220`) against the fully resolved `220/220` grid. Vector PDF: `figures/01_unresolved_anchors_and_sewing.pdf`.

---

## Probe 3 — Independent A7 Shapiro Scan, `w46_amp.py` Horner Bug, and A13 Cutoff Audit

### 3.1 A7 Shapiro Mass-Grid Sensitivity

- Independently reconstructed all **27,620** mass-grid cells (`results/probe3_shapiro.json`): **`200`** full-phase negative cells vs **`25,920`** Shapiro-subtracted negative cells (`0/1,625` full vs `1,525/1,625` subtracted at $\mu^2/M^2 = 10^{-12}$; worst full delay `-0.142014142889` at `(2.08, sqrt(0.4), 10)`; worst subtracted delay `-2.310727178536` at `(1000, 0.45, 1)`).
- Independently solved the 19 full-phase bump crossings for $\alpha \in [1.98, 2.16]$ (`results/probe3_bump_roots.json`), reproducing the minimum at **$\alpha = 2.07$**, **$\mu^2/M^2 = 1.991875949745 \times 10^{-6}$**, finite-difference bracket `[1.991830247684e-6, 1.991921652846e-6]`.

### 3.2 Discovery of the Off-by-One Horner Bug in `phase_source/w46_amp.py:199-205`

Inspecting PR #108's `small_eps_coeffs_array` and `vm1_over_xyz` against 60-dps `mpmath` across all 26 test probes (`8` from PR #108 + `18` across $\alpha \in \{10.5, 21.895, 124.831, 453.455, 1000.5, 10000\}$):

- **Root cause:** `small_eps_coeffs_array` sets `out[0] = 0.0` (so `out[k] = c_k` for $k = 1, \dots, 18$). The loop `for row in coefficients[::-1]: acc = acc * ee + row` therefore includes `row = out[0] = 0.0`, multiplying the result by `ee` once inside the loop, and the following line `log_v = acc * ee` multiplies by `ee` a **second** time.
- **Pointwise impact:** Across all 26 probes, PR #108's `w46_amp.py` has relative error **`0.9998999` to `0.9999995`** ($\approx 100\%$ error; ratio `buggy / exact ≈ eps`). Fixing the slice to `coefficients[:0:-1]` immediately reduces the worst relative error across all 26 probes to **`7.405 \times 10^{-12}`**, matching our independent Euler-reflection evaluator (`7.405 \times 10^{-12}`).
- **Test defect:** PR #108's `tests/test_replay.py:98-110` repeats the identical `c_0 = 0` plus `acc * ee` double multiplication in its reference check, producing a false `6.46e-27` agreement reported in `report.md:99`.
- **Integrated A13 impact:** Because the small-$\varepsilon$ branch only triggers for $|t| < 10^{-4}$ near the forward/backward integration endpoints, simulating the buggy branch inside the exact A13 solver shifts $J=2$ partial waves by $1.86\times 10^{-12}$ to $7.52\times 10^{-12}$ and shifts optical roots by $1.24\times 10^{-13}$ to $7.56\times 10^{-12}$. At $\alpha = 1000.5$, the buggy branch shifts the optical root by **`5.8079 \times 10^{-12}`** — matching PR #108's reported `5.81e-12` residual vs W50, whereas our exact solver hits **`7.7716 \times 10^{-16}`**!

### 3.3 High-Precision A13 Optical Curve and Level-Cutoff Audit

| $\alpha$ | Exact Root at $2n$ (GeV) | Shift $1n \to 2n$ | Shift $2n \to 4n$ | Buggy Horner Root Shift (at $2n$) |
| ---: | ---: | ---: | ---: | ---: |
| `10.5` | `5.3000631154e+17` | `3.3501%` | `1.0884%` | `1.24e-13` |
| `21.895133` | `3.5696988144e+17` | `3.9385%` | **`1.2429%`** (`0.4884%` $4n\to 8n$, `0.2070%` $8n\to 16n$) | `1.71e-13` |
| `124.830601` | `3.9890272958e+16` | `7.13e-13` | `2.08e-13` | `5.38e-12` |
| `453.455087` | `1.6789000000e+16` | `3.69e-14` | `1.10e-14` | `5.28e-12` |
| `1000.5` | `1.0492224237e+16` | `1.01e-14` | `3.62e-15` | **`5.81e-12`** |
| `10000.0` | `2.8760398370e+15` | `1.74e-15` | `5.22e-16` | `7.56e-12` |

All W292 (`0.0187333857`) and W411 (`0.0186860336`) flip thresholds and all 5 eikonal crossings (`0.01, 0.1, 0.5, 1.0, 2.0`) are independently reproduced, and `c2_n` / $\tau_n$ agree with 50-dps `mpmath` to $4.01 \times 10^{-13}$ and $1.34 \times 10^{-15}$.

![w46_amp Horner bug relative errors and A13 cutoff tail](figures/02_w46_horner_bug_and_a13_cutoffs.png)

*Figure 2.* (**a**) Relative error of `vm1_over_xyz` vs 60-dps `mpmath` across all 26 probes showing PR #108's $\approx 100\%$ off-by-one Horner error vs fixed digamma/Hurwitz and independent Euler reflection ($\le 7.41 \times 10^{-12}$). (**b**) A13 optical-root level-cutoff shifts ($1n\to 2n\to 4n\to 8n\to 16n$) alongside the buggy Horner root shift across $\alpha \in [10.5, 10^4]$. Vector PDF: `figures/02_w46_horner_bug_and_a13_cutoffs.pdf`.

---

## Probe 4 — Independent Tanh-Sinh & Clenshaw-Curtis Disk Quadrature and $S = 1600$ Probe

Using an independent 130-dps ($S \le 625$) and 160-dps ($S = 1600$) Levin-$u$ ${}_3F_2(1)$ evaluator (`probe4_disk_tanhsinh.py`) paired with half-panel-reusing Clenshaw-Curtis (`N = 16`, 17/33 nodes) on the real contour and nested global double-exponential tanh-sinh quadrature on two displaced parabolic contours (peaks `-0.15i` and `-0.20i`), executed on `spark-0808`:

| Energy $S$ | Real CC17 Local-Sum Drift | Tanh-Sinh `-0.15i` Drift | Tanh-Sinh `-0.20i` Drift | Max 3-Contour Diff | Max Rel. Diff vs PR #108 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `64` | `7.56e-11` | `3.83e-11` | `1.29e-13` | `2.21e-15` | `2.98e-15` |
| `100` | `7.58e-11` | `5.07e-11` | `6.72e-14` | `2.75e-14` | `2.77e-14` |
| `250` | `4.62e-11` | `4.56e-19` | `1.36e-12` | `4.11e-15` | `4.08e-15` |
| `625` | `5.08e-11` | `3.71e-11` | `8.03e-13` | `2.71e-15` | `1.57e-13` |
| **`1600`** | — (displaced pair) | **`9.77e-18`** | **`7.77e-21`** | **`0.00`** (`-0.15i` vs `-0.20i`) | — (new audit energy) |

### Integrated Secant Slopes $\Delta \ln |A| / \Delta \ln S$ Across `[64, 1600]`

| Sector | `[64, 100]` | `[100, 250]` | `[250, 625]` | **`[625, 1600]`** | Decays Below `2.0`? |
| --- | ---: | ---: | ---: | ---: | :---: |
| `hhhhh` | `6.4650` | `2.5125` | `1.9889` | **`1.8003`** | Yes |
| `hhh_gg` | `6.5356` | `2.5608` | `2.0174` | **`1.8176`** | Yes |
| `hhh_psipsi` | `6.5681` | `2.5831` | `2.0314` | **`1.8262`** | Yes |
| `hh_g_psipsi` | `6.2669` | `2.2241` | `1.6194` | **`1.3798`** | Yes |
| `hh_g_psipsi_central_fermion` | `6.1156` | `2.0446` | `1.4126` | **`1.1567`** | Yes |

All `12/15` integrated overshoots across `[64, 625]` are confirmed, and the new $S = 1600$ evaluation settles PR #108's open question: the `2.017` (`hhh_gg`) and `2.031` (`hhh_psipsi`) overshoots on `[250, 625]` are pre-asymptotic finite-energy transients that decay cleanly below `2.0` (`1.800`–`1.826`) on `[625, 1600]`.

![Width-one disk secant decay to S=1600 and three-contour precision audit](figures/03_disk_s1600_secant_decay.png)

*Figure 3.* (**a**) Integrated secant slopes across all 5 disk sectors from $S = 64$ through $S = 1600$, demonstrating decay below the asymptotic threshold `2.0` on `[625, 1600]`. (**b**) Quadrature drifts, 3-contour agreement, and discrepancy vs PR #108 across all 5 energies. Vector PDF: `figures/03_disk_s1600_secant_decay.pdf`.

---

## Probe 5 — Independent Pure-`Init` Lean `4.36.0` Audit and Read-Only GigaLean Verification

1. **PR #108 Lean Replay (`exploratory/wave53_b3_1loop_eikonal_a13/lean/Wave53B3Eikonal.lean`):**
   - `36/36` theorems pass `lean -j1 -DwarningAsError=true` with `0` imports, `0` sorry, `0` warnings, empty `#print axioms`, and `36/36` live semantic mutations killed.
   - Semantic substance audit (`results/probe5.json`): **`15` ground arithmetic constants** (`decide` on fixed numerals), **`10` trivial core identities** (e.g., `Nat.le_trans`, `Nat.add_assoc`, `rfl`), and **`11` substantive parametric theorems**. None formalizes the `w46_amp.py` Horner loop or Hermitian matrix Gram PSD.
2. **New Independent Audit Lean Certificate (`lean/Wave53XB3Audit.lean`):**
   - **`25/25` substantive parametric theorems** using constructive `Nat` and Grothendieck signed pairs `SInt` (`0` imports, `0` sorry, `0` warnings under `lean -j1 -DwarningAsError=true`, **empty `#print axioms` on all 25 theorems and all 25 counterexamples**, **`25/25` (`100%`) live semantic mutations killed**).
   - Formally proves $2\times 2$ and $3\times 3$ Hermitian Gram PSD and inelastic recovery (`gram2_diag_decomp`, `gram2_det_identity`, `gram2_quadratic_form_identity`, `gram3_inelastic_recovery`, `gram3_frobenius_decomp`), universal partial-wave $S$-matrix unitarity (`smatrix_unitarity_exact_identity`, `smatrix_contractive_iff_optical`), Shapiro subtraction additivity/monotonicity (`shapiro_subtraction_additive`, `shapiro_positive_shift_monotone`, `fd_upper_bound_certifies_negative`), **PR #108's exact Horner off-by-one bug** (`horner_zero_prefix_extra_factor`, `horner_double_mul_error`), telescoping upward recurrence (`telescoping_shifted_sum`), nested quadrature halving & local-sum triangle inequality (`nested_trapezoid_halving_exact`, `local_sum_dominates_signed_drift`), parabolic contour fixation, secant chaining & decay below `2`, and 4-state audit verdict precedence.
3. **Read-Only GigaLean Verification (`https://api.gigalean.org`, `0` VBM writes):**
   - Audited `2026-12-10T18:19:50Z` (corpus: `2,724,908` Lean 4 files across `1,191` repositories). All `3/3` cited cross-references (`mathlib4`, `Wave49.lean`, `PhotonControlAudit.lean`) resolve with `0` sorry and `0` custom axioms (all three live repo HEAD SHAs have advanced beyond PR #108's pinned SHAs while all cited declarations remain intact). Read-only dry-run static audit (`POST /api/v1/audit-lean`) confirmed `0` sorry / `0` axioms on both `Wave53B3Eikonal.lean` and `Wave53XB3Audit.lean`.

![A7 Shapiro bump crossing curve and Lean/tamper audit summary](figures/04_shapiro_and_audit_summary.png)

*Figure 4.* (**a**) Independent A7 full-phase bump crossing $\mu^2/M^2(\alpha)$ for $\alpha \in [1.98, 2.16]$ with FD bracket envelope and minimum at $\alpha = 2.07$. (**b**) Pure-`Init` Lean `4.36.0` semantic substance comparison (`36` PR #108 vs `25` independent zero-axiom parametric theorems) and Probe 1 tamper audit breakdown (`17` fixtures). Vector PDF: `figures/04_shapiro_and_audit_summary.pdf`.

---

## Counterfactual Replay & Authorized Spark Compute Ledger (`$0` Paid Spend)

### Counterfactual Replay of PR #108's Unchanged `verdict.py`

| Case | Substituted Audit Quantities | PR #108 `verdict.py` Output |
| --- | --- | --- |
| `F0` | Archived PR #108 baseline evidence | `BOUNDARY3_PARTIALLY_SCOPED` |
| `F1` | Probe 2 loop + tree optical flag | `BOUNDARY3_PARTIALLY_SCOPED` |
| `F2` | Probe 3 Shapiro + A13 species map | `BOUNDARY3_PARTIALLY_SCOPED` |
| `F3` | Probe 4 independent disk (`[64, 100, 250, 625]`, drift `7.58e-11`) | `BOUNDARY3_PARTIALLY_SCOPED` |
| `F123` | Joint substitution of Probes 2 + 3 + 4 | `BOUNDARY3_PARTIALLY_SCOPED` |
| `S1` (sensitivity) | Upgrade `resolved_anchors = 220` (`10176/20352 s=64`) | `BOUNDARY3_PARTIALLY_SCOPED` |
| `S2` (sensitivity) | Closed 2-body reading (`certified_tree_order_optical_obstruction = True`) | `BOUNDARY3_OBSTRUCTED` |
| `S3` (sensitivity) | Extended disk energy list `[64, 100, 250, 625, 1600]` | `BOUNDARY3_PARTIALLY_SCOPED` |

### Spark Compute Receipts (`spark-0808`, `aarch64`, Slim Base `1f63a926`, `$0` Spend)

| Workload | Run ID | Snapshot Commit | Gzip Snapshot | Workers / Threads | Peak RSS | Wall Time | Receipt |
| --- | --- | --- | ---: | :---: | ---: | ---: | --- |
| `probes2_3` | `8170e81d-d0f5-4f0f-bf01-1e69d6e1f8c0` | `9931a56b6b7f` | `44,491 B` | `3` / `2,2` | `502.1 MB` | `295.4 s` | `results/run_probes2_3.json` |
| `probe4_disk` | `9b0ce492-21c9-4cc5-acc7-4f064e30226b` | `be41bae0319d` | `44,404 B` | `3` / `2,2` | `190.7 MB` | `995.3 s` | `results/run_probe4_disk.json` |
| `probe3_a13_only` | `aa760891-102a-4ec8-8148-16d4538a659d` | `52bf970a64c2` | `44,573 B` | `3` / `2,2` | `169.5 MB` | `106.0 s` | `results/run_probe3_a13_only.json` |

*Note:* `run_probe3_a13_only.json` (`aa760891`, exact $x=0,n$ Clenshaw-Curtis `c2_n` limits verified to $4.01\times 10^{-13}$ against 50-dps `mpmath`) is the authoritative receipt for `results/probe3_a13.json`, superseding the earlier `probe3_a13` payload from `8170e81d` while all five other `8170e81d` payloads (`probe2_cuts`, `probe2_unresolved`, `probe2_angular`, `probe3_shapiro`, `probe3_bump_roots`) remain directly verified against `run_probes2_3.json`. All three runs satisfied `MemAvailable >= 117 GB`, `RSS <= 2,500 MB`, `archive_gzip_bytes < 2.5 MB`, and `spend_usd = 0`.
