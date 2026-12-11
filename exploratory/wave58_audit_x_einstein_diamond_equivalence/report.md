# Wave 58 Track 3A | Independent Cross-Family Adversarial Audit of PR 150

**Audit Verdict: AMENDED.** This independent zero-import cross-family audit (`gemini-4-neon-xhigh`) evaluates PR 150 (`exploratory/wave58_einstein_diamond_equivalence_relational/`, commit `f1f59cb8db1f9e1e2bd6727f11dfa33cc76028e6`, target verdict `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`) strictly on local CPU at $0 paid compute spend, zero remote launches, and zero GigaLean VBM writes.

All five core claims supporting PR 150's headline verdict (`EINSTEIN_DIAMOND_PARTIALLY_CLOSED`) survive independent zero-import reconstruction and counterfactual replay (`F0..F123` all yield `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`; fresh non-shallow replay passes `35/35` pytest and `reproduce.py --check`; all `30/30` target Lean theorems survive `30/30` live kernel-checked semantic mutations; all `4/4` live read-only GigaLean pins verify `111` declarations with `0` axioms and `0` sorries). However, the audit establishes concrete **verifier hardening gaps** and **numerical and physical scope amendments** that prevent a `VERIFIED` rating and require the frozen Task-0 gate verdict **`AMENDED`**.

---

## Executive Summary of Five Adversarial Probes

| Probe | Scope | Outcome | Key Quantitative Finding |
|---|---|---|---|
| Probe 1 | Fresh-clone replay & 30-fixture hostile tamper suite | Pass (Hardening Gap) | Fresh non-shallow clone passes `35/35` pytest + `reproduce.py --check`. Strict `reproduce.py` rejects `30/30`; standalone `verdict.py` rejects `15/30` and accepts `15/30` (including `independent_regulators=False`); forged `inputs/literature.json` bypasses semantic checks (`26/30`). |
| Probe 2 | Independent D1 RNC rebuild, anisotropic/Weyl & discrete `SU(2)_k` stress tests | Pass (Scope Amendment) | Exact RNC `(-2/45, -1/15)` and Bianchi `1/4` confirmed; `0.0` diff on Einstein-static/de Sitter; anisotropic Bianchi I matches `+1/45`; pure-Weyl Kasner confirms `0` at $O(L^4)$ (`-1.16e-10`) and nonzero `+(1/756) E^2 L^4` at $O(L^6)$ (slope `4.0008` in $\delta A/A_0$, i.e. `6.0008` in $\delta A$). `SU(2)_64` loss/gain `-2.72277%` / `+2.79898%`; PR 150 mixes float64 into 45-dps `mpmath` at `k=16384` (`1.73e-4` rel err). Regulators `R1..R4` and `k_cav/k_IH = 0.860796` distinct. |
| Probe 3 | Independent D2 INV-1/boost rebuild & co-dressed observer stress tests | Pass (Scope Amendment) | Reproduces `480`-dim slab, `1.01338e+5`, `2.05959e+5`, `1.33418`, `1.000000` (`7.07e-16` shared diff). Exposes PR 150 `sinh(h)/h - 1` float64 cancellation (`2.43e-4` at `2^23`, `8.81%` at `2^27`) and `8.58%` `|Delta omega|<=2` truncation understatement (`1.368e-6` vs `1.486e-6`). Co-dressing does NOT evade Paper VI: `K_obs(q+omega)` differs by `9.82%` (`j=4`) / `23.09%` (`j=6`), `q>=0` projection explodes `1.35e-6 -> 1.05e+6`, and exact full operator norm grows as $O(K^2)$ (`5.25e8 -> 8.19e9` for `K=64..256`). |
| Probe 4 | Complete 30/30 target Lean mutations + 26 new Lean theorems + 4 live GigaLean pins | Pass (Hardening Gap) | PR 150 only tested `5/30` Lean mutations (`83.3%` uncovered). We kill `30/30` target mutations + build `26/26` new zero-axiom Pure-`Init` theorems (`26/26` mutations killed, `0` imports/sorry/axioms/warnings/decide) on Lean 4.36.0 and verify `4/4` live GigaLean HTTPS GET pins (`111` declarations, `0` VBM writes). |
| Probe 5 | Counterfactuals `F0..F123`, 2 Arial vector figures & triple replay | Pass (`AMENDED`) | `F0, F1, F2, F3, F123` all yield `EINSTEIN_DIAMOND_PARTIALLY_CLOSED` under PR 150 `verdict.py`. Frozen audit gate classifies disk `results/evidence.json` directly as `AMENDED`. 2 Arial-only zero-raster PDF/SVG + 300-dpi PNG figures pass triple replay in lane, mirror, and simulated squash clone. |

---

## Probe 1 | Fresh-Clone Replay and 30-Fixture Hostile Tamper Suite

In a disposable non-shallow clone (`is_shallow = false`) checked out at commit `f1f59cb8db1f9e1e2bd6727f11dfa33cc76028e6`, PR 150 passes `35/35` pytest (`PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider`, exit 0) and `python3 -B reproduce.py --check` (exit 0). The clone is removed immediately after replay.

We execute **30** hostile tamper fixtures (`probe1_tamper.py`) in isolated temporary copies against both PR 150's standalone `verdict.py` classifier and its `reproduce.py` verification boundary:

- **Groups A and B (15 fixtures: bool/int/float coercion and strict JSON wire hostility on `evidence.json`):** PR 150's standalone `verdict.py` cleanly rejects **15/15** (`bool` as `int` or `float`, `0 == False`, `0.0 == False`, `1 == True`, `NaN`, `Infinity`, `-Infinity`, `1e999`, plain and unicode-escaped duplicate keys, extra top-level and nested undeclared keys).
- **Group C (7 fixtures: broken Lean, GigaLean pin, figure, and verdict archive certificates):** Standalone `verdict.py` **accepts 7/7** as `EINSTEIN_DIAMOND_PARTIALLY_CLOSED` because PR 150's `evidence_schema` omits Lean, GigaLean pin, figure, and archive digest fields entirely. Strict `reproduce.py` rejects `7/7` via its hardcoded `INVENTORY_SHA` and archive checks.
- **Group D (8 fixtures: unpicked JSON subfields, provenance tampering, and logical gate leaks):** Standalone `verdict.py` **accepts 8/8** as `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`. Crucially, two fixtures mutate **`results/evidence.json` itself** and expose a **logical gate leak** in PR 150's `verdict.py` line 79 (`if (d["local_derivation"] and d["independent_regulators"]) or any(passes.values()): return PART`):
  1. Setting `diamond.independent_regulators = False` (regulator conflation) still yields `EINSTEIN_DIAMOND_PARTIALLY_CLOSED` instead of `INVALID_FAIL_CLOSED` or obstructing, because `passes["factorized"]` overrides it.
  2. Setting all four `diamond` booleans to `False` still yields `EINSTEIN_DIAMOND_PARTIALLY_CLOSED` solely on the factorized control, even though `design_gate.json` specifies that an independent-clock control cannot substitute for D2 closure.
  3. Under a semantic build-time check (regenerated `inventory.json`), replacing all 7 entries of `inputs/literature.json` with forged `FAKE-0000.00000` records passes `reproduce.py`'s literature schema check (`len == 7`, non-empty strings) without error.

**Verdict impact:** Triggers `verifier_hardening_gap = True`.

---

## Probe 2 | Independent D1 Causal-Diamond Rebuild and Weyl/Discrete Stress Test

From first principles in 4D Riemann normal coordinates with signature `(-+++)`, flat waist area $A_0 = 4\pi L^2$, and flat 4-volume $V_{4,0} = 2\pi L^4 / 3$, we derive without assuming homogeneity or isotropy:

$$\frac{\delta_g A}{A_0} = -\frac{L^2}{18} R, \qquad \frac{\delta_g V_4}{V_{4,0}} = L^2\left(\frac{2}{15} R_{uu} - \frac{1}{45} R\right), \qquad \delta A|_{V_4} = -\frac{4\pi L^4}{15}\left(R_{uu} + \frac{2}{3} R\right).$$

The $R_{uu}$ term cancels identically in $\delta_g A / A_0$, and every linear Weyl component $C_{abcd}$ vanishes upon $S^2$ spherical averaging because $\delta^{ij} C_{0i0j} = 0$. The contracted Bianchi identity gives $(1/2 - 1/4) \partial_b R = -(1/4)(8\pi G)\partial_b T$ (`bianchi_coefficient = 1/4`).

We verify this independently across four exact spacetimes (`probe2_d1_diamond.py`):

1. **Einstein static ($R = 6\kappa, R_{uu} = 0$) and de Sitter ($R = 12\kappa, R_{uu} = -3\kappa$):** Exact closed-form antiderivatives cross-checked against 80-dps `mpmath` quadrature reproduce PR 150's coefficients `-4/15` (`-0.2666666603` at $\kappa L^2 = 10^{-6}$) and `-1/3` (`-0.3333333056`) with `0.0` maximum float difference across all 4 benchmark `(background, radius)` points.
2. **Anisotropic non-vacuum Bianchi I control ($a_1 = \cosh(\sqrt{\kappa} t)$, $a_2 = \cos(\sqrt{\kappa} t)$):** Has simultaneously nonzero $R = -2\kappa$, $R_{uu} = +\kappa$, and electric Weyl tensor $E_{ij} = \operatorname{diag}(-2/3, 1/3, 1/3)\kappa$. Direct Gauss-Legendre null-cone integration measures `0.022222547` at $\kappa L^2 = 10^{-5}$ against exact prediction `+1/45 = 0.022222222` (abs error `3.25e-7`, scaling cleanly linearly with $\kappa L^2$), confirming the leading formula without isotropy.
3. **Ricci-flat pure-Weyl Kasner vacuum ($a_1 = (1 + \epsilon t)^{-1/3}$, $a_2 = (1 + \epsilon t)^{2/3}$):** Satisfies $R_{ab} \equiv 0$, $R \equiv 0$ everywhere with $E_{ij} E^{ij} = (8/27)\epsilon^4$ and Kretschmann $K = (64/27)\epsilon^4$. Exact axisymmetric null-cone intersection and divergence-theorem 4-volume integration across $\epsilon L \in \{0.02, 0.04, 0.08, 0.12\}$ prove:
   - The $O(L^4)$ area deficit ($O(\epsilon^2 L^2)$ in $\delta A|_{V_4}/A_0$) vanishes identically (Richardson limit `-1.16e-10`).
   - The $O(L^6)$ area deficit ($O(\epsilon^4 L^4)$ in $\delta A|_{V_4}/A_0$) is **strictly nonzero**, with log-log secants `[4.0008, 4.0032, 4.0091]` in $\delta A|_{V_4}/A_0$ (i.e. `[6.0008, 6.0032, 6.0091]` in $\delta A|_{V_4}$) and Richardson coefficient `+0.001322742 E_{ij} E^{ij} L^4` ($\approx +1/756 \, E_{ij} E^{ij} L^4$, i.e. $\delta A|_{V_4} \approx +(\pi/189) L^6 E_{ij} E^{ij}$). Thus Weyl tidal curvature is invisible at $O(L^4)$ and enters quadratically at $O(L^6)$.
4. **Discrete `SU(2)_k` slope audit and regulator non-conflation:** At $c_{\log} = 1.5, \gamma = 0.274, k_{\text{IH}} = 64$, continuous entropy slope loss is `-2.72277%` (`0.027227693`) and conditional response gain is `+2.79898%` (`0.027989791`), matching PR 150 to `< 1e-15`. Centered finite differences converge as $O(k^{-3})$ (`2.216e-6` at $k=64$, `1.32072e-13` at $k=16384$), whereas forward/backward one-sided differences converge only as $O(k^{-2})$ (`2.11e-4` / `2.15e-4` at $k=64$). Notably, PR 150's `diamond.py` line 55 subtracts a float64 `1 - alpha` from 45-dps `mpmath` `centered`, introducing a `1.73e-4` relative error (`2.28e-17` abs) in its archived `discrete_slope_error` at $k = 16384$. All four Paper V regulators `R1..R4` are verified distinct in `paper5/paper5_ncqg.tex`, and $k_{\text{cav}} / k_{\text{IH}} = \pi \gamma = 0.860796 \neq 1$.

![D1 Weyl O(L^6) scaling and discrete SU(2)_k slope audit](figures/d1_weyl_and_discrete_audit.svg)

*Figure 1. Left: Fixed-V4 relative area deficit comparing O(L^2) Ricci-driven backgrounds (de Sitter, Einstein static, anisotropic Bianchi I) against the O(L^4) pure-Weyl Kasner vacuum response (slope 4.00 in delta A/A0, i.e. O(L^6) in delta A). Right: Discrete SU(2)_k centered (O(k^-3)) vs one-sided (O(k^-2)) slope errors relative to continuous log loss alpha (O(k^-1)).*

---

## Probe 3 | Independent D2 Relational Boost Rebuild and Co-Dressed Stress Tests

With zero imports from PR 150 or Wave 56, we rebuild from scratch (`probe3_d2_boost.py`): the 480-dim INV-1 slab (`gauss_violations = 0`, stress spectrum `[-5.621073514, +8.788626738]`), the $SL(2,\mathbb{C})_q$ principal-series shell ($s=2$, depth 16) with cancellation-free chiral series, the 3D harmonic-oscillator orbital observer ($l_{\max} = 3$), the bilateral Page-Wootters relative fiber (`constraint_commutator = 0.0`, `intertwiner_error = 0.0` on both 6-state and 8-state slices), the smooth rotational-scalar window, the explicit signed-$q$ co-dressed operator, and the fixed-axis scalar floor (`1.000000`, `adjoint_residual = 0.0`).

### Benchmark Calibration and Numerical Forensics

At $(K=128, A=2^{23})$, our shared-clock actions (`hard`, `faithful`, `tapered`) reproduce PR 150 to machine precision (`max_rel_diff = 7.07e-16`): low-spin `101337.882` (raw `1.33418`), excited `205959.074`, entangled `165384.672`. However, our independent cancellation-free rebuild uncovers **two previously undocumented numerical defects** in PR 150's co-dressed (`factorized`) calculation:

1. **Float64 catastrophic cancellation in `np.sinh(h)/h - 1`:** PR 150 executes Wave 56's `shell()`, which computes `np.sinh(h)/h - 1` directly in float64. At $A = 2^{23}$ ($h = 1.498 \times 10^{-6}$), this loses 12 decimal digits (`rel_err = 2.43e-4`), shifting benchmark `factorized.excited` by `5.05e-5` relative (`1.368203e-6` vs exact `1.368272e-6`; replicating PR 150's naive `sinh(h)/h - 1` yields `0.000e+00` diff!). At $A = 2^{27}$ ($h = 9.363 \times 10^{-8}$), the cancellation error reaches **`8.81%`**.
2. **`|\Delta\omega| \le 2` truncation understatement:** PR 150's `lorentz.py` projects `kmat` onto $|\Delta\omega| \in \{0, 2\}$ and $j \le 6$, dropping $O(h^2)$ $|\Delta j| \ge 2$ $q$-deformed boost matrix elements (`max_dropped = 2.779e-11`). Retaining the full $j \le 17$ $q$-deformed shell increases benchmark `codressed.excited` by **`+8.58%`** (from `1.36827e-6` to `1.48564e-6` at $A = 2^{23}$; still below $10^{-5}$, so the verdict does not flip).

### Co-Dressed Observer Stress Tests (a), (b), and (c)

- **(a) Explicit signed-$q$ operator properties and observable identity:** Constructed explicitly on the signed-$q$ space ($q \in [-8, 127]$, rank `92,160`), the co-dressed generators satisfy Hermiticity (`1.82e-15`), exact $SO(3)$ closure (`2.52e-15`), and vanishing mixed commutator (`1.38e-9` normalized). However, $\widetilde{K}_{\text{obs}} = K_{\text{obs}}(q + \omega)$ is **not** the original observer boost $K_{\text{obs}}(q)$: on the benchmark radial packet (`shape=28`), $\|\widetilde{K}_{\text{obs}}\psi - K_{\text{obs}}(q)\psi\| / \|K_{\text{obs}}(q)\psi\|$ is **`9.82%`** at $j=4$ ($\omega=4$) and **`23.09%`** at $j=6$ ($\omega=8$). For a low-$r$ packet (`shape=4, j=4`), **`44.54%`** of the state's probability spills into unphysical negative $q < 0$; while the unprojected signed-$q$ residual is `1.352e-6`, projecting back onto the physical non-negative domain $q \ge 0$ explodes the boost-boost defect by **12 orders of magnitude** to **`1.046e+6`** (`3.95e+6` for `j=6`, where `73.7%` spills into $q < 0$).
- **(b) Higher-energy, larger-entanglement states, cutoffs $K \in \{64, 128, 192, 256\}$, and exact full operator norm scaling:**

| Cutoff $K$ | Co-dressed bench (exc) | High-energy `shape=112` | Angular wall $l=3$ | 4-branch entangled | Radial ceiling $r=K-2$ | Exact full operator norm (raw) |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | `3.83e+2` | `5.80e+7` | `3.18e+7` | `1.61e+7` | `7.89e+7` | **`5.25e+8`** (`6912.5`) |
| 128 | `1.37e-6` | `1.25e+6` | `3.18e+7` | `1.59e+7` | `3.17e+8` | **`2.05e+9`** (`26935.7`) |
| 192 | `1.30e-6` | `1.10e-1` | `3.18e+7` | `1.59e+7` | `7.14e+8` | **`4.60e+9`** (`60555.1`) |
| 256 | `1.33e-6` | `1.50e-6` | `3.18e+7` | `1.59e+7` | `1.27e+9` | **`8.19e+9`** (`107876.3`) |

  The exact full operator norm $\|[\widetilde{K}_x, \widetilde{K}_y] + i \widetilde{L}_z\|_{\text{op}} / \lambda$ (certified by Lanczos with relative eigen-residuals `<= 2.4e-11`) **grows quadratically as $O(K^2)$** across $K \in \{64, 128, 192, 256\}$ with log-log secants `[1.9622, 1.9980, 2.0072]`. Both the $l=3$ angular wall (`3.18e+7`) and the 4-branch stress-spectrum entangled state (`1.59e+7`) stay permanently stuck 12 orders of magnitude above the $10^{-5}$ gate for every $K$.
- **(c) Explicit Paper VI determination:** **Co-dressing does NOT evade Paper VI.** On $\operatorname{Im}(V)$ it is unitarily equivalent to the factorized independent-clock model, shifting the shared-clock defect into a geometry-dependent observer generator $\widetilde{K}_{\text{obs}} = K_{\text{obs}}(q + \omega)$ and negative-$q$ domain. Even accepting that redefinition, closure `< 1e-5` is a purely low-energy interior artifact: the full operator norm diverges as $O(K^2)$, wall and 4-branch entangled states fail at $O(10^7)$, the fixed-axis scalar floor stays pinned at `1.000000`, and the finite-dimensional Hermitian trace-positivity no-go ($\operatorname{tr}(L_z^2) > 0, \operatorname{tr}(K_x^2) > 0$) remains unbroken.

![D2 co-dressed operator norm scaling and numerical forensics](figures/d2_codressed_stress_and_opnorm.svg)

*Figure 2. Left: Normalized Lorentz residuals across K in {64, 128, 192, 256} at A = 2^23 showing O(K^2) growth of the co-dressed full operator norm and permanent O(10^7) failures on l=3 angular-wall and 4-branch entangled states. Right: PR 150 float64 sinh(h)/h - 1 cancellation error (reaching 8.81% at A = 2^27) and |Delta omega| <= 2 truncation understatement (8.58% at A = 2^23), plus the q >= 0 projection explosion.*

---

## Probe 4 | Complete 30/30 Target Lean Audit, 26 New Audit Theorems, and Live GigaLean Pins

PR 150's `certify.py` only tested **5** semantic mutations across its 30 Lean theorems, leaving **25/30 (`83.3%`)** unmutated. In `probe4_lean_pins.py` on Lean `4.36.0` (`-j1 -DwarningAsError=true`):

1. **Target `Wave58.lean` (30/30 complete mutation audit):** All `30/30` theorems compile with `0` imports, `0` sorry, `0` axioms, `0` warnings, and `0` `decide`/`native_decide`, and **all `30/30` targeted semantic statement mutations are killed** inside their theorem line ranges.
2. **New `lean/Wave58AuditX.lean` (26/26 substantive universal theorems):** Proves `26` new universally-quantified Pure-`Init` theorems covering signed equivalence algebra, RNC waist $R_{uu}$ cancellation, Einstein-static/de Sitter/anisotropic Bianchi I fixed-$V_4$ coefficients, traceless Weyl linear vanishing and quadratic positivity, Bianchi unimodular shifts, discrete `SU(2)_k` centered midpoint, regulator scale separation ($k_{\text{cav}} \neq k_{\text{IH}}$), Page-Wootters composition and commutation transport, signed-$q$ injectivity and shift conservation, $\omega > 0$ observer shift, unavoidable negative-$q$ domain for $r < \omega$, $q \ge 0$ truncation loss, Paper VI finite-trace floor, Hermitian $\mathfrak{so}(3,1)$ trace-positivity contradiction, 4-branch entangled bound, and strict regulator gate conjunction. All `26/26` pass with empty `#print axioms`, `0` imports/sorry/warnings/decide, and **`26/26` live semantic mutations killed**.
3. **Live read-only GigaLean pins (`4/4` HTTPS GET, `0` VBM writes):** All 4 archived pins (`Physlib/Relativity/LorentzGroup/Basic.lean` 50 decls, `Rotations.lean` 8 decls, `EssentiallySelfAdjoint.lean` 12 decls, `TauCeti/Analysis/Matrix/SpectralMeasure/Basic.lean` 41 decls; total `111` declarations) return HTTP 200 with exact `head_sha`, `url`, `declarations_sha256`, `axiom_count = 0`, and `sorry_count = 0`.

---

## Probe 5 | Counterfactuals (`F0..F123`), Frozen Gate Classification, and Triple Replay

Evaluating all five counterfactuals through PR 150's unchanged `verdict.py` in isolated copies yields:

- `F0` (PR 150 archived evidence unchanged): `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`
- `F1` (Probe 2 independent D1 substitution): `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`
- `F2` (Probe 3 independent D2 shared-clock & controls substitution): `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`
- `F3` (Probe 3 independent D2 co-dressed benchmark substitution): `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`
- `F123` (simultaneous Probe 2 + Probe 3 full substitution): `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`

Diagnostic stress counterfactuals confirm: full $j \le 17$ untruncated co-dressing (`S_full_j17_codressed`) still yields `EINSTEIN_DIAMOND_PARTIALLY_CLOSED`; setting `independent_regulators = False` (`S_regulator_conflation_leak`) leaks `EINSTEIN_DIAMOND_PARTIALLY_CLOSED` through PR 150's `verdict.py` line 79; and setting all D1 flags `False` with angular-wall co-dressed residuals (`S_d1_false_and_codressed_wall`) flips to `EINSTEIN_DIAMOND_OBSTRUCTED`.

Classifying disk `results/evidence.json` directly through our immutable Task-0 frozen gate (`verdict.py`) returns **`AMENDED`**, with all `7/7` custody checks passing, all `10/10` verification checks passing, all `5/5` decisive contradiction keys clear, `regulators_distinct = True`, `verifier_hardening_gap = True`, and `scope_amendment_required = True`. All artifacts are archived in byte-identical lane and mirror directories (`diff -rq` exit 0) and pass triple replay in lane, mirror, and a disposable single-branch simulated squash clone with unrelated sibling commits before and after.
