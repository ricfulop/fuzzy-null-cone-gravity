# Wave 59 Track 1A Independent Cross-Family Audit (`W59-XCONCEPT-C-HORIZON-FLUX`)

**Deterministic frozen audit verdict: `AMENDED`** (`reason: audit_amendment`).

Target audited: **PR #158** (`Wave 59 Track 1: Concept C irreversible horizon-flux dark energy and linear perturbations`, base anchor `0a9f436c0fc95a47e1457c5ef081d0466b3b4a5b`, PR verdict `CONCEPT_C_PARTIALLY_VIABLE`).
Audit family: `gemini-4-neon-xhigh`. Local single-host CPU spend: `$0` (`0` Spark, `0` cloud GPU, `0` paid API, `0` GigaLean VBM writes). Regulators `R1` (Paper I Galerkin band cutoff), `R2` (Paper II Gaunt projection cutoff), `R3` (FRG/EFT renormalization scale), and `R4` (cavity representation level) remain strictly non-equated.

## Executive Summary

PR #158 is **numerically and procedurally sound on its stated 1-parameter specification**: fresh-clone replay (`59/59` pytest, `reproduce.py --check`, `57+57` mirror parity), independent background/joint likelihood rebuilds (`max |Delta chi2| = 2.20e-5` across all 30 fits), independent Newtonian and CDM-comoving synchronous coupled perturbation solvers (`5.74e-9` gauge invariance, `1.13e-11` potential parity, exact Valiviita doom reproduction), `28/28` target Lean mutations, `5/5` live HTTPS read-only GigaLean pins, and counterfactuals `F0..F3` all confirm PR #158's reported numbers and `CONCEPT_C_PARTIALLY_VIABLE` classification on its frozen 1-parameter gate.

However, our five-probe adversarial audit triggers **five substantive quantitative amendments** (`verdict = AMENDED`):

1. **Covariant 2-parameter horizon-flux (`C-2P`) closes the CPL gap (`c2p_closes_cpl_gap`):** PR #158's `+11.943..+13.971` DESY5 joint gap to `CPL` is a **1-parameter restriction artifact**, not a structural background obstruction of Concept C. The unique covariant 2-parameter geodesic horizon-flux unification $J = V(1+q)(\beta_0 + \beta_1 q) = V[(\beta_0-\beta_1)X + \beta_1 X^2]$ (same $k=7$ DOF as `CPL`, constant $G$ with $F(0)=1$, $\gamma_{\rm PPN} = \beta_{\rm PPN} = 1$, $\dot G/G = 0$, zero Solar-System screening, equilibrium GSL $\ge 0$, stable gauge-invariant linear perturbations) reduces the DESY5 joint gap to `CPL` from **`+11.943` to `+0.110`** (and beats $\Lambda$CDM in joint BIC by **`-0.437`**), reduces Union3 from **`+9.733` to `+0.130`** (joint BIC **`-3.487`** vs $\Lambda$CDM), and **beats `CPL` on joint PantheonPlus by `-0.792`**!
2. **Active box truncation on `C-III` (`c3_unboxed_box_truncation`):** Relaxing PR #158's artificial `beta = -0.5` box edge down to `-2.0` (and `-4.0`) reveals no positivity or GSL wall: DESY5 joint `C-III` drops by **`-1.103`** at `beta = -2.0` and reaches an interior physical minimum at `beta = -3.218` (`-1.314` vs boxed, `rho_c_min = 0.165 > 0`, `gsl_min = 0.355 > 0`), yet still trails `CPL` by `+12.66` because `C-III` locks the flux sign-flip to $q = 0$.
3. **Verifier hardening gaps (`verifier_hardening_gap`):** 37 live dynamic hostile tamper mutations exposed **17/37 bypasses** across PR #158's `verdict.py` (11), `experiment.load` (2), `reproduce.pin_count` (3), and `lean_verify.run` (1).
4. **Perturbation and entropy closure scope (`perturbation_closure_scope`):** Restoring massless neutrino free-streaming shear ($\Phi \neq \Psi$, early slip `13.8%` at $a = 10^{-4}$) shifts the **absolute** late-time ISW amplitude at $k = 0.005\,h\,\mathrm{Mpc}^{-1}$ by **`5.76%`**, while relative C/$\Lambda$CDM ISW ratios cancel the shift to `< 6.3e-5`. Non-geodesic total-frame momentum transfer (`alpha_mom <= 1`) and small radiation-sector coupling (`eps_rad <= 0.1`) remain linearly stable (`<= 1.8e-5` $f\sigma_8$ shift, `<= 5.2e-5` ISW shift). The apparent-horizon Gibbs GSL fails for any interior temperature ratio $\tau = T_m / T_A < |q_0| \in [0.500, 0.535]$ (well above PR #158's $\tau = 0.30$ check).
5. **Target Lean signed-scope gap (`target_lean_signed_scope_gap`):** PR #158's `HorizonFlux.lean` passes `28/28` mutations but uses only `Nat` (`0` signed `Int` theorems), making `temperatureWeightedEntropy` (`0 <= eps * balance`) vacuous over `Nat`. We prove **28 NEW zero-axiom Pure-Init Lean 4.36.0 theorems** (`28/28` live semantic mutations killed, empty `#print axioms`) formalizing signed GSL violation, `C-2P` basis equivalence, `C-III` sign flip, matter-growth cancellation, gauge maps, neutrino slip, and equal-DOF AIC/BIC cancellation.

---

## Probe 1: Fresh-Clone Replay and 37-Case Hostile Tamper Battery

- **Fresh-clone replay (`0a9f436c0fc95a47e1457c5ef081d0466b3b4a5b`):** Passed cleanly in a disposable sparse clone (`59/59` pytest, `reproduce.py --check` reporting `task0_reachable=False` and `CONCEPT_C_PARTIALLY_VIABLE`, `57+57` mirror parity with `diff -rq` exit `0`), and passed a second single-branch clone with unrelated commits inserted before and after PR #158. Disposable clones were completely removed (`clone_removed = true`).
- **Live dynamic tamper battery (`37` cases: `20` rejected, `17` bypasses):**
  - **PR #158 `verdict.py` (11 bypasses, 11 rejected):** `PARTIAL` never checks background convergence (`verdict_bg_unconverged_surviving_model`) or background $\chi^2$ (`verdict_bg_huge_chi2_surviving_model`); `row_check()` accepts negative `h`, `omega_c`, `sigma8`, and `rd`; `frozen_design()` permits extra keys and Python `bool == 0./1.` coercion (`gsl_floor = False`, `transition_z = [0.3, True]`); `classify()` accepts `n_joint < n_bg` and tiny inconsistent `doom_factor = 1e-12` at $w = -0.99$.
  - **PR #158 `experiment.load` (2 bypasses):** bare `json.loads` silently accepts duplicate JSON keys (literal and unicode-escaped `\u0073chema`).
  - **PR #158 `reproduce.pin_count` (3 bypasses, 3 rejected):** ignores spoofed `record["url"]` against `inputs/pins.json` repo/path, and accepts boolean `sorries=false`, `axioms=false`, and `vbm_writes=false` via Python `False == 0`.
  - **PR #158 `lean_verify.run` (1 bypass, 4 rejected):** `^theorem ` regex misses indented `  theorem ...`, skipping witness, `#print axioms`, and mutation verification.
  - **PR #158 `custody.py` and `reproduce.py` (2/2 rejected):** live clone modifications to frozen `design_gate.json` and `results/verdict.txt` are cleanly rejected.

---

## Probe 2: Independent Likelihood Rebuild, Unboxed `C-III`, and Covariant `C-2P` vs `CPL`

### Exact Independent Rebuild Parity (All 30 PR #158 Fits)
Using an independent $u = \ln(1+z)$ `RK45` background integrator, 96-node Gauss-Legendre acoustic quadrature, and exact Cholesky SN magnitude profiling:
- Maximum absolute difference across all 30 fits: `max |Delta chi2| = 2.196e-5`, `max |Delta AIC| = 2.196e-5`, `max |Delta BIC| = 2.196e-5`.
- Exact benchmark verification: DESY5 background `C-I` vs $\Lambda$CDM = **`-10.00725`**; DESY5 joint `C-I` vs $\Lambda$CDM = **`-3.65271`**; DESY5 joint `C-I..III` vs `CPL` = **`+11.94324..+13.97149`**; DESY5/PantheonPlus joint $\Delta$BIC vs $\Lambda$CDM = **`+3.87185..+7.03883`** (Union3 minimum **`+2.28734`**, confirming none of PR #158's 1-parameter models improves joint BIC over $\Lambda$CDM).
- **Constant-$G$ unit normalization check vs Wave 58 Track 1A (PR #152 / #159):** Unlike PR #152's nonminimal scalar-tensor models (where $F(0) \neq 1$ introduced a `+3.477 Mpc` calibration shift in $r_d$ and unscreened branches failed LLR), Concept C has $F(0) = 1$ and $G_{\rm eff}/G_0 = 1$ identically everywhere, with zero Solar-System screening required.

### Stress Test 2a: Unboxed `C-III` Joint `beta` Scan (Down to `-2.0` and `-4.0`)

| Sample | Boxed $\beta$ | Boxed $\chi^2$ | $\beta \in [-2, 0)$ best $\beta$ | $\Delta\chi^2$ vs boxed | $\Delta\chi^2$ vs CPL | Interior best ($\beta \ge -4$) | Interior $\Delta\chi^2$ vs boxed | Physical OK ($\rho_c > 0$, GSL $\ge 0$) |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| DESY5 | -0.500 | 1665.4033 | -2.0000 | -1.1034 | +12.8681 | -3.2183 | -1.3136 | Yes ($\rho_{c,\min}=0.165$, GSL $=0.355$) |
| PantheonPlus | -0.500 | 1421.8649 | -0.8417 | -0.2252 | +4.0064 | -0.8418 | -0.2252 | Yes |
| Union3 | -0.500 | 44.5493 | -0.8266 | -0.2013 | +9.5321 | -0.8266 | -0.2013 | Yes |

### Stress Test 2b: Covariant 2-Parameter Horizon-Flux `C-2P` vs `CPL` (Equal DOF)

Define the unique covariant 2-parameter geodesic horizon-flux family spanning `C-I`, `C-II`, and `C-III`:
$$J = V(1+q)(\beta_0 + \beta_1 q) = V\big[(\beta_0 - \beta_1)X + \beta_1 X^2\big].$$
At equal parameter count ($k = 6$ background, $k = 7$ joint), $\Delta\chi^2 = \Delta\mathrm{AIC} = \Delta\mathrm{BIC}$ head-to-head against `CPL`:

| Sample | Fit | $\beta_0$ | $\beta_1$ | $q_{\rm switch}$ | $z_{\rm switch}$ | `C-2P` $\chi^2$ | `CPL` $\chi^2$ | $\Delta\chi^2$ (`C-2P - CPL`) | $\Delta\chi^2$ (`C-2P - LCDM`) | $\Delta$BIC (`C-2P - LCDM`) | RSD $\chi^2$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DESY5 | background | +0.2672 | -3.1695 | +0.0843 | 0.903 | 1645.4858 | 1645.4476 | **+0.0382** | -13.5289 | +1.5084 | -- |
| DESY5 | joint | +0.3426 | -2.3648 | +0.1449 | 1.064 | 1651.5416 | 1651.4318 | **+0.1098** | **-15.4861** | **-0.4370** | **5.744** |
| PantheonPlus | background | +0.2187 | -1.4097 | +0.1551 | 1.069 | 1410.9848 | 1411.2743 | **-0.2895** | -5.1867 | +9.5726 | -- |
| PantheonPlus | joint | +0.2142 | -1.5917 | +0.1346 | 1.005 | 1416.8415 | 1417.6333 | **-0.7918** | **-6.5988** | +8.1741 | **5.821** |
| Union3 | background | +0.3583 | -4.0000 | +0.0896 | 0.916 | 28.5366 | 28.7800 | **-0.2435** | -10.3072 | -3.1965 | -- |
| Union3 | joint | +0.4412 | -2.9677 | +0.1487 | 1.098 | 34.9460 | 34.8160 | **+0.1300** | **-11.1446** | **-3.4873** | **5.696** |

All three joint datasets independently select the same sign-flip epoch $q_{\rm switch} \approx +0.135..+0.149$ ($z_{\rm switch} \approx 1.01..1.10$), where vacuum decays into CDM for $z < z_{\rm switch}$ (reproducing the DESI DR2 + SN thawing signal) and CDM feeds vacuum for $z > z_{\rm switch}$ (compensating the integrated CDM transfer so early $\omega_{bc}$ and $\theta_*$ match Planck with $\chi^2_{\rm CMB} = 0.007..0.056$, while $2(\beta_0+\beta_1) \approx -2.8..-5.1 < 0$ guarantees exponential radiation-era decay $V/\rho_r \to 0$). Remarkably, `C-2P` also outperforms `CPL` on both BAO and RSD $\chi^2$ across all three joint samples while requiring zero Solar-System screening ($F(0) = 1$).

---

## Probe 3: Independent Perturbations, Exact Gauge Invariance, Doom Control, and Physical Stress Tests

- **Independent Newtonian (`RK45`, direct standard density contrasts) & CDM-Comoving Synchronous (`DOP853`) solvers:**
  - Newtonian max $00$ constraint residual: **`4.143e-9`** (PR #158: `<= 7.36e-9`).
  - Synchronous max $00$ constraint residual: **`1.300e-11`**.
  - **Exact gauge invariance** across all 11 modes $\times$ 241 scale factors $\times$ 9 joint models via the Ma-Bertschinger map $\Phi_N = \eta_s - U_c$: max relative difference **`5.737e-9`**.
  - Target parity: `max rel diff Phi = 1.130e-11`, `max abs diff RSD = 4.426e-12` ($f\sigma_8 \in [0.3842, 0.4842]$, 8-point RSD $\chi^2 \in [5.9874, 6.1755]$), `max abs diff ISW ratio = 1.666e-12` (ratios `0.9237..0.9807 x LCDM`).
- **Covariant `C-2P` coupled perturbations:** Completely stable and gauge-invariant across all three joint best fits: Newtonian constraint `1.15e-9..1.20e-9`, synchronous constraint `1.47e-11..2.18e-11`, gauge diff `1.24e-9..1.36e-9`, `max |Phi| = 0.9827`.
- **Independent Valiviita wrong-sign `w = -0.99` doom control (`Radau`):** analytic exponent `194.969067`, finite-$k$ exponent `194.207393`, metric log gain `65.914090`, flipped-sign log gain `-0.377830` (exact parity with PR #158).
- **Physical closure stress tests:**
  - *Non-geodesic total-frame momentum transfer ($\alpha_m \in \{0.25, 0.5, 1.0\}$):* Linearly stable (constraint `~1.0e-9`), tiny late-time shifts (`max rel fs8 shift = 1.80e-5`, `max rel ISW shift = 2.76e-5`).
  - *Massless neutrino free-streaming shear ($\Pi_\nu \neq 0$, $\Phi \neq \Psi$):* Produces `13.8%` gravitational slip at $a = 10^{-4}$ and shifts the **absolute** late-time ISW source at $k = 0.005\,h\,\mathrm{Mpc}^{-1}$ by **`5.76%`**, while relative `C / LCDM` ISW ratios remain invariant to **`<= 6.3e-5`**.
  - *Radiation-sector vacuum coupling ($\epsilon_r \in \{10^{-3}, 10^{-2}, 10^{-1}\}$):* Stable through $z=0$ with `<= 5.2e-5` ISW shift.
  - *Cold-interior apparent-horizon GSL wall:* Exact violation threshold is $\tau_{\rm crit} = \max_{z \le 1100}(-q) = -q_0 \in [0.5004, 0.5348]$; the Gibbs apparent-horizon GSL fails for any interior cooler than $0.535\,T_A$.

---

## Probe 4: Lean 4.36.0 Formal Audits and Live GigaLean Pins

- **Target `HorizonFlux.lean` (`28/28`):** All 28 theorems compile with 0 axioms and all `28/28` live semantic mutations fail on Lean `4.36.0`. Code audit confirms `0` signed `Int` declarations, making `temperatureWeightedEntropy` (`0 <= eps * balance`) vacuous over `Nat`.
- **New audit formalization `lean/Wave59AuditHorizonFlux.lean` (`28/28`):** 28 NEW Pure-Init Lean `4.36.0` theorems using an axiom-free Grothendieck signed integer encoding (`SInt`) plus `Int`/`Nat`: **0 imports, 0 axioms (`does not depend on any axioms` on all 28), 0 sorries, 0 warnings (`-DwarningAsError=true`), 28/28 counterexample witnesses, and 28/28 live semantic mutations killed** (covering signed GSL cold-interior violation, `C-2P` basis equivalence, `C-III` signed flip, matter-growth flux cancellation, synchronous-Newtonian gauge maps, $F(0)=1$, Valiviita discriminant, neutrino slip, and equal-DOF AIC/BIC cancellation).
- **Live read-only GigaLean pins (`5/5`):** All 5 PR #158 pins verified live via HTTPS GET (HTTP 200, `0` sorries, `0` axioms, exact canonical declaration signature digests, strictly `0` VBM writes).

---

## Probe 5: Counterfactuals, Figures, Portability, and Offline Replay

- **Counterfactuals:** `F0_archived_replay`, `F1_independent_likelihood`, `F2_independent_perturbations`, and `F3_combined_independent` all return `CONCEPT_C_PARTIALLY_VIABLE` through PR #158's unchanged `verdict.py`. Substituting unboxed `C-III` (`beta = -2.0`) returns `CONCEPT_C_OBSTRUCTED` on PR #158's frozen box gate (`F4`). Synthetic audit classifier controls `G0..G3` cleanly exercise `AMENDED`, `CONFIRMED`, `REFUTED (core_refutation)`, and `REFUTED (invalid_evidence)`.
- **Vector figures:** Two Arial-only zero-raster vector figures (`figures/likelihood_unboxed_c2p.{pdf,svg,png}` and `figures/perturbations_gauge_stress.{pdf,svg,png}`), verified via `pdffonts`, `pdfimages -list`, SVG inspection, and 300-dpi PNG visual inspection.
- **Offline replay and portability:** Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check` and `PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider`, or `sh verify_clone.sh` to verify both the 2-commit branch (`task0_reachable=True`) and a squashed single-branch clone with unrelated commits before and after (`task0_reachable=False`).
