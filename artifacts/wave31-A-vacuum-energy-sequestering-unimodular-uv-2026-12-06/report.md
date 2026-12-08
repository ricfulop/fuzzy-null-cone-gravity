# Wave 31 Track W31-A: Vacuum-Energy Sequestering & Unimodular Gravity UV and String-Unlock Audit

## Executive Summary & Frozen Verdict

- **Frozen Verdict:** `SCOPED_OBSTRUCTION_SEQUESTERED_UNIMODULAR`
- **Unified String-Unlock Survivors (under idealized 4D CC oracle):** `0` across all `16` published `W28-B2` vacua, `1,159,086` `CMMNS26` ensemble vacua, `11` `W29-G` global F-theory/CY4/exceptional geometries, and `5` `W29-NS` non-SUSY 10D string families.
- **Link & Gate Credit Guardrails:** `link1_full_pass_granted = false` (IR EFT diagnostic only), `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `gate_5_credit = "OPEN"`.
- **Governance & Provenance:** `fabricated_proxy_spectrum_used = false`, `w26_1_ab0ae252_dependency_used = false` (any mention of `W26-1R` `2d7ad976` is strictly tagged `W26-1R_UNAUDITED_CANDIDATE`), remote cloud spend `` `$0` ``, `0` tracked cloud runs, single-threaded local CPU only.
- **Baseline & Quarantine Verification:** Branched cleanly off `origin/main` = `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` on `research/wave31-A-vacuum-energy-sequestering-unimodular-uv-2026-12-06`; all three quarantined commits (`c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8`, `417c8bef2b3726c30a28f50eb7ae417347029945`) return `git merge-base --is-ancestor` exit code `1`.
- **Task-0 Immutability:** `design_gate.json`, `verdict.py`, `test_gate.py`, and `conftest.py` remain byte-for-byte frozen at Task-0 commit `22ca88d45134b428b5ceb74d4c744780f53e5cd1` (`0`-byte `git diff`, 4/4 SHA-256 matches).

**Core Answer to Move A:** Neither Kaloper–Padilla vacuum-energy sequestering (global, local 4-form, or *Omnia Sequestra*) nor unimodular gravity (`TDiff`/`WTDiff` or Henneaux–Teitelboim `HT89`) resolves the cosmological constant problem in a UV-complete theory of quantum gravity, nor does an idealized 4D cosmological-constant oracle unlock a single string candidate previously obstructed in `W28-B2`, `W29-G`, or `W29-NS`. Local IR kinematics (2 massless helicity-$\pm 2$ gravitons, exact GR tree/soft-graviton amplitudes, PPN $\gamma = \beta = 1$, and conditional compatibility with slow-roll inflation) are healthy, establishing a precise **scoped obstruction** rather than a trivial IR pathology.

---

## Pillar 1 — Global & Local Kaloper–Padilla Sequestering Audit

**Pillar Status:** `OBSTRUCTED_SEQUESTERING_UV_GRAVITON_LOOPS_AND_BOUNDARY_TUNING` (`toe_clear = false`, `scoped_obstruction_proven = true`).

Using audited Wave 25 `A5` cosmology ($M_P = 2.43536 \times 10^{18}\,\mathrm{GeV}$, $H_0 = 1.43692352 \times 10^{-42}\,\mathrm{GeV}$, $\Omega_\Lambda = 0.6847$), the observed dark-energy scale is $\Lambda_{\rm obs} = 2.515447 \times 10^{-47}\,\mathrm{GeV}^4 = 7.150930 \times 10^{-121}\,M_P^4 = 1.132095 \times 10^{-123}\,M_{\rm Pl}^4$.

| Mechanism / Test (`arXiv`) | Quantitative Audit Result (120 dps) | Obstruction Verdict |
|---|---|---|
| Global `KP13`/`KP14` matter-only loops (`1309.6562v2`, `1406.0711v3`) | Exact `0.0 GeV^4` matter residual across QCD (`+43.80` dex), EW (`+54.67` dex), GUT (`+110.60` dex), Planck (`+120.15` dex) | **Scoped:** forbids $V_4 = \infty$ (eternal dS/Minkowski drives $\lambda \to 0 \implies m_{\rm SM} \to 0$); requires acausal future Big Crunch |
| Local `KPSZ15` mixed matter-graviton loops (`1505.01492v2`, `1606.04958v1` Eq. 7) | Uncancelled $-a_1 M^6/(2 M_P^2)$ overshoots $\Lambda_{\rm obs}$ by **`+27.53` dex** ($1\,\mathrm{TeV}$), **`+33.53` dex** ($10\,\mathrm{TeV}$), **`+69.53` dex** ($10^{10}\,\mathrm{GeV}$), **`+105.53` dex** (GUT), **`+119.84` dex** ($M_P$) | **Obstructed:** local 4-form sequestering fails radiative stability once graviton loops enter |
| Non-minimal Higgs $\xi H^\dagger H R$ + Weyl anomaly (`1505.01492v2`, `1606.04958v1`) | EWPT shifts $\Delta M_P^2/M_P^2 = 1.022 \times 10^{-32}\,\xi$; at inflation $\Delta V_\xi$ overshoots $\Lambda_{\rm obs}$ by **`+78.13` dex** ($\xi = 1/6$) to **`+82.91` dex** ($\xi = 10^4$) | **Obstructed:** field-dependent Planck mass violates constant-$\kappa^2$ cancellation |
| Local teleological boundary flux tuning (`1812.11625v3` Sec. 3.1) | Matching $\Lambda_{\rm obs}$ in finite 4-volume requires $|\hat c / c| = 1.430 \times 10^{-120}$ ($\mu = M_P$) or $5.031 \times 10^{-59}$ ($\mu = 1\,\mathrm{TeV}$) | **Obstructed:** converts CC fine-tuning into teleological boundary-flux tuning |
| Phase-transition bubbles (`1604.04000v1` Eqs. 55, 60–62, D5) | Exact dS$\to$dS see-saw $\Lambda_{\rm flux} = q_- q_+$ ($\mathcal{C}=1$) requires $\Lambda_{\rm flux}/H_0^2 = +21.82$ dex (QCD), $+27.25$ dex (EW), $+55.22$ dex (GUT); $\text{dS/M/AdS}\to\text{AdS}$ gives $I = \infty$ (**100% unsequestered**) | **Obstructed:** UV-dependent flux see-saw and complete AdS sequestration failure |
| *Omnia Sequestra* Gauss–Bonnet extension (`1606.04958v1`, `1903.02829v1` Eq. 3.6) | Exact $\frac{1}{2}(1+3w)\langle\rho^2\rangle$ Big-Bang divergence forces future expansion **$\Delta N_{\rm future} \ge 92.46$** ($M_{\rm UV}=M_P$), **$\ge 88.79$** (GUT), **$\ge 29.97$** (EW), **$\ge 23.06$** (QCD) | **Scoped:** UV-cutoff-dependent future volume floor, unresolved $\pm\sqrt{\cdots}$ branch ambiguity, absent $F_4^2$ kinetic terms |
| Four-form membrane nucleation (`2303.17723v1` Eq. 6.29) | Single-form Brown–Teitelboim misses BBN by **`-35.15` dex**; multi-form Bousso–Polchinski Minkowski stability forces $M_P q/\tau \le (9e\pi/(32N))^{1/4} < 1$ for all $N \ge 3$ (`0.946` at $N=3$, `0.394` at $N=100$) | **Obstructed:** single 4-form empty universe; multi-form violates unit membrane WGC; Kaloper–Westphal omits $F_4^2$ kinetic terms |

![Figure 1: Sequestering and unimodular radiative/phase-transition overshoots, membrane WGC ceiling, and Omnia Sequestra future e-fold floor](figures/fig1_sequestering_unimodular_cc_and_uv_obstructions.png)

---

## Pillar 2 — Unimodular Gravity UV Quantization & Wave 25 Link-1 Consistency

**Pillar Status:** `OBSTRUCTED_UNIMODULAR_PHASE_TRANSITION_PRETUNING_AND_UV_NONCOMPLETENESS` (`toe_clear = false`, `scoped_obstruction_proven = true`).

1. **Healthy Local IR Sector & Diagnostic Wave 25 Link-1 Calibration:**
   - Both `TDiff`/`WTDiff` and Henneaux–Teitelboim (`HT89`) propagate exactly `2` massless helicity-$\pm 2$ graviton degrees of freedom (`0` ghosts; Lean 4 Theorem 9), reproducing GR's transverse-traceless propagator residue and 3–5-point tree/soft-graviton Ward identities (`1301.5130v3`, `1605.02667v1`).
   - All `7/7` audited Wave 25 Link-1 (`A5`/`A1c`/`A2d`/`A3g`) SHA-256 pins on `1dcaa9a6` match live on disk. The live Standard Model 1-loop positivity calibration from `sm_light_spectrum_v1.json` passes with pure-$g_2$ margin `+2.9566e+38` and RN-WGC margin `+2.1503e+38`, while all three negative controls are rejected (`-2.9566e+38`, `-2.1503e+38`, and `A1c` matrix determinant upper bound `-0.15294 < 0`).
   - Because unimodular gravity is UV non-complete, IR positivity establishes **diagnostic IR EFT admissibility only** (`link1_full_pass_granted = false`, matching `A5`'s `LINK1-CONDITIONAL`).

2. **Phase-Transition Pre-Tuning Wall (`1409.3573v2`, `1505.04978v4`, `2203.15714v3`):**
   Because $\partial_\mu \Lambda_{\rm int} = 0$, unimodular gravity cannot adjust $\Lambda_{\rm int}$ across cosmological phase transitions; it converts the CC problem into an identically severe initial-condition / superselection pre-tuning problem whose required value changes at every loop order:

| Cosmological Transition | $\Delta V$ ($\mathrm{GeV}^4$) | Required $\Lambda_{\rm int}$ Pre-Tuning above $\Lambda_{\rm obs}$ |
|---|---|---|
| QCD chiral condensate ($f_\pi^2 m_\pi^2$) | `1.6559e-04` | **`+42.82` dex** |
| QCD bag scale ($(0.2\,\mathrm{GeV})^4$) | `1.6000e-03` | **`+43.80` dex** |
| EW 1-loop top Coleman–Weinberg ($3 m_t^4 / (16\pi^2)$) | `1.6849e+07` | **`+53.83` dex** (loop-order retuning!) |
| EW tree Higgs jump ($m_H^2 v^2 / 8$) | `1.1888e+08` | **`+54.67` dex** |
| GUT scale ($(10^{16}\,\mathrm{GeV})^4$) | `1.0000e+64` | **`+110.60` dex** |

3. **UV Non-Completeness, 1-Loop Counterterms, & Non-Minimal RG Split (`1505.01995v4`, `2006.06698v3`, `2207.08499v2`, `1907.11173v1`):**
   - `AGHM15` Eqs. (3.39)–(3.45): Exact cancellation of gauge parameter $\alpha$, generating the on-shell 1-loop divergence $\frac{119}{90} E_4 - \frac{83}{120} R^2$ — an Euler topological shift of **`+13/90`** relative to GR's $\frac{53}{45}$ (Lean 4 Theorem 7). Unimodular gravity remains perturbatively non-renormalizable (1-loop with matter, 2-loop pure gravity).
   - `HVSG20` Eq. (173) vs (A9): Exact physical RG split for non-minimally coupled matter $\beta_{\rm UG}(\Delta) - \beta_{\rm GR}(\Delta) = -\frac{15}{2\pi^2}\Delta G \xi$ (at $G=1$: `0.0` for $\xi = 0$, `-0.12665` for $\xi = 1/6$, `-0.75991` for $\xi = 1$, `-7.59909` for $\xi = 10$; Lean 4 Theorem 8).
   - `CRGGM22` Eq. (109) proves the Euclidean unimodular path integral is unbounded along longitudinal diffeomorphisms; unimodular asymptotic safety (`dBEP19`) leaves Lorentzian unitarity and higher-derivative ghost freedom open.

---

## Pillar 3 — Quantitative String-Unlock Audit (`W28-B2` + `W29-G` + `W29-NS`)

**Pillar Status:** `OBSTRUCTED_ZERO_STRING_UNLOCKS_NON_CC_WALLS_PERSIST` (`unified_string_unlock_survivors = 0`, `toe_clear = false`, `scoped_obstruction_proven = true`).

Even granting an **idealized 4D CC oracle** (setting $V_0 \mapsto \Lambda_{\rm obs}$ at zero cost with zero $\overline{D3}$ uplift and $Q_{\rm throat}^{\rm quot} = 0$), **zero** string vacua are unlocked:

1. **Universal Algebraic & Dimensional-Reduction Obstructions:**
   - Adding a constant $\Lambda_{\rm int}$ in 4D Einstein frame leaves $\partial_I V$ and $\partial_I\partial_J V$ identically invariant (Lean 4 Theorem 10), leaving every runaway slope and tachyon untouched.
   - Fixing the 10D unimodular determinant instead produces a 4D Einstein-frame potential $\Lambda_{10,E}\,\mathcal{V}_E^{-1}$ (or $\Lambda_{10,s}\,e^{5\phi/2}\mathcal{V}_E^{-1}$ in string frame), which is a moduli runaway rather than a constant CC (Lean 4 Theorem 13).

2. **`W29-NS` Non-SUSY 10D Strings (`0 / 5` families unlocked):**
   - **F1 (`SO(16)xSO(16)` CY3 line bundles):** Unsuppressed 10D tadpole runaway (0 moduli stabilized; fails Eöt-Wash/MICROSCOPE/CMP) + $\mathcal{O}(10^{28})$ Higgs hierarchy tuning.
   - **F2 (Scherk–Schwarz super-no-scale):** Dilaton/volume runaway or Hagedorn tachyon; antiperiodic Witten Bubble of Nothing yields $S_{\rm BoN} < 560$ for $M_{\rm SS} > 1.61655 \times 10^{17}\,\mathrm{GeV}$ ($S_{\rm BoN} = 58.54$ at $5 \times 10^{17}\,\mathrm{GeV}$); 62 thermalized hidden bosons give $\Delta N_{\rm eff} = 1.660 > 0.17$ (hard ceiling: `6` bosons, Lean 4 Theorem 15).
   - **F3 (Free-fermionic D-term & Banks–Zaks `2412.01914`):** Banks–Zaks stabilizes only the dilaton, leaving $>20$ geometric moduli unstabilized; D-term branch retains dilaton runaway.
   - **F4 (`SO(16)xSO(16)` circle enhancements `2307.13745`):** `0/107` local minima (99 tree-tachyonic, 8 unstable extrema; Hessian invariant under CC shift); no 3-generation SM.
   - **F5 (Rigid asymmetric orbifolds `2406.00185`):** Dilaton runaway $|\nabla V|/V = 2\sqrt{2} \approx 2.8284$ persists; no 3-generation SM.
   - **Universal `W29-NS` invariants unchanged:** Orientifold runaway slope $\sqrt{6} \approx 2.4495$, heterotic Casimir radion tachyon $\eta_V < -16/3$ (Lean 4 Theorem 14), Freund–Rubin $\mathrm{AdS}_4 \times S^3 \times S^3$ BF violation ($m^2/\Lambda = -0.4051 < -3/8$) & WGC brane decay ($\beta_1 = \sqrt{3/2}, \beta_5 = \sqrt{5/3}$), and Dudas–Mourad 10D singularities.

3. **`W28-B2` Large-$h^{1,1}$ KKLT / PFV (`0 / 16` published & `0 / 1,159,086` `CMMNS26` unlocked):**
   - **Moderate-$W_0$ (`MMNS24` Ex1–5, `CMMNS26` Ex1–6, and all `1,159,086` `CMMNS26` vacua):** Removing the single $\overline{D3}$ pair ($Q = -2$ covering) causes an exact **D3-tadpole Gauss-law overflow** $Q_{\rm rem}^{\rm cov} = Q_O^{\rm cov} - Q_{\rm flux+bdl}^{\rm cov} = -2 < 0$ (deficit **`-8`** relative to a minimal `+6` fractional-D3 SM quiver, Lean 4 Theorem 11), while `Jain 2610.28730` ($I_Q = 0$), `BMP07` ($h^{1,1}_- = 0$), `0/347` spare rigid divisors, $\tau_{s,\min}^{\rm ED3} \in [0.039, 0.234] < 1$, and `0` light Kähler QCD axions all persist.
   - **SUSY AdS (`DKMMR21`, 5 vacua):** All `5/5` vacua violate the exact universal CMP floor $m_{3/2,\min} = 413.07524714698\,\mathrm{GeV}$ by **`-12.61` to `-90.43` dex**, and `3/5` violate Eöt-Wash fifth-force bounds by **`-40.00` to `-74.66` dex**.
   - **Minkowski ($W_0 = 0$) KKLT:** Strict non-perturbative runaway ($\partial_T V < 0$ everywhere).

4. **`W29-G` Global F-Theory / Whitney Branes / CY4 (`0 / 11` geometries unlocked):**
   Even at $Q_{\rm throat}^{\rm quot} = 0$, all `5/5` global Whitney / large-$h^{3,1}$ CY4 geometries STILL fail the Tadpole Conjecture at $\alpha_{\rm TC} = 1/3$ (and even worse at $\alpha_{\rm TC} = 0.44$):

| Geometry (`W29-G`) | $Q_O^{\rm quot}$ | Flux Moduli | Zero-Throat TC Margin ($\alpha=1/3$) | Zero-Throat TC Margin ($\alpha=0.44$) | Persisting Non-CC Obstruction |
|---|---|---|---|---|---|
| `CQSV22_Whitney_11_491` | `3332` | `13288` | **`-1097.33`** | **`-2514.72`** | TC backfire (Lean Thm 12); no SM |
| `BBGL20_CP3_CY4` | `972` | `3878` | **`-320.67`** | **`-734.32`** | TC backfire (Lean Thm 12); no SM |
| `TW15_M_max_252_0_303148` | `75852` | `303148` | **`-25197.33`** | **`-57533.12`** | TC backfire (Lean Thm 12); rigid $E_8$ flux breaking obstructed (`LT22`) |
| `CQV20_Whitney_2_132` | `146` | `617` | **`-59.67`** | **`-125.48`** | TC backfire (Lean Thm 12); no SM |
| `CGLP24_FI_Whitney_4_100` | `28` | `100` | **`-5.33`** | **`-16.00`** | TC backfire (Lean Thm 12); `SO(10)xSp(2)` toy |
| `WANG20_max_h11_303148_0_252` | `75852` | `252` | `+75768.00` | `+75741.12` | Open Corner R1: $g_s \sim \mathcal{O}(1)$, `0` Kähler stabilization, `0` SM |
| `CMMNS26_Ex1` / `KS` / `LT22` (5 geoms) | `87–252` | `0–491` | Positive | Positive | $Q_{\rm rem}=-2$ (`CMMNS26`), `Jain` $I_Q=0$, `BMP07` $h^{1,1}_-=0$, or `0` Yukawas/moduli stab (`LT22`) |

![Figure 2: Zero-throat W29-G Tadpole Conjecture audit under idealized CC oracle and non-CC cosmological/inflationary margins](figures/fig2_string_unlock_obstructions_and_inflation_audit.png)

---

## Pillar 4 — Observational, Inflationary & IR Compatibility

**Pillar Status:** `PARTIAL_IR_COMPATIBLE_WITH_COSMOLOGICAL_FUTURE_AND_UV_CONSTRAINTS` (`ir_compatible = true`, `unconditional_cosmo_clear = false`, `conditional_constraints_proven = true`).

- **Slow-Roll Inflation vs Sequestering (`1406.0711v3`, `1604.04000v1`):** Primordial slow-roll inflation ($N = 60$, $V_{\rm inf}^{1/4} \in [10^{10}, 10^{16}]\,\mathrm{GeV}$) is **not** destroyed by sequestering provided inflation exits cleanly and post-inflationary 4-volume dominates:
  - GUT scale ($10^{16}\,\mathrm{GeV}, T_{\rm RH}=10^{15}\,\mathrm{GeV}$): $|\Lambda_{\rm inf}|/V_{\rm inf} = 1.01 \times 10^{-142}$, late-time residue $\log_{10}(|\Lambda_{\rm inf}|/\Lambda_{\rm obs}) = -31.40$ dex (`-28.94` dex no-reheating upper bound).
  - Starobinsky ($7.5 \times 10^{15}\,\mathrm{GeV}, T_{\rm RH}=10^9\,\mathrm{GeV}$): `-37.15` dex.
  - Low-scale ($10^{10}\,\mathrm{GeV}, T_{\rm RH}=10^4\,\mathrm{GeV}$): `-30.40` dex.
  - Conversely, eternal inflation (no exit) drives the worldvolume ratio to `1.0` and is forbidden in global `KP13` sequestering; *Omnia Sequestra* requires $\ge 92.46$ future e-folds at Planck cutoff.
- **Local Gravity, BBN, & SM Higgs Metastability:** Local 4-form sequestering and unimodular gravity satisfy exact PPN $\gamma = 1, \beta = 1$, $\alpha_{\rm 5th} = 0$, and $\Delta N_{\rm eff} = 0$ (whereas localized-dilaton variants `1507.04158v2` fail PPN/fifth-force bounds, and untuned unimodular gravity overshoots $\rho_{\rm BBN}(1\,\mathrm{MeV})$ by `+8.66` dex QCD and `+19.53` dex EW). SM Higgs metastability is preserved under `1604.04000v1` Eq. (34) ($r_{\hat\sigma} > 2, r_\sigma > 0$), whereas linear $\hat\sigma$ ($r_{\hat\sigma} = 1$) flips the Euclidean action sign (`-12 < 0`, Lean 4 Theorem 5).

---

## Independent Verification, Lean 4 Certificate, and Residual Open Corners

- **Zero-Local-Import Cross-Check (`crosscheck_independent.py`):** AST-verified zero local imports; **`18/18` checks passed** with **`max_rel_err = 0.0`**.
- **Pure-`Init` Lean 4.36.0 Formalization (`lean/Wave31TrackA.lean`):** **`18` kernel-checked theorems** (`8` strictly zero-axiom, `10` using only `propext` / `Quot.sound`), zero external imports, zero Mathlib, zero warnings, zero proof holes, zero `Classical.choice`, and **`10/10` live adversarial kernel mutations rejected** (`0` escaped). Scope is strictly bounded to exact algebraic identities, rational inequalities, Weyl-frame exponents, tadpole deficits, and the fail-closed 3-way verdict logic; continuum QFT and 120-digit numerics are audited in Python/SymPy.
- **Residual Open Corners (Why `SCOPED_OBSTRUCTION`, Not Unconditional No-Go):**
  1. Non-perturbative Lorentzian UV completion of unimodular asymptotic safety (`dBEP19`) with proven ghost freedom and dynamical selection of $\Lambda_{\rm int}$ across phase transitions remains unconstructed (open rather than disproven in full generality).
  2. A genuine string/quantum-gravity UV embedding of *Omnia Sequestra* supplying canonical 4-form kinetic terms, resolving the $\pm\sqrt{\cdots}$ branch ambiguity, and taming the Big-Bang $\langle\rho^2\rangle$ UV divergence without violating the membrane WGC remains open.
  3. In string theory (`W29-G`), Open Corner R1 (`WANG20` strong-coupling elliptic CY4 with $h^{1,1}=303148, h^{3,1}=252$) has positive zero-throat tadpole margin (`+75768`), but lacks weak coupling, Kähler stabilization, and a chiral Standard Model; solving the CC problem alone leaves all three walls intact.
