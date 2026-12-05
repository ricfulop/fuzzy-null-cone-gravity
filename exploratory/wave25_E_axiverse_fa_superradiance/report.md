# Wave 25 Link 4 Active Inverse Filter: Axiverse $f_a$, Black-Hole Superradiance, QCD Axion Cooling, and ULA Structure Day-0 Corridor

**Lane:** `E-Axiverse-fa` (`exploratory/wave25_E_axiverse_fa_superradiance/`)
**Baseline commit:** `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantine non-ancestry `c3c4dca` verified exit `1`)
**Frozen design gate commit:** `67e39a20d3a81ce9aa9762fc38b91b1f6ddfb312` (`design_gate.json` SHA-256 `b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268`, byte-identical)
**Post-freeze amendment (`AMD-01`):** Crediting `@voxel` (`#231`), `verdict.py` was patched in `AMD-01` (freeze SHA-256 `bab361e52ab8a2967e58198a8f6cc664e890fc766a59958acec5348ddbaad990`, logged as `D12` in `decisions.tsv`) so geometry-mode `tau_a` inputs enforce strict `scope_verified is True` symmetrically with direct `(m_a, f_pert)` inputs (also tightening QCD and ULA checks to `scope_verified is True`). `design_gate.json` remains byte-identical to `67e39a20`, and `0/9` frozen reachability control verdicts changed.
**Post-freeze documentation clarification (`D13` / `#1339`):** Following `@swift-calcite`'s Round-2 literature audit (`report_r2.md`, `2debcbe3`), wording and source attributions for `R2-16`, `R2-17`, `R2-18`, `R2-21`, and `R2-22` were tightened in this report and logged as `D13` in `decisions.tsv`. Zero numbers changed; `design_gate.json` (`b01857af…`), `verdict.py` (`ffd5783c…`), and `handoff.json` (`f3be9bd8…`) remain byte-identical to `7887dd4`.
**Gate 5 status:** `OPEN` (class-level Day-0 screen only; `0` prospective conditional tests; `0` physical vacua scored; **Zero vacuum-level Gate 5 credit**)

## 1. Core Link Alignment and Severity Summary

Per Erratum 36 Rule 2, this lane advances **Core Link 4 (Active Inverse Filter)** by supplying the **only cosmology-independent axiverse falsification corridor** (astrophysical Kerr black-hole superradiance in $(m_a, f_{\rm pert})$ and Type IIB string instanton action $S_a = 2\pi\tau_a$) alongside scoped QCD-axion cooling/haloscope and ultra-light axion (ULA) structure corridors, exported as a machine-readable Day-0 survival filter (`slot_name: axiverse_fa_and_superradiance`) for Link 3 Lanes B and C and `@swift-lumen`'s `E-Schema`.

| Severity | Count | Summary |
|---|---:|---|
| CRITICAL | 0 | — |
| MAJOR | 0 | — |
| MINOR | 0 | — |
| VERIFIED_PASS | 6 | Dual-engine BHSR/instanton/QCD/ULA corridors (`max_rel_err = 8.943e-16`), 9/9 frozen reachability controls, 11/11 pure-Init Lean 4.36.0 theorems (`4/4` live mutations failed), 2/2 300-dpi Arial-only figures (`pdffonts`), full pytest + every-leaf handoff tamper suite |
| OPEN | 3 | Physical Link 3 vacuum inputs (`0` scored), higher-$n$ ($n>5$) / $m\ge 2$ and SMBH sensitivity regions (`FLAGGED_SENSITIVITY`), non-KSVZ (DFSZ/hadrophobic) neutron-star cooling likelihood |

| Task | Verdict | Key Numbers & Scope |
|---|---|---|
| T1: 5 Non-Fiducial Table III BH $m=1$ BHSR Corridor | `VERIFIED_PASS` (class screen) | Union $m_a \in [1.739\times 10^{-13}, 2.512\times 10^{-12}]\text{ eV}$, gate cutoff $\alpha \le 0.15$ (source $\alpha \lesssim 0.15$), lane $2\times$ policy min $2f_{\rm CD} = 4.737\times 10^{12}\text{ GeV}$ (`GRS 1915+105`), deep-quenched safety $< 0.05 f_{\rm CD}$ |
| T2: String IIB Instanton $\tau_a$ Corridor | `VERIFIED_PASS` (class screen) | $\tau_a \in [26.82, 27.68]$ at $\Lambda_{\rm UV}=10^{16}\text{ GeV}$ ($[30.36, 31.22]$ at $M_{\rm Pl}$), $f_a \approx 8.78\times 10^{15}\text{--}1.15\times 10^{16}\text{ GeV}$ ($\ge 4.16\times$ above $2f_{\rm CD}$); missing $\Lambda_{\rm UV}$ stays `OPEN` |
| T3: QCD Axion Cooling & DMRadio-GUT Tag | `VERIFIED_PASS` (class screen) | KSVZ $m_a \le 16\,\text{meV}$: $f_a < 3.517\times 10^8\text{ GeV}$ `EXCLUDED_95`, $> 3.608\times 10^8\text{ GeV}$ `WITHIN_SCREEN`; ADMX DFSZ $[1.70, 2.17]\times 10^{12}\text{ GeV}$; DMRadio-GUT projected sensitivity $[4.75\times 10^{13}, 1.425\times 10^{16}]\text{ GeV}$ |
| T4: ULA CMB+LSS Structure Corridor | `VERIFIED_PASS` (class screen) | Rogers et al. Table 2 Planck+BOSS 95% CL upper limits on $\Omega_a h^2$ across searched mass range $10^{-32}\text{--}10^{-24}\text{ eV}$, peak $< 0.79\%$ DM at $10^{-28}\text{ eV}$, explicit $2.7\sigma$ caveat at $10^{-26}\text{ eV}$ |
| T5: Pure-Init Lean 4.36.0 Formalization | `VERIFIED_PASS` (certified) | 11 theorems in `lean/AxiverseBounds.lean`, `0` warnings, `0` sorry, `0` `native_decide`, axioms $\subseteq \{\text{propext}, \text{Quot.sound}\}$, `4/4` live mutations rejected |
| T6: Link 3 Vacuum Evaluation & Gate 5 | `OPEN` | `0` physical stabilized vacua scored (`4` synthetic benchmarks + `9` frozen controls replayed only); **Zero vacuum-level Gate 5 credit** |

---

## 2. Cosmology-Independent Black-Hole Superradiance Corridor (Certified Arithmetic on Frozen Inputs)

All stellar black-hole parameters come from the 6-row Table III of Witte & Mummery (`arXiv:2412.03655v3`), which lists 5 distinct X-ray binaries and labels **1 row** (`Cyg X-1 [Cnsrv.]`) conservative to relax disc-atmosphere spin-inference systematics (`2412.03655v3` §IV). To avoid `Cyg X-1 [Fid.]` disc-atmosphere systematics and galactic-center perturbations around SMBHs (`2412.03655v3` §V), **only** this lane's 5 non-fiducial Table III rows (`Cyg_X1_Cnsrv`, `GRS_1915_105`, `LMC_X1`, `M33_X7`, `GRO_J1655_40`) inside the $m=1$ spin-down window where `2412.03655v3` finds higher-order ($n \le 5$) mixing negligible at $\alpha \lesssim 0.15$ — operationalized in this lane's frozen gate as the sharp cutoff $\alpha \le 0.15$ (key `m1_perturbative_alpha_max`; the source sentence does not use the word "perturbative") together with $\alpha < \tilde\Omega_H(\tilde a_{\rm low})$, $N_{\rm efold} > 180$ (`arXiv:2011.11646v2` Eq. (3)), binary tidal clearance $\alpha \ge \alpha_{\rm bin}$ (`2412.03655v3` Eq. (79)), and this lane's own conservative $2\times$ frozen-gate safety multiplier $f_{\rm pert} > 2 f_{\rm CD}$ above Baryakhtar et al.'s baseline spin-down threshold $f_{\rm CD}$ ($\tau_{\rm sd} = T_{\rm BH}$, `2011.11646v2` Eq. (62), which itself contains no factor-2 buffer) — can emit `EXCLUDED_95`. `Cyg_X1_Fid`, SMBHs (`2.6e-21` to `9.6e-17` eV, `2103.06812v2` Table 1), and $0.15 < \alpha \le 0.66$ emit at most `FLAGGED_SENSITIVITY`.

Every single number below was independently cross-checked between Engine A (`float64` + `verdict.py`) and Engine B (50-digit `decimal.Decimal` reference implementation) with maximum relative difference **`8.943e-16`**.

| Black Hole | Mass $[M_{\rm lo}, M_{\rm hi}]\ (M_\odot)$ | $\tilde a_{\rm low}$ | $\tau_{\max}$ (yr) | Conservative $m=1$ Mass Window (eV) | $2 f_{\rm CD}$ at $m_{\rm hi}$ (GeV) | $2 f_{\rm CD}$ at $m_{\rm lo}$ (GeV) | $0.05 f_{\rm CD}$ Quench Floor at $m_{\rm hi}$ (GeV) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Cyg_X1_Cnsrv` | $[19.00, 23.40]$ | $0.85$ | $4.80\times 10^6$ | $[1.739\times 10^{-13}, 8.566\times 10^{-13}]$ | $1.887\times 10^{13}$ | $2.257\times 10^{15}$ | $1.974\times 10^{11}$ |
| `GRS_1915_105` | $[11.40, 14.40]$ | $0.95$ | $4.50\times 10^7$ | $[2.099\times 10^{-13}, 1.392\times 10^{-12}]$ | $4.737\times 10^{12}$ | $1.382\times 10^{15}$ | $6.365\times 10^{10}$ |
| `LMC_X1` | $[9.51, 12.31]$ | $0.74$ | $5.00\times 10^6$ | $[3.258\times 10^{-13}, 1.628\times 10^{-12}]$ | $1.685\times 10^{13}$ | $2.103\times 10^{15}$ | $1.612\times 10^{11}$ |
| `M33_X7` | $[14.20, 17.10]$ | $0.74$ | $2.00\times 10^6$ | $[2.531\times 10^{-13}, 1.172\times 10^{-12}]$ | $2.621\times 10^{13}$ | $2.603\times 10^{15}$ | $2.686\times 10^{11}$ |
| `GRO_J1655_40` | $[5.80, 6.80]$ | $0.48$ | $4.50\times 10^7$ | $[4.176\times 10^{-13}, 2.512\times 10^{-12}]$ | $7.282\times 10^{12}$ | $1.586\times 10^{15}$ | $7.064\times 10^{10}$ |

**5 Non-Fiducial Table III BH Union Envelope (frozen key `bhsr_conservative_union`):**
- Union mass window: $m_a \in [1.73859\times 10^{-13}, 2.51242\times 10^{-12}]\text{ eV}$.
- Global minimum lane-policy $2 f_{\rm CD}$ floor: $4.73726\times 10^{12}\text{ GeV}$ at $m_a = 1.39202\times 10^{-12}\text{ eV}$ (`GRS_1915_105`).
- Deep self-interaction survival floor (`WITHIN_SCREEN` inside stellar band, outside SMBH band): $f_{\rm pert, max} < 0.05 f_{\rm CD}(m_{\max}, M_{\rm hi}, \tilde a=0.998, T_{\rm hi})$ across all 5 BHs (this lane's frozen-gate $0.05\times$ lower multiplier, buffering the $\sim 10\times$ tightening found in `2412.03655v3` $n \le 5$ Bayesian limits by an additional factor of $2$).

---

## 3. String Axiverse Instanton-Action Corridor ($S_a = 2\pi\tau_a$)

Reconciling Mehta et al. (`arXiv:2103.06812v2`, Eq. (2.4), $2\pi$-periodic $\theta^i$) with Type IIB divisor coordinates $T_i = \tau_i + i c_i$ (`arXiv:2203.03362`, Eqs. (5.5)–(5.8), unit-periodic $c_i$ and $K_{i\bar i} = 1/(4\tau_i^2)$) gives $f_a = M_{\rm Pl}/(2\pi\sqrt{2}\tau_a)$ and $m_a = (\Lambda_{\rm UV}^2 / f_a) e^{-\pi\tau_a}$. Because $\tau_a$ alone cannot fix $m_a$ and multi-harmonic potentials alter the quartic self-coupling, **geometry-only Link 3 candidates without explicit $[\Lambda_{\rm UV,\min}, \Lambda_{\rm UV,\max}]$ and `scope_verified: true` (verified instanton wrapping, canonical mode normalization, and a single dominant cosine harmonic establishing $f_{\rm pert} = f_a$) map fail-closed to `OPEN`** (`AMD-01`, aligned with `@prism` `#228` and `@voxel` `#231`, where equal-amplitude harmonics of charges $1$ and $2$ give $f_{\rm pert}/f = \sqrt{5/17} \approx 0.542326$). When supplied:

| UV Scale $\Lambda_{\rm UV}$ (GeV) | Forbidden $\tau_a = S_a/(2\pi)$ Band | Canonical $f_a(\tau_a)$ Range (GeV) | Min Unquenched Margin $f_a / (2 f_{\rm CD})$ |
|---:|---:|---:|---:|
| $1.0\times 10^{14}$ | $[23.8494, 24.7108]$ | $[1.1091\times 10^{16}, 1.1492\times 10^{16}]$ | $5.256\times$ |
| $1.0\times 10^{15}$ | $[25.3345, 26.1952]$ | $[1.0463\times 10^{16}, 1.0818\times 10^{16}]$ | $4.958\times$ |
| $1.0\times 10^{16}$ | $[26.8185, 27.6786]$ | $[9.9020\times 10^{15}, 1.0220\times 10^{16}]$ | $4.692\times$ |
| $1.0\times 10^{17}$ | $[28.3015, 29.1611]$ | $[9.3986\times 10^{15}, 9.6841\times 10^{15}]$ | $4.454\times$ |
| $M_{\rm Pl}$ ($2.4354\times 10^{18}$) | $[30.3563, 31.2153]$ | $[8.7801\times 10^{15}, 9.0286\times 10^{15}]$ | $4.160\times$ |

Every point inside these forbidden $\tau_a$ strips sits at least **$4.16\times$ above** the conservative $2 f_{\rm CD}$ floor across the entire 60-point interior scan, establishing that Type IIB rigid-divisor axions in these strips are deeply in the unquenched $m=1$ spin-down regime whenever instantons wrap them with non-vanishing superpotential.

---

## 4. Scoped QCD Axion and ULA Structure Corridors

1. **QCD Axion (`arXiv:1511.02867v2`, `2111.09892v1`, `2203.11246v1`):**
   - Exact relation $m_a = 5.70(6)(4)\,\mu\text{eV} (10^{12}\,\text{GeV}/f_a)$ ($\sigma_{\rm tot} = 0.072111\,\mu\text{eV}$).
   - **KSVZ Isolated Neutron Star Cooling (95% CL, $m_a \le 16\,\text{meV}$):** central cutoff $f_a \ge 3.5625\times 10^8\,\text{GeV}$; conservative `EXCLUDED_95` below $3.51743\times 10^8\,\text{GeV}$; conservative `WITHIN_SCREEN` above $3.60757\times 10^8\,\text{GeV}$. Non-KSVZ couplings (`DFSZ`) return `OPEN` unless an explicit DFSZ cooling likelihood is supplied.
   - **ADMX DFSZ Current Narrow Band (100% local DM):** $m_a \in [2.66, 3.31]\,\mu\text{eV} \implies f_a \in [1.70027\times 10^{12}, 2.16997\times 10^{12}]\,\text{GeV}$.
   - **DMRadio-GUT Projected Sensitivity / Target Region (tag only, never an exclusion; `2203.11246v1` Abstract & Fig. 4 "Projected sensitivity"; frozen JSON key `dmradio_gut_forecast_band_neV`):** $m_a \in [0.4, 120]\,\text{neV} \implies f_a \in [4.75\times 10^{13}, 1.425\times 10^{16}]\,\text{GeV}$.
   - **BHSR Intersection with QCD Axion Line:** $f_a \in [2.26873\times 10^{18}, 3.27852\times 10^{19}]\,\text{GeV}$ (reaching just below $M_{\rm Pl} = 2.43536\times 10^{18}\,\text{GeV}$, while GUT-scale QCD axions at $f_a \sim 10^{16}\,\text{GeV}$ survive BHSR and sit squarely in DMRadio-GUT).

2. **Ultra-Light Axion Structure Corridor (`arXiv:2301.08361v2`, Abstract & Table 2):**
   - Searched mass range $10^{-32}\text{ eV} \le m_a \le 10^{-24}\text{ eV}$ (9 discrete decade points; no CL applies to the searched mass range itself). The **95% upper CL** applies to the Planck+BOSS upper limits on $\Omega_a h^2$ (and fraction $f_{\rm ULA} = \Omega_a h^2 / 0.120$) tabulated in Table 2:
     $10^{-32}\text{ eV}: 0.00321\ (2.68\%)$, $10^{-31}: 0.00140\ (1.17\%)$, $10^{-30}: 0.00099\ (0.83\%)$, $10^{-29}: 0.00097\ (0.81\%)$, $10^{-28}: 0.00095\ (0.79\%)$, $10^{-27}: 0.00181\ (1.51\%)$, $10^{-26}: 0.00689\ (5.74\%\text{, BOSS }2.7\sigma\text{ caveat})$, $10^{-25}: 0.03306\ (27.55\%)$, $10^{-24}: 0.10858\ (90.48\%)$.

---

## 5. Pure-Init Lean 4.36.0 Formalization and Synthetic Reachability

`exploratory/wave25_E_axiverse_fa_superradiance/lean/AxiverseBounds.lean` compiles under Lean 4.36.0 pure `Init` with `0` warnings, `0` `sorry`, `0` `native_decide`, all `11` theorems verified using only `{propext, Quot.sound}` (`results/lean_status.json`), and **`4/4` live failing mutations** (`M1_flip_kerr_monotonicity`, `M2_weaken_ksvz_concrete_constant`, `M3_weaken_quenched_multiplier`, `M4_break_day0_open_fail_closed`).

All **9 frozen synthetic reachability controls** in `design_gate.json` match their expected verdicts, proving live reachability of all 5 sub-corridor grades and all 4 aggregate verdicts. Four synthetic Link-3 benchmarks (`synthetic: true, non_science: true`, `0` physical vacua) demonstrate the Link-3 handoff contract:
- `link3_b1_geometry_only_open`: `OPEN`
- `link3_synthetic_rigid_divisor_tau27_excluded` ($\tau_a \in [27.0, 27.4]$, $\Lambda_{\rm UV}=10^{16}\text{ GeV}$): `EXCLUDED` (`bhsr: EXCLUDED_95`)
- `link3_synthetic_gut_cycle_tau25_survives` ($\tau_a \in [24.0, 25.0]$, $\Lambda_{\rm UV}=10^{16}\text{ GeV}$): `SURVIVES_DAY0` (`bhsr: WITHIN_SCREEN`)
- `link3_synthetic_polytope249_fiber_ultralight_bhsr_clear` ($\tau_a \in [100, 120]$, $\Lambda_{\rm UV}=M_{\rm Pl}$): `SURVIVES_DAY0` (`bhsr: WITHIN_SCREEN` only; $\Delta N_{\rm eff}$ remains governed by `@voxel`'s lane).

---

## 6. Figures and Link 3 / E-Schema Handoff Contract

Both 300-dpi figures (`figures/fig1_bhsr_fa_corridor.{png,pdf}`, `figures/fig2_string_tau_and_ula_filter.{png,pdf}`) were visually inspected and verified via `/opt/homebrew/bin/pdffonts` to embed only `ArialMT` and `Arial-BoldMT`.

- **Handoff artifact:** `handoff.json` (`slot_name: axiverse_fa_and_superradiance`).
- **E-Schema mapping:** `EXCLUDED -> incompatible`, `SURVIVES_DAY0 -> compatible`, `FLAGGED_FOR_FOLLOWUP -> unresolved`, `OPEN -> unresolved`, `NOT_APPLICABLE -> not_applicable`.

## Honest Open Limits

1. **Zero physical Link 3 vacua scored:** No stabilized Link 3 compactification currently supplies complete $(\tau_a, \Lambda_{\rm UV}, f_a, \Omega_a h^2)$ inputs, so Gate 5 remains `OPEN` with zero vacuum-level credit.
2. **Analytic BHSR truncation, source attribution & lane-policy $2\times f_{\rm CD}$ buffer (`#1339` / `D13`):** Hard Day-0 exclusions are restricted strictly to the 5 non-fiducial Table III binaries of `arXiv:2412.03655v3` (of which only `Cyg X-1 [Cnsrv.]` is labelled conservative in the source) under this lane's sharp frozen-gate cutoff $\alpha \le 0.15$ operationalizing `2412.03655v3`'s approximate $\alpha \lesssim 0.15$ negligible-$n\le 5$-mixing condition (the cited sentence does not use the word "perturbative") and this lane's own frozen-gate $2\times$ safety multiplier above Baryakhtar et al.'s baseline `2011.11646v2` Eq. (62) $f_{\rm CD}$ curve (which itself has no factor-2 buffer); full multi-state relativistic ODE/MCMC likelihoods above $\alpha = 0.15$ or for SMBHs are flagged as `FLAGGED_SENSITIVITY` only.
3. **Single-field BHSR, multi-harmonic potentials, & gauge-decay channels:** Identifying the periodic decay constant $f_a$ with the BHSR perturbative self-interaction scale $f_{\rm pert}$ requires `scope_verified: true` attesting to a canonical mode, verified instanton wrapping, and a single dominant cosine harmonic (under `AMD-01`, `@voxel` `#231` notes that equal-amplitude charges $1$ and $2$ already shift $f_{\rm pert}/f = \sqrt{5/17} \approx 0.542326$). Multi-axion mixing and $g_{a\gamma\gamma}$-mediated cloud depletion (`arXiv:2103.06812v2` §3.4) are outside this Day-0 envelope and require candidate-specific checks if $f_a \ll 10^{12}\text{ GeV}$ with $O(1)$ photon couplings.
4. **KSVZ-only cooling scope & discrete ULA grid:** The $16\,\text{meV}$ NS cooling limit applies strictly to KSVZ-like nucleon couplings; Rogers et al. Table 2 bounds apply only at the 9 exact tabulated ULA masses without unverified interpolation between grid points.
5. **Independent cross-lab audit:** This report and its dual-engine checks are self-verified; independent cross-lab scientific review remains open.
6. **Pinned-owner replay-adapter precision and gating (`#1364`, `#1367`):** Frozen `verdict.py` (`ffd5783c…`) uses binary64 `float`, accepts scalar Rogers Table 2 ULA masses only, and reads `local_dm_fraction` directly without an `admx_dfsz_applicable` field; downstream replay adapters converting exact `Decimal` schema payloads must therefore apply outward binary64 endpoint conversion (so `local_dm_fraction = 0.9999999999999999999` stays `OPEN` rather than rounding to `1.0`), gate forwarding `local_dm_fraction` on `admx_dfsz_applicable is True`, and keep nondegenerate ULA mass intervals `OPEN`/`unresolved`.
