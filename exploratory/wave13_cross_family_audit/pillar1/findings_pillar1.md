# Wave 13 cross-family audit: Wave 12 Pillar 1 (BH interior, Kerr echoes, Page remnant)

**Executive summary** (1 CRITICAL, 7 MAJOR, 6 MINOR, 10 VERIFIED_PASS):
- PASS: Leaver QNMs, SN reflectivity, the +55.52% gain, $|R_B(\omega_{220})|$ = 0.009135 / 0.1415 / 0.8463 and the χ = 0.99 shifts (+176.6%, +67.0%, +199.5%) all reproduce exactly and are converged.
- CRITICAL P1-C1: the Page-circuit headline is true by construction. "Purification at n_core = 0" is a hard-coded `return 0.0`; `f_rel_min ≥ 84.63%` and `1 − 1.42e-79` are closed-form arithmetic, reproduced bit-for-bit with no circuit.
- `max |R_BH R_B| ≤ 0.9998 < 1` is a grid artifact: the dense supremum is 1 − O(1e-7) at every spin, at ω = mΩ_H. Only the weak bound ≤ 1 survives (zero margin); a real-axis bound with a non-analytic $R_B$ does not establish stability.
- High-spin echo energy depends on an unverified Kerr left-reflection phase: at χ = 0.99, E_echo/E_QNM spans 0.030–0.603 (×20) under a global phase rotation.
- Critical spins are fragile to threshold, normalization and interpolation: O5 never reaches SNR 8; ET χ_c 0.161 → 0.198 on a dense grid; η_c(0.98) 2.458 → 2.270.
- LISA SNR is underestimated by √5 (Flanagan-Hughes 1/5 applied on top of a Robson sky-averaged S_n). Correcting it strengthens the LISA claims; the Section 2 Lyapunov-washout conclusion survives.
- TD/FD validates total echo energy only: echo 2 is off by up to 13.8×, and echo 3 has no FD counterpart.
- Lean compiles with standard axioms but does not formalize the prose: thm2 excludes superradiance by hypothesis, thm7 assumes stability, and thm1's premise is false for the solved bounces.

Audited material: `exploratory/wave12_pillar1_bh_interior_and_echoes/` at commit c47be51, specifically the Pillar 1 paragraph of `exploratory/wave12_synthesis/report.md` (line 13) and `exploratory/wave12_pillar1_bh_interior_and_echoes/report.md`. The auditor's model family differs from that of the Wave 12 researcher and of the Wave 12 audit subagents.

## Reproduction

Every probe is a function in `exploratory/wave13_cross_family_audit/pillar1/probes_pillar1.py`.
- **Wave 12 code is imported read-only.** Variants are produced as in-memory source patches whose anchors must match exactly once. No Wave 12 file is executed in place or written.
- **Full results** are in `probe_results_pillar1.json` (strict JSON). It records two non-finite values as `null` together with their JSON paths (see P1-m6).

```bash
cd exploratory/wave13_cross_family_audit/pillar1
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -W ignore probes_pillar1.py                    # full: 290.5 s wall (local CPU, 2 threads)
python3 -W ignore probes_pillar1.py --quick --out /tmp/p1_quick.json   # quick: 71.8 s
python3 -W ignore probes_pillar1.py --only <probe> --out /tmp/p1_<probe>.json   # one probe
python3 -m pytest -p no:cacheprovider -q test_pillar1_probes.py        # 21 tests, 2.7 s
```

Probe runtimes in the full run, in seconds:

| Probe | Seconds |
| :--- | ---: |
| ergoregion_supremum | 98.5 |
| leaver_qnm | 0.2 |
| sn_reflectivity_convergence | 45.7 |
| left_reflection_phase | 3.7 |
| echo_grid_convergence | 32.6 |
| cavity_phase_sensitivity | 7.0 |
| snr_critical_spin | 72.5 |
| snr_normalization | 0.9 |
| td_vs_fd | 16.7 |
| bounce_scaling | 2.5 |
| page_circuit | 1.9 |
| lean | 2.6 |
| wave12_tests_readonly | 5.5 |
| section2_lisa_corrected | 0.2 |

Literature cited below (URLs given; values quoted from these sources, no datasets downloaded):
- Leaver (1985), https://doi.org/10.1098/rspa.1985.0119
- Berti, Cardoso & Starinets (2009), https://arxiv.org/abs/0905.2975
- Berti, Cardoso & Will (2006), https://arxiv.org/abs/gr-qc/0512160
- Flanagan & Hughes (1998), https://arxiv.org/abs/gr-qc/9701039
- Robson, Cornish & Liu (2019), https://arxiv.org/abs/1803.01944. Read for this audit: eqs. 2, 4, 7–9, 13 and 28.
- Oshita, Wang & Afshordi (2020), https://arxiv.org/abs/1905.00464
- Wang, Oshita & Afshordi (2020), https://arxiv.org/abs/1905.00446
- Nakano, Sago, Tagoshi & Tanaka (2017), https://arxiv.org/abs/1704.07175
- Maggio, Pani & Ferrari (2017), https://arxiv.org/abs/1703.03696
- Ashtekar, Olmedo & Singh (2018), https://arxiv.org/abs/1806.00648 and https://arxiv.org/abs/1806.02406
- Page (1993), https://arxiv.org/abs/gr-qc/9305007
- Ajith (2011), https://arxiv.org/abs/1107.1267
- Hild et al. (2011), https://arxiv.org/abs/1012.0908

---

## CRITICAL

### P1-C1: The headline Page-circuit "purification" and "release fraction" are true by construction, not circuit evidence

- **SEVERITY:** CRITICAL (circular: headline claims not established by the evidence cited for them).
- **Claim:**
  - Synthesis, `exploratory/wave12_synthesis/report.md:13`: "our 14-qubit Page circuit (`d = 16,384`) confirms complete purification (`S_rad -> 0`) at `n_core = 0` and shows that Planck-area remnants force pre-bounce entropy release `f_rel_min >= 84.63%` in 14 qubits (`1 - 1.42e-79` at `10 M_sun`)".
  - Also `exploratory/wave12_pillar1_bh_interior_and_echoes/report.md:20`, `:73` and `:76`.
- **Code location:**
  - `exploratory/wave12_pillar1_bh_interior_and_echoes/module1c_bounce_page_remnant_audit.py:82-83`: `if n_rad <= 0 or n_rad >= psi_tensor.ndim: return 0.0`. With all 14 qubits emitted, the entropy is returned without looking at the state.
  - `module1c_bounce_page_remnant_audit.py:213`: `f_rel_min_circuit_dq = 1.0 - (s_bek_dq / s_bh0_circuit)` with `s_bh0_circuit = 14 ln 2` (`:189`).
  - `module1c_bounce_page_remnant_audit.py:251`: `unreleased_deficit_ratio_Planck_core = (Delta_q/4) / (4 pi (M/M_Pl)^2)`.
  - Wave 12 test `exploratory/wave12_pillar1_bh_interior_and_echoes/test_wave12_pillar1.py:162` asserts the stored flag `purified_to_1e_13 is True`.
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only page_circuit --out /tmp/p1_page.json`. Code: `probes_pillar1.py:892` (`probe_page_circuit`).
  - Tests `test_page_purification_hardcoded_live` and `test_page_release_fraction_closed_form`.
- **Observed output:**
  - `entanglement_entropy_rad(np.ones((2,)*14)*3.0, 14)` returns `0.0` for an unnormalised, unphysical tensor (`S_rad_returned_for_garbage_tensor_n_rad_14: 0.0`).
  - `f_rel_min_circuit_closed_form = 1 - (Delta_q/4)/(14 ln 2) = 0.8463213543049164`, which equals the stored `f_rel_min_circuit_Delta_q` exactly.
  - `unreleased_fraction_10Msun_closed_form = 1.4217931587263984e-79`, which equals the stored value exactly.
  - Neither number reads any circuit output.
  - The Bekenstein verdicts compare the measured `S_core` with `Delta_q/4 = 1.4913` nats. With at least 2 scrambling layers, `S_core` saturates at `n_core ln 2`: n_core = 2 gives 1.3853–1.3861, n_core = 4 gives 2.7602–2.7665 and n_core = 6 gives 3.9419–4.0380 (5 seeds × {2, 5, 8} layers). The verdict therefore reduces to the arithmetic `2 ln 2 < 1.4913 < 3 ln 2`: a violation occurs if and only if n_core ≥ 3.
  - With 1 layer, n_core = 4 gives S_core between 1.286 and 2.364 across seeds, so some seeds comply with the bound.
- **Why it matters:**
  - Global purity of a state evolved by unitary gates from a pure product state makes `S_rad(all qubits) = 0` an identity. It needs no simulation and cannot "confirm" anything about black-hole information release. The code does not even evaluate it.
  - The 84.63% and `1 − 1.42e-79` figures are definitions: one minus the Bekenstein capacity of a Planck-area core divided by the initial entropy. They hold for any circuit, or none.
  - Presenting them as outputs of a 16,384-dimensional unitary simulation overstates the evidence. The physics statements themselves (unitarity implies final purity; a Planck-area core can hold only $A_{\min}/4G$ nats) are textbook-true.
  - What the circuit genuinely shows is the Page curve, matching the Page (1993) formula within 0.0095 nats, and the S_core saturation.
- **Remediation:**
  - Re-label these items as "analytic identity / bookkeeping", not "circuit confirms".
  - Remove the early return, or compute the SVD with `d_bh = 1`, so that the n_core = 0 value is at least computed.
  - Make `f_rel_min` a derived consequence of the measured `S_core(n_core)` curve, for example the smallest released fraction with S_core ≤ S_Bek, interpolated in n_core.
  - Report the depth dependence (1 layer vs ≥ 2 layers).

---

## MAJOR

### P1-M1: `max |R_BH R_B| ≤ 0.9998 < 1` is a sampling artifact; the true supremum is 1 at every spin (marginal, not strict, stability)

- **SEVERITY:** MAJOR (the stated numeric bound is false; only the weak inequality ≤ 1 survives, which leaves no stability margin).
- **Claim:**
  - Synthesis `:13`: "preserving ergoregion stability (`max |R_BH * R_B| <= 0.9998 < 1` across all spins)".
  - Pillar report `:18` (table) and `:87`: "the cavity round-trip factor satisfies `max |R_BH * R_B| <= 0.9998 < 1` across every spin, eliminating the classical Kerr ergoregion instability".
  - Pillar report `:117`: "(`max |R_BH * R_B| = 0.99740`) ... the ergoregion stability ceiling `max |R_BH * R_B| < 1` is strictly invariant".
- **Code location:**
  - `exploratory/wave12_pillar1_bh_interior_and_echoes/module1d_kerr_superradiant_echo_phase.py:765` takes the maximum over the 4500-point grid `:729` (dω = 2.9e-4), spline-upsampled from 240 SN nodes (`:728`).
  - `:861`: `boltzmann_ergoregion_stable = max_loop_boltz < 1.0`.
  - The Wave 12 tests `test_wave12_pillar1.py:218` and `:228` re-read these flags.
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only ergoregion_supremum --out /tmp/p1_ergo.json`. Code: `probes_pillar1.py:365`.
  - The probe evaluates the patched SN solver directly, without a spline, on 481 geometrically clustered points around ω = mΩ_H (|δ| from 1e-8 to 0.3) plus 900 uniform points.
  - Tests: `test_ergoregion_sup_is_one_not_09998` and `test_ergoregion_live_threshold_product`.
- **Observed output:**

| χ | dense sup \|R_BH R_B\| (at ω − mΩ_H) | \|R_BH\|² at mΩ_H | s·T_H | Wave 12 grid max (stored) | nearest grid node to mΩ_H |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 0.30 | 0.99999999999 (0) | 0.99999999998 | 1.1e-5 | 0.999710 (0.999710) | 2.3e-5 |
| 0.68 | 0.999999994 (0) | 0.999999988 | 0.0048 | 0.999817 (0.999817) | 1.2e-5 |
| 0.90 | 0.99999993 (0) | 0.99999985 | 0.099 | 0.998700 (n/a) | 7.0e-5 |
| 0.95 | 0.99999989 (0) | 0.99999978 | 0.208 | 0.999218 (0.999218) | 2.5e-5 |
| 0.98 | 0.99999987 (0) | 0.99999975 | 0.340 | 0.995443 (0.995443) | 9.0e-5 |
| 0.99 | 0.99999987 (0) | 0.99999974 | 0.412 | 0.997397 (0.997397) | 8.7e-5 |
| 0.998 | 0.99999986 (0) | 0.99999973 | 0.507 | 0.994881 (n/a) | 9.5e-5 |

  - The Wave 12 grid maxima are reproduced to 1e-9 relative (column 5). They are the values at the grid node nearest to the threshold.
  - Refining the χ = 0.99 echo grid (probe `echo_grid_convergence`) raises the same quantity from 0.99740 (4500 points) to 0.99980 (18000), 0.99986 (72000) and 0.99999973 (291001, threshold-clustered).
  - The product never exceeds 1: `product_strictly_below_1_away_from_threshold = True`. The reason is that near threshold $|R_{BH}|^2 \approx 1 - s\,\delta$ while $R_B^2 = e^{-|\delta|/T_H}$, so the product stays ≤ 1 if and only if $s\,T_H < 1$. Measured $s\,T_H \le 0.564$ for χ ≤ 0.9999 (fixed solver; see P1-m6).
- **Why it matters:**
  - The quoted bound advertises a stability margin of 2e-4 to 2.6e-3. In fact the round-trip gain reaches 1 at ω = mΩ_H for every spin, where |R_BH| = 1 and R_B = 1.
  - The system is therefore marginal. Near-threshold cavity modes have loop gain arbitrarily close to 1, and the high-spin echo energy is dominated by such near-threshold resonances (see P1-M4: ω220(0.99) = 0.8709 lies only 0.0033 above mΩ_H = 0.8676).
  - Absence of the ergoregion instability is a statement about poles of the cavity response in the upper-half complex ω plane. A real-axis bound with sup = 1 gives no small-gain margin.
  - In addition, $R_B(\omega) = -e^{-|\omega - m\Omega_H|/2T_H}$ is non-analytic at ω = mΩ_H, so a Nyquist or small-gain argument does not directly apply.
  - The qualitative "≤ 1" agrees with the OWA argument in Wang, Oshita & Afshordi (2020). The stronger wording ("eliminating", "strictly invariant ceiling < 1") is not established.
- **Remediation:**
  - Report "sup over real ω = 1, attained only at ω = mΩ_H; product < 1 elsewhere because s·T_H < 1".
  - Drop 0.9998 and 0.99740.
  - Establish stability either from the complex resonances, using an analytic surrogate for R_B such as $|\delta| \to \sqrt{\delta^2 + \epsilon^2}$ with ε → 0, or from a Kerr time-domain run. Cite Maggio, Pani & Ferrari (2017) for the quenching criterion.
  - Replace the JSON-flag tests with a live threshold-resolved check.

### P1-M2: The critical spins and η_c are fragile to the detection threshold, SNR normalization and interpolation

- **SEVERITY:** MAJOR (materially fragile under defensible alternatives).
- **Claim:**
  - Synthesis `:13`: "`100 M_sun @ 400 Mpc` crosses at `chi_c = 0.753` (LIGO O5) and `0.161` (ET)"; LISA "clears `SNR = 5` at `chi_c = 0.0` (up to `eta_c = 2.458` at `chi = 0.98`, clearing Lyapunov broadening `eta_Lyap = 2.10660`)".
  - Pillar report `:18`, table `:90-96`, `:98`.
- **Code location:**
  - `module1d_kerr_superradiant_echo_phase.py:727` uses an 8-point χ grid `[0, 0.3, 0.5, 0.68, 0.85, 0.95, 0.98, 0.99]`, and `:918-926` (`find_chi_c`) interpolates linearly on it.
  - `:732`: `eta_grid = [0, 0.05, 0.1, 0.2, eta_H, 0.5, 0.8, 1.2, eta_Lyap, 3.5, 5.0]` with linear interpolation (`:887-897`).
  - The SNR is computed in `module1b_rw_zerilli_echo_microphysics.py:565-587`, with fixed `eps_rd = 0.01` (`:572`) and threshold 5.
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only snr_critical_spin --out /tmp/p1_snr.json`. Code: `probes_pillar1.py:663`.
  - The probe uses a 43-point χ grid (step 0.025, plus 0.95–0.99), the unmodified Wave 12 pipeline for each spin, thresholds 5 and 8, wall and phase variants, and a scan of multiplicative SNR factors.
  - Tests: `test_snr_critical_spin_fragility` and `test_eta_c_interpolation_bias`.
- **Observed output.** Values are χ_c at SNR thresholds 5 / 8; "none" means the SNR never reaches the threshold for χ ≤ 0.99.

| Scenario | Wave 12 | 8-pt grid re-interp | dense, base | r_wall 360 M | phase π | phase-avg | η_H dense (W12) | ×0.707 | ×√2 | ×√3 | ×√5 | ×2.5 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| O5 100 M_sun 400 Mpc | 0.753 | 0.7530 / none | 0.7636 / **none** | 0.760 / 0.879 | 0.757 / 0.858 | 0.759 / 0.877 | 0.850 (0.851) / none | 0.862 / none | 0.673 / 0.796 | 0.618 / 0.743 | 0.548 / 0.676 | 0.517 / 0.646 |
| ET 100 M_sun 400 Mpc | 0.161 | 0.1610 / 0.311 | **0.1980** / 0.3157 | 0.198 / 0.316 | 0.198 / 0.316 | 0.198 / 0.316 | 0.278 (0.270) / 0.407 | 0.284 / 0.407 | 0.116 / 0.228 | 0.070 / 0.179 | 0.015 / 0.119 | 0.000 / 0.093 |
| LISA M_src 1e6, z = 1 | 0.000 | 0.000 / 0.058 | 0.000 / **0.085** | 0.000 / 0.085 | 0.000 / 0.085 | 0.000 / 0.085 | 0.056 (0.036) / 0.162 | 0.056 / 0.172 | 0.000 / 0.005 | 0.000 / 0.000 | 0.000 / 0.000 | 0.000 / 0.000 |

  - **O5:** the dense peak SNR is 7.91 at χ = 0.925 (Wave 12: 7.74 at 0.95), so O5 100 M_sun is never detectable at threshold 8.
  - **ET:** the claimed 0.161 is a linear interpolation between the grid nodes χ = 0 (SNR 2.08) and 0.3 (7.52) on a convex curve. The dense crossing is 0.198, a +23% bias.
  - **LISA:** the Schwarzschild SNR is 5.537, so χ_c = 0 holds only for threshold ≤ 5.5 as coded. With the √5 correction of P1-M3 it becomes 12.38, which clears threshold 8 robustly.
  - **LISA Lyapunov clearance:**
    - Dense χ_c(η_Lyap) is 0.837 (claimed 0.833) at threshold 5, and **none** at threshold 8: the maximum SNR at η_Lyap is 6.45.
    - η_c at χ = 0.98 is **2.270** by dense root finding (41 η points, 1.5–3.5) vs the claimed 2.458. The claim interpolates linearly between the nodes η_Lyap = 2.107 and 3.5 on a convex curve. η_c at χ = 0.95 is 2.263.
    - The clearance margin over η_Lyap shrinks from 0.35 to 0.16. The SNR at η_Lyap is 6.44 at χ = 0.98.
  - **Wall model:** the r_wall, phase-π and phase-averaged variants move χ_c at threshold 5 by ≤ 0.01, but χ_c at threshold 8 for O5 by 0.12 or more (none vs 0.86–0.88).
- **Why it matters:**
  - Threshold 5 vs 8 and single detector vs network are standard, defensible choices. So is ε_rd: Flanagan & Hughes (1998) assumed 3% ringdown efficiency, and SNR ∝ √ε_rd.
  - Each of these choices moves χ_c by 0.1–0.3, comparable to the differences the report interprets physically.
  - The quoted 3-4 significant figures (0.753, 0.161, 2.458) reflect neither this spread nor the interpolation bias.
- **Remediation:**
  - Root-find χ_c and η_c on a dense grid, or with brentq on the live pipeline.
  - Report bands over threshold ∈ {5, 8}, ε_rd ∈ [0.5%, 3%] and detector network.
  - Present χ_c as "≈ 0.75–0.86 (O5), 0.07–0.32 (ET)".
  - Remove the 4-digit precision.

### P1-M3: The LISA SNR double-counts the sky/polarization average (underestimated by √5)

- **SEVERITY:** MAJOR (a systematic normalization error in a load-bearing detector computation; Section 2 and Section 4 LISA numbers are off by a factor of 2.236).
- **Claim:**
  - Pillar report `:49`: "LISA (`1e6 M_sun` at `6700 Mpc`, `SNR_QNM = 443.54`) ... yield `SNR = ... 2.019`, below a `5`-sigma detection threshold".
  - Pillar report table `:96`: LISA SNR 5.54 at χ = 0 and peak 112.57.
  - Synthesis `:13` (LISA χ_c = 0).
- **Code location:**
  - `module1b_rw_zerilli_echo_microphysics.py:584`: `pref = 2 G / (5 pi^2 c^3 d^2)`. This is the Flanagan & Hughes (1998) single L-shaped detector average, and the 1/5 is $\langle F_+^2\rangle$.
  - It is applied to the LISA `S_n` of `detector_psd_sn` (`:479-512`). That `S_n` is Robson et al. (2019) eq. 13, i.e. `S_n = P_n / R(f)` with the sky- and polarization-averaged response R = 3/10 already divided out.
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only snr_normalization,section2_lisa_corrected --out /tmp/p1_norm.json`. Code: `probes_pillar1.py:733` and `:987`.
  - Test: `test_lisa_sky_average_double_counting`.
- **Observed output:**
  - The code's LISA PSD equals our independent implementation of Robson eq. 13 to 2.9e-4.
  - Robson eq. 4 defines $R = \langle F_+F_+^*\rangle$ (eq. 7 gives R = 1/5 for LIGO). Eq. 28 gives the sky- and polarization-averaged $\rho^2 = 4\int (|\tilde h_+|^2+|\tilde h_\times|^2)/S_n\,df$, with no further 1/5.
  - With the orientation-averaged $\langle|\tilde h_+|^2+|\tilde h_\times|^2\rangle = G\,(dE/df)/(2\pi^2c^3d^2f^2)$, the consistent prefactor is $2G/(\pi^2c^3d^2)$, not $2G/(5\pi^2c^3d^2)$. That is a factor of 5 in ρ², or √5 = 2.236 in SNR, for LISA only.
  - **Section 2, LISA M_det = 1e6 at 6700 Mpc:**
    - The SNR goes from 2.019 as coded to **4.515** corrected (still below 5).
    - η_c(R0 = 0.85) at threshold 5 goes from 1.490 as coded to 1.749 corrected; at threshold 8 as coded it is 1.339.
    - All values stay below η_Lyap = 2.1066, so the Section 2 "Lyapunov washout" conclusion survives (P1-V9).
  - **Section 4, LISA z = 1:**
    - The SNR at χ = 0 goes from 5.54 to 12.38. χ_c = 0 now holds at threshold 8 too, and the factor scan (×√5) gives 0.000 / 0.000.
    - The SNR at η_Lyap reaches 14.4, which restores the threshold-8 Lyapunov clearance lost in P1-M2.
- **Why it matters:**
  - Every LISA SNR in the pillar is low by 2.236×. The error is conservative for the LISA detectability claims, but it changes the Section 2 statement "2.019, below 5" to "4.5, marginal".
  - It also makes the cross-detector comparison (LISA vs ET vs O5) inconsistent.
- **Remediation:**
  - Use `2G/(pi^2 c^3 d^2)` with the Robson `S_n`, or keep the FH prefactor with the un-averaged Michelson `P_n` and the 3/20-per-channel response.
  - State the convention next to the table and regenerate the LISA rows.

### P1-M4: The Kerr left-reflection phase is an unverified real-potential assumption, and the high-spin echo energy depends on it by up to ×20

- **SEVERITY:** MAJOR (an unverified load-bearing approximation; the χ ≥ 0.95 energies and peak SNRs are convention-dependent).
- **Claim:**
  - Pillar report `:87`: "raising `E_echo / E_QNM` from `1.802e-5` to `0.03670`".
  - Pillar report `:117` (caveat 5): "flipping the reflection phase by `pi` ... shifts Boltzmann `E_echo / E_QNM` to `0.10992` (`+199.5%`)".
  - Table `:96`: peak SNR and η_c at high spin.
- **Code location:**
  - `module1d_kerr_superradiant_echo_phase.py:376`: `r_bh_left = |R| * (-conj(a_out)/a_in) / |a_out/a_in|`. This is the time-reversal identity valid for a real potential (Regge-Wheeler). The s = −2 SN potential is complex and ω-dependent, so `conj(X)` is not a solution.
  - `:372`: `t_sq = |1 - r_sq|` (|T|² imposed from flux conservation rather than computed).
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only left_reflection_phase,cavity_phase_sensitivity --out /tmp/p1_phase.json`. Code: `probes_pillar1.py:556` and `:638`.
  - The patched solver also integrates the up-mode inward from rs_max (`return_upmode=True`).
  - Tests: `test_left_reflection_phase_assumption` and `test_cavity_phase_sensitivity`.
- **Observed output:**
  - **ω-dependent phase difference** between the directly integrated up-mode horizon-side ratio and the assumed phase, over ω220 ± 0.15:
    - χ = 0: 1.1e-13 rad. The SN-assumed left phase also matches the module1b RW left phase to 5.0e-8 rad, so the assumption is exact here.
    - χ = 0.68: **0.21 rad**.
    - χ = 0.99: **1.17 rad**.
    - Caveat: |up ratio| / |R| ranges from 0.61 to 1.97. This raw ratio is not flux-normalized, so the measured phase is indicative of a missing ω-dependent phase, not a corrected value.
  - **E_echo/E_QNM range** under a global rotation of the wall phase (16 phases, r_wall = 35 M, threshold-clustered 72k grid). A phase offset φ is equivalent to moving the wall by φ/(2ω) ≤ 3.6 M at ω ≈ ω220.

| χ | Range | max/min |
| :--- | :--- | :--- |
| 0 | 1.8017e-5 – 1.8022e-5 | ×1.0003 |
| 0.68 | 0.00471 – 0.00495 | ×1.05 |
| 0.85 | 0.0180 – 0.0247 | ×1.38 |
| 0.95 | 0.0299 – 0.127 | ×4.25 |
| 0.99 | **0.0299 – 0.603** | **×20.1** |

  - At χ = 0.99, the Wave 12 default 0.0367 sits near the minimum. The phase-averaged (incoherent) value is 0.110, a factor of 3.0 higher.
  - Over 8 phases, the SNR at χ = 0.99 spans 5.44–24.9 (O5), 31.7–144.4 (ET) and 86.9–393.5 (LISA).
- **Why it matters:**
  - At high spin, ω220 sits just above the superradiant threshold where the loop gain → 1 (P1-M1), so E is resonance-dominated. It is then set by where the nearest cavity resonance falls, which depends on a phase the code does not compute.
  - Caveat 5 shows only one phase flip (+199.5%), which understates the range (×20).
  - χ_c at threshold 5 is barely affected, because its crossings occur at χ ≈ 0.2–0.76 where the range is ≤ ×1.4. The headline high-spin E, peak SNR and η_c values are not robust.
- **Remediation:**
  - Compute the flux-normalized up-mode reflection of the SN or Teukolsky field with a consistent near-horizon convention (cf. Nakano et al. 2017), or treat the wall phase as a nuisance parameter.
  - Report the phase-averaged E with a min–max band for χ ≥ 0.85.

### P1-M5: "PDE trains verify echoes 1–3" holds only for the summed energy; echo 2 disagrees by up to 13.8× and echo 3 has no FD counterpart

- **SEVERITY:** MAJOR (a test that does not check the prose claim).
- **Claim:**
  - Synthesis `:13`: "Live `(1+1)`D PDE trains verify echoes 1–3 against Parseval FD integrals to `0.07%..2.85%`".
  - Pillar report `:19` and `:99`.
- **Code location:**
  - `module1d_kerr_superradiant_echo_phase.py:505` (`simulate_td_multiecho_suite`).
  - The FD side uses the TD GR run's spectrum, `np.fft.rfft(0.5 * wm_gr)` at `:604`, and an independent RW FD scattering solver. Per-echo `E1_FD` and `E2_FD` are computed at `:658-659`; no `E3_FD` exists (`:672` stores only `E3_over_E_QNM_TD`).
  - Only the totals `td_vs_fd_rel_diff_pct` are reported and tested: `test_wave12_pillar1.py:244-245` (< 3%).
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only td_vs_fd --out /tmp/p1_td.json`. Code: `probes_pillar1.py:785`. It includes a fresh `t_max = 900 M` rerun of the Wave 12 function (16.7 s).
  - Tests: `test_td_fd_totals_agree_but_per_echo_not`.
- **Observed output.** Stored Wave 12 values, TD vs FD:

| Case | Total | Echo 1 | Echo 2 | Echo 3 |
| :--- | :--- | :--- | :--- | :--- |
| Mirror | 0.21% | 0.09% | 0.08% | no FD |
| coherent η = 0.05 | 2.85% | 3.9% | 9.8% | no FD |
| Hawking η_H | 0.41% | 3.6% | **61.2%** | no FD |
| Lyapunov | 0.074% | 0.29% | **1279% (TD/FD = 13.8)** | no FD |

  - **t_max = 900 M:**
    - The totals agree to 0.51% / 0.050% / 0.11% / 0.074%: the 2.85% is a truncation effect.
    - The totals themselves shift: Mirror 0.6703 → 0.6788 and η = 0.05 0.6039 → 0.6198, about 1.3–2.6%.
- **Why it matters:**
  - Only the total echo energy is checked (see P1-V8). Individual echoes are not verified.
  - For the comb walls the per-echo split is ill-defined, because the internal T_q = 52.94 M reverberations leak across echo windows (inference). The claim "echoes 1–3 ... to 0.07%..2.85%" is therefore not supported.
  - The check is also χ = 0 only (caveat 4), so it does not touch the Kerr results.
- **Remediation:** Rephrase as "total echo-train energy agrees to 0.07–2.85% (0.05–0.51% at t_max = 900 M)", drop "echoes 1–3", and report the t_max dependence.

### P1-M6: The Lean theorems compile but do not formalize the prose claims (premises exclude or assume the result)

- **SEVERITY:** MAJOR (Lean theorems that do not check the prose; partially disclosed in caveat 3, `report.md:115`).
- **Claim:**
  - Pillar report `:21`: "7 pure-`Init` `Int`-scaled theorems compile offline (`0 sorry`, `0` warnings)".
  - Theorem names such as `boltzmann_reflectivity_unitarity_no_ergo_blowup`, `kerr_superradiant_boltzmann_gap_reduction` ("& Ergoregion Stability"), `polymer_bounce_positive_radius_bounds_kretschmann` ("Mass-Independence") and `echo_delay_logarithmic_wall_scaling`.
- **Code location:** `exploratory/wave12_pillar1_bh_interior_and_echoes/wave12_pillar1_bh_interior_theorems.lean`:
  - thm1 `:75`, with premise `hKmax : K_max * r_min^6 = 48 G^2 M^2` at `:84`.
  - thm2 `:113`, with premise `hr_bh_hi : r_bh ≤ scale` (i.e. |R_BH| ≤ 1) at `:117`.
  - thm5 `:215`.
  - thm7 `:251`, with premise `hstab : g_bh * r_b < scale * scale` at `:258`.
- **Reproduction:**
  - `python3 -W ignore probes_pillar1.py --only lean,bounce_scaling --out /tmp/p1_lean.json`. Code: `probes_pillar1.py:929`.
  - Counter-instances: `ELAN_OFFLINE=1 ~/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean lean_audit_pillar1.lean`.
  - Tests: `test_lean_audit_counterinstances_compile` and `test_lean_original_axioms`.
- **Observed output:**
  - The audit file compiles with exit 0, and all four theorems print "does not depend on any axioms".
  - **thm2** (`thm2_premise_fails_in_superradiant_band`, `thm2_conclusion_fails_without_premise`): the premise |R_BH| ≤ 1 is false in exactly the band the claim is about (|R_BH| = 1.2471 at χ = 0.99), and without it the conclusion fails: `12471·9999 < 10000²` is false.
  - **thm7** (`thm7_is_hypothesis_passthrough`): stability (`g_bh r_b < scale²`) is a hypothesis, and the theorem returns it. Nothing about R_B, T_H or superradiance enters.
  - **thm1** (`thm1_premise_false_AOS_M10`, `thm1_premise_false_mubar_M10`): for the solved bounces, `K_max r_min^6 / (48 M^2)` is 0.458–0.461 (AOS) and 0.018–0.033 (μ̄) across M = 10..1e10, not 1.
    - The theorem's "mass independence" follows from `K_max = 48M²/r_min⁶` together with `r_min⁶ ∝ M²`. That is the GR Kretschmann scalar evaluated at r_min, not the polymer K_max.
  - **thm5** "logarithmic": the statement uses `c dt = 2 R_s (1 + 2 L_wall)`, which is linear and contains no logarithm.
  - The original file compiles (exit 0). The axioms are `propext, Classical.choice, Quot.sound` for thm1 and `propext, Quot.sound` for the other six. There is no `sorryAx`.
- **Why it matters:** "7 theorems compile" reads as formal support for ergoregion stability, the curvature ceiling and the echo delay. In fact the theorems assume the key physical premise (thm2, thm7) or encode a relation the numerics do not satisfy (thm1), so they add no independent evidence.
- **Remediation:** Either state each theorem as a conditional lemma ("if |R_BH| ≤ 1 then ...") in the prose, or formalize the actual inequality, e.g. $|R_{BH}|^2 e^{-|\delta|/T_H} \le 1$ given $|R_{BH}|^2 \le 1 + s|\delta|$, $s\,T_H<1$ and $e^{-x}\le 1/(1+x)$ over rationals or Mathlib reals.

### P1-M7: The Wave 12 tests for the headline claims re-read stored flags produced by the same grid or hard-code

- **SEVERITY:** MAJOR (tests that do not check the prose).
- **Claim:** The test suite is presented as verification (Pillar report `:21`; `test_wave12_pillar1.py`).
- **Code location:**
  - `exploratory/wave12_pillar1_bh_interior_and_echoes/test_wave12_pillar1.py:162`: `runs["n_core_0"]["purified_to_1e_13"] is True`, which is hard-coded (P1-C1).
  - `:218` and `:228`: `all_chi_boltzmann_ergoregion_stable is True` and `max_loop_gain_Boltzmann < 1.0`, both from the 4500-point grid (P1-M1).
  - `:238`: `chi_c_Boltzmann_SNR5 == 0.0`, which uses the threshold-5 convention.
  - `:187`: compares against `BERTI_BENCHMARK_220`, the module's own rounded output (P1-m1).
- **Reproduction:** `python3 -W ignore probes_pillar1.py --only wave12_tests_readonly --out /tmp/p1_w12.json`. Code: `probes_pillar1.py:958`.
- **Observed output:**
  - The suite runs 6 tests (97 `assert` statements, 4 JSON loads): "6 passed in 4.18s".
  - git is unchanged, so the run was read-only (P1-V7).
  - Live checks exist for the Leaver root, SN vs RW and the SN step size. The ergoregion, purification, χ_c and release-fraction claims are verified only through stored JSON fields.
- **Why it matters:** Green tests give no independent support to the four claims most at issue above.
- **Remediation:** Add live checks:
  - the threshold product $|R_{BH}R_B|$ at ω = mΩ_H ± 1e-6;
  - SVD entropy at n_core = 0 without the early return;
  - χ_c by root finding at thresholds 5 and 8;
  - the LISA prefactor convention.

---

## MINOR

### P1-m1: The "Berti benchmarks" are the module's own output rounded to 8 decimals

- **Claim:** Pillar report `:86`: "matching `chi = 0.0, 0.68, 0.98` benchmarks to `<= 1.61e-8`".
- **Code location:** `module1d_kerr_superradiant_echo_phase.py:39-43` (`BERTI_BENCHMARK_220`).
- **Reproduction:** `--only leaver_qnm`. Code: `probes_pillar1.py:433`. Tests: `test_leaver_values_correct_but_benchmarks_are_own_output` and `test_leaver_benchmark_live_rounding`.
- **Observed output:**
  - `benchmark_equals_wave12_output_rounded_8dp = True` for χ = 0, 0.68 and 0.98.
  - The relative differences of 1.6e-8, 1.1e-8 and 4.6e-9 are pure rounding.
- **Why it matters:** The "agreement" is self-referential. The values are nonetheless correct (P1-V1), so nothing load-bearing changes.
- **Remediation:** Cite tabulated values from Berti, Cardoso & Starinets (2009) or the Berti ringdown tables with their stated precision.

### P1-m2: The μ̄ K_max is under-resolved, the "mass-independent ceiling" is set by the inputs, and μ0 depends on a hard-coded /5000 knob

- **Claim:**
  - Synthesis `:13`: "mass-independent curvature ceiling ... `K_max = 228.8..292.5 l_P^-4`, `M^0.0127` ... `mu_0` collapses unphysically (`K_max ~ M^-1.0216`)".
  - Pillar report `:13`.
- **Code location:**
  - `exploratory/wave12_pillar1_bh_interior_and_echoes/module1a_interior_bounce_wdw.py:322`: `s_grid = np.linspace(s_lo, s_hi, 601)`; K_max is sampled on this grid.
  - `:115-116`: μ0 `delta = sqrt(Delta)/5000`.
- **Reproduction:** `--only bounce_scaling`. Code: `probes_pillar1.py:825`. Test: `test_bounce_scaling_is_dimensional`.
- **Observed output:**
  - **Sampling:** going from 601 to 6001 samples raises the μ̄ K_max by +0.56%, +1.58%, +2.00% and +0.33% at M = 10, 1e2, 1e4 and 1e6 (e.g. 228.79 → 232.40 at M = 100).
  - **Fit exponent:** 0.0127 over all masses; 0.0110 dropping M = 10; 0.0267 for M = 1e2–1e6 only. K_max max/min = 1.278 over the sweep.
  - **AOS scaling:** K_max ∝ Δ^−2.000 γ^−4.000 (μ̄: Δ^−1.992). The ceiling value is a dimensional consequence of the chosen polymer scale, as expected from Ashtekar, Olmedo & Singh (2018).
  - **μ0:** K_max at M = 1e4 is 1.72e10 with /5000 vs 1.69e7 with /500. The magnitude is arbitrary; the slope (−1.022, or −1.026 dropping M = 10) is generic.
- **Why it matters:** "Mass-independent" is only approximately true for μ̄ (a 28% spread and a fit-range-dependent slope). The 4-digit K_max values carry a ~2% sampling error.
- **Remediation:** Locate K_max by root finding on dK/ds = 0. Quote the μ̄ slope with its fit-range spread. State that the ceiling ∝ (γ²Δ)^−2.

### P1-m3: Presentation inconsistencies

- **Claim and observation:**
  - The pillar table `:90` header reads "Peak `SNR` (at `chi = 0.99`)", but the entries are peaks at χ = 0.95 or 0.85, with the χ = 0.99 value in parentheses.
  - Section 2 gives the Schwarzschild Boltzmann E_echo/E_QNM as `1.873e-5` (`:17`, `:49`), while Section 4 gives `1.802e-5` for the same physical case (`:87`), a 3.9% difference between the module1b and module1d pipelines. Our module1d run gives 1.8017e-5 – 1.8022e-5. We infer different frequency ranges for the QNM normalization (0.04–1.0 vs 0.04–1.35).
  - "Strictly invariant" (`:117`) is applied to a grid-sampled maximum (P1-M1).
  - The Lean thm5 name says "logarithmic" (P1-M6).
- **Reproduction:**
  - `--only snr_normalization` (`labels.report_table_header_says_peak_at_0p99_but_values_at_0p95_or_0p85 = True`).
  - `--only cavity_phase_sensitivity` (χ = 0 row).
- **Why it matters / Remediation:** Readers will misattribute the numbers. Fix the header, reconcile the two Schwarzschild values (or explain the normalization window), and rename thm5.

### P1-m4: PSD and SNR modelling choices are uncited or idealized

- **Code location:**
  - `module1b_rw_zerilli_echo_microphysics.py:490`: O5 = 0.35 × (Ajith 2011 aLIGO fit), other LIGO = 1.6×. The code comment at `:489` says "O5 (A+) ~ 1.0x design/A+ scale", yet 0.35 is applied to the PSD (0.59× in amplitude).
  - `:495`: a 4-term analytic "ET-D" formula (`1.44e-50 ...`), not the published tabulated ET-D curve (Hild et al. 2011).
  - Single detector (no LIGO/Virgo network; ET treated as one detector). For ET's three 60° interferometers we infer an SNR factor ≈ √(3 sin²60°) ≈ 1.5.
  - `:572`: `eps_rd = 0.01` fixed.
  - Optimal matched filtering is assumed for an echo template that is not known a priori.
- **Reproduction:** `--only snr_normalization`. ASDs are printed: O5 √S = 1.69e-24 at 100 Hz; ET √S = 2.26e-25 at 100 Hz. We did not compare them against tabulated curves; no datasets were downloaded.
- **Why it matters:** Each choice is an O(1) SNR factor that feeds the χ_c spread quantified in P1-M2.
- **Remediation:** Use the official A+/O5 and ET-D curves with citations, specify the network, and quote ε_rd and threshold bands.

### P1-m5: The Planck18 d_L(z = 1) helper is off by 0.17%

- **Claim:** Pillar report `:96`: `d_L = 6802.5 Mpc`.
- **Reproduction:** `--only snr_normalization`.
- **Observed output:** The code gives 6802.53 Mpc; astropy `Planck18.luminosity_distance(1)` gives 6791.27 Mpc. f220 at M_det = 2e6 is 6.037 mHz (claimed 6.03).
- **Why it matters:** Negligible (an SNR change of 0.17%). Recorded for provenance.
- **Remediation:** Use astropy, or quote the cosmological parameters.

### P1-m6: The SN inner boundary sits within a factor of 1.5 of the double-precision floor; near-extremal spins give spurious |R|² > 1 at threshold

- **Code location:** `module1d_kerr_superradiant_echo_phase.py:214`: `rs_min = -min(380, max(50, 14/kappa))`, so 2κ|rs_min| = 28.
- **Reproduction:** `--only ergoregion_supremum,sn_reflectivity_convergence`. See the `near_extremal_rs_min_check` field and `meta.non_finite_values_replaced_by_null`.
- **Observed output:**
  - At χ = 0.9999 the default boundary gives `|R_BH|^2(mOmega_H) = 1.0000226` and product 1.0000113 > 1. With rs_min × 3 it gives 0.99999972 and 0.99999986.
  - At χ = 0.999 the result is identical for both boundaries.
  - Extending rs_min × 1.5 yields NaN at χ = 0 and 0.99 (r − r₊ underflows), though it is finite at 0.68 and 0.95, with changes ≤ 7.2e-9.
- **Why it matters:** Not load-bearing for χ ≤ 0.998, but anyone extending the sweep toward extremality would see an artificial "instability".
- **Remediation:** Integrate in (r − r₊) or use a near-horizon series start with an explicit floor check.

---

## VERIFIED_PASS

### P1-V1: Kerr (2,2,0) QNMs from Leaver continued fractions are correct

- **What was varied:**
  - An independent re-implementation: spin-weighted spheroidal eigenvalue by spectral matrix (lmax 24 and 40) and a radial continued fraction at depth 250 and 1000.
  - Comparison with Wave 12 at χ ∈ {0, 0.3, 0.68, 0.9, 0.98, 0.99}.
- **Result:**
  - Maximum relative difference vs Wave 12: 3.3e-14 (A_lm 2.2e-13); depth 250 vs 1000 ≤ 3.9e-15.
  - Schwarzschild 0.37367168 − 0.08896232i (Leaver 1985; Berti, Cardoso & Starinets 2009) reproduced to 1.6e-8 (rounding).
  - Within 0.2–2.4% of the Berti, Cardoso & Will (2006) fit, consistent with the fit's quoted accuracy.
  - ω220(0.99) = 0.870892659 − 0.029390424i.
- **Command:** `--only leaver_qnm`.

### P1-V2: The SN reflectivity is converged and correctly normalized; the +55.52% gain and |R_B(ω220)| values reproduce

- **What was varied:** h = 0.008, 0.004, 0.002; rs_max = 750, 1500, 3000; rs_min × 1.5 (where representable); outer steps halved. Spins χ ∈ {0, 0.68, 0.95, 0.99}.
- **Result:**
  - Maximum relative change in |R|² ≤ 7.2e-9. Halving the outer steps changes it by ≤ 5.2e-5, but only at |R|² ≈ 5e-9.
  - The |R|² = 1 crossing lies within 8.3e-8 of mΩ_H for χ ∈ {0.3, 0.68, 0.9, 0.99, 0.998}.
  - χ = 0 SN vs RW: 7.1e-10.
  - The gain peak is 55.5223% at ω = 0.83411 by direct optimization (h = 0.002: 55.5223%).
  - $|R_B(\omega_{220})|$ = 0.0091345, 0.1415371 and 0.8462835 (claimed 0.009135, 0.1415, 0.8463).
- **Command:** `--only sn_reflectivity_convergence`.

### P1-V3: The χ = 0.99 cavity-sensitivity numbers reproduce exactly and are grid-converged

- **What was varied:** Grids of 4500, 18000, 72000 and 291001 points (threshold-clustered); 960 direct SN nodes instead of 240 spline nodes; χ ∈ {0.68, 0.95, 0.99}.
- **Result:**
  - E_r35 = 0.0367033, E_r360 = 0.101528, E_flip = 0.109919, E_ηH = 0.0233092 / 0.0389153 reproduce the stored values to 1e-12. The +176.6%, +67.0% and +199.5% follow.
  - Refinement changes E by ≤ 0.09% at χ = 0.99. At χ = 0.95 the r_wall = 360 M value moves by 1.35% from 4500 to 18000 points; the denser comb is under-resolved on the 4500-point grid.
  - The +176.6% / +67.0% / +199.5% shifts change by < 0.1 percentage point.
  - SNR at χ = 0.99 with r_wall 35 → 360 M: O5 5.97 → 10.15, ET 34.8 → 59.0, LISA 95.6 → 161.0.
  - Caveat: the max_loop_gain column does not converge (P1-M1), and the phase dependence is ×20 (P1-M4).
- **Command:** `--only echo_grid_convergence`.

### P1-V4: LISA frame and label consistency, f220 and the PSD implementation

- **What was varied:** The figure script, report and module1b benchmark list were cross-checked; the Robson eq. 13 PSD was re-implemented.
- **Result:**
  - Labels are consistent: Section 2 uses M_det = 1e6 at 6700 Mpc; Section 4 uses M_src = 1e6 at z = 1, M_det = 2e6.
  - f220 = 6.037 mHz.
  - The PSD matches Robson to 2.9e-4.
  - The normalization issue is separate (P1-M3).
- **Command:** `--only snr_normalization`.

### P1-V5: AOS bounce scaling

- **What was varied:** γ ∈ {0.2375, 0.2741, 0.35} and Δ × {0.5, 1, 2}; fit ranges.
- **Result:**
  - r_min matches the closed form to 1e-14 at M = 10.
  - The K_max mass exponent is 0.00021 (3e-7 dropping M ≤ 100).
  - K_max ∝ Δ^−2.000 γ^−4.000: mass-independent, as in Ashtekar, Olmedo & Singh (2018).
- **Command:** `--only bounce_scaling`.

### P1-V6: The Lean file compiles with standard axioms only

- **Result:** `lean` v4.36.0 exits 0 on the original file. #print axioms shows only `propext`, `Quot.sound` (and `Classical.choice` for thm1). There is no `sorryAx`, and git is unchanged after compilation. The content issues are in P1-M6.
- **Command:** `--only lean`.

### P1-V7: The Wave 12 pytest passes read-only

- **Result:** `6 passed in 4.18s`. `git status` outside the audit directory is unchanged.
- **Command:** `--only wave12_tests_readonly`.

### P1-V8: The TD vs FD total echo energy is a genuine, semi-independent check

- **What was varied:** The independence of the two sides was inspected, and the suite was rerun at t_max = 900 M.
- **Result:**
  - The FD side shares only the source spectrum (the GR TD run) and uses an independent RW FD scattering solver for T and R, so it is not circular.
  - The totals agree to 0.07–2.85% at t_max = 540 M and 0.05–0.51% at t_max = 900 M.
- **Command:** `--only td_vs_fd`.

### P1-V9: The Section 2 η_c values and the Lyapunov-washout conclusion survive the LISA fix and threshold 8

- **What was varied:** η_c was root-found with brentq on the module1b pipeline, with the LISA prefactor corrected (×√5) and with threshold 8.
- **Result:**
  - The as-coded values 0.888 (O5), 1.578 (ET) and 1.490 (LISA) are reproduced.
  - Corrected LISA gives 1.749; at threshold 8 the values are 0.724, 1.426 and 1.339.
  - All are below η_Lyap = 2.1066.
- **Command:** `--only section2_lisa_corrected`.

### P1-V10: Page-curve physics of the circuit

- **What was varied:** 5 seeds × {1, 2, 5, 8} scrambling layers for n_core ∈ {2, 4, 6}.
- **Result:**
  - S_core ≤ n_core ln 2 in every case, within 0.22 nats of the cap with 2 layers and within 0.13 nats with ≥ 5 layers.
  - The Wave 12 Page-formula agreement (0.0095 nats) is a real circuit result.
  - With 1 layer, S_core is not saturated (P1-C1 context).
- **Command:** `--only page_circuit`.
