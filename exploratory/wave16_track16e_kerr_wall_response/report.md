# Wave 16 Track 16E: Kerr retarded wall response, independent Teukolsky exterior, R(ω) and echo template

- **Author:** claude-opus-5.5 (xhigh). **Cross-family audit:** X16E (gpt-6.2-sol).
- **Branch:** `research/wave16-track16e-kerr-wall-response-2026-12-03`, from `35f67a9`. The intermediate template commit is `6cc111e`.
- **Compute:** local CPU only. Remote spend is zero.

**Overall verdict: PASS.** A concrete edge-mode model gives a derived family of reflectivities R_w(ω̃). The family is causal (UHP-analytic, Kramers–Kronig), passive and KMS/FDT-consistent at T_H, with ω̃ = ω − mΩ_H. It is matched to an s = −2 Teukolsky exterior that was written from scratch and validated independently.

**Unique R(ω): NO (certified non-uniqueness).** KMS, the Paper II diamond projector and boost invariance leave the bath spectral weight free. A unique R_w per channel needs one extra principle plus one number γ_ℓm, and the wall position ε is a further free input.

This is a limited, single-channel (ℓ = m = 2) linear-response result. It is not a statement about full gravitational consistency. The Paper II diamond projector is a Paper II regulator / bootstrap truncation and is not Paper I's nonlinear regulator; nothing here equates the two.

## Verdict per task

| Task | Verdict | Key evidence |
|---|---|---|
| T1 edge-mode model | **PASS (family)** | Independent-oscillator boundary bath. Z = iΛ/ω̃ has Re Z = J(abs ν)/abs ν ≥ 0. All 14 catalog sets pass passivity, UHP, boundary-limit, KK, KMS and FDT checks. Lean: passivity iff Re Z ≥ 0 and the KMS ratio for every J. |
| T2 Teukolsky exterior | **PASS** (MINOR caveat m1) | 7 published Leaver QNMs, max relative error 9.2e-8. Low-frequency greybody vs BCP Eqs. 4.103–4.104 at 4 ω × 3 spins. Z_max vs Maggio et al. 2019. Flux conservation ≤ 1e-16. Teukolsky = Regge–Wheeler at a = 0. |
| T3 R(ω) and stability | **PASS** | Matching at r₊(1 + ε) for ε = 1e-10…1e-90. Parameter dependence is in closed form for the Ohmic family. The ergoregion stability window is computed; families D and γ = 0 are flagged unstable. |
| T4 echo template | **PASS** | `echo_template.json`: 112 sets (80 valid, 24 unstable_ergoregion, 8 no_echo), 3 echoes each, strict JSON. Committed early in `6cc111e`; the final numbers are identical. |
| T5 uniqueness | **NOT UNIQUE (certified)** | The KMS ratio is blind to J. Two Ohmic walls share every Paper II constraint but differ in R_w (Lean). Minimal extra input: γ_ℓm per channel under near-horizon dilatation covariance, otherwise the full g_ℓm ≥ 0, plus ε. |

## Severity tally

| Label | Count | Items |
|---|---|---|
| CRITICAL | 0 | — |
| MAJOR | 2 | M1: the projector-literal gapped wall (family D) is ergoregion-unstable for every ν_th > 0, by a certified algebraic argument plus numerical superradiance. M2: the Boltzmann reflectivity exp(−abs ω̃/2T_H) used in echo searches has no causal completion with that modulus on the whole axis (Paley–Wiener). Its causal analogue (family C) differs in modulus by up to 0.138. |
| MINOR | 5 | m1: greybody validated against a published analytic low-frequency formula and Z_max, not a numeric table (none found). m2: the printed Teukolsky–Starobinsky constant of Huang–Li Eq. (3.5) breaks flux conservation. m3: absolute echo phases depend on the coupled master field (0.86–1.97 rad). m4: echo amplitudes depend on the symmetric-source closure. m5: growth rates are first-order cavity estimates. |
| VERIFIED_PASS | 14 | QNMs; flux conservation; Teukolsky vs Regge–Wheeler; hold-outs; Z_max; 14/14 wall checks; KMS/FDT; Drude causal kernel; Paley–Wiener divergence; template validation; phase–delay locking; Ohmic closed form; stability-window edges; Lean (21 theorems, 8/8 live mutations). |
| OPEN | 4 | O1: the extra principle or number fixing γ_ℓm (uniqueness). O2: the map from diamond cost units to corotating Kerr frequency (fixes ν_th and the UV cap B). O3: ℓ ≠ 2, mode mixing and nonlinear saturation of the ergoregion instability. O4: observational status of echoes (published p-values do not reproduce). |

## Certified versus numerical

**Certified** (exact algebra or analytic proof):

- *Lean 4.36.0, pure Init:* 21 theorems; 0 warnings, 0 sorry, no native_decide; axioms ⊆ {propext, Classical.choice, Quot.sound}; 8/8 mutations rejected (`lean/Track16E.lean`, `data/lean_status.json`). Covered:
  - passivity: abs(1 − Z)² ≤ abs(1 + Z)² ⟺ Re Z ≥ 0, over Int and Rat;
  - the matching identity (iω̃ + Λ)/(iω̃ − Λ) = (1 − Z)/(1 + Z);
  - Ohmic passivity, a Drude sample with abs(R)² = 1/17, and the KMS ratio G_< = e^{−βω̃} G_> for every J (`kms_blind_to_weight`), including superradiant samples;
  - the echo geometric-series identity and abs(uv)² = abs(u)² abs(v)²;
  - two-valued non-uniqueness (`nonunique_ohmic`);
  - the reflectivity floor abs(R_w)² ≥ ((1 − g)/(1 + g))² for every dispersive part;
  - a gapped (g = 0) wall is lossless and unstable wherever abs(R_bh) > 1 (`gapped_wall_unstable`);
  - stability needs g > γ_min(ω) pointwise on the superradiant band (`stability_needs_dissipation`).
- *Analytic (wall_model.py docstring):*
  - the boundary condition ∂_{r*}X = Λ(ω̃)X follows from the bath action;
  - Z(z) = (i/π)∫ g(ν)/(z − ν) dν is holomorphic in the UHP with Re Z ≥ 0 there;
  - KMS/FDT hold for any J ≥ 0 in the Gibbs state of the corotating generator K = H − Ω_H J_z;
  - the Boltzmann log-modulus integral is (1/2T) ln(1 + cut²) → ∞;
  - dilatation covariance plus analyticity, reality and passivity force Z = γ ≥ 0 (Task 5).
- *Not covered:* integrals, Hilbert transforms, analyticity, Paley–Wiener, the Teukolsky exterior and numerical stability scans are not formalised.

**Numerical** (32-digit Teukolsky integration, double-precision wall and echo engine):

- the exterior grids and their validation (Task 2);
- the KK, boundary-limit and discrete-bath checks;
- sup abs(R_bh) on the superradiant band;
- echo delays, amplitudes and phases;
- ε scans and growth-rate estimates.

All of these are reproducible from `reproduce.py` and pinned by `test_wave16_track16e.py`.

## Task 1: edge-mode model

**Model** (`wall_model.py`). The channel's near-horizon master field X lives on r* > r*_w. It couples at the wall to an independent-oscillator bath (Caldeira–Leggett / Ford–Lewis–O'Connell) on the corotating stretched horizon:

  S = ½∫dt∫dr* [(∂_t X)² − (∂_{r*}X)²] + ∫dt Σ_n [½ q̇_n² − ½ ν_n² q_n² − X_w c_n q_n − ½ (c_n²/ν_n²) X_w²].

Here t is corotating Killing time with generator ξ = ∂_t + Ω_H ∂_φ, so a mode e^{−iωt + imφ} has ω̃ = ω − mΩ_H.

The boundary variation gives ∂_{r*}X = Λ(ω̃)X. Defining Z = iΛ/ω̃ and g(ν) = J(abs ν)/abs ν ≥ 0:

  Z(ω̃) = g(ω̃) + (i/π) P∫ g(ν)/(ω̃ − ν) dν,   R_w = (1 − Z)/(1 + Z).

R_w is referenced at r*_w, in the flux-normalised Teukolsky basis (decision D16).

**Families and free parameters.** Every listed parameter is free; the model gives a family, not a number.

| Family | g(ν) | Free parameters | Catalog values |
|---|---|---|---|
| A Ohmic (membrane) | γ | γ = η_BH/η = 1/(16πη) | 0, 0.1, 0.5, 1, 2, 10 |
| B Drude | γW²/(W² + ν²) | γ, W | (0.5, 1) × (0.1, 1) |
| C thermal-Ohmic | γ tanh(abs ν/4T_H) | γ | 0.5, 1 at T_H |
| D gapped (projector threshold) | γ θ(abs ν − ν_th) | γ, ν_th | γ = 1; ν_th = 0.05, 0.2 |
| all | — | ε (wall position), coupled field | ε = 1e-10, 1e-20, 1e-40, 1e-80 |

Family A is the near-horizon limit of the membrane boundary condition of Maggio et al. 2020 (arXiv:2006.14628, Eqs. 11 and 16). γ = 1 is the classical horizon (R_w = 0).

**Checks** at the GW150914 spin, T_H = 0.0334137 (`data/wall_checks.json`). All 14 sets pass.

| Check | Worst value over the 14 sets | Tolerance |
|---|---|---|
| Passivity, min Re Z on the real axis | 0 (A with γ = 0; C at ν = 0; D for abs ν ≤ ν_th) | ≥ 0 |
| UHP analyticity, min Re Z(x + iy) on a grid | ≥ 0 | ≥ −1e-12 |
| Boundary limit, Richardson | 6.4e-7 (C) | 1e-5 |
| Forward KK (Re → Im) | 3.9e-14 (C excluded: its Im Z is defined by this transform) | 1e-6 |
| Inverse KK (Im → Re) | 4.2e-6 (C, exact log tail), ≤ 2.7e-14 otherwise | 1e-5 (C), 1e-6 |
| KMS ratio G_</G_> = e^{−ω̃/T_H} | 6.4e-16 | 1e-10 |
| FDT ρ = 2ω̃ Re Z | 2.8e-16 | 1e-10 |

The Drude retarded kernel vanishes for t < 0 to within the numerical Fourier noise, 5.8e-5. A discrete bath of 2000 to 32000 oscillators matches the continuum Z(ω + iη) to 3.3e-9. As η → 0 it converges monotonically to the real-axis Z (0.29 → 0.13 → 0.042). A strictly finite bath is lossless off its poles, so dissipation needs the continuum limit.

**Compatibility with the Paper II diamond projector** (paper2 tex lines 74–78, read only). P_{N,B} = 1_[0,B](Q̂_N) is a spectral projector of the cost operator Q̂_N. Consequences for a bath diagonal in the cost basis:

1. The bath commutes with P_{N,B} and preserves sectors. KMS holds in the Gibbs state of the corotating generator, which also preserves sectors.
2. The budget cap B is a UV band limit, which is indistinguishable from family A or C for B ≫ the echo band.
3. The cost spectrum is discrete and gapped, which motivates family D. The threshold ν_th stays free because no map from diamond cost units to ω̃ is available (O2).

**OWA Boltzmann reflectivity (MAJOR M2).** Oshita, Wang and Afshordi (arXiv:1905.00464v3) give only a modulus; their footnote 3 leaves the phase model-dependent. Its log-modulus integral ∫ abs(ln abs R) /(1 + ω̃²) dω̃ = (1/2T_H) ln(1 + cut²) grows without bound: 10.4, 69.1, 137.8 and 206.7 at cut = 1, 10, 100, 1000. So no bounded causal reflectivity has that modulus on the whole axis.

The causal thermal family C with γ = 1 has a finite integral (7.71 on ±3.4). It differs from the Boltzmann modulus by up to 0.138 once Im Z is kept. A downstream echo search that pairs the Boltzmann modulus with an arbitrary phase therefore does not use a causal wall.

## Task 2: independent Teukolsky exterior

`teukolsky_radial.py` and `kerr_core.py` were written from scratch. Nothing was read, imported or run from `c3c4dca`, `a0a5f68`, `417c8be` or any Kerr code from an earlier wave. The solver uses:

- a horizon Frobenius series;
- 32-digit Taylor stepping;
- the Thomé asymptotic series at infinity;
- flux normalisation with the Teukolsky–Starobinsky constant in the BCP form (Eq. 4.84).

**QNMs** (`data/qnm_validation.json`): ℓ = m = 2, n = 0, Leaver continued fraction.

| a | Published Mω | Source | Relative error |
|---|---|---|---|
| 0 | 0.37367166 − 0.08896229i | arXiv:2312.10754v2 Table 1 p. 16 | 9.2e-8 |
| 0.25 | 0.41051791 − 0.08804765i | Huang–Li arXiv:2512.23510v2 Table II p. 6 | 7.2e-10 |
| 0.5 | 0.46412303 − 0.08563883i | same | 1.4e-8 |
| 0.68965517 | 0.5280722 − 0.08117468i | arXiv:2312.10754v2 Table 1 p. 16 | 3.7e-9 |
| 0.75 | 0.55681739 − 0.07860254i | Huang–Li Table II p. 6 | 7.0e-9 |
| 0.8 | 0.58601697 − 0.07562955i | Huang–Li Table III p. 6 | 9.2e-9 |
| 0.9 | 0.67161427 − 0.06486924i | Huang–Li Table IV p. 8 | 6.9e-9 |

**Greybody (MINOR m1)** (`data/greybody_validation.json`):

- The comparison is against the published low-frequency Kerr formula, BCP arXiv:1501.06570v8 Eqs. 4.103–4.104 p. 62, with BCP's T = (r₊ − r₋)/(4πr₊²), at Mω = 0.0025, 0.005, 0.01, 0.02 and a = 0, 0.69, 0.9.
- At Mω = 0.0025 the relative deviation is 1.60%, 1.34% and 1.07%. It is linear in ω (deviation/ω = 6.4–7.2, 5.3–6.0, 4.3–4.8), as expected for the next order of the expansion.
- The superradiant maximum Z_max = max(abs(R)² − 1) is 0.273% at a = 0.7 and 6.42% at a = 0.9. Maggio, Cardoso, Dolan and Pani 2019 (arXiv:1807.08840v3) give about 0.3% and 6% (`data/zmax_validation.json`).
- No numeric s = −2 Kerr greybody table was found in the four papers listed in `sources.md`. This is why m1 is MINOR and not VERIFIED_PASS.

**Internal checks:**

- Flux conservation abs(R)² ± abs(T)² = 1 holds to 9.9e-17 (a = 0.69 grid), 9.0e-20 (a = 0.79), 4e-26 (a = 0 Teukolsky) and 4.4e-16 (Regge–Wheeler).
- At a = 0 the Teukolsky and Regge–Wheeler bases agree on abs(R_bh) to 1.3e-6 and on Γ to 1e-12 relative.
- Eight off-grid hold-out frequencies per spin give interpolation errors of at most 4.3e-7 (`data/holdout_errors.json`).

**MINOR m2.** The Teukolsky–Starobinsky constant as printed in Huang–Li Eq. (3.5), 48(2Q − 1)(a²ω² − maω), breaks flux conservation: by 0.25 and 0.34 at a = 0.9, Mω = 0.5 (live test), and by up to about 47% in the development scan. It is kept as a live mutation; the BCP form conserves to 1e-26.

## Task 3: R(ω), ε scan and stability

**Matching.** The near-horizon field is X = a_in e^{−iω̃ r*} + b_out e^{+iω̃ r*}, and the wall imposes b_out = R_w(ω̃) e^{−2iω̃ r*_w} a_in. For r_wall = r₊(1 + ε), r*_w = (2r₊/(r₊ − r₋)) ln ε + O(1). The quantities are:

- the horizon-side reflection R_bh_c = sgn(ω̃) R_bh, the continuity convention of D07;
- the loop gain L = R_bh R_w e^{−2iω̃ r*_w};
- the echo-n transfer K_n = T_bh R_bh^{n−1} (R_w e^{−2iω̃ r*_w})^n.

The transfer is closure-free; only the time-domain template uses the symmetric-source closure (m4).

**Remnants** (GWTC medians):

| Remnant | a | M_det | Mω₂₂₀ | mΩ_H | T_H |
|---|---|---|---|---|---|
| GW150914 | 0.69 | 68.78 M⊙ | 0.52822 − 0.08116i | 0.40028 | 0.03341 |
| GW190519_153544 | 0.79 | 145.44 M⊙ | 0.57968 − 0.07631i | 0.48974 | 0.03025 |

The values come from GWTC-1 Table III PDF p. 12 and GWTC-2 Table VI PDF p. 27.

**Parameter dependence:**

- *Ohmic family.* R_w = (1 − γ)/(1 + γ) exactly, so at fixed ε the first-echo amplitude is A₁(γ) = A₁(0) abs(1 − γ)/(1 + γ). The closed form matches the engine to 1.5e-15 (`data/family_spread.json`).
- *ε dependence* (35 values, log10(1/ε) from 5 to 90; `data/eps_scan.json`):
  - The delay is 2abs(r*_w) plus a constant: 8.133 M (Ohmic γ = 0.1, GW150914) and 4.113 M (Drude γ = 0.5, W = 1). For GW190519 the constants are 8.517 M and 7.472 M.
  - The constant holds to 1.3e-5 M across the scan.
  - Amplitudes are ε-independent to 1e-12 relative.
  - φ₁ − 2mΩ_H r*_w is constant to 7.5e-6 rad, so the phase and delay are locked (dφ/d delay = −mΩ_H).

**Ergoregion stability.** sup abs(R_bh) on 0 < ω < mΩ_H is 1.0011746 for GW150914 and 1.0053189 for GW190519.

- *Ohmic window.* Stability requires γ_min < γ < 1/γ_min with γ_min = (s − 1)/(s + 1):
  - GW150914: γ ∈ (5.87e-4, 1704), η ∈ (1.17e-5, 33.9);
  - GW190519: γ ∈ (2.65e-3, 377), η ∈ (5.28e-5, 7.50).
- *Window edges.* The edges are confirmed live at 0.98 γ_min (unstable) and 1.02 γ_min (stable).
- *General necessary condition.* For any family, g(ω̃) > γ_min(ω) pointwise on the band (Lean `stability_needs_dissipation`). Every valid catalog set satisfies it; every family D set and Ohmic γ = 0 violate it (test `test_dissipation_floor_matches_numerical_stability`).

| Family | GW150914 sup abs(L) | GW190519 sup abs(L) | Status | e-fold time (first-order) |
|---|---|---|---|---|
| A Ohmic γ = 0 | 1.00117 | 1.00532 | unstable | 9.5e4–7.5e5 M (GW150914); 2.3e4–1.8e5 M (GW190519) |
| A Ohmic γ = 0.1, 10 | 0.819 | 0.823 | valid | — |
| A Ohmic γ = 0.5, 2 | 0.334 | 0.335 | valid | — |
| A Ohmic γ = 1 | 0 | 0 | no echo | — |
| B Drude (0.5, 0.1) / (1, 0.1) | 0.942 / 0.892 | 0.960 / 0.924 | valid | — |
| B Drude (0.5, 1) / (1, 1) | 0.411 / 0.194 | 0.442 / 0.236 | valid | — |
| C thermal-Ohmic γ = 0.5 / 1 | 0.999993 / 0.999985 | 0.999992 / 0.999984 | valid (marginal at threshold) | — |
| D gapped ν_th = 0.05 / 0.2 | 1.00117 | 1.00532 | **unstable for every ν_th > 0** (MAJOR M1) | 1.0e5–7.9e5 M; 2.4e4–1.9e5 M |

The e-fold range spans ε = 1e-10 to 1e-80. At ε = 1e-80 the Ohmic γ = 0 GW150914 e-fold time is 7.49e5 M, about 254 s in the detector frame. The growth rates are first-order cavity estimates (m5), quoted only where the cavity group delay dominates.

![Loop gain on the superradiant band](figures/fig3_kerr_loop_gain.png)

## Task 4: echo template

`echo_template.json` (schema `wave16_track16e_echo_template_v1`) holds 2 remnants × 14 wall sets × 4 ε, which is 112 parameter sets. For each echo it gives the delay (M and detector-frame seconds), amplitude, phase, match, rms ratio and the transfer function at Re ω₂₂₀. It also records each set's stability block, the GWTC 90% range of the leading delay, and its caveats.

- Status counts are 80 valid, 24 unstable_ergoregion and 8 no_echo. Strict JSON round trip: no problems.
- **Headline, Ohmic γ = 0.1, ε = 1e-80:**

  | Remnant | Delay (detector frame) | 90% range | Amplitudes, echoes 1–3 |
  |---|---|---|---|
  | GW150914 | 882.6 M = 0.299 s | 0.274–0.326 s | 0.437, 0.153, 0.081 |
  | GW190519_153544 | 975.1 M = 0.699 s | 0.529–0.875 s | 0.431, 0.149, 0.079 |

  For GW150914 this matches the Abedi et al. 2017 estimate of 0.2925 s (arXiv:1612.00266 Eq. 6). Their inputs are M_det = 67.8, a = 0.68, and our M_det is 1.4% larger.
- Across the stable sets at ε = 1e-80, A₁ spans 0.061–0.437 (GW150914) and 0.051–0.431 (GW190519). The phases cover most of (−π, π].
- The template was committed in `6cc111e` as soon as it validated. The final file differs from it only in text: two GWTC page strings (PDF p. 12, PDF p. 27) and one caveat (rms agreement stated as 2e-8 absolute). Every number is identical.

![Echo time domain](figures/fig4_echo_time_domain.png)

## Task 5: uniqueness

Each Paper II principle, tested against the family:

1. **KMS at T_H in the corotating frame.** G_</G_> = e^{−βω̃} holds for every J ≥ 0. It fixes the ratio of the Wightman functions, not J (Lean `kms_ratio`, `kms_blind_to_weight`). **Does not narrow.**
2. **Diamond projector P_{N,B}.**
   - A cost-diagonal bath of any J preserves sectors.
   - The cap B is a UV band limit.
   - Read literally, the gapped cost spectrum gives family D. That family is excluded by stability: g = 0 inside the gap makes the wall lossless where abs(R_bh) > 1 (Lean `gapped_wall_unstable`).

   So the projector constrains J only through the inequality g > γ_min(ω) on the superradiant band, which is an open set. **Does not narrow to finitely many parameters.**
3. **Boost invariance.** In the corotating frame this is stationarity in Killing time. It is built into every family, since the response depends on ω̃ alone, and the Casimir mask is boost invariant by construction. **Does not narrow.**

**Certified non-uniqueness.** γ = 1/2 and γ = 1/3 are both passive and share the KMS ratio, but give R_w = 1/3 and 1/2 (Lean `nonunique_ohmic`). Numerically, at ε = 1e-80 the stable sets alone span A₁ ∈ [0.061, 0.437] for GW150914.

**Minimal extra input.** Near-horizon dilatation covariance, Z(λz) = Z(z), is not part of Paper II. Added as an extra principle, it reduces the family to one number:

- Holomorphy plus scale invariance in the UHP gives a function of arg z alone.
- The polar Cauchy–Riemann equations then force Z to be constant.
- Reality of the response makes it real, and passivity makes it γ ≥ 0.

So the minimal extra input is **one number γ_ℓm per channel**. Without the extra principle it is the full function g_ℓm(ν) ≥ 0. In both cases the wall position ε is a further free input, and the echo phase is locked to it. γ = 1 (η = 1/16π, i.e. η/s = 1/4π with s = 1/4) is the classical horizon and gives no echoes.

![Non-uniqueness](figures/fig6_nonuniqueness.png)

## Figures

All figures are in `figures/` as 300-dpi PNG plus PDF, with Arial only (checked with pdffonts) and byte-reproducible.

| Figure | Content |
|---|---|
| fig1_exterior_validation | QNM errors; greybody deviation vs ω; superradiant amplification with Z_max and Maggio thresholds; flux-conservation and Teukolsky–Regge–Wheeler residuals |
| fig2_wall_families | abs(R_w) and arg R_w for the families, with the non-causal Boltzmann modulus |
| fig3_kerr_loop_gain | abs(R_bh) and abs(L) over the full band and zoomed on the superradiant band |
| fig4_echo_time_domain | Prompt ringdown plus 3 echoes for GW150914 at ε = 1e-80 |
| fig5_epsilon_scan | First-echo delay vs log10(1/ε) with Abedi et al.'s 0.2925 s; locked-phase residual |
| fig6_nonuniqueness | A₁(γ) with the stability window; amplitude–phase spread of the stable catalog |

## Reproduction and tests

- `python reproduce.py` runs, in order:
  1. validate_exterior;
  2. run_wall_checks;
  3. run_templates;
  4. run_scans;
  5. lean_mutations;
  6. make_figures.
- `--with-grid` also recomputes the exterior grids, the slowest step. `--with-tests` also runs pytest.
- Thread caps follow the wave contract. Only one heavy process runs at a time, gated on a 1-minute load average ≤ 24.
- `pytest -p no:cacheprovider -W error -v test_wave16_track16e.py` covers:
  - hygiene: token scan, imports, strict JSON, decisions, fonts, PNG dpi, report structure;
  - headline numbers;
  - live recomputations: one QNM and one template set;
  - live mutations: rejected48, an active wall, the wrong KMS temperature, the wrong locking sign, the stability-window edges and a Lean mutation.
- Decisions are in `decisions.tsv` and page-level sources in `sources.md`.

## Honest Open Limits

- **Not unique (O1).** R_w is a family. Fixing it needs γ_ℓm, or g_ℓm, plus ε. Dilatation covariance is an added principle, not a Paper II result.
- **Projector-to-Kerr scale map missing (O2).** ν_th and the UV cap B have no derived value in units of ω̃. The literal gapped reading is unstable (M1), so a projector-faithful wall needs dissipation reaching ω̃ → 0 in the superradiant band.
- **One channel, linear response (O3).**
  - Only ℓ = m = 2, n = 0 prompt ringdown is treated.
  - There is no spheroidal mode mixing, no ℓ ≠ 2 channels and no backreaction of the wall on the geometry.
  - The ergoregion instability is flagged, not evolved; its nonlinear saturation is unknown.
- **Closure-dependent amplitudes (m4).** Echo amplitudes assume the horizon-going pulse equals the prompt ringdown, the symmetric source. The transfers K_n are closure-free, but the template amplitudes are not.
- **Coupled-field convention (m3).** The edge modes couple to the s = −2 Teukolsky flux-basis field. Coupling to the Regge–Wheeler field instead shifts absolute phases by 0.86–1.97 rad and delays by 0.76–8.2 M at a = 0. The rms ratios agree to 1.9e-8.
- **Greybody validation (m1).** It rests on a published leading-order analytic formula and the published Z_max, not on a numeric greybody table.
- **Growth rates (m5).** These are first-order cavity estimates, valid where the cavity delay dominates (τ_g ≥ abs(r*_w)). They are not eigenvalues of the full system.
- **Inputs.** Remnant parameters are GWTC medians; only the leading delay carries the 90% intervals. The discrete-bath construction is lossless at finite size, and dissipation is a continuum-limit property.
- **Observational status (O4).** Published echo p-values do not reproduce (0.041 vs 0.151 for GW190519), so echo evidence is inconclusive. This template is a family of hypotheses for Track 16F's filter, not a prediction or a detection claim.
- **Scope.** Nothing here is a proof of full gravitational consistency. The diamond projector enters only as a Paper II regulator / bootstrap truncation, never as Paper I's nonlinear regulator.
