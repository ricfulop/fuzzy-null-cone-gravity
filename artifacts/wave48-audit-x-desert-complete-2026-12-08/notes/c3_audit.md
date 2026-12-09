# W48-XDESERT Probe 3: audit of W47 C3 threshold matching

Target: W47 lane `exploratory/wave47_desert_complete_stability_unification_neutrinos/` (here "W47/"). Gate: read-only W43 `uv_eft_gate.py` with bounds SHA-256 `eef277c3...` (AMD-01 ACCEPTED). The record is `results/c3_audit.json`, built by `c3_audit.py`; `--check` recomputes it.

Scope: this is a limited one-loop EFT threshold check scored through a dispersive gate with a finite-IR corridor. It is not a statement about full nonperturbative 4D quantum-gravity consistency. Nothing here equates any paper's regulator with another or with the running scale k.

## Outcome

| Item | Result |
|---|---|
| f3_flags | C1a_N1 = True, C1a_N2 = True |
| A5 (i) light field evaluated at M_eff | True |
| A5 (ii) repair differs by > 10% or in sign | True (20/20 rows, relative difference 1.0) |
| A5 (iii) coefficient-literature mismatch | True (6 coefficients) |
| A5 fired | **True** |
| A12 (negative controls) | not fired: 4/4 replay to their stated status, and the coupled wall is `excluded_only_by_coupled_sdp` |
| W47 verdict.py on F0 | `DESERT_COMPLETE_JOINT_SOLUTION_FOUND` (F0 re-derived per reproduce.py:59-154; equal to the stored inputs) |
| W47 verdict.py on F3 | `DESERT_COMPLETE_JOINT_SOLUTION_FOUND` |

The C3 matching is defective (A5 fires), but the defects do not flip W47's C3 flag: the repaired vacua stay ADMISSIBLE on every rung.

## Gate parameters (W43 lane documentation)

The gate's physical-to-hat map is W43 `uv_eft_gate.py:487-492`; the margin terms are in W43 `results/gate_bounds.json`.

- `g_2` and `f_2`: the gamma-gamma s^2 coefficients in the HMRV 2203.08164 convention (MHV, and all-plus with s^2+t^2+u^2). Units GeV^-4; hat = x M^2 M_P^2. They enter the margins as `+g2` and `-|f2|`.
- `beta`: the coefficient of R_mnrs F^mn F^rs (HMRV Eq. 1.1, mostly-plus MTW). Units GeV^-2; hat = beta M^2. It enters only as `-|beta|`, `-beta^2` and `-|beta g3|`, so its sign never affects scoring.
- `c_4psi`: the psi-psi s^2 coefficient. Units GeV^-4; hat = x M^2 M_P^2. It enters `rn_wgc_5x5` as `+c_4psi/25`.
- `c_hpsi`: the graviton-fermion Compton coefficient. Units GeV^-8; hat = x M^6 M_P^2. It enters `rn_wgc_5x5` as `-|c_hpsi|/19500`.
- `c_hh`: the s^2 coefficient of the subtracted forward hh amplitude (W46 audit, sec. 1.1). It enters the 4x4 and 5x5 margins as `+3 c_hh/25`.
- `c_R2`: required and parsed by the gate, but absent from every margin term (W43 `uv_eft_gate.py:499-503`).

**c_hh = c_R2 = 0 is a gate convention, not an omission** (W47/pillar_c3.py:81, 84, 173, 176, 227-229, 431-432, 469-470).
- c_R2 has exactly zero effect on any margin.
- The faithful one-loop matter contribution to the hh s^2 slot is exactly 0 in 4D: four-derivative pure-graviton operators vanish on shell.
- W45's own strict extraction gives c_hh ≈ 6.0e-48 (mech_b) and 8.2e-46 (mech_c), so dropping it moves a margin by at most 9.8e-47.

## Defects, with W47 file:line

1. **The rung mass is passed as every field's mass (A5 i).** W47/pillar_c3.py:417-421 calls `one_loop_field_threshold_phys(f, m_rung, ...)` for every field at M_eff ∈ {M_U, Λ_SMG}.
   - All 20 field evaluations have m/M_eff between 3.0e-10 and 9.1e-4, so every one is below the c3_light_field_ratio of 0.1.
   - My transcription and a live child run of W47's own function both reproduce the printed totals to better than 1e-8 relative, using mass = M_eff.
   - Evaluating at the actual masses gives totals larger by more than 10^20, so the printed numbers come only from the M_eff substitution.
   - The light fields are still dynamical at M_eff. No local threshold shift belongs there.
2. **Euler-Heisenberg coefficients disagree with the cited normalisation (A5 iii).** W47/pillar_c3.py:137-138 and 149-150 cite Schwinger and HMRV Eq. 2.13.
   - An independent Schwinger proper-time expansion in exact fractions gives a1, a2 = 1/90, 7/360 (spinor) and 7/1440, 1/1440 (scalar), matching PH18 Table 1.
   - The HMRV map is g2 = 8(a1+a2) and f2 = 8(a1−a2), the audited convention recorded in wave25 `beta_g2_handoff_v2.json`. It gives:
     - Dirac: g2 = 11/45, f2 = −1/15;
     - complex scalar: g2 = 2/45, f2 = 1/30.
   - W47 has:
     - Dirac: 44/45 and −4/15, four times too large;
     - complex scalar: 11/45 and 1/15, ratios 11/2 and 2. These are the wrong scalar-to-spinor ratios under any overall normalisation.
3. **The sign of β is flipped (A5 iii).** W47/pillar_c3.py:139 and 151 use −α/(360π m²) for Dirac and +α/(720π m²) for a complex scalar.
   - These are the mostly-minus signs that the X-A1b audit (MAJOR-SIGN-01) and Erratum E1 corrected.
   - In the HMRV (−,+,+,+) convention the values are +α/(360π m²) and −α/(720π m²) (BDS08 Eqs. 1.6 and 5.5).
   - Magnitudes agree. The gate is blind to the sign.
4. **c_hpsi and c_4psi are uncited and use inconsistent loop counting** (W47/pillar_c3.py:163-166).
   - The gauge term α_i² already carries a 1/(16π²) and is divided by 16π² again, which is two-loop order.
   - The Yukawa and portal terms carry a single 1/(16π²).
   - The prefactors 1/60, 1/30, 1/120, 1/15, 1/12 and 1/48 have no stated derivation.
   - Not counted for A5 (iii), because there is no cited normalisation to compare against.
5. **g_3 and c_R2F2 are cited without an equation, or not cited** (W47/pillar_c3.py:140, 146, 152, 158; 141, 153). I did not re-derive them. Their gate weights are 3/26000 and 9/260000, so they are immaterial here.
6. **Couplings are not run** (W47/pillar_c3.py:412, 465, 116, 94). Every rung uses α_U, including the sequential rungs from 1e7 to 3e12 GeV, and y_t is fixed at 0.50. The F3 repair keeps this, because F3 changes only the matching rule and the literature coefficients.
7. **The negative controls are gate self-tests** (W47/pillar_c3.py:508-558; reproduce.py:103-104 and 151). They score fixed payloads, not W47's matching, yet they feed both live_w261r2 flags and controls_resolved.
8. **Side finding for the A3 probe** (W47/report.md:103). The report claims 7 C1a-N2 rungs and "min_coupled >= 285.9". results.json has 5 C1a-N2 rungs, and min_coupled = 277.97212987 at the 1e12, 3e11 and 2e11 GeV rungs.

The charge sums, one-loop β-function shifts and Weyl counts all check exactly: VL Σ N_c Q² = 4, Σ N_c Q⁴ = 4/3, Δb = (4/5, 4, 4); Φ doublet Σ Q² = Σ Q⁴ = 1, Δb = (1/10, 1/6, 0); 36 Weyl fermions (W47/pillar_c3.py:292-295, 311-314, 329-332, 365-368). The hat conversion (W47/pillar_c3.py:181-216) matches W43 `uv_eft_gate.py:487-492`.

## Printed vs repaired UV totals (hat units)

F3 rule: at M_eff, a field with m < M_eff contributes zero, and a field with m ≥ M_eff contributes its shift at mass m. Every desert field is lighter than M_eff, so each repaired total is exactly 0. The relative difference is 1.0 in every entry, and the sign changes from ± to 0.

| Architecture @ M_eff | W47 printed (g2, f2, c4psi, chpsi, beta) | Repaired |
|---|---|---|
| C1a_N1 @ M_U = 1.447e16 | (+5.7608, −0.71415, +0.10766, +7.3227e-6, −2.8256e-5) | (0, 0, 0, 0, 0) |
| C1a_N1 @ Λ_SMG = 3.29e15 | (+111.454, −13.8166, +2.0829, +7.3227e-6, −2.8256e-5) | (0, 0, 0, 0, 0) |
| C1a_N2 @ M_U = 3.311e16 | (+0.82528, −0.22508, +0.018274, +1.7787e-6, −3.8252e-5) | (0, 0, 0, 0, 0) |
| C1a_N2 @ Λ_SMG = 3.29e15 | (+83.561, −22.789, +1.8503, +1.7787e-6, −3.8252e-5) | (0, 0, 0, 0, 0) |

## Live F3 scoring

Each payload was scored in an isolated child process, in both unit systems, against both clean baselines.

- **UV rungs.** The repaired UV rungs are the clean baselines alone. They are ADMISSIBLE with min coupled margin 279.972, against W47's 285.733, 391.426, 280.797 and 363.534, which include the spurious shifts.
- **Sequential rungs.** With W47's actual-mass evaluation and the literature g2, f2 and β, all 18 rungs (both baselines) are ADMISSIBLE and dual-unit consistent, with relative differences of at most 7e-16.
  - The smallest margins are 277.972, at the C1a_N2 1e12, 3e11 and 2e11 GeV rungs.
  - The C1a_N1 Φ rungs drop from 1.33e7 to 8.3e5, because of the smaller literature scalar coefficients.
- **Flags.** f3_flags = {C1a_N1: True, C1a_N2: True}. The mech_b-only variant, as W47 implements the sequential rungs (W47/pillar_c3.py:457), gives the same flags.

## Reproduce

```
python3 -B exploratory/wave48_audit_x_desert_complete/c3_audit.py --check
python3 -B -m pytest -W error -p no:cacheprovider exploratory/wave48_audit_x_desert_complete/tests/test_c3_audit.py
```
