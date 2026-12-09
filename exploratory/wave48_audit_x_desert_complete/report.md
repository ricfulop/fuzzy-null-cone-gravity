# W48-XDESERT: cross-family audit of W47-DESERT-COMPLETE

**Verdict: REFUTED** (frozen Task-0 reducer `verdict.py`, unchanged since 4f154ff0).

- **Refute triggers fired:** R3 and R5. The Wave 47 reducer flips from `DESERT_COMPLETE_JOINT_SOLUTION_FOUND` to `PARTIAL_DESERT_COMPLETE` under repair sets F2 and F123.
- **Amend triggers fired:** A3, A4, A5, A6, A7, A8 and A9.
- **Not fired:** R1, R2, R4, A1, A2, A10, A11 and A12.
- **Controls:** all 8 W48 controls hold, so `controls_resolved = true`.

Records: `results/verdict.json` and `results/analysis.json`.

The refutation is narrow, and it depends on two things that the report shows separately:

1. **W47's own global check.** W47 sets `both_neutrino_fork_options_analyzed` to N1-passes AND N2-passes:
   - W47 `pillar_c2.py:661-663` computes the AND;
   - W47 `reproduce.py:142` maps it to that global check.

   When the N2 option fails, every row loses FULL, even though the N1 row stays complete (W47 `verdict.py:44-52`).
2. **The literal flavon VEV.** The N2 option fails only its Majorana-perturbativity clause, and only at the literal ⟨σ⟩ = 3×10¹¹ GeV that W47's `report.md:84` states.
   - At that VEV, h₃ = M₃/⟨σ⟩ = 10, so h₃² = 100, 50 or 25 for κ = 1, √2 or 2. All exceed 4π.
   - The pre-registered diagnostics keep W47's label: the name-faithful reading of the global check, and the radial-mode reading of 3×10¹¹ GeV (⟨σ⟩ = 7.5×10¹¹ GeV, h₃² = 16, 8 or 4).
   - Even the radial reading leaves the flavon sector nonperturbative below M_P in the full flow (Section 4.5). No ⟨σ⟩ below 2.48×10¹² GeV on the 12×12 grid keeps that sector perturbative and stable to M_P.

Separately, the dense α_s sweep finds that C1a_N2 breaks its own species ceiling (α = 100.5) inside the ±2σ box. The break is at α_s(M_Z) ≥ +1.90σ (A7).

**Scope.** These are limited perturbative EFT/RGE, Boltzmann and selection-rule checks of one benchmark family.
- Nothing here bears on full nonperturbative 4D quantum-gravity consistency.
- Paper I's and Paper II's regulators are not identified with each other or with the running scale k.
- The refuted W26-1 result is not used.

## 1. Custody

| Item | Value |
|---|---|
| Baseline (merged origin/main) | e1a5371acde35916647287d1f7bb888ba358bde7 |
| Audited target | c7e1dfc3e3d5755eba481b4225082accc727894f (W47 lane and mirror, tree bce1d7a8, 20 files each) |
| Task-0 freeze | 4f154ff0: `design_gate.json` f73bfec8…, `verdict.py` 1976fb22…, `tests/test_gate.py` 96114c3b… (sha256; byte-unchanged) |
| Branch | research/wave48-audit-x-desert-complete-2026-12-08 (local commits only) |
| Lane / mirror | `exploratory/wave48_audit_x_desert_complete/` and `artifacts/wave48-audit-x-desert-complete-2026-12-08/` (byte-identical) |
| Quarantined commits | c3c4dca468a3024c2850e16d0cb2809dc2bc34e9, a0a5f688fbb2e7f5059e872d5cf42876024236f8, 417c8bef2b3726c30a28f50eb7ae417347029945: none is an ancestor (`merge-base --is-ancestor` exits 1) |

- **R1 (custody) does not fire.** Parts (a)–(e) are all false (`results/custody.json`, `custody_replay.py`), and part (f) is the F0 replay, which returns W47's frozen label.
  - main squash-merged W47, so c7e1dfc3 is not an ancestor of the baseline.
  - Custody therefore rests on tree equality: lane and mirror tree bce1d7a8 match at the audit commit, the baseline and HEAD.
- **Misprint in W47.** W47 `report.md:6` prints the third quarantined SHA as `417c8bef2b3726c30a2850eb7ae417347029945`, which has 39 characters and a missing `f`.
- **No shared imports.** Nothing in this lane imports from the W47 lane.
  - W47's `verdict.py`, pillar code and `uv_eft_gate.py` run only in isolated children: `python -I -B -c <driver>` with cwd set to that lane.
  - `analysis.py:74-97` holds the W47 reducer driver.

## 2. What was rebuilt independently

| Module | Rebuild |
|---|---|
| `group_theory.py` | Exact (Fraction) one- and two-loop gauge/Yukawa/quartic group factors; A1 per-Weyl rules |
| `rge2l.py` | Two-loop SM + vector-like RGEs (MV/LWX) with thresholds; W47 spectrum (`mode="w47"`) and the full declared spectrum (`mode="full"`: Φ_a Yukawas and quartics, Majorana h_i = M_i/⟨σ⟩, flavon quartic, one loop); M_VL solved for exact two-loop unification; Super-K floor; species ceilings anchor·√(292/W) |
| `boltz.py` | N1 (Dirac, Φ₁ decays) and N2 (thermal N₁) leptogenesis networks with literature normalisation, plus a `w47` variant that switches on W47's factors one at a time |
| `ps2l.py` | Pati-Salam two-loop gauge running and one-loop-complete quartics for W47's 7 spectra |
| `operator_scan.py` + `lean/XDesertSelection.lean` | Operator enumeration under U(1)_{B−L}×Z₃^lep, Z₆×Z₃ and the post-VEV regimes; Lean selection-rule certificate |
| `c3_audit.py` | W47 C3 threshold matching re-derived from Euler-Heisenberg literature coefficients, scored by the live W43 gate in a child |
| `custody_replay.py`, `report_audit.py` | Git custody (R1), W47 replays and portability (A10), 297 report numbers (A3), reducer-flag provenance (A4) |
| `spark_sweep.py` | The numerical parts of Probes 1 and 2 on the Spark (Section 7) |
| `analysis.py` | Trigger evaluation, W47 reducer children for every repair set, frozen W48 verdict |

## 3. Trigger table

| Trigger | Fired | Evidence |
|---|---|---|
| R1 custody provenance broken | no | Section 1; `results/custody.json` |
| R2 W47 reducer flips under F1 | no | F1 label FULL (Section 5) |
| **R3 W47 reducer flips under F2** | **yes** | F2 label PARTIAL: N2 fails the Majorana clause at ⟨σ⟩ = 3e11 (Section 5) |
| R4 W47 reducer flips under F3 | no | F3 label FULL; repaired C3 flags True/True (Section 6) |
| **R5 W47 reducer flips under F123** | **yes** | F123 label PARTIAL (same cause as R3) |
| A1 W46 correction claim wrong | no | Claims (i) and (ii) hold exactly; W46 `sm.py:66-67` carries +1/90 where the exact entry is −1/90, and `sm.py:69-70` carries twice the exact per-Weyl λ coefficients (linear 2, 10 vs 1, 5; cubic ratios all 2) |
| A2 C1 benchmark not reproduced | no | W48 vs W47: M_U rel 1.4e-9 (N1), 1.1e-8 (N2); M_VL ≤ 1.3e-8; α_U ≤ 3.2e-11; λ_H ≤ 2.04e-8 absolute |
| **A3 report number mismatch** | **yes** | 297 claims: 290 MATCH, 3 MISMATCH, 2 CONTRADICTS_CODE, 2 UNSUPPORTED (Section 8) |
| **A4 tautological certification flag** | **yes** | 5 HARD_CODED_TRUE, 5 CONSTANT_STRUCTURE_COUNT, 2 SELF_ATTESTED, 2 IDENTITY_BY_CONSTRUCTION reducer inputs (Section 8) |
| **A5 C3 threshold matching invalid** | **yes** | Conditions (i), (ii) and (iii) all hold (Section 6) |
| **A6 Boltzmann benchmark not reproduced** | **yes** | η_B = 2.659e-9 (N1) and 1.2315e-9 (N2) with literature normalisation, outside [6.08, 6.16]e-10; N1 ΔN_eff rel 0.313 (Section 4.7) |
| **A7 dense sweep robustness failure** | **yes** | N2 fails the α = 100.5 ceiling at 25 of 125 points of the ±2σ box, all at α_s +2σ; crossing at +1.90σ (Section 4.1) |
| **A8 operator claim not reproduced** | **yes** | The dim-17 witness needs a derivative: UV 18 / post-VEV 17, not 17/16 (Section 4.8) |
| **A9 untracked coupling inconsistency** | **yes** | N2 Majorana Yukawas at the literal VEV violate 4π, and the flavon quartic runs negative (Section 4.5) |
| A10 replay or portability failure | no | W47 reproduce on a main clone and an audit clone gives the frozen label; W47 pytest 20/20; W47 Lean 22 theorems, 22/22 mutants |
| A11 Pati-Salam claim not reproduced | no | 7 spectra; none passes all; M_PS rel ≤ 1.9e-5, M_U rel ≤ 8.2e-6 vs W47; flags False/False as W47 |
| A12 negative controls not reproduced | no | Every replayed W43-gate negative control returns its stated status |

## 4. Probes 1 and 2: numbers

All sweep numbers come from the Spark run (Section 7). The records are in `results/spark/*.json`, and `results/analysis.json` collects them.

### 4.1 P1a: (m_t, α_s, m_h) box and A7

The box spans offsets −3…+3σ in each input, with 7³ = 343 points per architecture.
- It uses W47's declared spectrum, with M_VL re-solved for exact two-loop unification at every point.
- Stability is also checked at W47's fixed M_VL.
- A7 is decided on the ±2σ sub-box (125 points per architecture).

| | N1 | N2 |
|---|---|---|
| ±2σ failures | 0 / 125 | **25 / 125** (all at α_s +2σ; reason `ceiling_100p5`) |
| ±3σ failures | 49 / 343 (α_s −3σ; `superk_floor`) | 98 / 343 (α_s +2σ, +3σ; `ceiling_100p5`) |
| M_U range in ±2σ (GeV) | 1.195e16 – 1.746e16 | 2.683e16 – 4.066e16 |
| α = 100.5 ceiling (GeV) | 3.994e16 | 4.023e16 |
| min λ_H over ±2σ, fixed-M_VL stability | 0.0173, all stable | 0.0173, all stable |

**A7 crossings.** These come from brentq on M_U(α_s), with m_t and m_h central and M_VL re-solved (`analysis.py:400-414`).
- **N2:** M_U reaches its α = 100.5 ceiling (4.023e16 GeV) at α_s offset **+1.90σ**, that is α_s(M_Z) = 0.11971.
- **N1:** M_U falls to the fixed Super-K floor (1.11e16 GeV) at **−2.77σ**, that is α_s(M_Z) = 0.11551, which is outside the ±2σ box.

**Diagnostic sweeps.**
- **Half-σ grid** (13³ = 2,197 points per architecture):
  - N1 fails at 169 points, all at α_s −3σ, on the Super-K floor.
  - N2 fails at 507 points, those at α_s +2, +2.5 and +3σ, on the ceiling.
  - Of these, 81 lie in the ±2σ sub-box, all at +2σ.
- **Full-spectrum N1 box** (343 points): 0 failures within ±2σ, and 49 at α_s −3σ (Super-K floor).

![P1a box: M_U against the alpha_s offset for both architectures](figures/fig1_input_box_MU_vs_alpha_s.png)

*Figure 1.* Each point is one point of the half-σ grid. M_U (with M_VL re-solved) is plotted against the α_s(M_Z) offset; the grey band is the ±2σ decision box.
- The dashed line is the α = 100.5 species ceiling; the dotted line is the fixed proton floor 1.11e16 GeV.
- The vertical lines mark the brentq crossings (−2.77σ for N1, +1.90σ for N2).
- Single deterministic computation; there is no seed variance.
- Files: `figures/fig1_input_box_MU_vs_alpha_s.pdf` and `.png`.

### 4.2 P1b: singlet-portal map

The map uses W47's fixed M_VL. Its grid is M_S from 1e5 to 1e11 GeV (13 values), Δλ_H from 0.01 to 0.10 (10 values) and λ_S in {0.01, …, 0.32} (6 values), with top offsets 0 and +2σ.

- **Stable and perturbative to M_P:**
  - N1: 701/780 at the central top mass, 541/780 at +2σ;
  - N2: 701/780 at the central top mass, 581/780 at +2σ.
- **Perturbative to M_P:** 761/780 in every block.
- **W47 benchmark** (M_S = 1e7 GeV, Δλ_H = 0.05, λ_S = 0.04): stable in all four blocks.
- **Portal coupling.** The tree-level matching λ_HS = √(4 λ_S Δλ_H) gives 0.0894 at the benchmark. W47's report prints 0.06 (A3, Section 8).

### 4.3 P1c: decay Yukawas and BBN

The scan covers y from 1e-8 to 3, at the central top mass and at +2σ, with M_VL re-solved at every point.

- **Small Yukawas.** For y ≤ 1e-2, every point passes.
  - |Δλ_H(M_P)| ≤ 3.43e-5 and |ΔM_U|/M_U ≤ 4.24e-6 relative to y = 0.
  - Lifetimes τ = 16πħ/(y²M) ≤ 3.7e-16 s at y ≥ 1e-8, so every point is BBN-safe.
  - The BBN-minimal Yukawa is 3.1e-16 to 6.1e-16.
- **Large Yukawas.** The failure boundary, found by 24-step bisection, sits at y ≈ 0.259–0.270, where λ_H turns negative.
- The decay part of A7 does not fire.

![P1c: decay-Yukawa scan](figures/fig3_decay_yukawa_scan.png)

*Figure 3.* λ_H(M_P), with M_VL re-solved, against the decay Yukawa y for both architectures, at the central top mass and at +2σ.
- The shaded band is the A7 window (y ≤ 1e-2).
- The dotted line marks the bisection boundary.
- Single deterministic computation. Files: `figures/fig3_decay_yukawa_scan.pdf` and `.png`.

### 4.4 P1d: Pati-Salam (A11)

`ps2l.ps_audit` runs all 7 W47 spectra.
- None passes every criterion, and the C1b flags are False/False, as W47 reports.
- Relative to W47: M_PS agrees to ≤ 1.9e-5 and M_U to ≤ 8.2e-6.
- Loop order: two-loop gauge running including the y_F trace; quartics are complete at one loop, plus pure-scalar two-loop terms.
- Two-loop gauge-scalar and Yukawa-scalar quartic terms are omitted (Open Limits).
- `notes/ps_notes.md` lists the defects in W47 `rge_core.py` and `pillar_c1.py` (D1–D7). None changes the C1b flags.

### 4.5 P1e: flavon sector and A9

The full flow uses Majorana Yukawas h_i = M_i/⟨σ⟩, with W47's M_N = (2e11, 8e11, 3e12) GeV (W47 `pillar_c1.py:56-62`).

| Point | ⟨σ⟩ (GeV) | h at threshold | λ_σ(min) | Flow |
|---|---|---|---|---|
| Literal (W47 report) | 3.0e11 | 0.667, 2.667, 10.0 | −0.499 | nonperturbative at 3.0e12 GeV |
| Radial reading | 7.5e11 | 0.267, 1.067, 4.0 | +0.030 | nonperturbative at 3.0e12 GeV (h₃² = 16 > 4π at κ = 1) |

On the 12×12 grid (⟨σ⟩ from 3e11 to 1e14 GeV, λ_σ from 1e-4 to 0.5), 88 of 144 points are perturbative to M_P and 68 are also stable.
- The smallest ⟨σ⟩ with a stable point is 2.48e12 GeV, and it needs λ_σ ≥ 0.23.
- From 1.21e13 GeV upwards, every λ_σ above the grid minimum is stable.

**Majorana threshold rule** (design gate): y_i = M_i/(κ⟨σ⟩) with κ ∈ {1, √2, 2}.
- At the literal 3e11, max y² = 100, 50 or 25, so every κ fails 4π.
- At the radial 7.5e11, max y² = 16, 8 or 4, so κ = √2 and 2 pass.

**A9** fires on the two N2 checks. The third check, on N1's Φ quartics and portals in the full spectrum, passes.

![P1e: flavon-sector map](figures/fig2_flavon_sector_map.png)

*Figure 2.* Flavon-sector map over log₁₀⟨σ⟩ and log₁₀λ_σ.
- Blue cells are perturbative and stable to M_P; orange cells are perturbative but have an unstable flavon potential; grey cells are nonperturbative below M_P.
- The markers show the W47 literal point and the radial reading.
- Single deterministic computation. Files: `figures/fig2_flavon_sector_map.pdf` and `.png`.

### 4.6 F1 flags (repair set F1)

`rge2l.c1_flags` evaluates both spectrum modes at W47's M_VL. The top-mass rows run from −2σ to +2σ and the Higgs-mass rows are ±1σ.

| Flag | N1 w47 | N1 full | N2 w47 | N2 full |
|---|---|---|---|---|
| joint unification, proton and species safe | True | True | True | False |
| two-loop Higgs stability ±2σ, perturbative | True | True | True | False |
| full two-loop consistent RGEs | False | True | False | False |
| every coupling perturbative (central) | True | True | True | False |

The full-spectrum N2 flow ends at 3e12 GeV because h₃ is nonperturbative there.
- F1 takes N2's unification flag from its gauge-sector value. The reason: gauge-singlet Majorana couplings and the flavon quartic do not enter two-loop gauge running (`analysis.py:349-351`).
- The strict full-flow value is kept as a diagnostic, and the W47 label is still FULL under it, because the N1 row stays complete.

**KSVZ diagnostic.** W47 declares f_a = 1e12 GeV but no axion-completion fields. Adding one KSVZ quark (3,1,−1/3) at 1e12 GeV and re-solving M_VL:
- raises W to 428 (N1) and 422 (N2);
- moves M_U to 1.04e17 and 3.66e17 GeV, above the α = 100.5 ceilings (3.91e16 and 3.94e16 GeV).

The joint flag then turns False for both architectures. This is a diagnostic only; the Y = 0 KSVZ variant was not run (Open Limits).

### 4.7 P2: Boltzmann benchmarks and A6

| | N1 (Dirac, Φ₁ decays) | N2 (thermal N₁) |
|---|---|---|
| η_B at W47's benchmark, literature normalisation | 2.659e-9 | 1.2315e-9 |
| W47 printed / W48 `w47` variant agreement | 2.5e-5 | 3.1e-8 |
| Root with literature normalisation | sin δ = 0.0466 (W47 factors: 0.2025) | Im z₁₃ = −0.0290 (W47 factors: −0.0803) |
| ΔN_eff at root | 0.0183 (W47 factors: 0.0266) | n/a |

- **A6 fires** on three checks: the N1 η window, the N2 η window, and the N1 ΔN_eff relative difference 0.313 > 0.25.
- The N2 K₁ and ε₁ agree with W47 to 4e-12 and 1e-11.

**Single-factor attribution** (ratio to the literature network):
- Y normalisation: ×0.464 on η for N1 (W47 `pillar_c2.py:109-110`) and ×0.5 for N2 (W47 `pillar_c2.py:541`);
- the 0.5 source factor in the N1 network: ×0.5 (W47 `pillar_c2.py:132`);
- three-flavour ν_R counting: ×1.456 on ΔN_eff;
- the ΔL = 2 coefficient: ×0.994 (W47 `pillar_c2.py:557`).

A Radau solver at rtol 1e-10 agrees with LSODA to within 2.1e-7. After re-tuning, both options still find roots inside their brackets: N1 passes, and N2 passes apart from the Majorana clause.

**Corridors** (diagnostic):
- P2a (N1): 900 points per variant; a root exists with ΔN_eff ≤ 0.17 at 663 points (literature normalisation) and 494 (W47 factors).
- P2b (N2): 4,536 points per variant; η reaches the window's lower edge at 1,781 points (literature) and 1,422 (W47 factors).

`notes/boltz_notes.md` has the derivations.

![P2: Boltzmann benchmarks](figures/fig4_boltzmann_benchmarks.png)

*Figure 4.*
- **(a)** η_B at W47's benchmark point: W47 printed value, the W48 network with W47's factors, and the W48 network with literature normalisation; the green line is the A6 window.
- **(b)** N1 ΔN_eff at W47's sin δ.
- Single deterministic computation. Files: `figures/fig4_boltzmann_benchmarks.pdf` and `.png`.

### 4.8 P2c: operators, Lean and A8

`operator_scan.py` reproduces every W47 count through dimension 9 in W47's convention:
- 631 operators recorded from dim 4 to 9;
- 0 with ΔB ≠ 0 under U(1)×Z₃;
- 86 with |ΔB| = 1 under Z₃^lep only;
- 20 of those collapsing to post-VEV dim 6;
- 6 at UV dim 6 under U(1).

The design-gate convention gives 514, 0, 64, 12 and 6. W47's "twenty dim-7 operators" (`report.md:86`) are 10 at UV dim 7 and 10 at UV dim 8.

**A8.** The first-ΔB = 3 witness σ†(u^c d^c d^c)³ L† H† has n_L = 9 and n_R = 1, both odd. Under the design-gate Lorentz parity rule it therefore needs one derivative, which makes it UV dim 18 and post-VEV dim 17, not the stated 17 and 16. A8 fires on this witness condition alone.

W47 calls the dim-17 witness the first ΔB ≠ 0 operator with only SM external fields (W47 `report.md:85`, `pillar_c2.py:407`). That is not minimal: contents without ν^c already reach UV dim 16 / post-VEV dim 15. One example is σ† (u^c)⁴ (d^c)⁵ e^c (Lean `t4c_sm_only_dim16`); nine such contents exist (`notes/operator_scan.md`).

**σ³ question.** Does breaking U(1)_{B−L} to Z₆^{B−L} via σ³ open any ΔB = ±1 or ±2 operator at dim ≤ 15? **No.** ΔB − ΔL_tot ≡ 0 (mod 6) together with ΔL_tot ≡ 0 (mod 3) gives ΔB ≡ 0 (mod 3) (Lean `t1_z6z3_dB_mod3`). The scan confirms it through UV dim 17.

**Lean certificate** (`lean/XDesertSelection.lean`, `verify_lean.py`):
- Pure Init, Lean 4.36.0, `lean -j1`, 0 imports.
- 18 theorems, 0 sorry, 0 admit, 0 warnings, 0 axiom declarations; standard axioms only.
- 27 of 27 mutants killed.
- Theorem `t5_exceeds_four_pi` takes π < 22/7 as a hypothesis; it is not proved.

## 5. Repair sets and W47 labels

`analysis.py:335-394` builds each set from W47 `reproduce.py:77-154` and substitutes only the repaired values. W47's unchanged `verdict.py` runs on each set in an isolated child.

| Set | What changes | W47 label |
|---|---|---|
| F0 | nothing (W47 inputs) | DESERT_COMPLETE_JOINT_SOLUTION_FOUND |
| F1 | C1 flags from the two-loop rebuild (Section 4.6); Pati-Salam global = 7 spectra executed | DESERT_COMPLETE_JOINT_SOLUTION_FOUND |
| F2 | neutrino flags from P2 (N1 True, N2 False); `both_neutrino_fork_options_analyzed` False | **PARTIAL_DESERT_COMPLETE** |
| F3 | C3 flags from the repaired threshold matching (True, True) | DESERT_COMPLETE_JOINT_SOLUTION_FOUND |
| F123 | F1 + F2 + F3, Lean/replay global, controls | **PARTIAL_DESERT_COMPLETE** |
| diag F1-strict | N2 unification from the full flow (False) | DESERT_COMPLETE_JOINT_SOLUTION_FOUND |
| diag F2 / F123 name-faithful | the global set True because both options were analyzed without error | DESERT_COMPLETE_JOINT_SOLUTION_FOUND |
| diag F2 / F123 radial reading | Majorana clause at ⟨σ⟩ = 7.5e11 (κ = √2, 2 pass) | DESERT_COMPLETE_JOINT_SOLUTION_FOUND |

**How F2 flips.** Of the seven N2 parts, only `majorana_perturbativity` is false (`results/analysis.json` → `F2_flags.N2_parts`).
- W47 then sets the global check to N1 AND N2, which is False (W47 `pillar_c2.py:661-663`, `reproduce.py:142`).
- FULL needs every global check to hold (W47 `verdict.py:44-52`), so the label drops to PARTIAL even though the C1a_N1 row is complete.

**Reading the diagnostics.** The name-faithful and radial-reading diagnostics were frozen at Task-0 as diagnostics, never triggers. They show where the refutation comes from:
- W47's implementation of its own global check;
- the ⟨σ⟩ that W47's report states. The code holds 3e11 only as the flavon mass `M_sigma_GeV` (W47 `pillar_c1.py:57`, `pillar_c2.py:573`).

![Triggers and W47 labels](figures/fig5_triggers_and_w47_labels.png)

*Figure 5.* **(a)** Each refute and amend trigger of the frozen W48 reducer, fired or not. **(b)** The W47 reducer's label for each repair set and each diagnostic set. Files: `figures/fig5_triggers_and_w47_labels.pdf` and `.png`.

## 6. Probe 3: C3 threshold matching (A5, F3, A12)

Probe 3 is `c3_audit.py`, with notes in `notes/c3_audit.md`. A5 fires because all three of its conditions hold:

- **Condition (i): every field is evaluated at M_eff.** W47 `pillar_c3.py:417-421` passes each rung's matching scale as every field's mass. W47's printed totals are reproduced only that way: 20 of 20 light-field evaluations.
- **Condition (ii): signs and sizes flip.** Evaluated at their actual masses, the fields decouple, and the repaired threshold totals vanish at both rungs. So the printed shifts (for example g₂ = 5.76 at C1a_N1@M_U) have the wrong sign and size.
- **Condition (iii): Euler-Heisenberg coefficients are wrong.**
  - Complex scalar (W47 `pillar_c3.py:137-139`): g₂ is 11/45 where the literature has 2/45 (×11/2); f₂ is 1/15 instead of 1/30 (×2); β is +1/720 instead of −1/720.
  - Dirac fermion (W47 `pillar_c3.py:149-151`): g₂ is 44/45 instead of 11/45 (×4); f₂ is −4/15 instead of −1/15 (×4); β is −1/360 instead of +1/360.

**Repaired F3.** Scored by the live W43 gate in a child:
- All 8 UV scorings (2 rungs × 2 mechanisms × 2 architectures) are ADMISSIBLE, with minimum coupled margin 279.972. W47's printed UV margins are 280.797–391.426, and those include the spurious shifts.
- All 18 sequential scorings (4 + 5 rungs × 2 mechanisms) are ADMISSIBLE, with minimum 277.972 at the C1a_N2 1e12, 3e11 and 2e11 GeV rungs.
- Both F3 flags stay True, so R4 does not fire.
- Every negative control replays to its stated status (A12 does not fire).

## 7. Spark run ledger

The record is `results/spark_ledger.json`. Commit 2bb0d726 is a slim Spark base (1f63a926) plus the W43 and W47 lanes from e1a5371a and six W48 files.

| Field | Value |
|---|---|
| Host | spark-0808 (100.76.107.42), aarch64 Linux; NVIDIA GB10 visible, unused (`gpu_used: false`) |
| Runtime | Python 3.12.3, numpy 1.26.4, scipy 1.11.4 (no torch); thread caps 4; 4 spawn workers |
| Experiment / run | 34fa7dbd-b063-4c16-8fb9-a1ac85006099 / a7e37e65-7a9f-4d6d-b00c-cfc0293c5d36 |
| Experiment commit | 2bb0d726060117e875a802b4e89e4e1a49a308a7 (snapshot 1,309,194 bytes gzip) |
| Admission | MemAvailable 17,118 MB of 124,608 MB (rule ≥ 6,144 MB), load 3.69 |
| Wall time / peak RSS | 110.7 s / 412.7 MB bound (parent 145.9 MB + 4 × 66.7 MB) |
| Cost / errors | $0 metered; 0 task errors; summary `complete` |
| Output | 13 files, 19,713 sweep records plus 4 bisections, streamed as DATA/HASH chunks and rebuilt byte for byte by `harvest_spark.py` (sha256 checked against both the HASH lines and the LEDGER) |

`snapshot_custody.json` holds the hashes that the Spark job computed on its own snapshot.
- The six lane code files and all 63 W43/W47 lane files equal this checkout.
- The code that ran is therefore exactly the committed code.

The raw log is not committed.

## 8. Report-number and flag audits (A3, A4)

Sources: `report_audit.py` and `notes/custody_and_report_audit.md`.

**A3.** 297 W47 report numbers were audited.

| Line | Claim | Finding |
|---|---|---|
| W47 `report.md:9` | `$0` remote cloud / GPU spend | UNSUPPORTED: no spend record |
| W47 `report.md:35`, `:43` | λ_HS = 0.06 | CONTRADICTS_CODE: code uses √(4·0.04·0.05) = 0.0894 (W47 `pillar_c1.py:155, 675`) |
| W47 `report.md:84` | ⟨σ⟩ = 3e11 GeV | UNSUPPORTED: 3e11 is only the flavon mass in code and results |
| W47 `report.md:86` | twenty dim-7 operators | MISMATCH: 10 at dim 7 and 10 at dim 8 |
| W47 `report.md:103` | 7 C1a-N2 rungs, min coupled ≥ 285.9 | MISMATCH ×2: 5 rungs, min 277.97 |

**A4.** These reducer inputs carry no computation behind their values:
- HARD_CODED_TRUE (5):
  - `full_2loop_consistent_rges` for all three rows (W47 `reproduce.py:79, 99, 117`);
  - C1b `splits_mt_mb` (`pillar_c1.py:457`);
  - C2 N1 `dim6_proton_decay_exact_zero` (`pillar_c2.py:207`).
- CONSTANT_STRUCTURE_COUNT (5): the Pati-Salam global is `len(spectra) == 7` (`reproduce.py:141`), plus four controls (`reproduce.py:148-151`).
- SELF_ATTESTED (2): the Lean/reproducibility global (`reproduce.py:143`) and one control (`reproduce.py:153`).
- IDENTITY_BY_CONSTRUCTION (2): the CPT term in N1's pass criteria (`pillar_c2.py:208`) and the seesaw term in N2's (`pillar_c2.py:590`).

## 9. Verification

- **`reproduce.py --check`** prints REPRODUCE OK. It never uses SSH and never relaunches the sweep. It runs five stages:
  1. **Task-0 hashes.**
  2. **Archive:**
     - the ledger fields;
     - the 13 files' sha256, byte counts and strict JSON;
     - the Spark-recorded code and lane hashes.
  3. **Probe self-checks:**
     - `analysis.py` (CHECK OK: REFUTED, W47 reducer children included);
     - `operator_scan.py`, `c3_audit.py`, `report_audit.py` and `custody_replay.py`;
     - `verify_lean.py`.
  4. **Local replay of 428 Spark records** with the same task functions, on Python 3.13.7, numpy 2.3.3 and scipy 1.16.2 (arm64), against the archived aarch64 values. The maximum relative differences are:

     | Stages | Max rel diff | Tolerance |
     |---|---|---|
     | Two-loop RGE stages (box, full, fine, portal, decay, bisection, flavon, F1) | 2.6e-13 | 1e-6 |
     | Pati-Salam | 5.3e-10 | 1e-6 |
     | Boltzmann (LSODA rtol 1e-7) | 2.5e-6 | 1e-5 |

     - Every flag, label, reason and None matches exactly.
     - Deviation measures (solver residuals, seesaw errors, relative differences) agree to ≤ 1.7e-6 absolute.
  5. **Main-portability:**
     - The lane, the W47 and W43 lanes and W46 `sm.py` are copied into a temporary layout with no `.git`.
     - Stages 1–2, the git-free probes and a 17-record replay pass there, under `python -I` with HOME pointing to the temporary directory.
     - The copy is byte-unchanged afterwards.
- **Pytest:** `python3 -B -m pytest -W error -p no:cacheprovider tests/` passes all 87 tests:
  - `test_gate.py` 22 (Task-0);
  - `test_c3_audit.py` 16;
  - `test_custody_and_report_audit.py` 15;
  - `test_operator_scan.py` 15;
  - `test_analysis.py` 19.
- **Lean:** `verify_lean.py --check` OK; 18 theorems, 27/27 mutants killed.
- **Hygiene** (tested in `tests/test_analysis.py`):
  - no tool-name token and no host paths in any lane file, including decoded PDF streams and PNG text chunks;
  - figures use only Arial (pdffonts: ArialMT, Arial-ItalicMT, Arial-BoldMT) and are 300 dpi;
  - no timing values in pinned records;
  - no bytecode caches.

## 10. Open limits

1. **KSVZ axion completion.** Only the (3,1,−1/3) heavy-quark diagnostic was run. The Y = 0 KSVZ variant, which would leave the hypercharge running unchanged, was not, so it is unknown whether some completion keeps the joint flag.
2. **Omitted couplings.** The full-spectrum mode omits the Φ₁–Φ₂ cross quartics, λ_Sσ and the Φ₂ Boltzmann dynamics, and runs the h_i, Φ and flavon sector at one loop.
3. **Pati-Salam quartics.** They omit two-loop gauge-scalar and Yukawa-scalar terms.
4. **Seesaw normalisation κ.** The convention linking M_i to ⟨σ⟩ is not fixed by W47. The verdict uses the design gate's literal VEV and its κ ∈ {1, √2, 2} rule; the radial reading is a diagnostic.
5. **R3/R5 dependence.** R3 and R5 depend on W47's AND implementation of `both_neutrino_fork_options_analyzed`. The name-faithful diagnostic keeps FULL.
6. **Lean scope.** The certificate covers the selection rules only, and `t5_exceeds_four_pi` assumes π < 22/7.
7. **Probe ranges.** The A7 box uses offsets in σ of m_t, α_s(M_Z) and m_h only; the threshold scales are W47's. The Boltzmann networks are standard one-flavour (N1, N2) networks without spectator or flavour effects beyond those stated in `notes/boltz_notes.md`.
8. **Scope of the whole audit.** These are limited perturbative checks. They make no statement about full nonperturbative 4D quantum-gravity consistency. The two papers' regulators are not equated with each other or with k, and the refuted W26-1 is not used.

## 11. Files

- `design_gate.json`, `verdict.py`, `tests/test_gate.py`: Task-0 freeze (unchanged).
- `analysis.py`, `figures.py`, `reproduce.py`, `harvest_spark.py`, `spark_sweep.py`, `spark_run.sh`: verdict, figures, checks, Spark transport.
- `group_theory.py`, `rge2l.py`, `boltz.py`, `ps2l.py`, `operator_scan.py`, `c3_audit.py`, `custody_replay.py`, `report_audit.py`, `verify_lean.py`, `lean/XDesertSelection.lean`: independent rebuilds and audits.
- `results/verdict.json`, `results/analysis.json`, `results/spark_ledger.json`, `results/spark/*.json` (13), and `results/{c3_audit, operator_scan, custody, report_audit, lean_status}.json`.
- `notes/*.md`: derivations and per-probe findings with W47 file:line references.
- `figures/fig1`–`fig5` (PDF + 300-dpi PNG, Arial only).
