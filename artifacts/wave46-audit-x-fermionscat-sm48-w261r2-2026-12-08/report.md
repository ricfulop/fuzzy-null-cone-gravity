# W46-XFERMIONSCAT: independent cross-family audit of W45-FERMIONSCAT

Frozen verdict: **REFUTED** (rule `1:any_refute_trigger`), for `W45-FERMIONSCAT` at final commit `6578ac8c` (freeze `31c1d609`, merged into `main` at `a3877c2a`).

| Item | Value |
| --- | --- |
| Audited lane | `exploratory/wave45_fermionscat_sm48_chiral_w261r2/` (read only) |
| Audited commits | freeze `31c1d609` → final `6578ac8c9a83c7c8027b67e0bb4f1df08a04161e` |
| Gate used for live scoring | `W26-1R2` with `AMD-01` (`exploratory/wave43_w26_1r2_uv_gate_patch/`, `ef784e0c`; bounds SHA-256 `eef277c3…daf2eb1`), read only |
| Audit branch | `research/wave46-audit-x-fermionscat-sm48-w261r2-2026-12-08`, based on `a3877c2a` |
| Task-0 freeze (this lane) | `552534e57aed4d9fe8bc3a59ed97470a2e5e4cab`: `design_gate.json`, `verdict.py`, `tests/test_gate.py` |
| Refute trigger fired | `R.frozen_verdict_flip` |
| Amend triggers fired (9) | `A.near_ir_unitarity_scope`, `A.high_spin_or_dense_scope`, `A.ceiling_horizon_conditional`, `A.hardcoded_certification`, `A.dimensional_faithfulness`, `A.p2_model_inconsistency`, `A.fermion_crossing_prefactor`, `A.accuracy_claim_overstated`, `A.report_number_mismatch` |
| Amend triggers not fired (3) | `A.threshold_masks_negativity`, `A.first_sheet_or_regge`, `A.taylor_or_gate_mismatch` |
| Notes raised (6) | `N.check_not_portable_to_main`, `N.gate_ir_log_dominance`, `N.lean_scope`, `N.h_sector_amplitude`, `N.regge_ir_shift_asymptotic`, `N.attestation_literals` |
| Scope invariants | all 8 `S.*` true |

The verdict comes from the frozen reducer `verdict.py:89-106` applied to `results/verdict_inputs.json`. Every trigger value is recomputed from the probe records by `a_assemble_verdict.py:326-431`; `results/trigger_evidence.json` lists the evidence behind each one.

## 1. What the verdict means

The refute trigger has a narrow meaning. W45's own frozen reducer, run unchanged on an input set that repairs one dimensionally non-faithful gate input, no longer returns W45's committed verdict pair (`SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE` / `POLE_FREE_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING`). It returns `REFUTED`. The repair was pre-registered in this lane's Task-0 `design_gate.json:136-143` (`repair_rule`). W45's certification chain therefore depends on an input that does not represent the slot it fills.

The trigger does not mean the W45 amplitude fails unitarity on W45's declared domain. It also does not mean the live `W26-1R2` gate rejects the W45 couplings. On W45's declared domain (15 α values, W45's spin lists), the audit's rebuild finds no resolved violation. Every sub-Planckian rung scores `ADMISSIBLE` in strict, matched and repaired modes (Section 5). The findings that limit W45's wider claims are amend-level: a dense-α and high-spin scan, near-IR behaviour, the species-ceiling horizon, prefactors, accuracy claims and hard-coded flags.

### 1.1 The flip, step by step

1. W45 scores each mechanism through `W26-1R2` twice: once with `c_hh = 0` ("strict") and once with `c_hh = g_0`, the $R^4$ coefficient of the subtracted forward hh amplitude ("matched", W45/p3_live_w261r2_scoring.py:239, fed at W45/p3_live_w261r2_scoring.py:383).
2. The gate's `c_hh` slot has dimension $M^{-2} M_P^{-2}$; the gate multiplies it by $M^2 M_P^2$ (W43/uv_eft_gate.py:488-491). $g_0$ multiplies $s^4$ and has dimension $M^{-6} M_P^{-2}$. The coefficient the slot represents is the $s^2$ coefficient of the same amplitude, which is exactly 0 (W45/p3_live_w261r2_scoring.py:235-238). The record is `results/p3_taylor_gate_audit.json`, key `dimensional_faithfulness`. The Lean file proves the exponent mismatch: `lean/W46XFermionScat.lean:80` and `lean/W46XFermionScat.lean:83`.
3. W45's P3 flag `P3.live_w261r2_all_4_sectors_scored` (W45/p3_live_w261r2_scoring.py:726) requires the matched 5x5 margin to be strictly larger than the strict one (W45/p3_live_w261r2_scoring.py:652-654). The `c_hh` coefficient of the `rn_wgc_5x5` margin is `3/25` (W43/results/gate_bounds.json:2014). So the matched-minus-strict margin is $(3/25)\,g_0$:
   - `mech_b`: 939.5991828565 − 939.5047299125 = 0.0945;
   - `mech_c`: 938.046889116 − 937.9262695656 = 0.1206.
4. With the faithful `c_hh = 0` in both modes, the two margins are equal. The strict inequality fails (`lean/W46XFermionScat.lean:65`), the flag becomes false, and W45's `verdict.py` returns `REFUTED` with reason `p3_required_false:P3.live_w261r2_all_4_sectors_scored` (W45/verdict.py:108-122).

| Input set (frozen definition, `design_gate.json:148`) | W45 reducer output |
| --- | --- |
| F1: committed model, W45 definitions, W45 domain | committed pair |
| F2: F1 plus the `repair_rule` repairs | `REFUTED` |
| F3: F1 plus P2 unitarity at J = 4, 6 and single-flavour channels | committed pair |
| Sensitivity: `c_hh` repair only | `REFUTED` |
| Sensitivity: γ-ψ prefactor repair only | committed pair |
| Sensitivity: F2 without the strict-improvement clause | committed pair |

The sensitivity rows isolate the cause: the flip comes from the `c_hh` repair alone, through the strict-improvement clause. The γ-ψ prefactor repair, the second allowed repair, does not change the W45 reducer's output. The reducer runs in a child process on the `6578ac8c` bytes of W45's `verdict.py` and `design_gate.json`; the blob hashes are checked (`results/w45_verdict_replay.json`).

![Reducer flip and margin shifts](figures/fig1_reducer_flip.png)

*Figure 1.* (a) W45 frozen reducer output on F1, F2, F3 and the three sensitivity sets. (b) Matched-minus-strict `rn_wgc_5x5` margin for each mechanism: as W45 implements it, and after the `c_hh` repair (exactly 0). Case: live `W26-1R2` gate (`AMD-01`, read only) at rung $\Lambda_{\rm SMG}$, `dimensionless_M` units, both mechanisms. Resolution: gate margins as recorded, 10 significant digits; the shift is identical at every sub-Planckian rung. Slope rule: none (the bars are differences of two margins). Deterministic, no seeds.

## 2. Custody, quarantine and live replay (pillar 1)

All six custody checks pass (`results/c_custody_replay.json`, from `c_custody_replay.py`):

- **C1** `design_gate.json`, `verdict.py` and `tests/test_gate.py` have identical blobs at `31c1d609`, `6578ac8c` and `a3877c2a`.
- **C2** `31c1d609` is an ancestor of `6578ac8c`, which is an ancestor of `a3877c2a`.
- **C3** the freeze tree holds no outputs.
- **C4** the W45 lane and its mirror are unchanged between `6578ac8c` and `a3877c2a`; W45's author diff (62 files) stays inside its own lane and mirror.
- **C5** lane-to-mirror parity is 31/31 files at both `6578ac8c` and `a3877c2a`.
- **C6** none of `c3c4dca4`, `a0a5f688` or `417c8bef` is an ancestor of `6578ac8c`, `a3877c2a` or this branch's `HEAD`.

The live replay runs in a separate local clone at `6578ac8c`:

- `reproduce.py --check` exits 0 and prints the committed pair.
- `pytest -W error` gives 15 passed.
- `hygiene.py --check` exits 0.
- Lean 4.36.0 compiles `W45FermionScat.lean` with 34 theorems, 0 sorry and 0 warnings. Axioms used: `propext`, `Classical.choice` and `Quot.sound`. All 22 of W45's mutations are rejected (`lean --stdin` exits non-zero).
- After the replay, the clone is clean.

`N.check_not_portable_to_main`: on the merged `main` tree, W45's `reproduce.py --check` exits 1, while it exits 0 in the faithful clone. The check is tied to the author's tree layout.

## 3. Probe 1: residues, UV split, dense and high spins, near IR, first sheet, crossing, Regge

Sources:

- `p1_reference_50d.py`: 50-digit references.
- `p1_exact_levels.py`: exact rational level-wise UV split, python-flint.
- `p1_rebuild.py`: dense scan, near IR, first sheet and Regge. The scan uses the amplitude rebuilt in `w46_amp.py`, `w46_pw.py` and `w46_mp.py`.
- `p1_prefactor_feynman.py`: tree-level structure.
- `w45_child_replay.py`: drives W45's evaluator in a child process, with no import.

Resolution rule for every classified number (`p1_rebuild.py:187-316`): $err = |q(N) - q(2N)| + 10^{-15}\,scale$. A value is a resolved violation only if $q < -(\text{slack} + 10\,err)$. Points on W45's declared domain that would stay unresolved are re-evaluated at 40 digits; none remains unresolved.

### 3.1 Residues to 60 digits (confirmed)

The Virasoro-Shapiro level residues $1/((n-1)!\,n!)$ and $1/(n!)^2$ are certified against trapezoidal contours $|x - n| = 1/2$ (256 nodes, 80 digits). The minimum agreement over nonzero values is 71.58 digits, against the 60 required. Exact zeros come out below $8.7 \times 10^{-78}$ (`p1_reference_50d.py:71-150`). W45's float residues agree to $2.1 \times 10^{-15}$ relative to the level maximum. The Lean file certifies the first levels as exact rationals (`lean/W46XFermionScat.lean:231-240`).

### 3.2 Exact level-wise UV split, J = 0..60 and half-integer J up to 79/2 (confirmed)

`p1_exact_levels.py:171-268` projects every UV level of the regulated split onto Wigner polynomials in exact rational arithmetic:

- single channels up to 2J = 120 (bosons) and 2J = 79 (fermions);
- coupled 3x3 blocks up to J = 60, with exact principal-minor PSD tests;
- levels $n \le 100$ (`mech_b`) and $n \le 118$ (`mech_c`).

Result: **0 negative projections and 0 non-PSD blocks** for the committed and for the repaired prefactors. This covers W45's spins and the extended spins J = 42..60 and 2J = 61..79.

The relative sign of the γγ → ψψ̄ off-diagonal is not fixed by $|M|$. The repaired model takes the sign that makes the exactly rank-1 leading level $g g^T$ (`p1_exact_levels.py:76-79`). The other sign (`repaired_naive_sign`, recorded as a diagnostic and not counted) gives 29 non-PSD coupled levels per mechanism, 14 of them at W45's listed spins. The sign is therefore not cosmetic. The diagnostic does not enter any trigger (`a_assemble_verdict.py:353-379`).

### 3.3 Dense α and high spins (finding: `A.high_spin_or_dense_scope`)

The float scan (`p1_rebuild.py:187-316`) covers 191 values of α = s/M² in [1e-8, 100.5], 176 of them off W45's 15-point P1 grid (W45/p1_chiral_5channel_smatrix.py:1316), and all spins up to 2J = 120. Resolved violations, all outside W45's declared domain:

| Mechanism | Linear (dense α) | Nonlinear (dense α) | Nonlinear (extended spins) | On the W45 domain |
| --- | --- | --- | --- | --- |
| `mech_b` (committed) | 0 | 551 | 118 | 0 |
| `mech_c` (committed) | 1 | 382 | 92 | 0 |
| `mech_b` (repaired) | 0 | 544 | 116 | 0 |
| `mech_c` (repaired) | 1 | 379 | 92 | 0 |

- **Inside W45's stated interval, `mech_c` has negative J = 2 partial waves.** In the `gg_parity` block at 2J = 4, the linear (Im T) and nonlinear eigenvalues are resolved negative for α ∈ [1.004, 1.09]. That window lies between W45 grid points 0.9 and 1.15.
  - At α = 1.003998 the audit gives −7.639408038e-13, with error 3.5e-22; W45's own evaluator, replayed in a child process, gives −7.639408968e-13.
  - The minimum is −1.5785e-11 (linear) at α = 1.03.
  - The values turn positive by α = 1.11.
  - W45's threshold `uv_linear_min_pw_ge` is −1e-17 (W45/design_gate.json:84), so these points fail W45's own criterion. W45's report claims both mechanisms pass all P1 checks across [1e-8, 100.5] (W45/report.md:37).
- Nonlinear unitarity fails from α ≈ 36.69 onward at high spin. The onset is 2J = 78 for `mech_b` and 2J = 86 for `mech_c`. The onset rises to 2J = 120 at α = 87–100.5. One dense-α violation for `mech_b` (`hh_pp`, J = 40, α = 36.69) lies on a W45 spin.

![Dense-alpha window and nonlinear onsets](figures/fig2_p1_dense_onset.png)

*Figure 2.*

- (a) The `mech_c` `gg_parity` J = 2 linear partial wave near α = 1. Audit values are joined in α order; W45 child-replay values are overlaid. The W45 grid point 1.15 is marked.
- (b) Lowest violating 2J against α, for both mechanisms. The shaded bands mark W45's spin coverage (J ≤ 30, fermions 2J ≤ 59; hh_pp diagnostics to J = 40). The dotted line marks the top of the audit's spin range (J = 60). Ticks along the top mark W45's 15 P1 α values.

Case: W45 amplitude rebuilt by the audit (mpmath), with W45 code values from the child replay in panel (a). Resolution: 191 α values in [1e-8, 100.5], 176 not on the W45 grid, 2J ≤ 120, with the q(N)-against-q(2N) rule above. Slope rule: none; panel (b) shows points only. Deterministic, no seeds.

### 3.4 Near-edge principal values to 50 digits (finding, part of `A.accuracy_claim_overstated`)

The 50-digit PV references have quadrature error ≤ 1e-52 (`p1_reference_50d.py:202-257`). On W45's edge set (W45/p1_chiral_5channel_smatrix.py:731-742), W45's metric (W45/p1_chiral_5channel_smatrix.py:759-761) is at most 2.71e-12, inside its 1e-10 threshold. On the extended edge set it reaches 8.71e-8, which exceeds that threshold.

The box kernel $I_{\rm thr}$ is documented as an "Exact Stieltjes transform" (W45/p1_chiral_5channel_smatrix.py:148). It forms $1 - v$ in float64 (W45/p1_chiral_5channel_smatrix.py:186-189). Its relative error grows to 4.55e-5 at α = 100.5, against 1.5e-16 for the audit's float form (`p1_reference_50d.py:151-190`).

At α = 55, W45's `hh_pp` and `hpsi_beta3` imaginary partial waves deviate from the 50-digit reference by 2.6e-8 to 3.1e-8 relative. W45 claims doubling errors of 2.5e-14 to 6.0e-14 there, so the deviation exceeds ten times the claim for both mechanisms.

### 3.5 Below 4μ² and near s = μ² (finding: `A.near_ir_unitarity_scope`)

W45's lowest audited energy is α = 1e-8, which is $s = 10^4 \mu^2$. The audit samples s/μ² ∈ {0.5, 0.9, 0.99, 0.999999, 1.000001, 1.01, 1.5, 2, 3, 3.99, 4.01, 5, 10, 100, 1000, 10000} (`p1_rebuild.py:581-623`).

- **The IR-regulator pole at s = μ² has the ghost sign.** In the convention $S = 1 + 2iT$, a healthy s-channel pole has a negative residue. All 60 residues (12 helicity channels × 5 spins, committed and repaired) are positive (`p1_rebuild.py:551-580`). The hh_pp J = 0 closed form is $N_{\rm ID} \cdot (2/3) \ln 2 \cdot \mu^4 > 0$ (`lean/W46XFermionScat.lean:266`).
- **Nonlinear unitarity fails below the box threshold.** At each of the ten points below 4μ², all 152 sampled rows (both mechanisms, committed and repaired, every block and spin) are resolved nonlinear violations, 1520 in total. There are 56 at 4.01μ² and none at s ≥ 5μ². Below 4μ² the regulated amplitude is real, so $\mathrm{Im}\,T_J - |T_J|^2 = -|T_J|^2 < 0$. In the rows the record stores, the violations range from 2.6e-51 to 7.0e-29, the largest next to the pole: tiny, but resolved.

Both effects lie four decades below W45's domain. They limit any statement that the regulated amplitude is unitary at all energies; they do not affect W45's grid.

### 3.6 First-sheet analyticity (confirmed)

Eight circle integrals (radius 0.05, 48 nodes, 30 digits) around first-sheet points of both mechanisms vanish to at most 9.1e-32 relative, within their tolerances. Schwarz reflection holds exactly (`p1_rebuild.py:700-756`).

### 3.7 Fermion crossing and spinor-helicity prefactors (finding: `A.fermion_crossing_prefactor`)

`p1_prefactor_feynman.py` builds tree-level graviton-exchange amplitudes from stress-tensor contractions with explicit Weyl spinors and polarisation vectors (processes at `p1_prefactor_feynman.py:211-234`). Identical fermions carry the Fermi sign $-1$ between diagrams.

The channels with external gravitons are fixed by little-group counting (`p1_prefactor_feynman.py:278-291`):

- the measured helicity weights match on every channel;
- the numerator exponents give the expected prefactors;
- the stress tensor and counting agree on γ-ψ and γγ → ψψ̄.

As a control, ψψ̄ → ψψ̄ equals the identical-fermion function with $(s, t, u) \to (u, s, t)$ to 1.6e-15.

W45's implemented prefactors are read by child replay and fitted as $s^a |t|^b |u|^c$; `mech_b` and `mech_c` are identical. Five channels differ from the tree-level structure:

| Channel | W45 $(a, b, c)$ | Tree level | Max relative mismatch |
| --- | --- | --- | --- |
| `gpsi_12` (λ = 1/2) | (1.5, 0, 2.5) | (2.5, 0, 1.5) | 42 |
| `gpsi_32` (λ = 3/2) | (0.5, 0, 3.5) | (1.5, 0, 2.5) | 42 |
| `gg_to_psi_pm` | (0, 0.5, 3.5) | (0, 1.5, 2.5) | 1.8e3 |
| `psipsi_pp` | (4, 0, 0) | $s^2 \lvert s^2 - \tfrac32 tu\rvert$ | 0.55 |
| `psipsi_pm` | (0, 0, 4) | $u^2 \lvert u^2 - \tfrac32 st\rvert$ | 2.8e3 |

- The `hpsi_32` ↔ `hpsi_52` pair is an exact s ↔ u crossing pair.
- The `gpsi_12` ↔ `gpsi_32` pair is not: the mismatch at the audit points is 1870.
- Two W45 prefactors are singular in a channel with no massless exchange: `gg_to_psi_pm` at t = 0 (only an s-channel graviton is allowed) and `gpsi_32` at s = 0 (only t is allowed).
- After the repair, both pairs cross exactly and no prefactor is singular without an exchange.

The ψψ rows reflect W45's use of a single monomial for a two-diagram (t + u, or t + s) Fermi-signed amplitude.

### 3.8 Regge growth on all channels (confirmed, with a note)

Local exponents $d \log|M| / d \log s$ were measured:

- at s/M² ∈ {50, 100, 200, 400} and t/M² ∈ {−0.1, −0.5, −1, −2};
- over 18 helicity channels, including Compton h-γ and h-ψ;
- for both mechanisms, committed and repaired, with and without the IR shift;
- 528 rows in all (`p1_rebuild.py:757-796`).

The maximum is 1.8714 (unshifted; `gg_pm`, `mech_b`, t = −0.1 M²). Every unshifted exponent is below 2. W45's own definition (t = −0.5 M², s between 15 and 35 M²; W45/p1_chiral_5channel_smatrix.py:1107-1110) reproduces W45's printed 1.402 for `mech_b`.

`N.regge_ir_shift_asymptotic`: with the IR shift, the difference from the unshifted amplitude over $s^2$ at fixed t tends to $\mu^2 / (t(\mu^2 - t)) \neq 0$. The shifted pole therefore reintroduces $s^2$ growth at very large s. It is invisible at s ≤ 400 M² because it is suppressed by $\mu^2/M^2 = 10^{-12}$.

W45's `tu_factor` check is confirmed: the legacy form has negative imaginary parts at 20 spins (minimum −3.6e-18), while the clean form W45 uses is positive, with minimum 9.6e-23 (`p1_rebuild.py:797-830`).

## 4. Probe 2: J = 2 annihilation ratios and the SM48 species ceiling

Source: `p2_species_audit.py`. The Han-Willenbrock matrix is rebuilt from stress tensors with standard Wigner functions (`p2_species_audit.py:141-205`).

### 4.1 The 1:3:12 ratios (confirmed) and the rank-1 claim (contradicted)

The J = 2 diagonal elements are −1, −3 and −12 in units of $G_N s/120$ for a real scalar, a Weyl fermion and a gauge vector. The normalisation factor against W45 is 1 to 2e-15. The species traces are confirmed: $c_W(\mathrm{SM48}) = 73/30$ and $c_W(N_f = 48) = 6/5$ (`lean/W46XFermionScat.lean:182-188`).

The audit's full matrix is exactly rank 1, $-v v^T$ with $v = (1, -\sqrt3, 2\sqrt3)$. Its eigenvalues are (−16, 0, 0)/120 and its three-cycle product is −36/120³. This is certified over $\mathbb{Q}(\sqrt3)$ in `lean/W46XFermionScat.lean:158-178`.

W45's committed matrix has the opposite off-diagonal sign pattern: eigenvalues (−15.392, −3.378, +2.770)/120, three-cycle +36/120³, rank 3. The cause is the sign of $d^2_{0,-1}$ at W45/sm48_chiral_content.py:301: W45 uses $+(\sqrt6/2)\, z \sqrt{1 - z^2}$, while the standard value is $-\sqrt{3/2}\sin\theta\cos\theta$. W45's rank-1 test compares squares only (W45/sm48_chiral_content.py:315-317) and so cannot see signs. `lean/W46XFermionScat.lean:126` proves that no rank-1 $-x x^T$ form reproduces W45's pattern.

The ceilings below use the diagonal elements and are unaffected. The rank-1 statement in W45/report.md:60 is contradicted (`A.report_number_mismatch`).

### 4.2 Ceilings (confirmed at W45's definitions; horizon-conditional)

Each ceiling below is a certified root of W45's J = 2 coupled construction, recomputed by the audit (`p2_species_audit.py:475-498`):

| Content | Audit ceiling (GeV) | W45 committed | Relative deviation |
| --- | --- | --- | --- |
| SM48 | 4.009846496e17 | 4.0099e17 | 6.5e-6 |
| $N_f = 48$ | 4.810110368e17 | 4.8102e17 | 1.0e-5 |
| $N_f = 48$ + photon | 4.737841562e17 | 4.7379e17 | 9.8e-6 |
| SM48, pure annihilation | 3.92231e17 | 3.92231e17 | 2.2e-12 |
| $N_f = 48$, pure annihilation | 5.58538e17 | 5.58538e17 | 1.8e-12 |

The pure-annihilation ratio is $\sqrt{36/73} = 0.7022468831768$ (deviation 5e-13). The 1e-5 deviations trace to the diagonal box term, where W45's float64 kernel deviates by up to 4.0e-5 (Section 3.4). With W45's own diagonal, the audit reproduces W45 to 5.5e-13.

The higher-spin 3x3 check stays positive:

- minimum eigenvalue 1.425e-11 at $\Lambda_{\rm SMG}$;
- 1.218e-5 at 1e17 GeV;
- the committed model agrees with W45 to 2.4e-8, and the repaired model gives the same minima.

**The ceiling depends on the α horizon.** W45 binds at α = 20.5. Adding a larger α_max to the primary α set moves the SM48 ceiling to:

- 3.292e17 GeV at α_max = 30.5;
- 2.841e17 at 40.5;
- 2.523e17 at 50.5;
- 8.21e16 at 60.5;
- 4.7326e16 at 100.5, which is 88% below the committed value.

The ceiling reaches 1e17 GeV at α_max = 54.70 (`p2_species_audit.py:823`). W45's P1 domain itself extends to α = 100.5. This fires `A.ceiling_horizon_conditional` (threshold: a shift above 1%).

Higher spins do not tighten the ceiling: J = 4 gives 4.843e17 (SM48) and 5.344e17 ($N_f = 48$); J = 6 gives 5.276e17 and 5.613e17. The single-flavour elastic channels give no frozen ceiling; the lowest root is 5.716e17 GeV (`psipsi_pp`, α = 20.5; `p2_species_audit.py:600-648`). J = 2 at α = 20.5 binds.

### 4.3 Model consistency (finding: `A.p2_model_inconsistency`)

W45 inserts the one-loop optical imaginary part only for α < 1 (W45/p2_species_scale_unitarity.py:205-209). Applying the insertion at every α moves the SM48 ceiling by 7.59%. Dropping it changes nothing. Dropping the diagonal s-channel UV imaginary part shifts the ceiling by 0.04%. No rung classification flag changes.

The 7.59% shift exceeds the frozen 1% threshold, so the trigger fires. The ceiling depends at the 8% level on where the one-loop part is switched on.

At $M_P$, the live gate returns `FAIL_CLOSED_INVALID` (`weak_coupling_scope_violated:M_eff_ge_0.5_M_P`, W43/uv_eft_gate.py:479). That is consistent with W45's rung bookkeeping.

`N.h_sector_amplitude`: W45's P2 Higgs sector uses the graviton-like $s^4 f$ amplitude (W45/p2_species_scale_unitarity.py:157), weighted by $\sqrt{n_s/120}$ (W45/p2_species_scale_unitarity.py:191), rather than a scalar matrix element.

The "coupled 4x4" higher-spin check (W45/p2_species_scale_unitarity.py:320) builds a 3x3 matrix (W45/p2_species_scale_unitarity.py:358); the Higgs singlet is absent. W45/report.md:73 is contradicted.

![Species-ceiling horizon and spin ceilings](figures/fig3_p2_ceiling.png)

*Figure 3.* (a) SM48 ceiling against the largest α included, on a log scale, with the committed value and the 1e17 GeV crossing at α_max = 54.70 marked. (b) J = 2, 4 and 6 ceilings for SM48 and $N_f = 48$. Case: W45's J = 2 ceiling definition rebuilt by the audit (committed model; W45 primary α values plus α_max in panel a). Resolution: each point is a certified root; points only, no interpolation. Slope rule: none. Deterministic, no seeds.

## 5. Probe 3: 50-digit Taylor extraction and live W26-1R2 scoring

Source: `p3_taylor_gate_audit.py`. The gate module `uv_eft_gate.py` is imported read-only for live scoring; its pinned inputs match (`AMD-01` `ACCEPTED`, `PATCH_VERIFIED`, bounds SHA-256 `eef277c3…daf2eb1`).

### 5.1 Extraction (confirmed values; W45's accuracy claim overstated)

All nine inputs (`g_2, f_2, g_3, beta, c_R2, c_hpsi, c_R2F2, c_hh, c_4psi`) and the A2d coefficients $(g_0, g_2^{D^4R^4}, g_3^{D^6R^4})$ were recomputed (`p3_taylor_gate_audit.py:222-266`):

- extraction at 70 digits by Cauchy contours with 64 nodes at radii 0.05 and 0.02;
- the two radii and the closed forms agree to ≤ 5.5e-62.

The deviations from W45's committed values are well within the frozen 1e-10 tolerance, so `A.taylor_or_gate_mismatch` stays false:

- `mech_c`: up to 1.86e-15 relative (`g3_D6R4`). The source is W45's float64 hybrid weight moments, which deviate by 2.9e-16 to 1.86e-15.
- `mech_b`: up to 4.9e-21, at W45's 20-digit print floor.

The `mech_c` deviations are, however, ~1e28 times W45's claimed bound of 1.29e-43 (W45/report.md:98). That claim describes contour agreement, not accuracy against the amplitude; this feeds `A.accuracy_claim_overstated`.

`c_R2` is declared 0 (W45/p3_live_w261r2_scoring.py:259, W45/p3_live_w261r2_scoring.py:273) rather than extracted. The audit confirms that the amplitude has no $R^2$ term, so the zero is not a phantom input. The statement that all nine are extracted (W45/report.md:22) is contradicted.

### 5.2 Dimensional faithfulness (finding: `A.dimensional_faithfulness`)

The audit measures each slot's dimension by probing the gate's unit conversion (`p3_taylor_gate_audit.py:351-373`) and compares it with the order of the amplitude coefficient each input is read from:

- Faithful: eight inputs, plus `c_hh` in strict mode.
- Not faithful: matched-mode `c_hh`, because an $s^4$ coefficient is fed into an $s^2$ slot (Section 1.1).

### 5.3 Live scoring across A5, A1c, A2d, A3g

The read-only gate holds ten bounds:

- six single-channel bounds: `A1c_gg_2x2_rn_wgc`, `A1c_lin_beta`, `A1c_pure_g2`, `A5_cartesian_rn_wgc`, `A5_single_g2`, `W26_1R_hgamma_beta2_univ`;
- four coupled witnesses: `pure_g2`, `rn_wgc_2x2`, `rn_wgc_4x4`, `rn_wgc_5x5`.

It contains no A2d or A3g sector (W43/results/gate_bounds.json:1923-2030 and W43/results/gate_bounds.json:2132-2199). W45 checks A2d positivity (W45/p3_live_w261r2_scoring.py:337) and the A3g corridor (W45/p1_chiral_5channel_smatrix.py:1503-1511) outside the gate. The A2d check passes for both mechanisms. "Scored live across A5, A1c, A2d, A3g" (W45/report.md:15, W45/report.md:1) is therefore contradicted for A2d and A3g.

Live statuses agree with W45 at every rung and mode: 0 mismatches, maximum relative margin deviation 1.6e-13. All sub-Planckian rungs ($\Lambda_{\rm SMG}$, 1e16, 1e17 GeV and W45's ceiling) are `ADMISSIBLE` in strict, matched and repaired modes. The binding single-channel bound is `A1c_pure_g2`, with floor $g_2 \ge -318.364$ at the extracted point.

The weak-coupling wall sits at $M_P/2 = 1.21768 \times 10^{18}$ GeV: `ADMISSIBLE` 1 GeV below it, `FAIL_CLOSED_INVALID` at it.

`N.gate_ir_log_dominance`: the $c_1 \log(1/\epsilon)$ term carries at least 87.5% of every margin at W45's point, so `ADMISSIBLE` is weakly discriminating for O(1) couplings.

All 12 negative controls are rejected (`p3_taylor_gate_audit.py:809-873`).

### 5.4 The (c_4psi, |c_hpsi|) wall (confirmed exactly)

Only `rn_wgc_5x5` contains $c_{4\psi}$ (coefficient `1/25`, W43/results/gate_bounds.json:2013) and $|c_{h\psi}|$ (coefficient `-1/19500`, W43/results/gate_bounds.json:2009). The wall is the line $|c_{h\psi}| = 19500\,(\text{base} + c_{4\psi}/25)$, with slope exactly $(1/25)/(1/19500) = 780$ (`lean/W46XFermionScat.lean:38`, `lean/W46XFermionScat.lean:44`). Live probes on both sides confirm it (`p3_taylor_gate_audit.py:430-458`).

| Mechanism | $c_{h\psi}^{\max}$ at the extracted $c_{4\psi}$ | $c_{4\psi}^{\min}$ at the extracted $c_{h\psi}$ | W45 bisection slope |
| --- | --- | --- | --- |
| `mech_b` | 1.83203430e7 | −2.34866182e4 | 780.0000000005 |
| `mech_c` | 1.82895633e7 | −2.34471567e4 | 780.000000001 |

W45's wall values agree to 2.7e-12.

### 5.5 Dimension-6 proton decay (confirmed; the flag is a literal)

An independent SM48 enumeration with exact hypercharges (`p3_taylor_gate_audit.py:487-563`) finds:

- all gauge anomalies and $\sum (B-L)$, $\sum (B-L)^3$ vanish;
- `QQQL` has B = L = +1 and $u^c u^c d^c e^c$ has B = L = −1; both are gauge singlets of dimension 6;
- all 4608 four-fermion structures in W45's amplitude have ΔB = ΔL = 0, so the overlap with dimension-6 proton-decay operators is exactly zero (`lean/W46XFermionScat.lean:192-207`);
- the monomial counts match W45: 48 `QQQL`, 9 `uude`.

W45, however, sets the two projections to the literal 0 (W45/sm48_chiral_content.py:177-178) and `chiral_selection_ok = True` (W45/sm48_chiral_content.py:125).

![Taylor accuracy against claims](figures/fig4_p3_accuracy.png)

*Figure 4.* (a) Relative deviation of each W45-extracted coupling from the audit's 70-digit reference, with W45's claimed bounds and its 20-digit print floor marked. (b) Relative deviation of W45's weight moments from the audit's adaptive moments; the `mech_c` hybrid moments are float64. Case: both mechanisms at W45's extraction point; exact zeros are omitted. Resolution: 70-digit reference from Cauchy contours of 64 nodes at radii 0.05 and 0.02. Slope rule: none. Deterministic, no seeds.

## 6. Static findings

Static findings are read from the `6578ac8c` bytes; every site's line is checked against the expected text (`s_static_evidence.py`; `results/s_static_evidence.json`).

- **`A.hardcoded_certification`.** Two literals stand in for checks that the W45 reducer consumes:
  - `chiral_selection_ok = True` (W45/sm48_chiral_content.py:125). It feeds `P1.zero_proton_dim6_and_chiral_selection_certified` through W45/sm48_chiral_content.py:189, W45/sm48_chiral_content.py:376 and W45/p1_chiral_5channel_smatrix.py:1593.
  - `D.zero_remote_compute: True` (W45/reproduce.py:138).
  - Four further literals are recorded but not counted, because the reducer does not read them: W45/sm48_chiral_content.py:177, W45/sm48_chiral_content.py:178, W45/p1_chiral_5channel_smatrix.py:1553, W45/p1_chiral_5channel_smatrix.py:945.
  - The audit confirms the chiral selection and zero-proton-decay properties independently (Section 5.5). The finding is about the certification path, not the property.
- **`N.attestation_literals`.** Three scope invariants are literals (W45/reproduce.py:125-127).
- **`A.report_number_mismatch`.** Eleven headline numbers match the audit within their printed precision. Five statements are contradicted:
  - the rank-1 factorisation (W45/report.md:60);
  - the 4x4 blocks (W45/report.md:73);
  - live scoring across four sectors (W45/report.md:15);
  - passing all P1 checks across [1e-8, 100.5] (W45/report.md:37);
  - all nine couplings extracted (W45/report.md:22).
- **`N.lean_scope`.** All 34 W45 theorems state Int/Nat/Rat identities. Three are cited for objects they do not cover:
  - `han_willenbrock_j2_ratios_and_ceiling_ratio` (W45/lean/W45FermionScat.lean:274; doc W45/lean/W45FermionScat.lean:273) checks products of squares (W45/lean/W45FermionScat.lean:282), not signs or rank.
  - `w26_1r2_c_hh_monotonicity` (W45/lean/W45FermionScat.lean:334; doc W45/lean/W45FermionScat.lean:333) proves a non-strict inequality (W45/lean/W45FermionScat.lean:336). The reducer needs a strict one, and it fails at the faithful `c_hh`.
  - `chiral_helicity_selection_rule` (W45/lean/W45FermionScat.lean:146) assumes conservation as a hypothesis (W45/lean/W45FermionScat.lean:147).

## 7. Audit certificate and checks

**Lean.** `lean/W46XFermionScat.lean` is Pure-`Init` Lean 4.36.0 (commit 611c117b), compiled with `lean -j1 --stdin` by `lean_check.py`.

- 42 theorems, 0 sorry, 0 warnings, 0 errors, no `native_decide`, no axioms declared.
- `#print axioms` reports only `propext`, `Classical.choice` and `Quot.sound`; two theorems use no axioms.
- **35/35 mutations rejected.**

The certificate covers exact arithmetic only:

- the 780 wall and the F2 flip inequality (Lean sections 1–2);
- the J = 2 matrix over ℚ and over ℚ(√3) (Lean section 3);
- species traces and the 36/73 ratio (Lean section 4);
- B and L bookkeeping (Lean section 5);
- level residues (Lean section 6);
- the classification arithmetic of four findings (Lean section 7, with literals tied to the records by `tests/test_audit.py`).

It does not certify any floating-point or quadrature result.

**Tests.** `pytest -W error -p no:cacheprovider tests` gives 55 passed: 23 from the frozen `tests/test_gate.py` and 32 from `tests/test_audit.py`. The audit tests check:

- the Task-0 bytes and the no-shared-import policy, by AST scan;
- hygiene;
- verdict re-derivation, with tamper probes;
- the W45 reducer blobs;
- strict JSON without timings;
- Lean literals against the records;
- the figure audit;
- every file:line reference in this report.

**Reproduction.**

- `python -B reproduce.py --check` replays the static evidence, verdict assembly, Lean check and figures from the committed probe records into a temporary directory. It compares every output byte for byte and runs hygiene, mirror parity and pytest.
- `python -B reproduce.py --full` first reruns all seven probes. One `--full` run passed before the final commit. Lean drivers retry a compile that hangs (no exit within the timeout, against 2–4 s normally) up to three times and fail closed after that; retries are not recorded.

**Figures.** The four figures are Arial only (embedded `ArialMT`), built at 7.2 in wide as PDF plus 300 dpi PNG, with no titles inside the axes. Every PNG was inspected visually. `results/figures_audit.json` records their hashes, fonts, layout and banned-token checks.

**Hygiene.** `hygiene.py --check` scans every text, PDF and PNG file, decoded streams included. It looks for host paths, the banned token, the refuted W26-1 commit prefix, affirmative full-consistency or regulator-equation claims, network modules and remote-call words. It also checks lane-to-mirror parity.

**Compute.** All runs were local and single-threaded (`OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = MKL_NUM_THREADS = VECLIB_MAXIMUM_THREADS = 1`, `lean -j1`). There was no remote or GPU compute and zero spend.

## 8. Interpretation choices

`decisions.tsv` lists every interpretation made after Task-0, with its reason:

- the tolerance for printed numbers;
- the child-process replay used in place of imports;
- the F2 reading of the repair rule;
- exact-zero handling of the UV-only projections;
- the rank-1 mapping;
- why `pole_free_continuum` is not counted;
- exclusion of the naive-sign diagnostic;
- the sign of the repaired γγ → ψψ̄ off-diagonal;
- the ℚ(√3) Lean encoding;
- the platform-free Lean version string;
- the reference used to judge Taylor accuracy;
- the retry of a hung Lean compile.

None changes a trigger's frozen definition.

## 9. Open limits

- These are limited checks of one finite, regulated 2 → 2 amplitude model: graviton exchange, a smeared UV level sum and an IR box. Passing them is not evidence of full four-dimensional quantum-gravity consistency, and failing them is a statement about this construction only.
- This audit makes no comparison between the Paper I and Paper II nonlinear regulators, and none of its numbers transfers between them.
- The exact level-wise split is certified for levels $n \le 100$ (`mech_b`) and $n \le 118$ (`mech_c`), J ≤ 60 and 2J ≤ 79. The dense float scan stops at 2J = 120 and α = 100.5. Nothing is claimed beyond these ranges.
- The repaired prefactors are the audit's tree-level structures. The off-diagonal sign is chosen by the rank-1 positivity rule, not derived from a phase convention (Section 3.2).
- The near-IR results describe the regulator, at s ≤ 10⁴ μ², far below any physical scale W45 scores.
- The audit's Lean file certifies rational and ℚ(√3) identities and classification arithmetic. Numerical results rest on the 50- to 70-digit references and the stated resolution rule.
- Live scoring uses the read-only `W26-1R2` gate as accepted (`AMD-01`). The audit does not re-derive the gate's bounds.

## 10. Files

| Path | Role |
| --- | --- |
| `design_gate.json`, `verdict.py`, `tests/test_gate.py` | Task-0 freeze (`552534e5`), unchanged |
| `c_custody_replay.py` | custody and the live replay of W45 in a local clone |
| `p1_reference_50d.py`, `p1_exact_levels.py`, `p1_rebuild.py`, `p1_prefactor_feynman.py` | Probe 1 |
| `w46_amp.py`, `w46_pw.py`, `w46_mp.py`, `w46_gate.py` | independent amplitude, partial waves, mpmath kernels, gate pins |
| `w45_child_replay.py` | drives W45's evaluator in a child process (`python -I -B`), with no import |
| `p2_species_audit.py` | Probe 2 |
| `p3_taylor_gate_audit.py` | Probe 3 |
| `s_static_evidence.py` | static findings with checked line evidence |
| `a_assemble_verdict.py` | trigger evaluation, W45 reducer replay, verdict |
| `lean/W46XFermionScat.lean`, `lean_check.py` | Lean certificate and mutation driver |
| `make_figures.py`, `figures/` | figures and their audit |
| `hygiene.py`, `reproduce.py`, `tests/test_audit.py` | hygiene, reproduction, tests |
| `results/` | strict-JSON records (no timings) |
| `decisions.tsv`, `README.md` | interpretation log and usage |
