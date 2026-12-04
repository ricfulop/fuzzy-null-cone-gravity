# Wave 14 Gate 1: lead-auditor findings (cross-cutting)

Auditor: claude-opus-5.5 (lead). The audited commits are Track 4 `a0a5f68` and Reverse-Physics / Paper II `d0e2d6f`. Each is read only through `git show` and `git archive`.

These findings cover the cross-cutting items. Three groups were not delegated to a sub-audit:
- branch ancestry and integration;
- the four obstruction claims the brief asked Lattice v2 to formalize;
- the brief's own framing of those obstructions.

The Paper II citation findings are in [audit_citations/citation_evidence.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_citations/citation_evidence.json).

Severity follows the Wave 13 taxonomy:
- **CRITICAL:** the claim is false, or its evidence is true by construction.
- **MAJOR:** the claim is materially overstated, or the verification chain has a gap.
- **MINOR:** an issue of provenance or wording.
- **VERIFIED_PASS:** independently reproduced, and it holds.

Reproduce the probe:

```
cd exploratory/wave14_gate1_audit_and_lattice_v2/audit_lead && python3 track4_split_probe.py
cd ../lattice_v2 && python3 build_lattice_v2.py
```

Results land in `probes_lead_results.json` (this folder) and `../lattice_v2/lattice_v2_results.json`.

| ID | Severity | Finding | Evidence |
|---|---|---|---|
| L-M1 | MAJOR | Track 4 `a0a5f68` descends from quarantined `c3c4dca`. Fronts A and C import a module that exists only in the quarantined Wave 12 Pillar 1 folder, so Track 4 cannot be cherry-picked onto `main` as is. | `probes_lead_results.json`: `track4_contains_quarantined = true`; import matrix |
| L-m1 | MINOR | The dispatch brief's closed interval `nu_l in [1.0396, 1.1371]` is false at 4-decimal rounding for every `l >= 302`. Track 1's own wording ("decreasing to 1.0396") is correct. | `lattice_v2_results.json`: `first_l_with_nu_below_1p0396 = 302`; Lean `nu_400_below_rounded_floor` |
| L-m2 | MINOR | The brief lists Track 2's "119/132 PrimalInfeasible" as an obstruction. These are solver status codes with no exported certificate, and 13 of the 132 solves are inconclusive. Lattice v2 keeps it as an unchecked status node. | Track 2 report; `lattice_v2_results.json` `status_nodes[T2ARC]` |
| L-V1 | VERIFIED_PASS | P2S-C1 reproduced formally. The benchmark passes the per-coordinate bounding box but is excluded by the slice certificate. | Lean `box_not_sufficient`, `p2s_c1_box_passes_slice_excludes`; `g2 / slice_max = 1.477` (no_j0) and `1.353` (std) |
| L-V2 | VERIFIED_PASS | The corner pullback holds: zero full-sphere variance iff the monopole is empty, and the Wave 10 ladder fails it. `nu_l` strictly decreases to `sqrt(32/(3 pi^2)) = 1.0395957 > 1`. `W3 <-> Q-flux = 0` is an identity, independent of the corner data. | Lean `fullSphereVar_zero_iff_monopole_empty`, `nu_strictly_decreasing`, `ward_closure`, `ward_closure_independent_of_corner_data` |


**Merged into sub-audit findings.** Two lead observations duplicate findings the Fronts B+C sub-audit reached independently. They are counted once, under its IDs:
- The hard-coded `"lorentz_invariant_a3_eq_0_required_by_data": True` (front_c:607) and the overstated "`a_3 = 0` required" headline are counted under **T4C-C1** (CRITICAL). The sub-audit grades it CRITICAL because the flag is true by construction, and the lead auditor agrees. Lattice v2 module M2 gives the formal basis (section M2 below).
- The Model C to constant-`w` wCDM identity and the impossibility of phantom crossing are counted under **T4B-V3** (VERIFIED_PASS). Lattice v2 module M1 adds the Lean proof and the crossing of the recorded CPL fits (section M1 below).

---

## L-M1 (MAJOR): Track 4 has quarantined ancestry and a runtime import from the quarantined folder

**Claim audited.** Track 4 is a Wave 13 deliverable that is ready to integrate. The Gate 0 dispatch treats it as a candidate for `main`.

**Ancestry.**
- `git merge-base a0a5f68 35f67a9` returns `9bc6a7f`.
- `git merge-base --is-ancestor c3c4dca a0a5f68` succeeds, so the quarantined commit is in Track 4's history.
- Against its merge base, Track 4 changes 150 files:
  - 26 in each of the four `wave12_pillar*` folders;
  - 3 in `wave12_synthesis`;
  - 22 in `wave13_gate0_farkas_and_datasets`;
  - 21 in Track 4's own folder.
- None of these folders is on `main`.

**Runtime dependency.**
- `common_track4.py:17-29` puts `wave13_gate0_farkas_and_datasets` and `wave12_pillar1_bh_interior_and_echoes` on `sys.path`.
- `front_a_kerr_teukolsky_gwosc.py:47` and `front_c_heasarc_multimessenger_bounds.py:46` import `module1d_kerr_superradiant_echo_phase`.
- They call `solve_leaver_kerr_qnm_*` and `compute_kerr_sn_scattering`.

**Live probe.** `track4_split_probe.py` extracts trees into a temporary directory with `git archive` and imports each Track 4 module in a fresh interpreter:

| Layout | common_track4 | Front A | Front B | Front C |
|---|---|---|---|---|
| Track 4 folder alone on `main` | fails (`dataset_loaders`) | fails | fails | fails |
| plus the Wave 14 Gate 0 loaders; `GATE0_DIR` rewired (one-line edit) | imports | fails (`module1d_kerr_superradiant_echo_phase`) | **imports** | fails (`module1d_kerr_superradiant_echo_phase`) |

Every `dl.*` function the fronts call exists in the hardened Gate 0 module (`dl_calls_missing_from_gate0_w14` is empty).

**Verdict: MAJOR, integration-blocking.** This is a provenance and verification-chain gap, not a false number. The Wave 13 cross-family audit verified this module's Leaver QNMs. The module still sits on the quarantined line, and the user's rule forbids bringing that line onto `main`. Fronts A and C therefore cannot land without one of two things:
- an independent clean-room re-implementation of the Leaver and Sasaki-Nakamura routines on a clean branch;
- an explicit decision by the user to release the quarantine for that one file.

The split blueprint in the main report applies this.

## M2 formal basis for T4C-C1: "`a_3 = 0` required by data" (counted under T4C-C1)

**Claims audited.**
- `report.md:17` (Track 4 summary table): "Dim-5 linear LIV at `M_s` and `M_new` FALSIFIED (Lorentz invariance `a_3 = 0` required)".
- `report.md:186`: GRB 221009A and the IXPE blazars "force Lorentz invariance ($a_3 = 0$, zero dim-5 LIV) in the UV completion".
- `report.md:258`: the same statement again.
- `front_c_heasarc_multimessenger_bounds.py:607`: `"lorentz_invariant_a3_eq_0_required_by_data": True,` is a literal, not a computed comparison.

**What the data support.**
- GRB 221009A gives `E_QG,1 >= 1.00e20 GeV`, which is `535.05 x M_s`, using `M_s = 1.869e17 GeV` from the literals.
- Linear dim-5 LIV at `M_s` with an O(1) coefficient is therefore excluded. A coefficient below `1/535` is not.
- The IXPE blazars give `|xi| < 3.27e-12`.

**Formal statements (Lattice v2, module M2).**
- `finite_bound_admits_nonzero_xi`, `finitely_many_bounds_admit_nonzero_xi`: any finite set of strictly positive bounds admits `xi != 0`. The explicit countermodel is `xi = 1.635e-12`, which satisfies the recorded bound and is nonzero.
- `xi_zero_iff_every_bound`: `xi = 0` iff the bound holds for every `epsilon > 0`, which no finite data set supplies.
- `xi_zero_iff_symmetric`: `xi = 0` iff the dispersion is invariant under `xi -> -xi`. Exact vanishing is a symmetry input, not a data output.
- `a3_independent_of_photon_bounds`: two EFT points give identical photon observables at every energy and distance, yet one has `a3 = 0` and the other `a3 = 1`.
  - Under the project's `(g0, g2, a3)` graviton-sector meaning, photon bounds say nothing about `a3`.
  - If `a_3` is instead read as the dim-5 photon coefficient, the finite-bound theorems apply.
  - Either reading refutes "required by data".

**Verdict.** Counted as T4C-C1 (CRITICAL). The numerical bounds and the O(1)-coefficient exclusion at `M_s` stand. The step to "exact `a_3 = 0` required" does not follow, and the JSON flag that reports it is true by construction.
- The same claim has spread into the Wave 14 Gate 0 dispatch documents: this Gate 1 brief's "Strict `a_3 = 0` ... forced by GRB 221009A + IXPE", brief2 line 24, and `toe_master_roadmap.md` lines 58, 93 and 108.
- Those documents belong to the Gate 0 commit and are not edited here. They should be corrected before the next dispatch. **Suggested rewording:** "dim-5 linear LIV with an O(1) coefficient at `M_s` (resp. `M_new`) is excluded; the coefficient is bounded by `|xi| < 3.27e-12` (IXPE) and `E_QG,1 >= 535 M_s` (GRB 221009A); exact vanishing would require a symmetry."

## L-m1 (MINOR): the rounded closed interval for `nu_l`

**Claim.** The Gate 0 dispatch brief states "mixed `nu_l in [1.0396, 1.1371]`".

**Recomputation.**
- `pi^2 nu_l^2 = [(2l-1)(2l+1)(2l+3)]^2 / [6 (l-1) l^2 (l+1)^2 (l+2)]`.
- `nu_2 = 1.1370578`, which lies inside `1.1371`.
- `nu_inf = sqrt(32/(3 pi^2)) = 1.0395957`, which is below `1.0396`.
- The first `l` with `nu_l < 1.0396` is `l = 302` (`nu_302 = 1.03959999543`).
- Lean `nu_400_below_rounded_floor` certifies `nu_400 < 1.0396` as an exact rational inequality, given the stated `pi^2 >= 9.8696`.

**Correct statement.** `nu_l in (1.0395957, 1.1370578]` for all `l >= 2`. The upper end is attained at `l = 2` and the lower end is the limit.

Track 1's report (`report.md:163`: "nu_2 = 1.1371, decreasing to sqrt(32/(3 pi^2)) = 1.0396") is correct. Only the brief's closed-interval paraphrase is wrong.

## L-m2 (MINOR): Track 2 solver statuses are not certificates

Track 2 reports the arc as 119 PrimalInfeasible, 12 InsufficientProgress and 1 NumericalError out of 132 solves. None of these is an exported dual (Farkas) certificate that a pure-`Init` Lean file could check. Lattice v2 therefore carries `T2ARC` as a status node with `machine_checked: false` and draws no edge from it.

Promoting it would need two things:
- rational certificates, of the kind Wave 14 Gate 0's hardened Farkas checker accepts;
- re-solves of the 13 inconclusive points.

## L-V1, L-V2 (VERIFIED_PASS) and the M1 formal basis for T4B-V3

The theorems are in [lattice_v2/wave14_reverse_physics_lattice_v2.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/lattice_v2/wave14_reverse_physics_lattice_v2.lean):
- 57 theorems;
- `lean` exit code 0, with 0 warnings;
- axioms within `propext`, `Classical.choice`, `Quot.sound`.

The Python cross-checks are in `lattice_v2/build_lattice_v2.py`. They read the pinned Track 4 `front_b_results.json` at `a0a5f68` and the Wave 13 audit `p2s_module2b_benchmark`.

- **M1, Model C (counted under T4B-V3).**
  - The ansatz `rho_DE ~ a^{-3(1+w0) - beta}` solves the coupled system iff it equals the wCDM map with `w_shift = w0 + beta/3`.
  - `modelC_phantom_iff`: Model C is phantom iff `1 + w_shift < 0`.
  - `modelC_ghost_free_never_phantom`: ghost-free Model C is never phantom.
  - `cpl_crossing_iff_endpoints`: CPL crosses iff `(1+w0)(1+w0+wa) < 0`.
  - The recorded fits cross:
    - DESY5 (`-0.761, -0.798`) at `z = 0.427`;
    - Pantheon+ (`-0.851, -0.521`) at `z = 0.399`;
    - All-5 (`-0.832, -0.546`) at `z = 0.444`.
  - This verifies the structural collapse only. The quoted significances (5.12-8.57 sigma) are audited in `audit_track4_front_bc/`.
- **L-V1, P2S-C1.**
  - The bounding box is necessary: `box_necessary`, `box_iff_axis_support`.
  - It is not sufficient: `box_not_sufficient` uses the triangle `{x, y >= 0, x + y <= 4}`. On the quarter-step grid, 136 of 289 box points (47%) lie outside it.
  - The benchmark `(g0, g2) = (3.6442, 2.2388)` lies below the 1-D ceiling `3.7932`. It lies above the slice maxima `1.5162` (no_j0) and `1.6547` (std), and the exclusion survives literal rounding.
- **L-V2, Corner.**
  - `4 Var = u(2-u)(3(u-1)^2+1)` with `u = 1 - cos(alpha)`, which vanishes iff `u` is 0 or 2.
  - The pullback spectrum `(C_0, C_1, C_2) = (0, 0, 4/3)` has zero full-sphere variance; the Wave 10 ladder `(1, 0, 4/3)` does not.
  - `J_P + Q_P = 0` holds for every truncated Lie bracket and additive projector (`ward_closure`), so `W3 <-> Q-flux = 0` holds in every model.
  - The `so(3)` oblique-projector model has `J = (0, 0, -1)` (`so3_w3_nonzero`), so W3 itself does not follow from the corner data.
  - Correct reading: the pullback obstruction and `W3 + Q-flux = 0` are logically independent. Neither proves the other.

## Honest Open Limits

- L-M1 shows that Fronts A and C fail to import. It does not re-run them, and it does not show their numbers would change under a clean re-implementation.
- Front B was only import-tested against the rewired Gate 0 loaders. Its MCMC was not re-run under them in this probe. The `audit_track4_front_bc/` sub-audit covers the covariance and cut questions.
- Pure `Init` has no reals. Every bound involving `pi` is a hypothesis, `pi^2 >= 9.8696` or `pi < 22/7`, rather than a proof about `Real.pi`. The SymPy and mpmath values are cross-checks, not Lean facts.
- The `a3` independence theorem (the M2 basis of T4C-C1) is a model-theoretic statement about the photon-observable map as formalized. It says nothing about any graviton bound from other data.
- The lattice is a logical scaffold over FLRW-background, EFT and truncated-algebra models. It is not a proof of full gravitational consistency. The papers' distinct nonlinear regulators are not identified with each other here.
