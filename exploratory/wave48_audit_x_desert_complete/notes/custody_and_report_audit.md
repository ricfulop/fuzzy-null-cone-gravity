# W48-XDESERT: custody, replays, report-number audit and static flag audit

Scope: refute trigger R1 clauses (a)-(e), amend trigger A10 (replays), A3 (report
numbers) and A4 (reducer flags) of `design_gate.json`. Audit target: W47 commit
`c7e1dfc3e3d5755eba481b4225082accc727894f`, lane
`exploratory/wave47_desert_complete_stability_unification_neutrinos/`. Every W47
file is read with `git show` at that commit. No W47 module is imported. R1 (f) and
the physics probes (A1, A2, A5-A9, A11, A12) are outside this piece.

Records: `results/custody.json` (from `custody_replay.py --full`) and
`results/report_audit.json` (from `report_audit.py`). Both scripts take `--check`.

## R1 (a)-(e): custody holds (no clause broken)

| Clause | Result | Evidence |
|---|---|---|
| (a) lane tree at audit commit = at baseline main `e1a5371a` | holds | both `bce1d7a8572e689ddb659d2bbbd55bd6302028e8` |
| (b) mirror tree = lane tree at baseline; lane file count 20 | holds | mirror tree `bce1d7a8…` (identical tree object); 20 files in lane and mirror |
| (c) task-0 files unchanged from `b8d11348` to audit commit | holds | `design_gate.json` `21aed374…`, `verdict.py` `179ba0a9…`, `test_gate.py` `756d7ef3…` at both |
| (d) `b8d11348` is an ancestor of the audit commit | holds | `git merge-base --is-ancestor` exit 0 |
| (e) no quarantined commit is an ancestor of audit, baseline or W48 HEAD | holds | each of `c3c4dca4`, `a0a5f688`, `417c8bef` is a valid commit; exit 1 in all 9 tests |

Main squash-merged W47 (#83), so the audit commit is not an ancestor of main
(`audit_is_ancestor_of_baseline_rc` = 1). Custody therefore rests on tree equality.
The tree equality is exact.

Provenance finding (not a number, so not counted in A3): W47 `report.md:6` prints
the third quarantined SHA as `417c8bef2b3726c30a2850eb7ae417347029945`. That is
39 hex characters, where the true id is `417c8bef2b3726c30a28f50eb7ae417347029945`
(`f` dropped). The ancestry claim on that line is still true for the real commit.

## A10: replays pass (A10 does not fire)

| Replay | Result |
|---|---|
| `reproduce.py --check` (report.md:128-133 command) on a shared clone of the audit commit | exit 0, prints `DESERT_COMPLETE_JOINT_SOLUTION_FOUND`; results.json and figures byte-identical |
| Same command on a shared clone of baseline main `e1a5371a` (portability) | exit 0; stdout digest identical to the audit clone |
| W47 pytest (report.md:135-139 command) | 20 passed, 0 failed, 0 errors (claim: 20) |
| W47 `verify_lean.py --check` in an isolated child (`python3 -I -B`) | exit 0: fresh record byte-equal to W47 `lean_status.json` |
| Independent Lean replay (own runner, `lean -j1 --stdin`, `ELAN_OFFLINE=1`) | 22 `theorem` declarations, 0 `sorry`, 0 warnings, 0 errors, no `sorryAx` in `#print axioms`; W47's 22 mutations (read from `verify_lean.py` text with `ast`) all rejected |

`pillar_c3.py:32` walks up the parent directories to find a `.git` directory for
the live W26-1R2 gate. A plain `git archive` export therefore cannot run the C3
pillar, so the replays use `git clone --no-hardlinks --shared` with a detached
checkout. Both clones stayed clean (`git status --short` empty) after the runs.
Timings and host paths are not recorded.

## A3: report-number audit fires

`report_audit.py` declares 297 quantitative claims. Each claim records the report
line, an exact substring of that line (checked at runtime), the printed number, a
unit scale and a support specification. Tolerance is one unit of the last printed
digit. Counts: **290 MATCH, 3 MISMATCH, 2 CONTRADICTS_CODE, 2 UNSUPPORTED**.

Every claim that is not MATCH:

| Report line | Claim | Class | Evidence |
|---|---|---|---|
| 35 | $\lambda_{HS} = 0.06$ (singlet benchmark) | CONTRADICTS_CODE | The code sets $\lambda_{HS} = \sqrt{4\lambda_S\Delta\lambda_H} = \sqrt{4\cdot0.04\cdot0.05} = 0.08944$ (`pillar_c1.py:155` and `pillar_c1.py:675`, from `S_BENCH` at `pillar_c1.py:44`). `results.json` records no $\lambda_{HS}$ input. |
| 43 | $\lambda_{HS} = 0.06$ (joint benchmarks) | CONTRADICTS_CODE | Same code path: every C1 flow with $S$ starts from 0.0894. |
| 84 | $\langle\sigma\rangle = 3\times10^{11}$ GeV | UNSUPPORTED | No flavon VEV exists in `results.json` or the code. $3\times10^{11}$ is the flavon mass `M_sigma_GeV` (`pillar_c1.py:57`, `pillar_c2.py:573`), which C1 uses as the `FLAVON` threshold (`pillar_c1.py:818`). Line 83 also says $\langle\sigma\rangle = M_R$, which matches neither this value nor `M_R` = (2e11, 8e11, 3e12) (`pillar_c2.py:602`). |
| 86 | "Twenty dim-7 operators" collapse to post-VEV dim 6 | MISMATCH | `count_dim7_collapsing_to_eff_dim6_proton` (`pillar_c2.py:386`, `pillar_c2.py:445`) counts every $\mathbb{Z}_3^{\rm lep}$-only $|\Delta B|=1$ operator with post-VEV dimension 6. An independent recount with W47's rules splits the 20 into 10 at UV dimension 7 and 10 at UV dimension 8 ($\sigma^2$ insertions). W47's own sample `collapsing_dim7_operators/0` has `dim_uv` = 8. The total 631 and the 86 $\Delta B=\pm1$ operators match the recount. |
| 103 | "7 rungs (C1a-N2)" | MISMATCH | `results.json` `/C3/C1a_N2/sequential_desert_rungs` has 5 rungs. C1a-N1 has 4 (matches). |
| 103 | `min_coupled >= 285.9` over all sequential rungs | MISMATCH | The C1a-N2 rungs reach 277.97 (three rungs at 277.972). The rungs are still ADMISSIBLE, but the printed bound is false. |
| 9 | `$0` remote cloud / GPU spend | UNSUPPORTED | A process claim with no record in `results.json` or code. It cannot be checked from the tree. Listed so that the count covers every number. |

Notes on claims that MATCH only under one convention:

- The Super-K factors on lines 39, 62, 63 and 64 (`9x`, `12x`, `9x`, `7x`) do not use a single floor.
  - Line 62 matches only the $\alpha$-dependent floor (9.76e15). Against the effective floor $\max(\cdot, 1.11\times10^{16})$ the factor is 13.8.
  - Lines 39, 63 and 64 match only the fixed $1.11\times10^{16}$ floor. Against the $\alpha$-dependent floor they would be 8.0, 7.6 and 5.7.
- The decl counts on line 115 (27, 4, 30) match `results.json`. They are literals in `reproduce.py:158-184`, not recomputed.

Code-comment findings, recorded in `code_comment_findings` and not counted in A3:

- `pillar_c2.py:38`: the `GSTAR_N2` comment puts the N2 bath at $M_{N_1} = 5\times10^{10}$ GeV, but the benchmark uses $M_R[0] = 2\times10^{11}$ GeV (`pillar_c2.py:602`).
  - The value $g_* = 171.75$ and its sum, 106.75 + 1 + 1 + 63, are the same at either scale. Inference: no N2 species sits between 5e10 and 2e11 GeV.
- `pillar_c2.py:173`: the comment gives the $\Gamma_{\rm LR}$ prefactor as $5\times10^{-3}$, but the code uses 0.01 (`pillar_c2.py:174`). The report's 4.48e-12 (line 81) follows the code.
- `pillar_c1.py:62`: C1 hard-codes Tr$(Y_\nu^\dagger Y_\nu)$ = 0.0042416 and comments that it is the exact C2 value. C2 computes 0.0042404 (relative difference $2.8\times10^{-4}$). This affects only the N2 seesaw-coupling input to the C1 running.

## A4: static flag audit fires

The W47 sources are parsed with `ast` from their text. The table lists every
reducer input in `reproduce.py:77-154` and the pillar flags that feed it.

| Flag | Class | file:line | Why |
|---|---|---|---|
| `candidates.C1a_N1_unbroken_Z3lep.full_2loop_consistent_rges` | HARD_CODED_TRUE | `reproduce.py:79` | literal `True` |
| `candidates.C1a_N2_broken_Z3lep_flavon.full_2loop_consistent_rges` | HARD_CODED_TRUE | `reproduce.py:99` | literal `True` |
| `candidates.C1b_PatiSalam.full_2loop_consistent_rges` | HARD_CODED_TRUE | `reproduce.py:117` | literal `True` |
| `candidates.C1b_PatiSalam.neutrino_fork_…` / `live_w261r2_…` | HARD_CODED_FALSE | `reproduce.py:132-133` | literal `False`, which cannot certify anything |
| `candidates.*.joint_gauge_unification_proton_and_species_safe` | RECOMPUTED | `reproduce.py:80,100,118` | from the unification flags |
| `candidates.*.global_2loop_higgs_stability_2sigma_and_perturbative` | RECOMPUTED | `reproduce.py:86,106,126` | from the stress-test flags |
| `candidates.C1a_*.neutrino_fork_resolved_…` | RECOMPUTED (with inputs below) | `reproduce.py:91,111` | N1 includes the hard-coded `dim6_proton_decay_exact_zero` |
| `candidates.C1a_*.live_w261r2_…` | RECOMPUTED | `reproduce.py:94,112` | live W43 gate |
| `global_checks.pati_salam_2loop_audit_resolved` | CONSTANT_STRUCTURE_COUNT | `reproduce.py:141` | `len(spectra) == 7` over seven declared spectra |
| `global_checks.both_neutrino_fork_options_analyzed` | RECOMPUTED | `reproduce.py:142` | equals N1 pass AND N2 pass (`pillar_c2.py:661`) |
| `global_checks.lean_certificate_and_reproducibility_verified` | SELF_ATTESTED | `reproduce.py:143` | `lean_ok` (`reproduce.py:59-67`) reads `lean_status.json`; `reproduce.py` never runs Lean |
| `controls_resolved[0..3]` | CONSTANT_STRUCTURE_COUNT | `reproduce.py:148-151` | `len(...) == 5/11/6/7` over fixed loops and configs |
| `controls_resolved[4]` | RECOMPUTED | `reproduce.py:152` | live negative controls |
| `controls_resolved[5]` | SELF_ATTESTED | `reproduce.py:153` | `lean_ok` |
| `C1.unification.found` | RECOMPUTED | `pillar_c1.py:270` | a literal on the root-found branch only; the else branch writes `False` (`pillar_c1.py:328`) and `pillar_c1.py:789,831` assert it |
| `C1.unification.above_superk_floor`, `below_ceiling_*`, `stable_and_perturbative_central` | RECOMPUTED | `pillar_c1.py:278-300` | |
| `C1.stress_tests.all_top_2sigma_stable_perturbative` | RECOMPUTED | `pillar_c1.py:439` | full criterion (`pillar_c1.py:401-409`) |
| `C1.stress_tests.all_higgs_1sigma_stable_perturbative` | RECOMPUTED | `pillar_c1.py:440` | a reduced criterion (see below) |
| `C1b.spectra.passes_*`, `any_scalar_grid_ok_to_MU` | RECOMPUTED | `pillar_c1.py:648-653` | |
| `C1b.spectra.splits_mt_mb` | HARD_CODED_TRUE | `pillar_c1.py:457` (and 468-526) | declared per spectrum (True for 5 of 7); cannot make C1b pass |
| `C2.N1.dim6_proton_decay_exact_zero` | HARD_CODED_TRUE | `pillar_c2.py:207` | literal; the N1 path never runs the operator scan |
| `C2.N1.passes_N1_criteria` | RECOMPUTED | `pillar_c2.py:208` | $\eta_B$ window after the $\sin\delta$ root solve, $\Delta N_{\rm eff}$, $\Gamma_{\rm LR}/H$ |
| `C2.N1.passes_N1_criteria[cpt term]` | IDENTITY_BY_CONSTRUCTION | `pillar_c2.py:208` | `eps_u = -eps_nu` (`pillar_c2.py:107`), so `abs(eps_nu + eps_u) == 0.0` always holds |
| `C2.N2.passes_N2_leptogenesis_criteria` | RECOMPUTED | `pillar_c2.py:590` | |
| `C2.N2.passes_N2_leptogenesis_criteria[seesaw term]` | IDENTITY_BY_CONSTRUCTION | `pillar_c2.py:590` | the Casas-Ibarra $Y_\nu$ (`pillar_c2.py:511`) rebuilds $m_\nu$ exactly whenever $R^TR=1$ (asserted at `pillar_c2.py:507`); `seesaw_err < 1e-13` tests only round-off |
| `C2.N2.passes_N2_all_criteria` | RECOMPUTED | `pillar_c2.py:639` | operator counts come from the enumeration; their zero values follow from the selection rule at dim ≤ 9 |
| `C2.both_options_resolved` | RECOMPUTED | `pillar_c2.py:661` | |
| `C3.passes_C3_criteria` | RECOMPUTED | `pillar_c3.py:504` | every rung ADMISSIBLE in both units (`pillar_c3.py:281-286`) |
| `C3.negative_controls.all_negative_controls_rejected` | RECOMPUTED | `pillar_c3.py:557` | |

Firing classes: HARD_CODED_TRUE 5, CONSTANT_STRUCTURE_COUNT 5, IDENTITY_BY_CONSTRUCTION 2,
SELF_ATTESTED 2. Of these, the HARD_CODED_TRUE `full_2loop_consistent_rges` rows feed
`C1a_N1` and `C1a_N2` directly, and `dim6_proton_decay_exact_zero` feeds the N1
neutrino flag.

Further scope observations (not classified as A4):

- The Higgs-mass stress rows (`pillar_c1.py:432`) check only perturbativity, $\lambda_H^{\min} > 0$ and $\max|\lambda| < 4\pi$. They have no $\lambda_S$, portal-margin, $\alpha$ or $y^2$ terms, whereas the top-mass rows check all of them (`pillar_c1.py:401-409`).
- `both_options_resolved` is named as an analysis check but carries the joint pass. This is the point of the frozen `diagnostic_name_faithful` set.
- The SELF_ATTESTED Lean record agrees with a fresh run at the audit commit: `verify_lean.py --check` passed and the independent replay counts 22/22. The flag is still self-attested in W47's own pipeline.

## Uncertain or out of scope

- R1 (f) (W47 `verdict.py` on F0) is not evaluated here.
- The A3 classification is per printed number. Prose that only names a parameter, such as `rtol` settings, Eq. numbers or SHAs, is not counted.
- The `$0` spend claim is the only process claim in the table. A3 fires without it.
- The 10/10 split of the dim-7 collapse count comes from an independent re-implementation of W47's own selection rules (`pillar_c2.py:287-381`) at dim ≤ 9. It does not use the W48 P2c scan, which goes to dim 17.
