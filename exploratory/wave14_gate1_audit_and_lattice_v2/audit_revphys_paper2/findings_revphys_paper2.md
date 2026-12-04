# Cross-family audit: Wave 12 Reverse-Physics lattice, RAD Gate 6 and Paper II v0.5.3

Audited commit: `d0e2d6f` (branch `research/wave12-reverse-physics-lattice`, parent `9bc6a7f`).
Compared against: old main `9bc6a7f`, current main `35f67a9`, audit worktree HEAD `2e64ac6`.
Auditor: Anthropic-family sub-auditor. The audited work was produced by a Gemini model.
All probes ran on local CPU. No GPU, Modal or network call was made.

**Verdict in one line.** The Lean file is clean and every one of its 17 statements is true, but the
statements are much weaker than the report and Paper II say they are. Paper II v0.5.3 carries two
CRITICAL claims of my own finding plus two CRITICAL citation findings from the lead auditor, so the
paper2-only cherry-pick is on **HOLD**.

Shorthand used below: `W12/` = `exploratory/wave12_reverse_physics_postulate_lattice/`,
`lean:` = `W12/wave12_reverse_physics_lattice.lean`, `build:` = `W12/build_reverse_physics_lattice.py`,
`rad:` = `W12/rad_reverse_physics_audit.py`, `tex:` = `paper2/paper2_einstein_gravity.tex`.
All line numbers refer to the files as committed in `d0e2d6f`.
Every number quoted comes from `probes_revphys_paper2_results.json` or, for the Paper II suite,
`paper2_suite_run_record.json`. Wall-clock times are the one exception: they are left out of the
results JSON on purpose so that it is byte-identical from run to run.

## Summary table

| ID | Severity | Component | Finding | Key evidence |
|---|---|---|---|---|
| RPL-C1 | CRITICAL | Lean T1 | "P1 derived / eliminated" is circular: the spin cap `2*j_max = k_BY` is a hypothesis | `lean:291`; base-only countermodel `14 != 36` compiles |
| RPL-C2 | CRITICAL | Lean T8 | "[B]FINENT via Type II_1" conjunct is `∃ S : Int, S ≤ 0`; the boost-defect conclusion is assumed by the floor hypotheses | `lean:755-758`; sign-flipped twin also proves |
| RPL-C3 | CRITICAL | Lean T7 | "Double Entropic Bound refutes volume law" is "a cubic beats a quadratic"; the bound is never used | `lean:610-651`; re-proved with only `R > 0` |
| RPL-C4 | CRITICAL | Lean T10, T15 | The four-wall "iff" is `Iff.rfl` on a definition; a static, sub-10D model with `alpha_CS != 0` is valid | `lean:984-1002`; countermodel `pfaff_D = 4` compiles |
| RPL-C5 | CRITICAL | Lean T17 | The reduction ledger is `decide` on six typed numerals and undercounts the file's own model | `lean:1080-1092`; sixth free direction `k_BY` 36 vs 1 |
| RPP-C1 | CRITICAL | Python driver | "4/4 negative controls" cannot fail: 2 are literal `True`, 2 are constant arithmetic | `build:351-385` |
| P2V-C1 | CRITICAL | Paper II Sec. 13.1 | The Double Entropic Bound is asserted, not derived; its lower bound contradicts the Type II_1 claim made in the same commit | `tex:758-762`, `tex:778` |
| P2V-C2 | CRITICAL | Paper II Sec. 11.2 | Type II_1 "cure without rank-1 projections" rests on a finite-dimensional analogue that has rank-1 projections | `tex:583` vs `tex:483`, `tex:580` |
| RPL-M1 | MAJOR | Lean T9, T11-T13 | Independence results are equation counting on a hand-built predicate; `k_cl` is unconstrained; all six witnesses break the driver's own P2-M_s lock | `lean:267`; `216 != 3` |
| RPL-M2 | MAJOR | Lean T14 | Regulator "non-equivalence" proves only that the embedded `tag` field is injective; 2 of 6 regulators share all four booleans | `lean:169-205`, `lean:963-974` |
| RPL-M3 | MAJOR | Lean T2-T6, T16 | "Equivalences" are injectivity of hypothesised relations; the single class P2-P4-M_s-g_s/v_6 is not proved and fails in-model | `lean:324-598`, `lean:1018-1072` |
| RPP-M1 | MAJOR | Python driver | The 4x4 "QSTO:V + Type II_1 witness" is trivial: the generators commute with the projector exactly; `0.3997 = 0.65*0.55*sqrt(1.25)` | `build:316-348` |
| RPP-M2 | MAJOR | RAD Gate 6 | The gate accepts a public proof of `False` from a custom axiom, misses 5 of 6 regulator-conflation phrasings, and never compiles 30 of the 31 files it counts | `rad:57-67`, `rad:188-262` |
| P2V-M1 | MAJOR | Paper II Sec. 6.2 | "Exact gravitational QSTO:V cure" restates the already-known interior zero; the paper's own boundary-shell defect is 5.14 to 36.24 | `tex:314` vs `tex:191` |
| P2V-M2 | MAJOR | Paper II Table 7 | Table inherits RPL-C1..C5, relabels P1-P4 against the paper's own definitions, and puts three regulator tags in one "Equivalent" row | `tex:766-788` vs `tex:683` |
| P2V-M3 | MAJOR | Paper II Sec. 13.1 | Paper II now cites a Lean file and a "452 / 31" count that do not exist on main | `tex:764`; main is 435 / 30 |
| HYG-M1 | MAJOR | Commit shape | One commit on a non-paper branch mixes 19 files in four areas and couples a paper release to exploratory work | `git show --stat d0e2d6f` |
| HYG-M2 | MAJOR | Skills edit | "Gate 6 integrated into the gatekeeper skill" exists in 1 of 60 worktree copies and not in the global skill, outside git | commit message; snapshot hashes |
| RPL-m1 | MINOR | Lean / report | Witness values quoted in report, JSON and paper do not match the Lean file; a theorem is misnamed; hypotheses are unused | `W12/report.md:28-29`, `lean:920` |
| RPP-m1 | MINOR | Wave 12 tests | 3 of 8 tests only read the committed JSON; the suite gives 7/8 outside a full checkout | `W12/test_wave12_reverse_physics_lattice.py:89-116` |
| RPP-m2 | MINOR | Counts | "452 theorems / 31 files" holds only on `d0e2d6f`; it is a regex count, not a compile | 435/30 on main, 640/31 on HEAD |
| RPP-m3 | MINOR | Provenance | Six regulators in Lean, seven in Python, report and paper; report lacks "Honest Open Limits"; decision rows are hard-coded | `rad:31-39`, `build:479-505` |
| P2V-m1 | MINOR | Paper II wording | Section numbers in commit message, report and README are wrong; Table 7 floats four pages away | 11.2 not 10.2; 13.1 not 11 |
| P2V-m2 | MINOR | Paper II README | The documented wave5 `unittest discover` command gives 28/37 (7 errors, 2 failures); one wave4 test needs a git checkout | pre-existing since v0.5.2 |
| HYG-m1 | MINOR | Ancestry | Stale base: main is 4 commits ahead; a whole-file pick of `README.md` would drop main's v6 map line | `git log 9bc6a7f..35f67a9` |
| HYG-m2 | MINOR | Mirror | The scratch mirror holds 5 of the 8 top-level files; driver, figure script and tests are missing | archive listing |
| RPL-V1 | VERIFIED_PASS | Lean | Compiles offline: exit 0, 0 errors, 0 warnings, 17/17 axiom lines standard, no escape hatch | live compile |
| RPL-V2 | VERIFIED_PASS | Lean | 12/12 live mutations rejected; 13/13 auditor probes compile | live compile |
| RPP-V1 | VERIFIED_PASS | Python | Every headline number reproduces; regenerated JSON is byte-identical to the committed one | live run |
| RPP-V2 | VERIFIED_PASS | RAD Gate 6 | The 6 self-tests are live (they fail when the regex they guard is disabled); 8/8 tests pass in a full tree | live run |
| P2V-V1 | VERIFIED_PASS | Paper II suite | 200/200 reproduces by the pytest + uv route in a git checkout; zero GPU or Modal launches | 85 + 26 + 37 + 52 |
| P2V-V2 | VERIFIED_PASS | Paper II PDF | Two-pass build: 63 pages, 0 undefined references, 7 overfull boxes (all pre-existing); committed PDF text identical | live build |
| P2V-V3 | VERIFIED_PASS | Paper II numbers | The seven new numbers in Sec. 13.1 are arithmetically right | recomputed |
| HYG-V1 | VERIFIED_PASS | Split | Three-branch split and paper2-only recipe tested in throwaway clones: 14 + 3 + 2 = 19 files, lossless | merged tree `c57ccbf` |

**Severity counts (my findings only):** 8 CRITICAL, 10 MAJOR, 8 MINOR, 8 VERIFIED_PASS.
The lead auditor's citation findings CIT-1..CIT-5 are listed separately further down and are not
counted here.

## Per-theorem audit of the 17 public theorems

"Literal content" is what the Lean kernel checked. "Report claim" is the wording in
`W12/report.md:20-32` and `tex:777-785`. Classes: **TBC** = true by construction (definitional,
hypothesis restatement, or free literals); **COND** = correct algebra whose physics sits entirely in
the hypotheses; **WIT** = existence of integer solutions to a hand-written predicate.

| # | Theorem (`lean:` lines) | Literal content | Report claim | Class | Physics hidden in hypotheses or definitions |
|---|---|---|---|---|---|
| 1 | `p1_eliminated_from_by_and_p2_gap` (286-318) | From `4*pi*gamma*G*hbar*k_BY = A_*` and `2*j_max = k_BY`, rewrite to `gamma*hbar*2*j_max = G*E_max^2`; restate `N_punc*a_min <= A_*`; plus an unrelated `Nat` division lemma | P1 "Derived (eliminated)" from `Base4DQG + P2` | TBC | `h_cs` (corner CS level) and `h_jcap` (the spin cap itself); `_h_amin` is unused |
| 2 | `p2_p4_horowitz_polchinski_iff` (324-361) | A positive-coefficient linear relation `3*gamma*g_s^2*k = c_eff*alpha'` is injective and monotone at fixed `gamma, g_s, c_eff` | "P2 <-> P4" Horowitz-Polchinski equivalence | COND | The HP lock `h1`, `h2`; fixed `g_s` |
| 3 | `four_way_gsv6_ms_equivalence_iff` (366-415) | Two linear relations make `g_s`, `v_6`, `M_s^2` mutually injective | 4-way class `{g_s, v_6, M_s}` | COND | The two 4-way closure equations `hc*`, `hg*` |
| 4 | `ds_level_lambda_rank_equivalence_iff` (421-500) | `Lam*k = const`, `k = N^2`, `S = gamma*k` are injective and order-locked for positive integers | `k_dS <-> Lambda_obs <-> N_dS^2` | COND | The level lock, `k = N^2`, `S = gamma*k`; `hpi`, `hL1` unused |
| 5 | `p3_radius_invariance_iff_extensive_tiling` (507-557) | Cross-multiplying `Omega^2 * 4*pi*R^2 = gamma_eff * a_bar` at two radii | "P3 <-> extensive tiling" | COND | The frequency law `h1`, `h2` |
| 6 | `myers_stiffness_iff_nonzero_alphaCS` (563-598) | If `2*g0^2*x = 9*a^2*xi` with positive `g0, xi`, then `x > 0` iff `a != 0` | Myers stiffness criterion | COND | The Myers law `h_law` |
| 7 | `double_entropic_bound_refutes_volume_law` (610-651) | `pi < c*G*hbar*R` implies `pi*R^2 < c*R^3*G*hbar`; an area coefficient below `pi` stays below; `6*n^2 < n^3` for `n >= 7` | "Double Entropic Bound refutes volume law" | TBC | The area bound is never a hypothesis or a conclusion; `hG, hhb, hpi, hcv` unused |
| 8 | `qsto_v_typeII1_covariant_defect_and_finent` (746-818) | In an associative ring: commuting idempotents plus "K maps P*V back into range(P_ge0)" kill the compression defect on `V`; and `∃ S : Int, S ≤ 0 ∧ ∃ b : Bool, b = false` | "Gravitational cure for [B]WDQ and [B]FINENT via Type II_1" | COND + TBC | `hSub` (subsumption) and the two floor hypotheses for `K_x`, `K_y` (no leakage); second conjunct is hypothesis-free |
| 9 | `indep_gamma_BI_of_base4DQG` (910-914) | Two integer models (`gamma = 1` and `9`) satisfy `UnifiedClosure` with equal `G_N, R_star` | `gamma_BI` independent | WIT | Free compensating fields `k_BY` (36 vs 4), `k_dS` (9 vs 1) |
| 10 | `indep_alphaCS_of_static_or_sub10d_ikkt` (920-927) | Two valid models, both `pfaff_D = 10`; one carries the labels `x0_odd = false, alpha_CS = 0`, the other `true, 1` | "Static / sub-10D IKKT enforces `alpha_CS = 0`" | WIT + TBC | `pfaff_*` fields occur in no constraint; the correlation is typed into the witnesses |
| 11 | `indep_kdS_of_passive_flrw_uq` (932-938) | `Lam*k = 9` has solutions `(1,9)` and `(9,1)` | `k_dS` not fixed by passive FLRW | WIT | `flrw_*` fields satisfy a copy of the same equation (`lean:275`) |
| 12 | `indep_kcl_of_base4DQG` (943-947) | Two models differ only in `k_cl` (28 vs 4) | `k_cl` independent | TBC | `k_cl` enters the base only as `0 <= k_cl` (`lean:267`) |
| 13 | `indep_gsv6_of_4way_closure_without_moduli_stab` (952-957) | The two closure equations have two integer solutions | `g_s/v_6` independent until moduli are lifted | WIT | `alpha'` is a free field, so the HP lock never bites |
| 14 | `regulator_non_equivalence_separation` (963-974) | A function whose output record contains its own input tag is injective; five hard-coded booleans read back by `rfl` | "Strict regulator non-equivalence across all six regulators" | TBC | The boolean table `lean:169-205` is typed in |
| 15 | `minimal_four_wall_escape_for_induced_alphaCS` (992-1010) | A predicate defined as a four-way conjunction equals that conjunction (`Iff.rfl`) and fails when a conjunct fails | "Minimal escape, if and only if" | TBC | The Wave 11 Pfaffian no-go is the definition `lean:984-985` |
| 16 | `minimal_single_lock_for_kdS_iff` (1018-1072) | `k = N^2` rewritten (`rw [hNsq]`); cancellation in `Lam*C*k = 3*pi`; monotonicity | "Minimal single dynamical lock" | COND | `UnifiedClosure`; first conjunct restates a hypothesis |
| 17 | `wave12_reverse_physics_postulate_reduction_ledger` (1080-1092) | `4 - 2 = 2`, `5 < 6`, `4 < 5`, `2 < 4`, `2 = 2` | "Exact reduction 4 -> 2 -> 6 -> 5 -> 4 -> 2" | TBC | Six numerals typed into `let` bindings; no definition from the file is referenced |

Tally: 6 theorems are true by construction outright (1, 7, 12, 14, 15, 17), 2 more in part (8, 10),
6 are conditional algebra (2, 3, 4, 5, 6, 16) and 3 are bare witnesses (9, 11, 13).

---

## Findings: Lean lattice (RPL)

### RPL-C1 (CRITICAL) "P1 derived / eliminated" is circular

- Claim: `W12/report.md:8` and `:24`, `tex:777`: P1 (`2 j_max = k_BY`) follows from `Base4DQG + P2`.
- What Lean has: `lean:291` takes `h_jcap : 2 * m.j_max = m.k_BY` as a hypothesis. The JSON node for
  P1 describes its own role as "spin ceiling (2*j_max = k_BY)" (`build:58`). The theorem assumes the
  statement it is said to derive.
- The other two conjuncts add nothing: `lean:293` is `h_punc` with `A_star` rewritten, and
  `lean:294` is `Nat.le_div_iff_mul_le`, which mentions no field of the model.
- Probe `probe_base4dqg_alone_does_not_derive_p1` compiles: a `Base4DQG` model with `j_max = 7`
  gives `gamma*hbar*2*j_max = 14` against `G*E_max^2 = 36`. The base alone derives nothing about P1.
- The physical argument (spins truncate at `k/2` in `U_q(sl_2)` at level `k`) may well be sound. It
  is simply not what the Lean file checks.

### RPL-C2 (CRITICAL) The Type II_1 / [B]FINENT conjunct is vacuous and the defect result is assumed

- Claim: `W12/report.md:8`, `:25`, `tex:314`, `tex:778`: QSTO:V plus Type II_1 "resolves" [B]WDQ and
  [B]FINENT, status "Derived".
- Second conjunct, `lean:758`: `∃ S_II1 : Int, S_II1 ≤ 0 ∧ (∃ has_rank1 : Bool, has_rank1 = false)`.
  It is closed at `lean:818` by `⟨0, by omega, ⟨false, rfl⟩⟩`. It has no hypotheses and no algebra.
  Probe `probe_finent_conjunct_is_hypothesis_free` proves it standalone together with its
  sign-flipped twin (`0 < S` and `b = true`). It says nothing about any von Neumann algebra.
- First conjunct: the two floor hypotheses, one each for `K_x` and `K_y` (`lean:755-756`), state that `K_x`, `K_y` send
  `P_uni*V` back into the range of `P_ge0`. With `[P_cov, K] = 0` that is exactly "K does not leak
  out of range(P_uni) on V". The conclusion then follows from Paper II's existing compression
  identity (`tex:180-184`). The cure is the hypothesis.
- The only instance of `AssocRingOps` in the file is `Int` (`lean:42-63`). Probe
  `probe_int_instance_has_trivial_defect` shows the defect is identically zero there with no
  hypotheses, so the file exhibits no non-commutative model of the theorem.
- Fairness: the first conjunct is a real conditional theorem. Mutation `T8_drop_floor_hypothesis_Y`
  is rejected by Lean, so the floor hypothesis is genuinely used.

### RPL-C3 (CRITICAL) "Double Entropic Bound refutes volume law" never uses the bound

- Claim: `W12/report.md:8`, `:42`, `tex:778`.
- `lean:613-617` states three arithmetic facts about integers. `Base4DQG` does not appear. The
  positivity hypotheses `hG, hhb, hpi, hcv` are discarded at `lean:618-621`.
- Probe `probe_volume_vs_area_is_pure_arithmetic` re-proves conjunct 1 with only `R > 0` and the
  crossover inequality: any cubic eventually exceeds any quadratic.
- The area bound is an input, not an output: `Base4DQG` defines `S_max` by
  `S_max*(4*G*hbar) = A_*` (`lean:258`) and no theorem links `S_min`, `S_max` to an entropy.
  "Assume an area bound, observe a volume count exceeds it" restates the holographic tension; it
  does not refute a volume law.
- Conjunct 3 compares `n^3/6` (a Hilbert-space dimension) with `n^2`, while the Python driver
  compares `(n^3/6)^2` with `(n+1)^2` (`build:302-304`). The two layers measure different things.

### RPL-C4 (CRITICAL) The four-wall "if and only if" is a definition; the static/sub-10D claim is a label

- Claim: `W12/report.md:11`, `:31`, `tex:784`: inducing `alpha_CS > 0` "requires escaping all four
  walls"; "static / sub-10D IKKT forces `alpha_CS = 0`".
- `lean:984-985` defines `induced_alphaCS_allowed D N a b := D = 10 ∧ 4 ≤ N ∧ a = true ∧ b = true`.
  Theorem 15's first conjunct is `Iff.rfl` (`lean:1002`); the rest unfold that definition. Probe
  `probe_alphaCS_gate_is_rfl` confirms the two sides are definitionally equal.
- Theorem 10's fields `pfaff_D`, `pfaff_N`, `pfaff_6d_noncomm`, `pfaff_X0_odd` (`lean:239-244`)
  occur in neither `Base4DQG` nor `UnifiedClosure` (`lean:250-275`). The link "x0_odd = false goes
  with alpha_CS = 0" exists only in how the two witnesses were typed.
- Probe `probe_static_sub10d_model_with_nonzero_alphaCS` compiles: a `UnifiedClosure`-valid model
  with `pfaff_D = 4`, `pfaff_N = 2`, `x0_odd = false`, commuting 6D, and `alpha_CS = 1`,
  `gamma_eta1 = 1`, for which the file's own gate says "not allowed". The model does not enforce
  the no-go.
- The theorem is named `..._static_or_sub10d_...` but both witnesses have `pfaff_D = 10`.

### RPL-C5 (CRITICAL) The reduction ledger is free numerals and disagrees with the model

- Claim: commit message and `lean:1074-1079`: "exact numerical reduction", 5 independent classes
  before stabilisation, 4 after, 2 remaining locks.
- `lean:1080-1092` binds six numerals with `let` and proves five comparisons by `decide`.
  `#print axioms` reports no axioms and the statement references no other declaration. Probe
  `probe_ledger_accepts_other_literals` proves the same ledger with 3 post-stabilisation classes.
- The numeral 5 is contradicted inside the file. Probe `probe_sixth_free_direction_kBY` exhibits
  two `UnifiedClosure` models that agree on all five class representatives (`gamma_BI`,
  `alpha_CS`, `g_0`, `k_dS`, `Lambda_obs`, `N_dS`, `k_cl`, `g_s`, `v_6`, `M_s_sq`) and on
  `G_N, R_star, c_eff`, yet have `k_BY = 36` and `k_BY = 1`. The P2 corner level is a sixth free
  direction of the encoded model.

### RPL-M1 (MAJOR) Independence countermodels reflect the encoding, not physics

- `k_cl` (T12): `UnifiedClosure` mentions `k_cl` once, as `0 ≤ m.k_cl` (`lean:267`). Probe
  `probe_kcl_is_unconstrained` proves the general lemma: any non-negative value can replace
  `k_cl` in any valid model. Independence from a base that does not mention the parameter is
  true by construction.
- `k_dS` (T11): the "passive FLRW" fields satisfy a second copy of the level equation
  (`lean:275` duplicates `lean:272`), so the theorem is "one equation, two unknowns".
- `gamma_BI` (T9) and `g_s/v_6/M_s` (T13) hold because `k_BY`, `k_dS` and `alpha'` are free fields.
- All six witnesses violate a relation the Python driver itself asserts. `build:222` and the P2 node
  text (`build:88`) state `6*gamma_BI*G_N*M_s^2*k_BY = c_eff`. Probe
  `probe_witnesses_violate_p2_ms_lock` shows the left side is 216 against `c_eff = 3` for
  `wBase_A`, and unequal for the other five. Likewise `alpha' = g_s^2/(2*G_N*M_s^2)`
  (`build:228`) fails: `2*G*M_s^2*alpha' = 41472` against `g_s^2 = 576`.
- Probe `probe_p2_ms_lock_forbids_T13_pair`: once that lock is imposed, two models sharing
  `(gamma_BI, G_N, k_BY, c_eff)` must share `M_s_sq`. Theorem 13's witness pair (which shares
  those four and has `M_s_sq = 1` vs `4`) could not exist.
- These are honest existence proofs. They are materially overstated when called "strict
  independence countermodels" for the physical postulates.

### RPL-M2 (MAJOR) Regulator "non-equivalence" proves that distinct constructors differ

- `canonicalRegulatorProfile` stores its argument in the `tag` field (`lean:170-205`). Injectivity
  (`lean:964-965`) is therefore immediate. Probe `probe_regulator_injectivity_from_tag_only`
  proves it from the `tag` projection alone.
- Probe `probe_boolean_regulator_profile_not_injective`: `REG_P4_Smatrix_Tree` (`lean:188-193`) and
  `REG_IIA_Orientifold` (`lean:200-205`) have identical values on all four physical booleans.
  The "physical profile" does not separate them.
- `QGModel.reg`, `tree_M3_nonzero`, `g0_positive` are never constrained by `UnifiedClosure`, so
  no theorem about models depends on which regulator a model is tagged with.
- Lean has 6 tags. Python has 7 (`rad:31-39` adds `REG:PaperI_redTT_HMC`). The report says "all
  six" and then lists seven (`W12/report.md:12`); Paper II lists seven (`tex:764`).
- The theorem is harmless as a naming guard. It is not evidence that the regulators are physically
  inequivalent, and it does nothing to stop an "Equivalent" row from spanning three tags (P2V-M2).

### RPL-M3 (MAJOR) Equivalences are conditional algebra; the single P2-P4-M_s-g_s/v_6 class is not proved

- Theorems 2 to 6 and 16 are correct. Each takes the physical relation as a hypothesis and proves
  that a positive-coefficient polynomial relation is injective or monotone.
- The report's row "P2 <-> P4 <-> M_s <-> (g_s/v_6), one 1D family" (`W12/report.md:27`,
  `tex:780`) needs a link between `alpha'` (or `k_BY`) and `M_s`. Theorem 2 holds only at fixed
  `g_s`; Theorem 3 never mentions `alpha'` or `k_BY`. No theorem joins the two.
- Inside the encoded model the row is false: `probe_sixth_free_direction_kBY` varies `k_BY` at
  fixed `g_s`, `v_6`, `M_s_sq`.
- Theorem 16's first conjunct (`lean:1020`, proof `lean:1032`) is the hypothesis `k_dS = N_dS^2`
  rewritten. "Minimal" is not proved; nothing shows a smaller lock is impossible.

### RPL-m1 (MINOR) Report, JSON and paper describe witnesses the Lean file does not contain

- `gamma`: report, JSON and paper say "1 vs 2" (`W12/report.md:28`, `build:112`, `tex:781`); Lean
  uses 1 vs 9 (`lean:858-864`).
- `k_cl`: "16 vs 32" (`W12/report.md:29`, `build:156`, `tex:782`); Lean uses 28 vs 4
  (`lean:858`, `lean:876`).
- `k_dS`: "(k -> 10k, Lambda -> Lambda/10)" (`build:124`); Lean uses 9 vs 1.
- Nine unused hypotheses are silenced with `have _ := ...` (`lean:435-436`, `:568`, `:618-621`, `:1025`, `:1047`)
  or an underscore (`lean:288`), which is why the file reports 0 linter warnings.

### RPL-V1 (VERIFIED_PASS) The file compiles clean

- `ELAN_OFFLINE=1 lean wave12_reverse_physics_lattice.lean`: exit code 0, 0 errors, 0 warnings,
  about 2.2 s.
- 17 `#print axioms` lines: 10 report `[propext, Quot.sound]`, 7 report no axioms.
- 17 public and 16 private theorems (33 total), matching the README claim.
- `sorry`, `admit`, `native_decide`, `axiom`, `opaque`, `unsafe`, `implemented_by`, `extern`:
  0 occurrences outside comments. The only word-boundary matches in the raw text are in the
  comments at `lean:3` and `lean:942`.

### RPL-V2 (VERIFIED_PASS) Mutations are rejected; auditor probes compile

- 12 of 12 single-edit mutations make Lean exit 1: T1 (factor 2 to 3), T2 (monotone flip), T6
  (`≠ 0` to `> 0`), T7 (strict crossover to weak; `7 ≤ n` to `6 ≤ n`), T8 (floor hypothesis
  weakened to a tautology), T9 (witness `k_BY` 4 to 5), T12 (`S_max` claimed different), T13
  (`alpha_GUT` claimed different), T14 (PV6 `g0_positive` flipped), T16 (direction flip), T17
  (5 to 6).
- 13 of 13 auditor probes compile with standard axioms only.
- So the 17 statements are not vacuously accepted. They are true and weak.

---

## Findings: Python driver and RAD Gate 6 (RPP)

### RPP-C1 (CRITICAL) The four "negative controls" cannot fail

- Claim: `W12/report.md:56`, `build:14-15`: "four adversarial negative controls verifying
  non-derivation and regulator separation"; `4/4` pass.
- `build:351-385`, by AST inspection:
  - `gamma_invariance_under_torsion_free_GR`: `"passed": True` literal, `E_max_rel_diff: 0.0`
    literal (`build:357-358`).
  - `static_ikkt_pfaffian_parity_no_go`: `"passed": True` literal, `alpha_CS_forced: 0.0` literal
    (`build:363-365`).
  - `non_extensive_p3_radius_drift`: `abs((20.0/10.0)**2 - 4.0) < 1e-12`, a constant expression
    (`build:383`).
  - `passive_flrw_kdS_non_selection`: the ratio of `1/0.1` to `1/10` equals 100 (`build:375`).
- None of the four calls Lean, the model, or any computation that could return a different answer.
  Test 8 (`W12/test_wave12_reverse_physics_lattice.py:111-116`) then asserts these stored flags.
- The claim that the controls verify non-derivation and regulator separation is unsupported.

### RPP-M1 (MAJOR) The 4x4 "QSTO:V + Type II_1 witness" adds no independent support

- `build:318-327`: `P_uni = diag(1,1,0,0)` and `Kx_good`, `Ky_good` are supported on the same 2x2
  block. Their commutators with `P_uni` are exactly `0.0`. The "clean" defect is zero because the
  generators never leave the subspace, not because any headroom mechanism acts.
- `P_BY` is defined as `P_cov @ P_ge0` (`build:320`), so "subsumption" holds by definition.
- The tamper value reproduces and has a closed form: `0.65 * 0.55 * sqrt(1.25) = 0.3996971510`,
  the product of the two leak amplitudes typed at `build:331` and `:333` and the norm of `V`.
- The "Type II_1 witness" is `[log(t) for t in linspace(0.05, 1, 20)]` (`build:345-348`). No
  algebra is built. A 4x4 matrix algebra is Type I and contains rank-1 projections, so it cannot
  witness "finite entropy without rank-1 projectors" (`W12/report.md:44`).
- The claim-level CRITICAL for this content is carried by RPL-C2 and P2V-C2; this finding records
  that the numerical layer does not rescue it.

### RPP-M2 (MAJOR) RAD Gate 6 lets false results through

Live probes against `rad:` (static scan plus compile check, default settings):

| Tamper | Static scan | Compile check | Gate verdict |
|---|---|---|---|
| `open Nat in axiom magic : False` + `theorem cheat : False := magic`, cheat not printed | clean | passed | **accepts a proof of False** |
| `section axiom magic2 : False end` on one line + unprinted cheat | clean | passed | **accepts** |
| `native_decide` in an unprinted theorem | clean | passed | **accepts** |
| `theorem cheat : False := by sorry` with `#print axioms` (control) | rejected | rejected | rejects |

- Cause: `CUSTOM_AXIOM_RE` anchors `axiom` to the start of a line (`rad:61`), and the compile check
  inspects only declarations that appear in a `#print axioms` line (`rad:235-243`). Nothing checks
  that every public theorem is printed.
- The repo-wide "452 clean theorems across 31 files" is `scan_repo_lean_files` (`rad:188-210`): a
  regex pass. The other 30 files are never compiled by the gate.
- Regulator conflation (`rad:49-55`, `:290-296`): 1 of 6 phrasings is caught. Passing unflagged:
  reversed order (`REG:PaperII_PV6 = REG:PaperI_FSG`), the two Paper II regulators
  (`REG:PaperII_PV6 == REG:PaperII_BY_Uq_II1`), prose ("is identical to"), the `≡` sign, and
  `REG:PaperIV_Smatrix == REG:IIA_Orientifold`.
- The witness field is free text (`rad:286-288`): a one-character witness passes for an
  `independent_countermodel`. Nothing ties it to a Lean theorem, which is how the mismatches of
  RPL-m1 went unnoticed. Two public theorems (14 and 17) are referenced by no node.

### RPP-m1 (MINOR) Three of eight tests only read the committed JSON

- Tests 6, 7, 8 (`W12/test_wave12_reverse_physics_lattice.py:89-116`) load
  `wave12_lattice_results.json` and assert stored values. They do not run the driver. Test 5 is
  half live.
- Test 2 is named "exact count" but asserts `>= 25` and `>= 452` (`:41-42`).
- The suite depends on repository state: 8/8 in a tree that holds all 31 Lean files, 7/8 in a tree
  holding only `W12/` and `paper2/`.
- Nothing is wrong today because the driver regenerates the JSON byte-identically (RPP-V1).

### RPP-m2 (MINOR) "452 theorems / 31 files" is true on one commit only

| Commit | `.lean` files | Public theorems | Including private |
|---|---|---|---|
| `d0e2d6f` (audited) | 31 | 452 (69 Paper I + 383 exploratory) | 635 |
| `9bc6a7f` (old main) | 30 | 435 | 602 |
| `35f67a9` (main) | 30 | 435 | 602 |
| `2e64ac6` (audit worktree HEAD) | 31 | 640 | 816 |

Independent recount with my own comment stripper. Rebased onto main the number stays 452 / 31; on
top of the Gate 0 commit it becomes 657 / 32. Paper II hard-codes "452 ... 31" at `tex:764`.

### RPP-m3 (MINOR) Provenance and presentation

- `W12/report.md` has 66 lines and no "Honest Open Limits" section.
- `decisions.tsv` rows are string literals in the driver, including timestamps and the status
  `VERIFIED` (`build:479-505`). They do not record what a run observed.
- Six regulators versus seven: see RPL-M2.
- `+241.42` decades compares `dim End(H)` (an operator count) with `k_dS`. The entropy capacity of
  the same space is `ln dim H = 419.6` nats against `S_dS = 3.26e122` nats, so by that measure the
  fuzzy `S^4_n` sits about 120 decades below the bound, not above it. The identification
  `n = R_dS / l_P` is also assumed. The number is reproducible and convention-laden.

### RPP-V1 (VERIFIED_PASS) Headline numbers reproduce

| Quantity | Claimed | Recomputed |
|---|---|---|
| `R_cross = 3/(4 ln 2)` | 1.08202 l_P | 1.0820212807 |
| volume / area at de Sitter | +60.97 decades | 60.97403 |
| `S^4_n` End-dimension over `k_dS` | +241.42 decades | 241.41745 |
| `k_dS = 3*pi/(Lambda*gamma)` | 1.19074e123 | 1.1907413006e123 |
| log-Jacobian rank, nullspace | 2 of 3, `[1, 1/2, 1]` | 2 of 3, `[1, 1/2, 1]` |
| boost defect clean / tampered | 0.0 / 0.3997 | 0.0 / 0.3996971510 |
| public theorems / files on `d0e2d6f` | 452 / 31 | 452 / 31 |

Re-running `build_reverse_physics_lattice.py` in an extracted tree regenerates
`wave12_lattice_results.json` and `decisions.tsv` byte-for-byte.

### RPP-V2 (VERIFIED_PASS) The six self-tests are live

- `rad_reverse_physics_audit.py --scan-repo --lean-file ... --self-test` exits 0 with 6/6.
- Disabling `SORRY_TOKEN_RE` makes `tamper_injected_sorry_rejected` fail; emptying
  `FORBIDDEN_CONFLATION_PATTERNS` makes `tamper_regulator_conflation_rejected` fail. The self-tests
  can fail. Their coverage is the problem (RPP-M2), not their honesty.
- `test_wave12_reverse_physics_lattice.py`: 8 passed, 0 skipped in a full tree.

---

## Findings: Paper II v0.5.3 (P2V)

The commit changes three files in `paper2/`: `README.md` (1 line), the TeX (+48 / -7 lines by `git diff --numstat`) and the
PDF. New material: a paragraph in Sec. 6.2 (`tex:314`), a paragraph in Sec. 11.2 (`tex:583`), a new
Sec. 13.1 with Eq. (32) and Table 7 (`tex:756-788`), three bibliography items (`tex:861-863`), and
version strings.

### P2V-C1 (CRITICAL) The Double Entropic Bound is asserted, and its two halves are incompatible

- Claim, `tex:758-762` and `tex:778`: Paper II's results "replace this conjecture with an exact
  gravitational bound", `0 ≤ S_phys ≤ A_*/(4 G_R hbar)`, which "refutes volume law for
  `R > 1.082 l_P`", status "Derived".
- Not derived. The phrase "Double Entropic Bound" has 0 occurrences in v0.5.2. `S_phys` appears
  only in Eq. (32) and is never defined. The supporting Lean theorem is arithmetic (RPL-C3).
- Lower bound versus Type II_1. The same commit says entropy is regulated by a Type II_1 algebra
  without minimal projections (`tex:583`). In a II_1 factor the trace of projections takes every
  value in `[0, 1]`, and the flat state on a projection of trace `t` has entropy `ln t`, unbounded
  below. With `S_phys = S_max + S_II1`, the bound `S_phys ≥ 0` needs `t ≥ exp(-S_max)`: a minimal
  projection, which is Type I. Probe: at `R_* = 2 l_P`, `S_max = 4*pi = 12.566`; a projection of
  trace `e^-20` gives `S_phys = -7.43`; the bound requires `t ≥ 3.49e-6`. The driver's own list
  already reaches `ln 0.05 = -2.996`. Both halves cannot hold in the algebra the paper names.
- Lower bound versus the cited source: see CIT-1 in the lead auditor's table. The cited theorem has
  no `S ≥ 0` statement.
- The "conjecture" being refuted: see CIT-4.
- `R_cross = 1.082 l_P` depends on choosing one bit per Planck volume. One nat per Planck volume
  gives 0.75 l_P; one bit per `(2 l_P)^3` cell gives 8.66 l_P. "Exact crossover" is a convention.
- `tex:762` ends "is what algebraically drives standard QM into finite-horizon 4D quantum
  gravity". Nothing in the paper derives that.

### P2V-C2 (CRITICAL) The Type II_1 claim promotes a finite-dimensional analogue

- Claim, `tex:583`: the Type II_1 crossed product "cures this pathology identically" and enforces
  finite entropy "precisely by relinquishing pure minimal rank-1 projections".
- Evidence cited in that sentence: `S_bare = 4.094 -> 15.525` and `Delta S_II1 = -0.08854` from
  `tex:580`. That computation has `M = 4 to 16` modes, `N_q = 256`, and 4096 x 4096 blocks.
- v0.5.2 was explicit about scope: `tex:483` calls the construction "a finite-dimensional
  block-diagonal Type II_1 crossed-product analogue (distinct from an infinite-dimensional Type
  II_1 factor)". A finite-dimensional matrix algebra has minimal rank-1 projections. The new
  sentence attributes the result to their absence. The evidence cannot support that.
- "Infinite-entropy instability" is an extrapolation from two finite values (ratio 3.79).
- `S_II1 ≤ 0` is a property of the trace normalisation `tau(1) = 1`. It holds for every state by
  definition and is not a result.
- This is the pattern the repository rules forbid: a limited check promoted to a structural claim.
- Reading of the cited theorems: see CIT-2.

### P2V-M1 (MAJOR) "Exact gravitational QSTO:V cure" overstates Sec. 4's own data

- Claim, `tex:314`: Brown-York subsumption and clock headroom, "supplemented in" Sec. 10.2 and
  Sec. 11.2, "realizes the exact gravitational QSTO:V cure: boost-frame compression defects
  vanish on physical covariant states", "eliminating QSTO:H's frame-dependence".
- Attribution: `P_{\mathrm{cov}}`, "subsumption" and "headroom" have 0 occurrences in the v0.5.2
  TeX. The identity comes from `exploratory/unified_cavity_ii1/` and
  `exploratory/observer_dressed_typeII1_prop3/`, not from the two Paper II sections named.
- Paper II's own data (`tex:191`, reproduced live from
  `paper2/verification/projection_and_constraint_defects.py`): the boost defect is zero in the
  interior and equals 5.14, 9.33, 14.55, 20.77, 28.00, 36.24 on the boundary shell
  `j_cut = 3..8`, log-log slope 1.99. On the two-graviton sector it leaks to 7.1429 at `B = 9`.
- So "the defect vanishes on states with headroom" is the interior zero that Sec. 4 already
  reports. The boundary defect is still there and grows quadratically. Frame-dependence is
  confined, not eliminated.
- The Lean theorem cited assumes the no-leak condition (RPL-C2).
- Reading of the cited theorems: see CIT-3.

### P2V-M2 (MAJOR) Table 7 inherits the lattice defects and collides with the paper's own postulates

- Caption and lead-in (`tex:764`, `tex:768`) call the table a "machine-checked" classification. Its
  "Derived", "Equivalent" and "Independent" entries are the theorems of RPL-C1..C5 and RPL-M1..M3.
- Label collision. Paper II states its four irreducible postulates in bold at `tex:683`:
  P1 = time-gauge compact SU(2) and `gamma = gamma_0 > 0`; P2 = discrete puncture support;
  P3 = horizon selection and extensive stiffness; P4 = "a covariant nonperturbative 4D bulk UV
  completion ... distinct from the 2D corner CS Hilbert space". Table 7 uses different meanings:
  P1 = `(a_min, j_max)`, P2 = `(k_BY, gamma)`, P4 = Regge gap. A reader finds "P1: Derived
  (eliminated)" at `tex:777` and "gamma: Independent" at `tex:781` while `tex:683` says P1 is
  the choice of `gamma`.
- Regulators. `tex:780` puts `{P2, P4, M_s, g_s/v_6}` in one "Equivalent (⇔) 1D orbit" row
  tagged `BY_Uq`, `PaperIV`, `IIA`. `tex:683` says P4 is distinct from the corner construction,
  and the repository rules say the papers' regulators must not be equated. The sentence at
  `tex:764` says they "remain explicitly separated"; the row reads otherwise. The underlying
  relation `3*gamma*g_s^2*k_BY = c_eff*alpha'` is a hypothesis of Theorem 2, imported from
  `exploratory/toe_bridges/`.
- New undefined vocabulary. `S_master`, `k_dS`, `alpha_CS`, `g_s`, `v_6`, `M_s`, `k_cl`, `IKKT`
  have 0 occurrences in v0.5.2 and are not defined in v0.5.3.
- Witness text at `tex:781-782` does not match the Lean file (RPL-m1).

### P2V-M3 (MAJOR) Paper II depends on files and counts that are not on main

- `tex:764` cites
  `exploratory/wave12_reverse_physics_postulate_lattice/wave12_reverse_physics_lattice.lean` and
  "452 public zero-sorry Lean 4 theorems across 31 tracked files".
- That folder does not exist at main `35f67a9` nor at the audit worktree HEAD `2e64ac6`. Main has
  435 / 30 (RPP-m2).
- None of the commands in `paper2/README.md` "Reproduce all calculations and figures" compiles
  that Lean file. Paper II's new claims are verified by nothing inside `paper2/`.
- Consequence for the split: a paper2-only pick onto main produces a manuscript with a dangling
  path and a wrong count. The recipe prints this warning before doing anything.

### P2V-m1 (MINOR) Wrong section numbers and a distant float

- Built `.aux`: the QSTO paragraph is in Sec. 6.2, the FINENT paragraph in Sec. 11.2, the new
  subsection is 13.1.
- The commit message and `W12/report.md:44` say "Sec. 10.2" for the FINENT paragraph.
  `paper2/README.md:9` and `W12/report.md:14` say "Section 11 postulate dependency lattice".
- Table 7 is placed on page 57; Sec. 13.1 starts on page 53.
- The bibliography links point at an alphaXiv mirror, not at arXiv (`tex:861`, `:863`).

### P2V-m2 (MINOR) One documented reproduction command does not pass

Pre-existing since v0.5.2; `paper2/verification/` is untouched by `d0e2d6f`.

- `python3 -B -m unittest discover -s verification/wave5_20261129 -p 'test_*.py' -v`
  (`paper2/README.md:99`): 37 tests run, 28 ok, 7 errors, 2 failures. Same result in an exported
  tree and in a git checkout. `paper2/README.md:127` claims 37/37 "under both pytest and unittest
  discover".
- Cause: with `-s verification/wave5_20261129`, the directory `covariant_adm_oneloop/` is imported
  as a package and shadows the module `covariant_adm_oneloop.py` of the same name (7
  `AttributeError`s). In that process the Modal client is imported by
  `verification/unified_20261129/oneloop_4pt_amplitude.py:3246`, so the two "no modal import"
  tests fail. No Modal app runs; this is import bookkeeping.
- `test_fix1_repo_portability_no_hardcoded_paths_and_zero_dead_code` needs the working directory
  to be inside a git checkout. It fails in a `git archive` export (25/26) and passes in a
  checkout (26/26).
- The same 37 tests pass under pytest, so no physics result changes.

### P2V-V1 (VERIFIED_PASS) 200/200 reproduces by the pytest + uv route

Run from inside `paper2/`, commands as written in `paper2/README.md:84-99`.

| Step | Result | Seconds |
|---|---|---|
| 4 `verification/*.py` scripts | 4/4 exit 0; regenerated JSONs match committed (26, 430, 671, 214 leaves; 0 beyond 1e-9) | 11, 20, <1, 31 |
| 5 `figs/generate_*.py` scripts | 5/5 exit 0 | 8, 10, 7, 7, 15 |
| unittest, `unified_20261129` | 85 ran, OK | 644 |
| pytest, `wave4_20261129` | 26 passed (git checkout); 25 passed + 1 failed (export) | 108 |
| unittest, `wave4_20261129` | 26 ran, OK (git checkout); 25 + 1 error (export) | 99 |
| pytest, `wave5_20261129` | 88 passed, 1 skipped (no `cvxpy` in system Python) | 812 |
| uv curated (`--offline`, packages from local cache) | 52 passed, 0 skipped, 1 solver warning | 94 |
| unittest, `wave5_20261129` | 28 ok, 7 errors, 2 failures (P2V-m2) | 209 |

`85 + 26 + 37 + 52 = 200`: 85 unified, 26 wave4, 37 wave5 pillars (inside the 88), 52 curated under
uv. Zero GPU or Modal launches: every Modal entry point is behind `--modal` or a `MODAL_*`
environment variable, and none was set.

### P2V-V2 (VERIFIED_PASS) The PDF builds and matches the TeX

- `pdflatex` twice from inside `paper2/`: both passes exit 0; 63 pages; 0 undefined references,
  0 undefined citations, 0 LaTeX warnings.
- 7 overfull `\hbox`es, largest 96.17 pt. The v0.5.2 TeX gives the same 7 with identical widths,
  so the new material adds none.
- Committed PDF: 63 pages, title-page string "Working Research Draft v0.5.3". `pdftotext -layout`
  output of the committed PDF and of the fresh build are identical.
- v0.5.2 builds to 61 pages, so the page delta is +2.

### P2V-V3 (VERIFIED_PASS) The new numbers are arithmetically right

`3/(4 ln 2) = 1.0820`; `R_dS/l_P = sqrt(3/2.888e-122) = 1.0192e61`; `+60.97`;
`log10 dim End = 364.49`; `log10 k_dS = 123.08`; `+241.42`; `k_dS = 1.1907e123`;
`A_*/(4 G hbar) = pi (R_*/l_P)^2`. What they mean is the subject of P2V-C1 and RPP-m3.

---

## Findings: ancestry and hygiene (HYG)

### HYG-M1 (MAJOR) One mixed commit on a non-paper branch

- `d0e2d6f` touches 19 files in four areas: `README.md` (1), `exploratory/README.md` (1),
  `W12/` (14), `paper2/` (3).
- Repository rules: keep a paper-specific change inside that paper's folder; use a paper-specific
  branch and PR title; root files are for navigation. The branch is
  `research/wave12-reverse-physics-lattice`.
- The commit message does declare the Paper II edit as an "intentional cross-folder framing
  upgrade", so the "intentional and described" clause is nominally met. No PR exists.
- The practical harm is P2V-M3: Paper II v0.5.3 cannot merge without the un-audited lattice.

### HYG-M2 (MAJOR) The "Gate 6" skill integration is one untracked local file

- The commit message says Gate 6 was integrated into `.agents/skills/rsi-gatekeeper` and the SIM
  schema into `.agents/skills/rsi-memory-loop`. It does add "git-excluded, snapshotted in scratch
  artifacts", so the location is disclosed. `W12/report.md:13` lists "RAD Gate 6 Integration" as
  a headline result without that qualifier.
- `.agents/skills/` is excluded by `.git/info/exclude` line 11. `d0e2d6f` and main track 0 files
  under `.agents/`.
- The scratch snapshot contains the gate text (item 6 of the gatekeeper skill). Of the 60 worktree
  copies of the gatekeeper skill on this machine at probe time, 1 matches the snapshot hash and 1
  mentions the audit script. The global user skill mentions it 0 times. The audit worktree has no
  `.agents/` directory at all.
- The gate text points at `W12/rad_reverse_physics_audit.py`, which does not exist on main.
- So the gate is not enforced for any other session, cannot be reviewed or reverted through git,
  and has the holes of RPP-M2.

### HYG-m1 (MINOR) Stale base

- Parent of `d0e2d6f` is `9bc6a7f`. Main `35f67a9` is 4 commits ahead (2 merges, 2 docs commits)
  and touches `README.md` and `presentations/`.
- `paper2/` is byte-identical between `9bc6a7f` and `35f67a9`, so the paper2 pick is safe.
- `README.md` is edited on both sides. The three-way merge is clean. A whole-file pick of
  `d0e2d6f:README.md` would silently drop main's Campaign Visual Map v6 line (0 occurrences in
  `d0e2d6f:README.md`, 1 on main). The blueprint therefore applies a three-way patch for commit 3.
- Quarantined commit `c3c4dca` is not an ancestor of `d0e2d6f` or of `35f67a9`.

### HYG-m2 (MINOR) Partial mirror

The scratch mirror holds `decisions.tsv`, `rad_reverse_physics_audit.py`, `report.md`,
`wave12_lattice_results.json`, `wave12_reverse_physics_lattice.lean` (all hash-identical to the
commit), `figures/` and `skills_snapshot/`. Missing: `build_reverse_physics_lattice.py`,
`make_wave12_figures.py`, `test_wave12_reverse_physics_lattice.py`.

### HYG-V1 (VERIFIED_PASS) The split and the recipe work in throwaway clones

- Three branches cut from `35f67a9`: 14, 3 and 2 files; 0 paths outside the intended area on each.
- Merging the three reproduces tree `c57ccbf35e73`, identical to the three-way application of
  `d0e2d6f` onto main. The split loses nothing: 19 of 19 files.
- Paper2-only recipe: 3 files changed, 0 outside `paper2/`, `paper2/` subtree identical to
  `d0e2d6f`. The archive form and the index-only form give the same tree `cf97793bd41e`.

---

## Lead-auditor citation cross-reference (CIT-1..CIT-5)

These five findings belong to the lead auditor, who read the three sources in full. They are
reproduced here only as a cross-reference and are not counted in my severity totals. All three
sources exist with the stated authors, titles and dates.

| Lead ID | Lead severity | TeX line | What Paper II says | What the source says | My finding it bears on |
|---|---|---|---|---|---|
| CIT-1 | CRITICAL | `tex:758`, `tex:762` | Thm 11 gives an equivalence between Planck-scale quantisation and `S ≥ 0` (forcing the Moyal bracket) | Thm 11: over QSTO:H+1DOF, CL-HBAR ("hbar can be considered small"), CL-HENT ("entropy can be considered high") and CL-CST are equivalent. A classical-limit theorem with no `S ≥ 0` statement | P2V-C1 (lower half of the bound) |
| CIT-2 | CRITICAL | `tex:583` | "not BR-ORME" means relinquishing minimal rank-1 projections; Thms 7, 9 isolate an infinite-entropy instability | BR-ORME = "orthogonal states are mutually exclusive"; Thm 7 makes it equivalent to BR-BORN and BR-ENT; Thm 9 concerns EQ-MEAS / EQ-LIND / EQ-HS | P2V-C2 |
| CIT-3 | MAJOR | `tex:314` | QSTO:H is "deterministic classical state evolution with Heisenberg-picture discrete-spectrum quantization"; [B]WDQ is boost frame-covariance | QSTO:H is standard Hilbert-space QM; [B]WDQ is "measurable quantities well-defined in all frames"; no "infinite state entropy" alternative | P2V-M1 |
| CIT-4 | MAJOR | `tex:758` | Slides 67-68 conjecture that holographic quantum gravity scales with bulk volume | Slide 68: "Conjecture: quantum gravity => lower bound on DOF count"; volume additivity only for distant points; "holographic" does not appear | P2V-C1 (what is being "refuted") |
| CIT-5 | MINOR | `tex:758` | arXiv:2611.40005 supports the CL-HBAR / CL-HENT claim | A classical nonconservative variational principle; says nothing on this | P2V-C1 (decorative citation) |

Literature cited by v0.5.3 and where, for the record:

| Source | Bibliography line | Cited at | Statements resting on it |
|---|---|---|---|
| arXiv:2608.27543v2, Carcassi-Thrien-Aidala | `tex:861` | `tex:314` (Thms 3, 4, pp. 5-6), `tex:583` (Thms 7, 9, pp. 8-10), `tex:711`, `tex:758` (Thm 11, p. 12), `tex:762` | QSTO:H inconsistency and QSTO:V cure; FINENT / BR-ORME seam; CL-HBAR ⇔ CL-HENT; "lower Moyal positivity bound" |
| Aidala, Wayne State colloquium, slides 67-68 | `tex:862` | `tex:758` | The volume-law conjecture that the bound is said to replace |
| arXiv:2611.40005v1, Carcassi-Kolumban-Aidala | `tex:863` | `tex:758` | Listed alongside Thm 11 |

---

## Rebase / split blueprint

Goal: three independent branches, each one commit on top of main `35f67a9`, never touching
quarantined `c3c4dca`. Run in a standalone clone, not in a shared worktree. No command below is a
path-restore (`git checkout <commit> -- <paths>`); files are streamed with `git archive`.

```bash
BASE=35f67a9beda43ede9f3e26620517ffbb4a975e1b
SRC=d0e2d6f80f3b083569a599cc073305abb3bbe3de
OLD=9bc6a7fbeddc79f34b3a7485dac3d85b8dbda5e8
W12=exploratory/wave12_reverse_physics_postulate_lattice
C=/path/to/standalone/clone        # clean working tree

# pre-flight
git -C "$C" diff --quiet "$OLD" "$BASE" -- paper2            # must succeed: paper2/ unchanged on main
git -C "$C" merge-base --is-ancestor c3c4dca "$SRC" && echo "STOP: quarantined ancestry"

# commit 1: exploratory/wave12_reverse_physics_postulate_lattice only (14 files)
git -C "$C" switch -c research/wave12-reverse-physics-lattice-rebased "$BASE"
git -C "$C" archive "$SRC" -- "$W12" | tar -x -C "$C"
git -C "$C" add -- "$W12"
git -C "$C" commit -m "wave12: Reverse-Physics postulate lattice (exploratory only)"

# commit 2: paper2 only (3 files)  -- this is paper2_only_cherry_pick_recipe.sh
git -C "$C" switch -c paper2/v0.5.3-reverse-physics-framing "$BASE"
git -C "$C" archive "$SRC" -- paper2/README.md paper2/paper2_einstein_gravity.tex \
    paper2/paper2_einstein_gravity.pdf | tar -x -C "$C"
git -C "$C" add -- paper2/README.md paper2/paper2_einstein_gravity.tex paper2/paper2_einstein_gravity.pdf
git -C "$C" commit -m "paper2: v0.5.3 Reverse-Physics framing (paper2 only)"

# commit 3: root navigation (2 files), as a three-way patch so main's v6 map line survives
git -C "$C" switch -c docs/wave12-root-navigation "$BASE"
git -C "$C" diff "$OLD" "$SRC" -- README.md exploratory/README.md | git -C "$C" apply --3way --index
git -C "$C" commit -m "docs: Wave 12 root navigation (README.md, exploratory/README.md)"

# checks
git -C "$C" diff --name-only "$BASE" research/wave12-reverse-physics-lattice-rebased | grep -vc "^$W12/"   # 0
git -C "$C" diff --name-only "$BASE" paper2/v0.5.3-reverse-physics-framing | grep -vc '^paper2/'           # 0
git -C "$C" diff --name-only "$BASE" docs/wave12-root-navigation                                           # README.md, exploratory/README.md
git -C "$C" show docs/wave12-root-navigation:README.md | grep -c campaign_visual_map_v6                    # 1
```

Notes for whoever applies it.

- Merge order is 1, then 2, then 3. Commit 2's TeX cites a path created by commit 1; commit 3's
  README links to both and states "v0.5.3 (63p)" and "452 / 31".
- Commit 3's numbers must be recomputed if anything else lands first. On top of the Gate 0 commit
  `2e64ac6` the count is 657 / 32, not 452 / 31.
- Commit 3 must not be made by copying `d0e2d6f:README.md` whole; that drops main's v6 map line.
- The `.agents/skills` edits are not in git and are not covered by this blueprint (HYG-M2).
- Splitting fixes the hygiene. It does not fix the content: commit 1 still carries RPL-C1..C5 and
  commit 2 still carries P2V-C1, P2V-C2.

## Cherry-pick recipe verdict

**HOLD.**

`paper2_only_cherry_pick_recipe.sh` is prepared and tested, and it applies cleanly: 3 files, 0
paths outside `paper2/`, subtree identical to `d0e2d6f`. It is not recommended for use, for these
reasons.

1. Paper II v0.5.3 has two CRITICAL findings of mine (P2V-C1, P2V-C2) and two CRITICAL citation
   findings from the lead auditor (CIT-1, CIT-2). The brief's rule is APPLY only with no CRITICAL.
2. A paper2-only pick is not self-consistent on main. It leaves a cited path that does not exist
   and a "452 / 31" count that is wrong there (P2V-M3).
3. The three new passages attribute to Paper II results that live in exploratory folders or in a
   Lean file whose headline theorems are true by construction (P2V-M1, P2V-M2).

The script enforces the verdict: without `--override-hold` it prints the verdict and exits 3 with
nothing changed.

What would move this to APPLY, in my judgement:

- Remove Eq. (32) and the word "refutes", or state the bound as an assumption with `S_phys`
  defined, and reconcile it with the Type II_1 statement.
- Restore the "finite-dimensional analogue" qualifier at `tex:583` and drop "identically" and
  "precisely by relinquishing".
- Reword `tex:314` to say the defect vanishes on states with headroom and stays on the boundary
  shell, citing the exploratory source of the subsumption identity.
- Either drop Table 7 or relabel it as a conditional classification with distinct labels from
  `tex:683`, and remove the cross-regulator "Equivalent" row.
- Correct the five citation readings (CIT-1..CIT-5).
- Remove the "452 / 31" count from the manuscript, or land the lattice first and recount.

## Honest Open Limits

- **Citations were not checked by me.** I made no network call. Everything about what the three
  sources say comes from the lead auditor (CIT-1..CIT-5). I only recorded where they are cited.
- **I judged the Lean statements, not the physics behind the hypotheses.** Whether the
  Horowitz-Polchinski lock, the Myers stiffness law or the Pfaffian parity no-go are true physics
  is outside this audit. My finding is that the Lean file assumes them.
- **The II_1 lower-bound argument assumes a reading.** P2V-C1 takes `S_phys = S_max + S_II1`, the
  only reading under which Eq. (32) connects to the Type II_1 text. `S_phys` is undefined in the
  paper, so another reading may be intended. The finding that the bound is undefined and underived
  stands either way.
- **"True by construction" is a judgement about the encoding.** A different, richer predicate
  could make the same theorem names meaningful. I audited the predicate that was committed.
- **The Paper II suite was run once.** About 35 minutes in an exported tree, plus a 7-minute
  re-run of three commands in a git checkout. Counts are from those runs, parsed from logs and
  stored in `paper2_suite_run_record.json`. `test_revphys_paper2.py` checks the recorded counts and
  re-runs one script live; it does not repeat the suite. Everything else in the test file is
  recomputed live and compared with the recorded JSON (36 tests, about 55 s).
- **The uv command ran with `--offline`.** All packages resolved from the local cache. I did not
  test a cold cache.
- **Environment deviations from the README commands.** I set `MPLBACKEND=Agg` for the figure
  scripts and `OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=2`. The README's `OMP_NUM_THREADS=1` prefixes
  were kept.
- **Figures were regenerated but not inspected.** 28 regenerated figure files differ in bytes from
  the committed ones, as expected for PDF and SVG metadata. I did not compare them visually.
- **The Wave 12 figures were not audited** (`make_wave12_figures.py` and the six figure files).
- **Split blueprint: what was tested.** All three commits were built and checked twice in
  throwaway clones: once in the archive form shown above (sparse non-bare clone) and once in an
  index-only form (bare clone). Both gave merged tree `c57ccbf35e73`. Not tested: an actual
  `git merge` with a working tree, pushing, or opening PRs. The blueprint was never run in the
  shared worktree or the user's checkout.
- **Recipe guard coverage.** Tested live: HOLD exit 3, apply exit 0, existing-branch refusal,
  linked-worktree refusal, non-repository refusal, bare-without-flag refusal, unknown-flag refusal.
  The refusal for the shared audit worktree itself is a pure path comparison placed before the
  first git command; it was exercised only through a copy of the script with the path constant
  replaced, never by pointing the real script at the shared worktree.
- **A local command guard blocks path-restores.** `git checkout <commit> -- <paths>` typed directly
  is rejected by a hook on this machine, even in a throwaway clone. I did not use that form.
- **Read-only git in the shared worktree went slightly beyond the four allowed verbs.** Early in
  the audit I ran read-only `ls-tree`, `rev-parse`, `merge-base`, `check-ignore`, `cat-file`, and
  one `git branch -a --contains d0e2d6f` listing there. None of them changes a ref, the index or
  the working tree. The delivered scripts use only `show`, `log`, `diff` and `archive` in the
  shared worktree.
- **Gate-bypass list is not exhaustive.** I found three source-level bypasses and five phrasing
  bypasses. There are likely more.
- **Skill-copy counts are machine state.** "1 of 60" is the value at the final probe run (it was 1
  of 59 a few hours earlier) and will drift. The `machine_state` block of the results JSON is
  marked volatile and the tests do not pin it.
- **Throwaway clones are cloned from the user's checkout.** `git clone` reads that repository and
  writes nothing to it. Every clone has its push URL disabled and lives in a temporary directory
  that is removed afterwards.
- **The suite re-run path of the probes script is only smoke-tested.** The recorded counts were
  produced by an equivalent shell runner and parsed with `--ingest-suite-logs`. The
  `--run-paper2-suite` option runs the same commands; I exercised it on one cheap step only.
