# X24M audit of Track 24M (Link 1 nonmaximal a3 Born-dressing pilot)

Auditor: claude-opus-5.5 (cross-family; 24M was written by gpt-6.2-sol). Audited commit: 24M `6410ec9` (gate `7c62244`, controls `6f24604`, results `ecc82aa`). Base `35f67a9`. All grades below are computed by `verdict_x24m.py` from the results files; `findings.tsv` and `wave24_handoff.json` are rendered from the same computation. The audit was started in an earlier chat that stopped after commit `9984348`. It was finished here on top of that commit, and the uncommitted draft was re-audited in full before use (D20–D27).

**Verdict.** The pilot stop is real, but it is not only a data gap. The universal one-loop soft dressing makes every one of the 9 new contact columns survive C1 at order lambda ln E, the same order as the a3 response, so the route is **STRUCTURALLY-OBSTRUCTED** (scoped) whatever the missing remainder turns out to be. The pilot verdict is AMENDED to **PILOT-FAIL [N2-data; N3-structural (certified)]**. C5 v2.2 is **READY** on the N=8 MHV slice. Link 1 stays **LINK1-CONDITIONAL** (CONFIRMED). F04 is **DATA-GAP-CONFIRMED**, and the gap no longer matters for this route. The recommended next step is a ≤ 1 core-hour graviton–photon G0 gate, with the 6–12 core-hour rows run only if G0 passes; otherwise HOLD. Two-strike: **RECOMMEND-CLOSE-SCOPED** (a Gate ii decision for the user).

Tally: 0 CRITICAL / 2 MAJOR / 6 MINOR / 3 OPEN / 6 VERIFIED_PASS.

![Dressed C1 contact columns against the a3 response](figures/dressing_columns.png)

*Panel a: exact |B_j / B_a3| for the 9 new contacts, with the sign at each bar's end. Blue columns are certified independent of the unknown remainder (degree ≤ 7); orange columns (degree 8) could take an unknown shift. Grey bars show the certified range of the two degree-9 bare columns relative to the a3 ell-response over all lambda pieces and the ell window. Panel b: |S_j / S_a3| across the frozen window, with S = A_soft + ell B_soft (enclosure midpoints). Exact and certified values; there is no sampling uncertainty.*

## Findings

| ID | Grade | Finding |
|---|---|---|
| F01 | MINOR | The N1 controls reproduce exactly: −1, (313/2500, 629/20000, 0, 0), the crossed residues, 5/3. But 24M's circular zero-slice negative control returns True from a literal it supplies itself (`pilot_checks.py` lines 147–152). The audit's measured replacement does flag the circularity. |
| F02 | VERIFIED_PASS | N=8 recovery reproduces on an independent 8-corner sample, 8/8 inside the pinned enclosures. The full set of 320 was not rerun. |
| F03 | VERIFIED_PASS | The C1 pure-GR source and all 9 bare new contacts vanish exactly. Scope: bare columns only. |
| F04 | OPEN | Data gap confirmed: no verified source gives the one-loop R³-inserted single-minus finite part. The gap is moot for the route (X01). |
| F05 | VERIFIED_PASS | 24M's "unmeasured" is true, but superseded: the profiled C1 a3 response is structurally absorbed (X01). |
| F06 | VERIFIED_PASS | C5 v2.2 replays 184 records per environment with 0 mismatches. 31 adversaries (61 evaluations): 0 critical deviations, 0 crashes. |
| F07 | VERIFIED_PASS | 21 byte-only benchmark qualifications are identical with and without Git; 21 commit-backed ones are correctly lost without Git. |
| F08 | OPEN | Confirmed open: no verified source gives a scheme-valid g0 inequality (a finite-transfer analogue of BKZ (6.13)) or Standard Model coverage, and the audit derives neither. |
| F09 | MINOR | Amended: `verdict.py` was also edited after the measurements (`ecc82aa`). The edit is fail-closed and has no verdict effect. |
| X01 | MAJOR | The "N2-data" label mischaracterizes the stop. The route is structurally obstructed for any remainder data. |
| X02 | MAJOR | N3 profiles only contacts of degree ≤ 8, and degree-9 contacts enter C1 bare. 24M's counting prose asks for an error bound beyond the truncation, but no gate text or verdict code implements one. |
| X03 | MINOR | N2 inputs are hand-set booleans and the ordered gates stop at N2, so the data-independent N3 failure was never evaluated. |
| X04 | MINOR | D14 does not disclose the post-measurement `verdict.py` edit. |
| X05 | MINOR | The C5 CLI accepts a duplicated JSON key (last value wins) and returns PASS[REPLAY-BENCHMARK] (A14). |
| X06 | MINOR | The C5 harness silently overwrites duplicate record ids: 16 items in, 15 reported (A31). |
| X07 | OPEN | Gluing finds a minimal-coupling × κ₃ (a3) t13 residue ⟨13⟩²[12]²[14]²[24]² in γ⁺γ⁻h⁺h⁺, nonzero exactly. 2510.12138's Table 2 has no h⁺h⁺γ⁺γ⁻ entry. Unresolved. |
| X08 | VERIFIED_PASS | 24M hygiene reproduces: pytest, Lean, reproduce (4 modes, read-only), Arial-only figure, complete ledger. |

## 1. N2: data gap or not (F04)

**Grade: DATA-GAP-CONFIRMED.** Re-reading Dunbar, Godwin, Jehu and Perkins (1711.05526 v2, §4, Eqs. 39–55) confirms 24M's cut inventory:
- **All-plus:** Born triangles and bubbles are given. The R⁴ finite rational term is kept as a separate uncomputed piece (Eq. 47).
- **Single-minus:** only the bubble sum and the UV cancellation are given (Eqs. 50–54).

The later literature does not complete it:
- Abreu et al. (2002.12374 v2) insert R³ only as a tree-level counterterm. Their ancillary files hold tree R³ amplitudes and one-loop Einstein–Hilbert amplitudes through O(ε), not one-loop R³-inserted amplitudes.
- Fernandez–Ruhdorfer–Serra (2603.15755 v2) give the full one-loop four-photon amplitude with a graviton in the loop (Eq. D.4), but no R³-inserted one-loop amplitude.
- No cheap derivation was found. Collinear and soft limits fix the logarithms, not the rational remainder in the 24E finite-transfer scheme.

**Cost.** Obtaining the data needs a new one-loop computation of the R³-inserted all-plus and single-minus amplitudes with rational terms, by D-dimensional or numerical unitarity (as in 2002.12374). That is specialist work of order weeks, not a CPU item. Once the amplitudes exist, the conversion and one certified C1 enclosure cost about 5 core-seconds per column (measured here for the soft part).

**Why it no longer matters.** Probe 2 shows that the route fails at N3 whatever the remainder is.

## 2. The dressed-contact test

**Method.** Each frozen contact polynomial (24M `design_gate.json` counting: 7 all-plus h-type and 2 single-minus g-type) is multiplied by BKZ's universal soft factor (2103.12728 v2, Eq. F35). C1 is then applied: the k = 3 centred z⁻⁷ moment on |z| = 1 − q/2 with the signed weight P''' (P = v⁵(1 − v)⁵), on q ∈ [1/2500, 1/4]. Per lambda, each dressed column is A_soft + ell·B_soft, with ell = 2 ln E ∈ [−20, −8.5174].

**Grade: STRUCTURALLY-OBSTRUCTED (scoped).**
- All 9 bare columns vanish exactly, as do the a3 Born columns.
- All 9 dressed B coefficients are nonzero.
- Six are certified independent of the unknown remainder: h x², h xy, h x³, h y², h x²y and g (stu)². For degree ≤ 7, any remainder adds a z⁶ term of degree ≤ 8, which Φ annihilates.
- No soft zero falls inside the ell window. Every column is nonzero on every lambda piece (P1–P4).
- |B_j / B_a3| ranges over 0.0233–2.81, so the contacts enter at the same order, λ·ell, as the a3 response. Per unit a3, the a3 ell-response |λ·ell·B_a3| runs from 1.45×10⁻⁶ to 5.47×10⁻⁵ across the pieces. The full soft column, with A_soft included, runs from 1.49×10⁻⁶ to 5.52×10⁻⁵ (enclosure ends).
- Each surviving column belongs to a free contact coefficient, so the one new C1 equation is solvable for every a3. This is the null-family lemma in `lean/X24M.lean`. A remainder constant cannot cancel a column that is linear in ell with a nonzero slope over the whole window.

**Scope.** C1, and any single fixed-weight finite-IR nonmaximal four-graviton row of this class (24E ln E window, universal soft dressing).

**The degree-9 tail (X02).** Degree-9 contacts are not cancelled by C1:
- y³ gives a bare column of −632736/18798828125, which is 0.616–23.1× the a3 ell-response.
- x³y gives −10123776/18798828125, which is 9.85–370× the a3 ell-response.

24M's counting prose asks for an error bound on terms beyond the truncation, but neither the N3 gate text nor the N3 verdict code implements one. So even an N3 pass would not have been sound.

**Dimension count.**
- Isolating a3 needs at least one independent equation per surviving contact column plus one for a3. That is 10 with the universal count, or at least 7 counting only the certified columns.
- C1 supplies 1, a deficit of 9.
- At this truncation, no finite set of fixed-weight rows suffices without a bound on the d ≥ 9 contact tower. Each new row brings its own dressed contacts, and the tail enters bare.
- A route needs either ≥ 10 independent finite-IR rows with a certified tail bound, or an improved/null-constraint sum rule that kills the contact tower exactly. 2201.06602 v1 does this for four-dimensional graviton scattering, with bounds on |g3|² and g4 that are finite up to an IR logarithm log(M/m_IR).

## 3. Controls, C5 v2.2 and pre-registration

**Controls (F01–F03).** These are independent re-derivations:
- The BKZ (6.12) coefficient is −1; the factor-two control gives −2.
- The corrected column is (313/2500, 629/20000, 0, 0).
- The crossed residues at q = 1/4 cancel pairwise (k = 2: ∓40 and ∓8; k = 3: ±1920 and ±384; k = 4: ∓102400 and ∓20480).
- The local soft z⁴ coefficient is 5/3.
- All four negative controls are detected: factor two, dropped crossed pole, swapped map, circular zero-slice box.
- The circular-box control is measured, not asserted. On the exact bare rows (det C = 3251029926933/6272000000000000) every a3 solves the rows through g(a3) = C⁻¹(T − a3²c). A box of half-width 10⁻⁶ around the a3 = 0 solution 'bounds' a3² by 361225547437/26300400000000000000 for two unrelated targets T, so the bound ignores the data. 24M's own control only tests membership of a string it passes in itself (F01).
- Both pure-GR sources (F33, F34) give 0 in C1.
- The N=8 sample is 8/8 inside the pinned 24E enclosures.

**C5 v2.2 (F06, F07): READY on the N=8 MHV slice.**
- **Replays.** In both a Git clone and a Git-free archive, the 184 records replay byte-identically to 24M's committed files, with 0 mismatches.
  - Git: INVALID[PARSE] 68, UNDECIDED[UNVERIFIED] 52, PASS[REPLAY-BENCHMARK] 24, and smaller classes.
  - Archive: UNDECIDED[UNVERIFIED] 82, INVALID[PARSE] 68, PASS[REPLAY-BENCHMARK] 12.
- **Adversaries.** 31 pre-registered cases (61 environment evaluations), committed before they ran. They include:
  - a byte-only record with the right bytes and a wrong path;
  - NaN and infinite box endpoints;
  - a shift with the right length and the wrong orientation;
  - a duplicated record id.
- **Outcomes.** All 61 predictions were met: 0 critical deviations, 0 crashes. Every X24J item is fixed by a measured check:
  - four-component validation, with empty, truncated and reversed conversions giving INVALID[CONVERSION];
  - exceptions become INVALID;
  - replay_policy is reported in every result;
  - the CLI runs without Git and raises no TypeError;
  - sha-only admission is portable;
  - V02 is identical across environments.
- **Non-critical deviations.** A14 (a duplicated JSON key passes; X05) and A31 (duplicate ids are silently overwritten; X06).

**F09: MINOR (amended).**
- `verdict.py` is absent at the gate and first appears in the measurement commit `6f24604`.
- It changed again in `ecc82aa`, after the measurements: `all(checks.values())` became four named keys `is True`.
- The measurements are unchanged (same blob) and the verdict is unaffected (N2 fails under both predicates).
- The edit is fail-closed: the old predicate passes N2 on an empty check set.
- D14 discloses the late first commit but not this edit (X04).

## 4. The graviton–photon rows: unknown count and ranking

**New contacts.** Exact finite-field ranks (p = 2⁶¹ − 1, two independent point sets) at the truncation P ≤ 16 (with P ≤ 12 in brackets):

| Sector | Configurations (P ≤ 16) | Total |
|---|---|---|
| Four photons | (++++) 9, (+++−) 5, (++−−) 16 | 30 (18) |
| Mixed γγhh | A γ⁺⁺h⁺⁺ 18, B γ⁺⁺h⁻⁻ 12, C γ⁺⁺h⁺⁻ 6, D γ⁺⁻h⁺⁺ 9, E γ⁺⁻h⁺⁻ 15 | 60 (28) |

Validation: the four-photon counts at P = 4 and 6 are 2 and 3, as in 2203.08164 v2 Eq. (2.12) and Table 3.

**Other unknowns.**
- Three-point couplings: R³ even (a3) and odd, RFF even (κ₁) and odd. Two are parity-even. In D = 4 the R³ structures come in one parity-even and one parity-odd combination (1407.5597 v1, §3.2), and Eq. (3.10) there gives the minimal F² and non-minimal RFF photon structures.
- Light-spectrum inputs: the whole Standard Model is light at M_gap, so one-loop charged-particle photon amplitudes are needed; also Einstein–Maxwell graviton–photon loops (2603.15755 v2), graviton loops in γh → γh, and one common finite-transfer IR scheme.

**What the rows could bound.** The mixed rows contain no MHV g_k, so the only island coordinate they share with Link 1 is a3. a3 enters through a t13 graviton exchange in configuration D:
- The minimal vertex ⟨3P⟩⁴/⟨13⟩² glued to the R³ vertex [24]²[4P]²[P2]² gives Res = ⟨13⟩²[12]²[14]²[24]². On the branch [13] = 0, ⟨24⟩ = 0, the identity ⟨3P⟩[P2] = ⟨31⟩[12] makes this exact. It is checked by an exact rational-spinor test and by gluing mod p for 3 seeds.
- The exchange has momentum power 6, below the minimal local contact power 8 in D.
- So a3 is separable in principle, but smeared finite-IR rows leak the contact tower.

New rows can fix the 28–60 new contacts only if each brings fewer new unknowns than equations. That is the erratum 65 test, and it has not been passed yet.

**What the literature already covers.** 2203.08164 bounds the F⁴ couplings with gravity, and 2510.12138 bounds κ·κ_g and the RFF coupling κ₁. 2408.03439 matches four-photon and four-graviton coefficients but has no mixed photon–graviton amplitude, so it is context only. A new local computation would add only the a3-linear mixed-channel row. It would also give the first mixed-channel box toward erratum 60's LINK1-PASS, but not L1-d.

2510.12138's Table 2 has no h⁺h⁺γ⁺γ⁻ entry, and its caption says unlisted amplitudes involve none of its couplings (X07). If that is right, the rows carry no a3 information at all.

**Ranking.**
1. (a) The graviton–photon rows, gated by a **G0 gate** (≤ 1 core-hour, \$0, frozen before any row is computed):
   1. Fix the normalization of the minimal-coupling × κ₃ t13 residue against 2510.12138 Eqs. (2.1)–(2.4) and resolve X07. That the residue is nonzero is already exact.
   2. An exact tail-free a3 functional on the mixed rows. It must annihilate every local contact at P ≥ 8 (the whole tower), keep a3 with a certified nonzero coefficient, and use a frozen finite-IR prescription (for example 2610.19149 v2 or the 24E window).
   3. An erratum 65 count of unknowns against independent constraints, with no box derived at a3 = 0. G0 passes only if equations ≥ surviving unknowns + 1.

   If G0 passes, run the 6–12 core-hour rows.
2. (d) HOLD if G0 fails. Any of these would reopen the question:
   - G0 passes;
   - one-loop R³-inserted amplitudes with rational parts appear, together with a ≥ 10-row design with tail control;
   - L1-d-compatible amplitudes exist.
3. (c) The L1-d finite parts: blocked.
4. (b) A narrow 24M rerun: not justified, because the obstruction is structural.

**Two-strike accounting.**
- 24H (linear functional): structural rank failure, a strike.
- 24J (four rows): a design obstruction, not a strike.
- 24M (one-loop nonmaximal row): structural obstruction certified here, a second strike.

Recommendation: **RECOMMEND-CLOSE-SCOPED** for the a3 entry of L1-g. The scope is four-graviton finite-IR single-row and linear-functional routes in the 24E finite-transfer scheme. Graviton–photon routes and multi-row routes with tail control stay open. Whether 24J breaks the consecutive-track condition is part of the user's Gate ii decision.

## 5. Hygiene (X08)

All of 24M's checks were rerun in a scratch clone at `6410ec9`, and the clone stayed clean after every job.
- **pytest:** 80 passed, 0 failed, 0 skipped, 0 warnings.
- **Lean:** `lean_check.py` stdout is byte-identical to the committed status: 12 theorems, 0 warnings, axioms {propext}, 3 of 3 mutations fail.
- **reproduce.py:** passes in all four modes (default, `--archive-only`, `--figures`, `--mirror … --figures`).
- **Figure:** ArialMT only, 300 dpi.
- **CPU ledger:** 13 rows, 40.378 core-seconds, with a producing row for every committed output. Two failed first attempts (replay_archive, pytest_first) are kept as rows. 24J's A14 and A15 problems do not recur.

## Link 1

**LINK1-CONDITIONAL, CONFIRMED.** The grades are L1-a, L1-b, L1-c CERTIFIED; L1-d, L1-e, L1-f CONDITIONAL; L1-g OPEN. The structural obstruction closes one route to L1-g, not L1-g itself. Nothing here certifies L1-d or promotes a limited check into full gravitational consistency.

## Certified vs numerical

**Certified (exact or rigorous).**
- The Φ moments: Φ[q⁰] = Φ[q¹] = Φ[q²] = 0 and Φ[q³] = −632736/18798828125.
- All bare C1 columns, including the two degree-9 values.
- The B_soft values in closed form in Q[ln 2, ln 5, ln 7, ln 4999], each inside an independent arb enclosure.
- The A_soft enclosures (python-flint `acb.integral`; integral radii ≤ 7.2×10⁻¹⁴, column widths ≤ 8.7×10⁻¹³).
- The signs and nonvanishing of every dressed column on every piece and over the whole window.
- The N1 controls, including the measured circular-box control (exact det C, exact C⁻¹c and the data-independent derived bound).
- The a3 residue identity ⟨3P⟩[P2] = ⟨31⟩[12] on the t13 branch, checked by an exact rational-spinor test.
- C5 replay byte identity.
- The contact counts. These are exact finite-field ranks, with a failure probability of order 10⁻¹⁵ per point set; two sets agree.
- The Lean file:
  - Φ moments, bare columns and contact cancellation;
  - sample dressed signs for a3 and h x², under stated 40-digit bounds on ln(4999/4375);
  - unknown totals and the exchange-power inequality;
  - the null-family lemma;
  - the C5 four-interval shape rule.

  It has 15 theorems and 0 warnings, uses axioms ⊆ {propext, Classical.choice, Quot.sound}, and all 5 mutations are live.

**Numerical.**
- The float cross-check of the soft split (maximum deviation 9.6×10⁻¹⁵).
- The N=8 sample values.
- Panel b's midpoint curves.
- The mod-p gluing of the a3 residue at 3 seeds, which is probabilistic but exact per point; the analytic identity above agrees.

## Reproduction and budget

- `python3 -B reproduce.py` reruns 12 steps in a temporary copy, and every output comes out byte-identical. `--full` adds the 16 arb enclosures and the C5 audit.
- `python3 -B probe5_hygiene.py --clone DIR` repeats probe 5.
- Budget before the release checks: 333.7 core-seconds, of which probe 2 used 81.3 (cap 3600). Total cap 9000. This includes the predecessor's 83.1 core-seconds at `9984348` and its uncommitted draft runs, all kept as ledger rows. \$0 remote, no GPU, one process at a time with ≤ 2 threads.
- Every job is in `cpu_ledger.json`.

## Honest Open Limits

- **Soft dressing only.** The obstruction rests on the universal soft dressing. It is certified for the 6 columns of degree ≤ 7. The 3 columns of degree 8 could take an uncertified shift, but this does not change the grade.
- **Scope of the obstruction.** It applies to single fixed-weight finite-IR rows of this class. A multi-row design with ≥ 10 independent rows and a certified bound on the contact tail is not excluded.
- **F04 cost.** The cost estimate (weeks of specialist work) is a judgment, not a measurement.
- **X07 is unresolved.** The residue is nonzero exactly, but its normalization against 2510.12138 Eqs. (2.1)–(2.4) is not fixed, and that paper's Table 2 has no h⁺h⁺γ⁺γ⁻ entry. If that paper is right, the graviton–photon rows carry no a3 information and G0 fails at its first item.
- **Continuation.** The predecessor's draft was re-audited file by file. Its CPU stays in the ledger, and every committed output was regenerated by a metered job in this chat. Sub-second interactive checks of edited helpers were not metered (D27).
- **Unverified mixed-sector inputs.** The one-loop graviton contributions to γh → γh were not located in verified sources. The Standard Model light-spectrum inputs were listed, not computed.
- **Sampled checks.** The N=8 recovery was checked on 8 corners, not all 320.
- **Not re-read.** The three arXiv IDs that 24M carries only inside inherited 24H inputs were not re-read (not relied on).
- **Limits of the Lean file.** It does not formalize the integrals behind B, the finite-field ranks or the C5 classifier. The logarithm bounds are hypotheses.
- **No full-consistency claim.** Nothing here is a proof of gravitational consistency. The Paper I and Paper II regulators are not compared.
