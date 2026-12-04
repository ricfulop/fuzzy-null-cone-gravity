# Wave 24 Audit X24H: Track 24H (Link 1 L1-g pilot, C5 contract v2, PASS definition v2)

Auditor family: Claude (Opus 5.5). Audited: Track 24H by gpt-6.2-sol at `76e0353ab1bd88a52c881b0d0e2150e3997af03d` (gate `20c92e6`, fixtures `3e1ac64`), base `35f67a9`. Everything here is a recommendation; the orchestrator and the user decide.

## Verdict

- **H09: CONFIRMED-GENERAL** (scoped). The frozen response matrix is exactly [[0, 2], [0, 0]]. Every tree-level a₃-linear response vanishes for the whole class of dispersive functionals that BKZ's Regge bound allows (B_k, k ≥ 2, crossed poles kept). Only two escapes exist, and both lie outside that class: B₁, which needs a stronger Regge bound and an IR cutoff in D = 4, and the O(λ ln E) one-loop soft dressing.
- **C5 v2: READY on the stated slice** (verified finite-transfer and reviewed inputs on the 24E rectangle). Two hardening fixes are recommended (X02, X03). The general-deployment NOT-READY is stated with the right conditions (`c5_link3` = NOT-READY until LINK1-PASS).
- **PASS definition v2: FAITHFUL** to erratum 60, with nits (X06).
- **Link 1: LINK1-CONDITIONAL CONFIRMED.** Link 1 stays PARTIAL.
- **Next Link 1 computation: (b), the a₃-quadratic MHV pilot**, at 0.5–1 core-hour, gated by G0–G4 below. It should run before 24H's route (a).

Severity tally: CRITICAL 0, MAJOR 2, MINOR 5, OPEN 3, VERIFIED_PASS 8

All verdicts are computed in `verdict.py` from probe grades written by `reproduce.py` (erratum 51). The tests flip every grade.

## Per-finding grades

| ID | Grade | Key evidence |
|---|---|---|
| H01 | VERIFIED_PASS | Production stays LINK1-CONDITIONAL with fixture refs and with grades only. An approved registry of size 0, so only a test approval reaches LINK1-PASS. Dropping any of the 6 roles gives CONDITIONAL; 14 grade flips behave as stated |
| H02 | VERIFIED_PASS | Replayed 17 + 20 records. 24E reviewed classes 8/3/1/5 and X24E 3/2/5/10 (PASS/REJECT/UNDECIDED/INVALID) under 24H's classifier and under mine; no raw record passes; the four critical records have the amended classes; 24H's 15 adversaries pass in its own 24/24 pytest |
| H03 | VERIFIED_PASS | My own row-model rebuild gives the four half-width vectors exactly equal to 24H's. 64/64 committed vertices are inside (min slack exactly 0). The g₂ overshoot is R3 = 339.6481 against 53.1162 (excess 286.53) |
| H04 | VERIFIED_PASS | Proxy 7.223122973975274×10⁻²⁰ GeV (g₀); gaps 3.052225×10¹⁷–1.22089×10¹⁸ GeV; the v1 label held row radii r/λ_hi; there is no waveform match |
| H05 | VERIFIED_PASS | F33/K = −35/12 and F34/K = 7/4050000 at (5, −15, 10). 24 all-plus and 6 single-minus permutation checks pass on 24H's kinematics and on mine (stu = (49, −714/13, 77/13)) |
| H06 | VERIFIED_PASS | (−1, 2, −1)/(30q⁴) and (2, −4, 2)/q³ at q = 1/4 and 1/16; the residue at infinity is 0 |
| H07 | VERIFIED_PASS | Sewing residues −15625 (single and double) = −(sewn 15625). The all-line rebuild gives −10·stu·prefactor for 3 reference spinors on 2 kinematics. The scalar control f₀₀ = 1/2000, h₄,₀ = 1/1000 saturates BKZ (6.2) at k = 2 |
| H08 | VERIFIED_PASS | Pairwise minors pass and the coupled block determinant is −7/200. Nit: BKZ (4.8), (4.11)–(4.12) give positivity and pairwise Cauchy–Schwarz only; the cap B·I is 24E's x⁻³ relaxation, not BKZ (4.8) |
| H09 | MAJOR | CONFIRMED-GENERAL, scoped (probe 1) |
| H10 | OPEN | Cheap to close: about 0.1 core-hour (probe 4) |
| H11 | OPEN | Stage 2 was correctly not run under the frozen stop rule |
| H12 | OPEN | L1-d CONDITIONAL and L1-g OPEN; my own grade vector gives LINK1-CONDITIONAL |
| X01 | MAJOR | Next-computation ordering amended: an a₃-sensitive tree-level route exists through BKZ (6.11)–(6.13) and the frozen R3/R4 rows |
| X02 | MINOR | A reviewed conversion is accepted without a containment check (A08: 24H gives PASS, I give UNDECIDED) |
| X03 | MINOR | A14 and A25, E-form records just inside either edge, crash 24H's classifier (integer-string digit limit); the failure is closed |
| X04 | MINOR | Hard-coded replay attestations give class PASS to literal benchmarks, and the replay provenance path does not exist at commit 1c9930b |
| X05 | MINOR | The pilot's Stage 1 grades are literals; with a nonzero determinant the rank grade is OPEN and the label INCOMPLETE, so PILOT-PASS is unreachable |
| X06 | MINOR | The PASS definition is not digest-pinned in verdict.py. With `ARTIFACTS` emptied, CERTIFIED grades plus any contract string give LINK1-PASS; "one IR scheme" is not enforced |

## Probe 1: the rank failure (H09)

**Reproduction.** I wrote my own transcription of BKZ (3.7)–(3.8), (4.1), (4.4) and (4.13)–(4.14), checking it on two independent momentum-conserving kinematics. With it, the frozen moment pair (h fourth Taylor moment and g zeroth contour) gives [[0, 2], [0, 0]] at q = 1/4, 1/16, 1/2500 and 3/7: rank 1, determinant 0.

**Is the cancellation an artifact of the chosen pair? No, within the class.** Here is the degree-counting lemma (`rank_lemma.py`, verified exactly):

- **What carries a₃ linearly.** In BKZ's physical normalization, the a₃-linear tree terms are 10a₃·stu (h) and 2a₃·stu (2s²t²u²·g). At fixed transfer, both are polynomials of degree 2 in the dispersion variable.
- **Which kernels see them.** A low-energy arc with a rational kernel decaying like x^−(2k+1), all poles enclosed and crossed poles retained, equals minus the residue at infinity. That residue vanishes for any numerator of degree ≤ 2k − 1. So every B_k with k ≥ 2 is blind to a₃. This holds identically in s, and so for every s-derivative, for every transfer smearing (impact-parameter or improved combinations), and for both rows. The k = 2, 3, 4 identities are decided exactly at 40 points of a degree-bounded rational function.
- **Seven explicit kernels follow the rule.** These include 24H's two functionals and three random admissible kernels: the response is zero exactly when the decay is ≥ 5.
- **What BKZ uses.** BKZ (4.23) bounds one loop by t³, and (4.24) uses only k ≥ 2. B₁ needs "a more stringent Regge bound". BKZ bounds R³ through (6.11)–(6.13): (1/m² + ∂_s) of the unsubtracted f rule gives β⁺/m² − |β_R3|² ≥ 0. This is **quadratic** in a₃; the linear Jacobian at a₃ = 0 vanishes, and my exact coefficient is −1.
- **The MHV entry** carries a₃ only through |β_R3|²·su/t, again quadratically.

**Escapes (outside the class).**

- **B₁.** This gives −10a₃s (h row) and −2a₃s (g row). It is the twice-subtracted spin-2 rule. CMRS (arXiv:2102.08951, Caron-Huot, Mazáč, Rastelli, Simmons-Duffin, verified through alphaXiv) shows two things:
  - (2.24): only the spin-2 rule C₂ sees the stu contact;
  - §3.7: in D = 4 its impact-parameter form diverges logarithmically against the graviton pole, so only a leading-log bound with an IR cutoff b_max exists ((3.34)).
- **One-loop soft dressing.** The IR factor s ln(−s) + t ln(−t) + u ln(−u) of BKZ F35, multiplied by the a₃ Born term, gives an exact z⁴ coefficient of stu·L equal to 5/3. That is 50/3 per a₃ in the h row and 10/3 in the g row; a 4096-node contour confirms it to 3.9×10⁻¹³. The dressed matrix [[50/3·ε, 2], [10/3·ε, 0]] has determinant −20/3·ε, but ε is the one-loop IR strength, O(λ ln E) (inference). So route (a) can give only an O(λ ln E) a₃-linear response, and only in a scheme-dependent IR-dressed observable.

**Grade: CONFIRMED-GENERAL**, with scope: the tree-level a₃-linear response of every B_k with k ≥ 2 functional (BKZ's Regge class) is identically zero in D = 4 with crossed poles retained. No in-class linear functional was found; the code grades `linear_functional_in_class = NONE`.

**X01 (MAJOR).** The rank failure was predictable from degree counting before the pilot ran. The useful a₃-sensitive route is quadratic: the term a₃²·su/t enters the frozen 24E rows. In R1 and R2 (residue of P/s) the coefficient is exactly 0. In R3 and R4 (residue of P/s³) it is ⟨1/q⟩, Beta(3,3)-smeared, ≈ 9.95 and 39.3 (numerical). The coefficient does not depend on λ, whereas the a₃-linear dressing is suppressed by λ ln E.

## Probe 2: the C5 contract v2 and the PASS definition

**Replay.** 24H's classifier ran in a separate process on a `git archive` extraction of 76e0353 (never imported), alongside my own classifier, which I wrote from the gate text. My classifier differs in three ways:

- it encloses exp/log by bisection on 256-bit rationals;
- it uses a digest-keyed allow-list built from the pinned archives;
- it adds a containment check on conversions.

Both classifiers reproduce the claimed counts. Neither passes a raw record. The critical cases come out as: two_cutoffs_disagree INVALID, below_frozen_but_W2_safe INVALID, keyhole_zero_unsubstantiated UNDECIDED, unknown_scheme UNDECIDED.

**My 25 adversarial records (A01–A25).** They cover tampered evidence bytes, right path with wrong hash, an attested record mis-normalized in mass powers and in units, a wrong cap, an 8π rescaling, too-narrow and adequate keyhole conversions, a conversion to the wrong target, lnE and E exactly at and 10⁻²⁰–10⁻³⁰ beyond each rectangle edge, λ at and below the edge, rider fields, an extra provenance key, an equivalent rational spelling, a float λ, and missing evidence. My classifier meets every expectation. 24H's differs on exactly three records:

| Record | 24H | Audit | Reading |
|---|---|---|---|
| A08_conversion_box_too_narrow | PASS | UNDECIDED | X02: the reviewed box is taken without checking it contains submitted + shift |
| A14_E_just_inside_lower_edge | CRASH | PASS | X03: ValueError (integer-string digit limit) |
| A25_E_just_inside_upper_edge | CRASH | PASS | X03: the same at the upper edge |

No unreviewed record reaches PASS under 24H (`unreviewed_pass` = 0). A08 passes only through a synthetic reviewed admission, so it is contract-compliant: review owns the rigor. The A10/A11 exact lnE edge points pass under both classifiers (closed rectangle).

**X04.** Production replay attestations return class PASS for literal benchmarks such as 24E PC1_T6, whose T6 values erratum 60 calls a tolerance test. The scope appears only in `evidence_scope`. The replay provenance pairs commit 1c9930b with `inputs/24e/...`, which does not exist at that commit, so only the sha256 binds the evidence.

**PASS definition v2 against erratum 60.** All five erratum-60 elements map to required roles:

- spectrum: Standard Model, thresholds, IR scheme;
- normalization: conventions;
- mixed Wilson boxes: four-graviton, graviton-photon, graviton-fermion;
- one common certificate;
- L1-d CERTIFIED and a reachable SM positive control.

The seven grades L1-a…g are listed. Production cannot reach PASS: the approved registry is empty, fixture refs give CONDITIONAL, and only `_link1` with a test approval gives PASS. No production file mentions the fixtures, which were committed after the gate.

Nits (X06):

- verdict.py loads the definition without a pinned digest;
- with the role table emptied, any CERTIFIED vector plus any contract string gives LINK1-PASS (probe `empty_definition_roles_with_contract`);
- "one IR scheme" is a non-empty field, not a single-value check.

**Grade: FAITHFUL.**

## Probe 3: Wilson boxes and the map

I rebuilt the 24E row model from 24E's own certificates and re-derived the tree columns by interpolation on the contact basis. For example, R3 = (0, 2, 313/2500, 2349381/10937500). I then solved S + C·g ∈ [−r, r]/λ_hi at all four rectangle corners with the same maximal fixed-shape construction. The four half-width vectors agree exactly with 24H's. Each box is maximal: growing it by 10⁻⁶ fails. All 64 committed vertices pass, with minimum slack exactly 0 on every piece.

The archived g₂ width 5355967/31250 (171.39) at λ = 1/800, lnE = −6 gives an R3 target of 339.648079226 against the radius 1659881/31250 = 53.116.

On the map: the proxy and gap match, the v1 label was a row radius, and v2's widths are box half-widths.

## Probe 4: pilot controls and H10

All the stated controls are reproduced exactly: −35/12, 7/4050000, the residue triples, −15625, the scalar control and −7/200. H08 carries the citation nit above.

**H10 (cost of rigor).** For each piece and row, I computed the largest hard-arc magnitude per λ that keeps the pure-GR origin inside the inner set.

| Piece | Admissible per λ (rows) | 24H crude bound | Crude bound fits? |
|---|---|---|---|
| P1 | 42,446 – 136,699 | 6,883 (R1/R2) / 12,236 (R3/R4) | yes |
| P2 | 10,577 – 33,864 | same | fails on R3 |
| P3 | 2,609 – 8,155 | same | fails on R1, R3, R4 |
| P4 | 617 – 1,728 | same | fails on all rows |

My own float rebuild of the F35 gap arc matches 24H's signed integrals to 10⁻¹³. The triangle-inequality integrals are at most 11.73, which is 52× below the smallest admissible value (617.3). An interval enclosure on a few hundred sub-arcs therefore certifies the origin on every piece. Estimated cost ≤ 0.1 core-hour (estimate, not run).

## Probe 5: the next Link 1 computation

| Rank | Candidate | Cost (core-h) | Sees a₃ at tree level | Moves Link 1 | Status |
|---|---|---|---|---|---|
| 1 | (b) a₃-quadratic MHV pilot on the frozen 24E rows | 0.5–1 | yes (quadratically, R3/R4) | yes: first certified a₃ constraint toward L1-g | unblocked |
| 2 | (a) 24H: nonmaximal contacts and a₃ Born dressings | 4–8 | no (linear only at O(λ ln E)) | yes | unblocked |
| 3 | (c) graviton–photon EFT rows | 6–12 | no | yes (an erratum-60 mixed channel) | unblocked |
| 4 | (d) L1-d finite-part bound | 1–3 | no | yes | blocked until compatible amplitudes exist |

`verdict.next_computation` selects (b): the cheapest unblocked candidate that moves Link 1 and sees a₃ at tree level.

Under the 70/30 rule this is positive construction on Core Link 1. A positive outcome is a certified two-sided |a₃| bound on every λ piece, the first a₃ entry in the certified island, and it moves L1-g toward PASS. A negative outcome (no finite bound) is cheap and banks a scoped obstruction.

The pilot gate, frozen before running:

- **Freeze:** rows, q stencil, a₃² coefficients, the rank/margin rule (factor 100 × 10⁻¹⁰) and the stop rule.
- **G0:** H10 closed, with a rigorous hard-arc enclosure and the pure-GR origin inside all four pieces.
- **G1:** an exact transcription of the a₃²·su/t coefficient that reproduces BKZ (6.12)'s −1 and the bosonic-string control (6.7) inside (6.13).
- **G2:** nonzero exact a₃² coefficients in R3/R4 at the frozen q (residue 1/q) with finite smearing; R1/R2 exactly 0.
- **G3:** a₃ = 0 reproduces the archived 24E boxes and 24H's widths exactly, with N = 8 recovery as a separate control.
- **G4:** a certified |a₃| bound on every λ piece; any piece without a finite bound is reported OPEN, not PASS.

The indicative scale from the outer supports alone is |a₃| ≲ 52.7 (λ = 1/1600) to 13.2 (λ = 1/100) on R3. This is a numerical estimate, not a certificate.

## Probe 6: pre-registration and hygiene

**Timing.**

- Gate 20c92e6 at 14:35:04, fixtures 3e1ac64 at 14:44:50, final 76e0353 at 14:49:49 (−05:00), with linear parents back to 35f67a9.
- The gate holds only design_gate.json, link1_pass_definition_v2.json and verdict.py, with no result or certificate. All three are unchanged at the final commit.
- The rank rule (1/10000000000, factor 100) was frozen at the gate. The fixtures commit adds the six fixture JSON files only. The final tree has 48 files.

**Rerun of 24H in a git-archive extraction.**

- pytest: 24 passed, 0 failed, 0 skipped, 0 warnings.
- Lean 4.36: 13 theorems, 0 warnings, 0 sorry, axioms {propext, Classical.choice, Quot.sound}; 3/3 mutations rejected.
- `reproduce.py all` regenerates every committed file byte-identically.
- The figure PDF embeds ArialMT only.
- There are no third-party data files (inputs are program archives 24E/X24E/X21G).

**CPU.** 24H's "under a CPU-second" refers to its in-process pilot (0.19 s + 0.10 s). The full pytest took 4.0 CPU-s and reproduce 3.2 CPU-s.

**Verdict flips.** Production gives the documented results, and flipping each grade behaves as stated. Two wiring defects are noted as X05:

- with a nonzero determinant the rank grade is OPEN, never PASS;
- the cap/margin clause is unimplemented.

## Certified results

These are exact rational arithmetic, or Lean 4.36 `decide +kernel` with standard axioms only:

- the response matrix [[0, 2], [0, 0]] and its determinant 0;
- B_k a₃-identities for k = 1…4 in both rows, and the generic-kernel decay rule;
- residue triples, sewing −15625, all-line −10, scalar control, cap determinant −7/200;
- the dressed z⁴ coefficient 5/3 and dressed determinant −20/3·ε;
- BKZ (6.12) coefficient −1 and a₃² coefficient exactly 0 in R1/R2;
- the four Wilson boxes, 64 vertices and the g₂ overshoot excess 7163297180650686237368013/25000000000000000000000;
- the H10 admissible bounds (exact rationals);
- the C5 classifications (exact rationals with rigorous exp enclosures).

Lean: `lean/AuditX24H.lean` (9 theorems) and the generated `lean/AuditVertices.lean` (2 theorems, the exactly tight vertex constraints of P1 and P4). That makes 11 theorems, 0 warnings and 0 sorry, with no native_decide. Five live mutations are all rejected: loop residue, response f₀ entry, cap determinant, dressed coefficient, and a tight-vertex radius cut of 10⁻⁴⁰.

## Numerical results

These are floats and not certificates:

- the a₃² row coefficients 9.953 (R3) and 39.29 (R4), from 20,000-node midpoint quadrature, and the indicative |a₃| scales;
- the dressed-moment contour check (error 3.9×10⁻¹³);
- the H10 arc integrals: signed values −0.9023, −1.0306, −0.7644, −0.7123 and absolute values 8.03, 11.35, 9.39, 11.72, stable from 48 to 64 nodes at the 10⁻¹³ level;
- the dimensional proxy in GeV.

## Definition-of-Done gates

- **Gate 3 / Link 1: method only; Link 1 stays PARTIAL.** The H09 lemma replaces the trial-and-error search for an a₃-linear functional with a class-wide no-go and names the in-reach a₃-sensitive route (b). H10 is shown to be cheaply closable.
- **Link 3, C5:** C5 v2 is confirmed READY on the slice, with two hardening fixes. The Link 3 handoff stays NOT-READY until LINK1-PASS.
- **Link 4 / Gate 5:** no change. The 7.2×10⁻²⁰ GeV figure stays a proxy, and there is no derived falsifier.

## Reproduction

`python3 -B reproduce.py all` from this folder. It:

- checks the 9 input hashes against their commits;
- writes `results/*.json`;
- reruns 24H in a temporary extraction;
- compiles the Lean files with mutations;
- computes `results/verdict.json` and `wave24_handoff.json`.

Every job goes through `guard.py`: a 1-minute load check (limit 16) before launch, thread caps of 2, a 900 s timeout and a CPU ledger. The final run used 13 jobs, 11.75 child CPU-s plus 2.48 parent CPU-s, with a peak launch load of 5.12. Tests: `python3 -B -m pytest -p no:cacheprovider -W error -v`.

## Honest Open Limits

- **Lemma scope.** The H09 lemma covers tree-level a₃-linear responses of contour functionals with kernel decay ≥ 5 and enclosed crossed poles. It does not exclude:
  - a B₁-type functional under a stronger Regge assumption with an explicit IR cutoff (CMRS leading-log);
  - an a₃-linear response induced at one loop.

  The 5/3 dressed coefficient uses only the BKZ F35 IR factor. The scheme-dependent finite parts, and the identification ε ~ λ|ln E|/π, are inference, not derived.
- **The quadratic route (b) is not run.** The a₃² row coefficients (9.95, 39.3) and the |a₃| scales are float quadrature and indicative only. Whether the a₃² term enters the 24E rows with exactly the normalization assumed (8πG stripped, a₃ = β_R3/(κ/2)) must be re-derived as gate G1.
- **H10 cost** (≤ 0.1 core-hour) is an estimate from a float rebuild. The mapping from F35 to the rows is trusted from 24H's transcription, cross-checked only numerically.
- **The C5 classifier** is my own reading of the frozen gate text. Its conversion-containment rule (X02) is a proposed hardening, not part of the frozen contract. The synthetic admissions are test-only and say nothing about real Standard Model artifacts.
- **Load-rule slip.** One early ad-hoc Lean compile ran without the guard while the 1-minute load was 17.8 (above the limit of 16), for a few CPU-seconds. Every later job, including all reported results, went through the guard.
- **CPU accounting.** The final reproduction is logged in `results/cpu_ledger.json`. Development runs earlier in the session were not individually logged; by estimate they total well under 0.1 core-hour, far below the 4 core-hour cap.
- **Temporary files.** Extraction and tamper directories were left under the system temp area, because recursive deletes are disallowed. No result depends on them.
- **Figures.** No figure was produced (optional), so the Arial-only rule was checked only on 24H's figure.
