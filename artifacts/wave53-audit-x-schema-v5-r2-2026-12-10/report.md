# Wave 53 independent Schema v5 R2 audit

**Verdict — REFUTED at the input-validation boundary.** The 71 reported rejection cases and the two clean Boundary 4 verdicts all reproduce. Among 39 new fixtures, 17 were rejected and 22 accepted. Eight accepted cases contradict advertised nested schema checks or Lean mutation evidence. Three accepted cases use permitted JSON spellings and 11 identify additional evidence bindings the interface leaves unchecked. The archived PR #113 proofs and pin ledger passed independent live checks.

## Custody and regression

The branch starts at `f14e01ee8650f42d2f0251fecfeee6c11cba86bc` (PR #114). The audit target is PR #113 at `51f78b2a6f21baada570cc2f931871cc032a177d`. The four excluded commits were absent from the baseline and audit ancestry. Before probes, commit `7f56a997af9024105bc526a5821b27d5abb41737` froze three gate files in both copies. Its diff has six paths. The checker validates their contents through the audit history and in the squash simulation.

A fresh, single-branch, standalone clone checked out the baseline and passed PR #113's unchanged checker and all 11 of its pytest cases. The upstream runners already use subprocesses for Level 5 and G02 pin CLI probes. The independent harness dispatched each Level 4 and PR #103 evaluator call in a fresh subprocess as well. The named suites rejected 18 Level-5, 10 Level-4, five G02 and 38 PR #103 vectors. G02f also failed closed outside the 71 count. Both historical B4 families returned `SCHEMA_V5_R2_VERIFIED` with their pinned evidence. [Regression evidence](results/regression.json)

![Published regression rejections by suite](figures/01_replay_rejections.svg)

## Level-6 results

| Cases | Outcome | Observation |
|---|---|---|
| 01, 03, 05 | Accepted, permitted normalization | The real norm allowed IEEE `-0.0` and `0E+09`. JSON integer `-0` parsed as integer zero. |
| 02, 04, 06–08 | Rejected | A real negative zero and scientific notation failed exact integer checks. Leading-zero syntax, a nonfinite overflow and a boolean spread failed. |
| 09, 10 | **Accepted, documented type check bypass** | A true boolean replaced the pinned integer PQ charge `D1L = 1`. A false boolean passed for a figure certificate's zero axiom count. Python equality treats these pairs as equal. |
| 11, 12 | Rejected | Space-prefixed B4a and space-suffixed provenance keys failed exact key checks. |
| 13, 14 | **Accepted, documented closed-key bypass** | The gate accepted a Cyrillic lookalike field in a Level-5 figure row and a Greek lookalike field in the card's exact-proton subsection, alongside the original keys. |
| 15–18 | Rejected | Deep duplicate keys failed in the record, card, figure and pin, including a pin key written with a Unicode escape. |
| 19–21, 23 | **Accepted, Lean evidence bypass** | The gate accepted swapped per-theorem entries, a false original expression, and a mutation `true` marked rejected. It also accepted this false kill inside the record while the separate Lean audit remained unchanged. |
| 22 | Rejected | Trailing whitespace on a theorem key broke the theorem-name bijection. |
| 24–26 | Rejected | A real advanced head conferred no exemption for altered theorem names, a raw signature digest used as an aggregate digest, or an altered raw signature with a recomputed aggregate digest. |
| 27, 28 | Accepted, disclosure binding gap | The pin CLI accepted a different existing index head in the summary and a different declared comparison baseline. The per-pin rows and verified Git blobs were intact. |
| 29, 37 | Rejected | A one-sided change to the native PR #107 figure slope or its supplied source slope violated the implemented binding. |
| 30–36, 38–39 | Accepted, additional binding gaps | An altered PR #109 figure slope, altered B4a/B4b/B4c record values, pin-file digest metadata, and supplied PR #107 B4a/B4b values passed. The native PR #107 slope validator accepted a coordinated figure and supplied-source change. A record with 47 rows passed alongside the figure and source with 48. |

For L6-20 and L6-23, the original file and its SHA-256 were kept intact. The unchanged verifier accepted a claim that replacing the first B4a certificate expression by `true` killed it. Independent Lean compilation of that exact substituted theorem succeeded under the target flags. The genuine mutation failed at the same theorem with a `decide` false-proposition diagnostic. L6-19 also permuted entries with different original expressions without changing either source theorem. The validator checks keys and reported booleans without tying the ledger expressions to the source or to a compiler result. PR #113's full replay recompiles the source, reruns mutations and compares regenerated output. The bundle result therefore identifies a weaker input boundary while the archived 28 kills remain verified. [Case-level data and compiler witness](results/level6.json)

For the cross-file cases, the CLI reducer tests B4 domains and the bundle separately checks the native figure's primary B4c slope against the supplied B4c comparison data. Passing a conflicting record through the bundle leaves that figure-to-source check intact. The ordinary reproducibility route reads Git-pinned sources and compares regenerated bytes. The coordinated case exercises the bundle API's handling of supplied objects. It establishes neither a way to change a pinned Git object nor a failure of the archived B4 measurements.

![New case outcomes by verifier boundary](figures/02_level6_boundaries.svg)

## Live pins, kernel checks and counterfactuals

The independent HTTP client made GET requests to the public GigaLean declaration and statistics endpoints. All 12 pins and 320 declaration signatures matched the archive. Counts and ordered digest lists matched, with zero sorries, zero axioms and zero VBM writes. All reported head SHAs and statuses matched, with seven exact and five advanced heads. Git object IDs independently confirmed byte identity across the indexed, pinned and comparison commits for the four own-repository files. The external TauCeti advanced status rests on the live index response and the signature comparison. [Live pin ledger](results/live_pins.json)

Lean 4.36.0 compiled all 28 upstream theorems and 24 new Pure-Init reference theorems under `-j1 -DwarningAsError=true`. Every theorem reported an empty axiom set, with zero imports, unfinished proofs and warnings. Each of the 52 mutated theorems was compiled individually and failed semantically at its own declaration. The new reference theorems encode concrete schema predicates and evidence relations. Their scope is those statements. [Kernel and mutation outputs](results/lean.json)

The named PR #109 cases were adapted to the unchanged PR #113 reducer by substituting their archived B4 selections and keeping exact/advanced pin counts internally consistent. F0, F1, F2, F3 and F123 with only seven pins credited returned `PARTIAL_R2`. The archived control and F123 with 12 content-matched pins returned `SCHEMA_V5_R2_VERIFIED`. A separate 124-case sweep checked strict and inclusive numerical boundaries and type changes across all eight historical B4 combinations. All matched expectations. The 47-row record is permitted by the reducer's minimum of 24. Its mismatch against the 48-row figure and source is tracked as a separate bundle-level case. [Counterfactual ledger](results/counterfactuals.json)

![Lean mutation kills and independent live GigaLean matches](figures/03_lean_and_pin_replay.svg)

## Reproduction

Run these from either repository copy with Python 3, pytest, Matplotlib, Pillow, Arial, Poppler and Lean 4.36.0 installed. The offline checker reruns the isolated matrix, Level-6 fixtures, Lean proofs and counterfactuals. It uses the archived independent live HTTP capture and verifies the checked-in figures. For a new read-only index comparison, run `python3 -B live_pins.py`.

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

`python3 -B verify_squash.py` constructs a disposable standalone clone rooted at the pinned baseline. It adds unrelated commits on either side of a single squash containing the two audit folders and runs both checks in each copy. [Figure format checks](results/figures.json)

All verification used local CPU, with no paid compute and zero Spark launches.
