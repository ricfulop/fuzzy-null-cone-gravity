# W43-W26-1R2: input-validation patch of the W26-1R Link-3 UV gate

Track W43-W26-1R2, Wave 43, 2026-12-07. Branch `research/wave43-w26-1r2-uv-gate-patch-2026-12-07`, from base
`41c9103d4139b2107d9999b92626c6f3e0ee792d`. Task-0 freeze `496f85048193554020f7c21d2d8d6ac7bda0a798`. That commit
holds `design_gate.json` and `verdict.py` in this lane and in the mirror, and it was made before the patched gate
ran on any X26-1, X26-1R, boundary-table or fuzz case.

**Frozen verdict: PATCH_REFUTED.** One pre-registered patch check is false: `P.reverted_fix_mutants_detected`. It
is false only because mutant M3 survives the frozen rule. Every other check is true:

- 6/6 scope invariants;
- 14/15 patch checks;
- 8/8 deliverables.

The patched gate passes every behavioural test:

- X26-1 historical cases: 21/21.
- X26-1R adversarial cases: 216/216, with the expected statuses equal to X26-1R's own record.
- Fuzz: 40,606 cases with 0 mismatches.
- Boundary table: 75/75 rows.
- Inputs inside the contract: every response is byte-identical to the pinned W26-1R gate's response.
- The math path is AST-identical to the pinned gate.

So the refutation is not of the gate. It is of a prediction made in this track's own Task-0 design: that X26-1R's
probe would catch mutant M3. The section "Reverted-fix mutants" explains why it does not.

A post-freeze amendment, AMD-01 in `results/amendment_01.json`, is proposed but not accepted here. It judges M3 on
boundary row X4, which encodes the same X26-1R case. Under AMD-01 the frozen `verdict.py` gives PATCH_VERIFIED.
The frozen verdict stands unless a reviewer accepts AMD-01.

## Scope

This track changes only the input validation of `uv_eft_gate.py`. The certified bounds file is unchanged and pinned
by its SHA-256, `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`. The margins, logarithm
brackets, corridor and response format are also unchanged: all 34 frozen top-level names are AST-identical to the
pinned gate. So is the evaluator's tail of 21 statements, after exactly two `>` to `>=` flips.

The W26-1R mathematical results are inherited unchanged: C1, the C2 corridor, the M2 seams and the
SCOPED_OBSTRUCTION verdict. X26-1R verified them at `0d7f53e0`, and this track does not revisit them.

This is not a proof of full gravitational consistency. The Paper I and Paper II regulators are not equated here,
and no step of this track depends on either of them.

## The documented contract and the two boundaries

The contract comes from three sources:

- W26-1R `report.md` line 87: "Guards reject inputs above 1e150, integers above 600 bits, strings over 64
  characters, decimal exponents over 1000, and any product term at or above 1e300."
- The W26-1R gate docstring, lines 20-22: "inputs above 1e150 are rejected; every product term must stay below 1e300".
- X26-1R `report.md` lines 54-75, together with its probe `uv_probe.py`.

**Inputs keep the inclusive comparator.** The gate rejects `abs(x) > 1e150` and admits `|x| = 1e150`, as
documented. X26-1R's own case `huge_scale_ratio` (`uv_probe.py` line 83, with `M_P_GeV = M_KK = "1e150"`)
expects ADMISSIBLE. The brief's suggestion of `abs(val) >= INPUT_MAGNITUDE_MAX` would reject that valid,
in-contract input, which X26-1R's rule counts as a refutation. Mutant M4 confirms this: a `>=` input comparator
fails `huge_scale_ratio`, along with 11 boundary-table rows.

**Product terms use the strict comparator.** The gate rejects `abs(t) >= 1e300` in both the coupling guard and the
term guard, as documented. The pinned gate used `>` and so admitted terms exactly at 1e300. That covered X26-1R's
`limits_positive_exact` and `beta_squared_exact`, and the boundary table finds the same equality defect for every
other coupling and term at exactly 1e300: `g2` at -1e300, `beta2`, `f2`, `g3`, `c_hpsi`, `c_R2F2`, `c_hh` and
`c_4psi` (rows T03-T15).

W26-1R's own guard row `product_at_guard_edge` (`m1_gate_checks.py` line 548, with beta = g_3 = 1e150) expected
REJECT_SINGLE_CHANNEL, which contradicts its report line 87. The change to FAIL_CLOSED_INVALID with
`term_magnitude_guard` was pre-registered in `design_gate.json`.

## The patch

All changes are in `uv_eft_gate.py`. The full diff against the pinned gate is `results/gate_patch.diff` (+100/-10
lines).

| Change | Lines | X26-1R case |
|---|---|---|
| String length measured on the raw value, before trimming | 145-149 | `guard_trim_length` |
| Coupling and term guards use `abs(v) >= 1e300` | 496, 504 | `limits_positive_exact`, `beta_squared_exact` |
| `_short`: bounded and never raises. It reprs only exact str, int, float, bool or None values, and replaces an int above 2000 bits with `<int with N bits>` | 379-397 | `direct_oversize_units` |
| `_type_name`: reads a class name through the type's own descriptor, so no user code runs | 367-376 | hardening |
| Fail-closed wrapper: any exception becomes FAIL_CLOSED_INVALID with `internal_error:<type>` | 403-424 | hardening |
| Exact dict type test (`issubclass(type(params), dict)`) and a snapshot of the stored items through `dict.items` | 433-445 | hardening |
| Bounds parsed from the bytes that were hashed, by a local strict RFC 8259 reader; the `verdict` import is dropped | 275-278, 288 | hardening |
| Docstrings state the contract | 1-50, 403-417 | documentation |

The documented guards are unchanged:

- integers above 600 bits are rejected;
- decimal exponents with |e| > 1000 are rejected;
- non-finite floats, booleans, unknown keys and unsupported types are rejected.

## Results

| Check | Result | Record (lines) |
|---|---|---|
| X26-1 historical cases under X26-1R's probe | 21/21 (pinned gate 21/21) | `results/x26_replay.json` 4513-4532 |
| X26-1 cases under W26-1R `probe_gate.py` | 21/21 | `results/x26_replay.json` 2598 |
| X26-1R adversarial cases under X26-1R's probe | 216/216 (pinned gate 212/216) | `results/x26_replay.json` 4533-4558 |
| The four X26-1R discrepancies | 4/4 FAIL_CLOSED_INVALID | `results/x26_replay.json` 2730-2755 |
| Expected statuses equal X26-1R `results/uv.json`, in order | 237/237 | `results/x26_replay.json` 2-12 |
| Full responses to X26-1R's case lists: exceptions, internal errors | 0 of 232 evaluated | `results/x26_replay.json` 13-22 |
| In-contract X26 cases identical to the pinned gate | 205/205 | `results/x26_replay.json` 15-18 |
| W26-1R guard rows and subnormal rows | 21/21 and 8/8; in-contract 11/11 identical | `results/w26_rows.json` 2-7, 282 |
| Contract boundary table | 75/75; the pinned gate differs on 23 rows | `results/boundary_table.json` 4-42 |
| Fuzz, W26-1R generator (seed 2912061) | 20,000 cases, 0 mismatches; differential 13,646/13,646 | `results/fuzz.json` 217-244 |
| Fuzz, boundary generator (seed 4326107) | 20,000 cases, 0 mismatches; differential 6,559/6,559 | `results/fuzz.json` 2-110 |
| Fuzz, isolated `python -I -B` children (seed 4326108) | 606 cases, 0 mismatches; differential 316/316 | `results/fuzz.json` 119-205 |
| Math path AST-identical; bounds pinned; float conversions bounded | true, true, true | `results/static_checks.json` 42-46 |
| Reverted-fix mutants detected under the frozen rule | 4/5 (M3 survives) | `results/mutants.json` 2-4, 59-79 |

**How each fuzz case is judged.** Each case has an expected result from two oracles:

- `contract_oracle.py` decides validity. It is an independent reading of the documented contract that uses
  character scanning and `decimal`, and shares no code with the gate.
- For admitted inputs, W26-1R's independent margin oracle (`m1_gate_checks.Oracle`) gives the expected status and
  failed bounds, and its `corridor_ok` test checks the corridor.

Every admitted input must also give the pinned gate's response byte for byte, on a plain copy of the stored items.
A case counts as a mismatch if any of the following holds:

- the status differs from the expected status;
- the failed or undecided bounds differ;
- the corridor fails its test;
- the response is not strict JSON;
- the input is invalid and the response either has no validation errors or marks the corridor evaluated;
- an exception escapes;
- the response carries an internal error;
- the differential comparison fails.

**How the pinned gate differs on the boundary generator.** It disagrees with the contract on 3,003 of the 13,441
invalid inputs, in four groups:

| Pinned gate behaviour | Inputs |
|---|---|
| Admits a raw string of more than 64 characters | 1,397 |
| Treats a product of exactly 1e300 as in range | 1,354 |
| Raises an exception on an unrepresentable control value or key | 169 |
| Raises an exception on a container that is not a dict, or misreports one | 83 |

These are the three X26-1R classes, plus container handling. The patched gate rejects every one of them with a
structured reason.

## Reverted-fix mutants (why the frozen verdict is PATCH_REFUTED)

The design gate froze five mutants, each a copy of the patched gate with one change:

| Mutant | Change | X26-1R probe cases failed | Boundary rows failed | Frozen rule |
|---|---|---|---|---|
| M1 | term comparators `>=` back to `>` | 2 (`limits_positive_exact`, `beta_squared_exact`) | 12 | detected |
| M2 | length measured after trimming | 1 (`guard_trim_length`) | 5 | detected |
| M3 | pinned `_short` (repr, then truncate) | 0 | 6, including X4 | **not detected** |
| M4 | input comparator `>=` (over-strict) | 1 (`huge_scale_ratio`) | 11 | detected |
| M5 | no snapshot, no fail-closed wrapper | 0 | 2 (C11, C12) | detected |

The frozen rule for M3 says it must fail `direct_oversize_units` under X26-1R's probe. It does not:

1. With units = 10^5000, M3's repr raises ValueError inside the evaluator.
2. The fail-closed wrapper, which M3 keeps, turns that error into FAIL_CLOSED_INVALID with `internal_error:ValueError`.
3. X26-1R's probe compares only the status and the corridor flags, so it marks the case passed.

The fix of the X26-1R discrepancy therefore has two independent layers, and reverting one of them does not bring
the discrepancy back.

The frozen boundary row X4 does catch M3: it requires the error code `invalid_units:<int with 16610 bits>` and no
internal error. So do the full-response checks of the replay and the fuzz. The frozen files are not modified.
AMD-01 records the observation, the proposed rule, and the evaluation under it.

## Lean certificate

`lean/W43_UV_Gate_Guards.lean` is generated by `make_lean.py` and checked by `lean_verify.py`, with the record in
`results/lean.json`. It is pure Init, built with Lean 4.36.0 using `lean -j1`.

It proves 31 theorems with 0 warnings and 0 sorry. The axioms used are a subset of {propext}: 28 theorems use no
axioms and three use propext. The theorems establish that:

- the term guard rejects exactly 10^300, the X26-1R products and beta^2 at beta = 10^150, while the pinned `<=`
  guard admitted them;
- the input guard admits exactly 10^150, which is X26-1R's `huge_scale_ratio`;
- the raw length guard rejects X26-1R's 65-space string, which the pinned trimmed guard admitted, and is at least
  as strict as the trimmed guard for every string (a universal theorem over code-point lists, with Python's
  `str.isspace` set written out);
- the length limit is tight at 64/65;
- every integer below 2^2000 has at most 603 decimal digits, below CPython's smallest configurable int-to-str limit
  of 640;
- the exponent guard is tight at 1000/1001;
- the largest margin cannot overflow a double.

Eleven semantic mutants are each rejected by Lean: the guard comparators, the limits, the X26-1R string, the
whitespace set, the digit bound and the float bound.

## Tests, reproduction, figure, hygiene, mirror

- **Tests.** `python -B -m pytest -W error -p no:cacheprovider -q tests` gives 43 passed, with 0 failed, 0 errors,
  0 warnings and 0 skipped (`results/pytest.json`).
- **Reproduction.** `reproduce.py --check` gives 21/21 checks. It re-runs every generator in check mode and compares
  bytes, re-runs the pytest suite, and recomputes the scope invariants, patch checks, deliverables, verdict, manifest
  and mirror comparison. `reproduce.py --full` also reruns the fuzz and compares it byte for byte.
- **Figure.** The figure is `figures/uv_gate_patch.pdf` (fonts ArialMT and Arial-BoldMT only) and
  `figures/uv_gate_patch.png` (300 dpi), and the PNG was inspected visually (`results/visual_inspection.json`).
  It has four panels:
  - the replay, pinned against patched;
  - the boundary table by clause;
  - the fuzz by generator and family;
  - the reverted-fix mutants.

  ![UV gate patch: replay, boundary table, fuzz and reverted-fix mutants](figures/uv_gate_patch.png)
- **Hygiene.** `results/hygiene.json` is clean. It covers the banned token in paths, bytes and decoded PDF
  streams, host paths, strict JSON, internal tooling names in the prose, and bytecode in this lane, its mirror and
  the two read-only lanes. Each PDF stream is decoded through its own `/Filter` entry only, and a stream that
  cannot be decoded counts as a finding. An earlier version of the scanner read a font descriptor's `/Flags` as
  the `/Fl` filter and crashed. The test `test_pdf_stream_decoder_reads_only_each_streams_own_filter` covers
  that case.
- **Mirror.** `artifacts/wave43-w26-1r2-uv-gate-patch-2026-12-07/` is a byte-identical copy of this lane, and
  `diff -r` is empty.
- **Compute.** Everything ran on local CPU with one thread and `lean -j1`. Remote and GPU spend is $0.

## Honest Open Limits

1. **The frozen verdict is PATCH_REFUTED.** The cause is a design error made at Task-0. The design predicted that
   X26-1R's status-only probe would catch the reverted `_short` fix, without allowing for the fail-closed wrapper
   in the same patch. AMD-01 is a post-freeze proposal and has not been accepted. A reviewer may reject it, and
   then the frozen verdict stands.
2. **The input boundary is read as inclusive** (|x| = 1e150 admitted), from W26-1R `report.md` line 87, the gate
   docstring and X26-1R's `huge_scale_ratio`. If the parent intends an exclusive input boundary, that is a change
   of contract: it would also change X26-1R's expected status for `huge_scale_ratio`.
3. **The validity oracle is this track's own reading of the documented contract.** The margin oracle is W26-1R's,
   which X26-1R audited. A shared misreading of the contract by the gate and an oracle would not show up as a
   mismatch. The boundary table and the X26-1R expectations pin the readings that matter.
4. **The fuzz is seeded sampling, not an exhaustive search.** It is aimed at the documented boundaries. The Lean
   certificate covers the guard arithmetic and the string model, not the Python code itself; there is no verified
   extraction.
5. **Some reason strings change for values that cannot be represented.** For example, the gate now reports
   `invalid_units:<int with 16610 bits>` and `unknown_key:<RaisingObject>` where the pinned gate raised. Responses
   to in-contract inputs are byte-identical to the pinned gate's.
6. **W26-1R's guard row `product_at_guard_edge` changes its expected status**, as pre-registered, because its old
   expectation contradicted W26-1R's own documented contract.
7. **Nothing here revisits W26-1R's mathematics, its corridor or its SCOPED_OBSTRUCTION verdict.**
   This is not a proof of full gravitational consistency.
   The patch does not touch either paper's regulator and equates no regulators.

## Reproduce

From this directory, with python-flint 0.9.0, sympy, mpmath, numpy, scipy, matplotlib and pytest installed (the
runs here used an offline `uv` environment with exactly these packages, plus Lean 4.36.0):

```
python -B reproduce.py --check
python -B reproduce.py --full
```

The generators can also be run one at a time:

```
static_checks.py
boundary_table.py
replay_x26.py
w26_rows.py
fuzz_gate.py
mutants.py
make_lean.py
lean_verify.py
make_figures.py
figure_check.py
hygiene.py
finalize.py
```

Each accepts `--check`, except `fuzz_gate.py` and `finalize.py`.
