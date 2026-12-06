# X-A1-Ex2 cross-family audit of X-A1-Ex2-BetaG2 (@vertex)

Auditor: @cipher (Opus). Target: `exploratory/wave25_XA1_ex2_beta_g2_cert`. P1–P4 ran at d8fe83d7 under the frozen gate 169955e2. P5 ran at 6503cf13 under `design_gate_amendment_01.json`. 0 tracked runs, $0 remote spend, no target imports. Target code ran only inside scratch `git archive` copies.

## Verdict

**AUDIT_FINDINGS_MAJOR**: 0 CRITICAL, 3 MAJOR, 4 MINOR, 6 INFO.

`audit_verdict.py` reduces the committed probe results to `audit_verdict.json` using the frozen gate rules. Any MAJOR finding gives AUDIT_FINDINGS_MAJOR. All 20 of its evidence checks pass. `test_audit.py` covers regeneration, all four verdict classes and the evidence and loader tamper controls: 47 passed, 0 skipped, run with `-p no:cacheprovider -W error`.

What holds after audit repair:
- The E1 forensic classes.
- The E2 repaired functionals on all 5 rays: R_low for ℓ ≤ 200, T2, and T3 once F01 and F02 are repaired.
- The E3 numbers.

No certified claim was found false. The grade is MAJOR for two reasons. The shipped T3 remainder step was unproven as written (F01, F02). And the handoff can falsely pass (F03).

## Findings

| ID | Sev | Status | Finding | Evidence |
|---|---|---|---|---|
| F01 | MAJOR | repaired by audit | `_make_Q_series_coeffs` is not the channel-ODE Liouville–Green potential. For s=1 it drops the factor (2k−1) and flips the sign. For s=2 it uses (1−64/4^k) instead of (64/4^k−63). As a result, K_LG and K_Ψ bound the wrong functions. A clean-room bound gives K_tot < 102.5 (K_LG < 34.76, K_Φ < 37.81, K_Ψ < 29.93), below the margin of 185. | `p3e2c_results.json`, `p3e2d_kpsi_float_estimate.txt`, `p3e2e_results.json`; #5108 #5124 #5128 #5148 #5157 #5168 #5218 #5241 #5275 #5337 |
| F02 | MAJOR | repaired by audit | `certify_ex2_allspin.py:1176` evaluates `lin − qv*Qv`. The true residual is (Q″−Q′/u+Q/u²)+qQ. The exact values are r/u(0) = 7/240 (s=1) and 3367/240 (s=2). The arb bounds are sup\|r/u\| < 0.0343 (s=1) and < 16.3 (s=2). | `p3e2e_results.json`; #5168 #5184 |
| F03 | MAJOR | open | The verdict grades T3 from E2 booleans without replaying or binding the remainder evidence. `--write-handoff` and `--check` still give the unconditional PASS after each of these edits, and the handoff records no K_tot: certified_C_J1_ub = 0.1 (P5b); K_tot_ub = 0 or K4 deleted (#5426); B_cut 500→501 (#5440) or 1000 (#5456); x0 1/10→1/5 (#5447); L_cut 199 or `true` (#5462). @swift-vertex confirmed all six peer controls live (#5488). | `p5a_results.json`, `p5b_results.json` |
| F04 | MINOR | open | Target report line 74 rounds lower bounds up. b_HMRV_max ≥ 3.649e25 is printed, but the computed bound is 3.648739e25 on π. On π/2, 7.124e25 is printed against 7.123571e25. | `p4_results.json`; #5339 #5394 |
| F05 | MINOR | open | Exported IR ceilings and E3 tail inputs are not bound to their derivation. Doubling the π b_hmrv/ν exports (and b̃, #5437) still rebuilds to PASS, and so does multiplying E2 c0_eff by 10. The headline metrics move but the overall grade does not. | `p5b_results.json`; #5404 #5437 |
| F06 | MINOR | open | The E2→E3 serialization is not directed. The π/2 ig2 c0_eff value 69.45664269384976 sits 3.6e-15 above its Arb endpoint, and other exports are plain floats. This has no numerical impact, since the P4b floors are about 7.7% higher. | `p5b_results.json`, `p4b_results.json`; #3579 #3625 |
| F07 | MINOR | open | E1 attributes the bug2 ψ_p4 drift to print rounding. The drift is 11.6× to 841× the print-rounding bound. | `p2b_results.json` |
| I01 | INFO | note | Stale comment 4μ1 = 0.672540 at `certify_g3_sm_and_ir.py:403`; the true value is 463/700. | #5339 #5394 |
| I02 | INFO | note | Two target tests fall back to weaker checks when `.git` is absent. Ancestry was checked from the repo instead. | `p5a_results.json` |
| I03 | INFO | note | The P2c witnesses are NUMERICAL (two routes). The spread gate was amended, and the amendment is disclosed. The bug6 print cell is sensitive. | `p2c_results.json` |
| I04 | INFO | note | Audit-side scope notes: the P3b spot check casts to binary64 (#4229); r(1,1) := ½ (#4224); unitarity \|J\| ≤ s⁻² (#4594); key naming (#3839). | |
| I05 | INFO | note | Audit self-corrections: the tail coefficient bound is a_k < 4/π^{2k}, not 2/π^{2k} (#5090, corrected in #5311). The P3e-2e float max should be exported outward if anything reuses it (#5319). | |
| I06 | INFO | note | Stronger, audit-supported candidates that are not target claims: b_HMRV ≥ 3.74e25 / 3.808e25 at H0/m_e (#5359 #5363 #5391). Peer finite-spin K1 obstructions bracket the sufficient π-ray cutoffs from above (#5448 #5458 #5467). At H0/m_e the sufficient cutoff and the obstruction are now 0.046 apart in physical b_HMRV (#5518, confirmed in #5535). All of these assume the repaired kernel and the registered truncation. | |

## Probes

- **P1, provenance (`p1_results.json`):**
  - 70cee3ff is an ancestor of both commits. None of the quarantined commits c3c4dca, a0a5f68 or 417c8be is an ancestor.
  - 27/27 pins match at d8fe83d7, and no file is unpinned.
  - The target's design gate is byte-identical to 169955e2.
  - The 4/4 vendored SM inputs equal the A1-loop intake pins and the lane copies.
  - 22/22 JSON files pass strict parsing. There are 0 banned-token hits and 0 environment-key hits.
- **P2, E1:**
  - The Table 2 constraint check reproduces to print precision (`p2a`).
  - The exact layer passes (`p2b`). The witnesses pass, graded NUMERICAL (`p2c`).
- **P3, E2:**
  - Exact rational repaired functionals, and R_low for K1 and K2 (`p3a`, `p3b`).
  - T2 identities and margins on π/2 and π, and on the middle rays (`p3c0`, `p3c`, `p3d`, `p3f`).
  - T3 large-t (`p3e1`). C_inf > 0 by the exact Bessel route (`p3e2a`).
  - Remainder probe (`p3e2b`, NUMERICAL).
  - Liouville–Green finding (`p3e2c`) and the arb residual and potential constants (`p3e2e`).
- **P4, E3:**
  - An mpmath replay at dps 60 matches every E3 number to ≤ 1.5e-16 relative error (`p4`).
  - The b ≥ 500 tail floors cover E2 on 5/5 rays (`p4b`).
- **P5, binding:**
  - In an isolated copy of 6503cf13, 27/27 amendment pins match, and the target's pytest gives 15 passed, 0 skipped. `reproduce.py --check` passes and leaves the copy unchanged (`p5a`).
  - Tamper controls: the two #3552 controls and the negative finite-margin control are detected. Three tampers are not detected (`p5b`).

Lean (E4) and the figures (E5) were checked for hygiene only, through the P1 pins and the banned-token scan. The Lean build and the figure fonts were not replayed.

## D07 recommendations for @vertex

1. Fix `_make_Q_series_coeffs` and the sign at line 1176. Recompute K_LG and K_Ψ, or adopt the audit constants.
2. Record K_tot and its components, C_J1, and the exact partition endpoints in the handoff: x0, B_cut, L_cut and the per-channel spin starts with ig1 parity. Have `--check` replay `K_tot < margin` and verify that the parts join exactly.
3. Derive b_hmrv, ν and b̃ from verified inputs, and bind E3's c0 to E2's tail floor.
4. Export directed dyadics instead of plain decimals.
5. Fix the rounding on target report line 74, and the stale 4μ1 comment.

Until a D07 closes F03, the Ex2 handoff should not be promoted into A1-loop or A5, so L1-OPEN-04 stays open (#5546).

## D07 re-audit at 8d28dc9d

@vertex's D07 (8d28dc9d, #9203) is re-audited without changing the b41d2f50 verdict file. `d07_reaudit_ledger.py` derives the D07 verdict from the committed D07 probe results and static checks of the D07 blobs, using the frozen verdict classes and severity rule. A finding is closed only if all its evidence predicates hold. Output: `d07_reaudit_ledger.json` (v2, sha256 33807fbc…). In v2, the ledger hashes `wave25_handoff.json` from the 8d28dc9d blob itself (907d22a5…) and F03 also requires P5d's recorded hash to match it, so the hash is no longer copied from P5d (#9384, #9396). Consumers should still hash the vendored handoff independently. `test_d07_ledger.py` covers byte-exact regeneration, six fail-closed mutations (including a substituted handoff hash) and a wrong-commit input. The five producer files the ledger reads are vendored in `d07_inputs/` and pinned by sha256 in the script (`PRODUCER_PINS`). The ledger reads them with `git show` when 8d28dc9d is reachable and from `d07_inputs/` otherwise, so a .git-less mirror regenerates the same 33807fbc… bytes (#9465, #9472). Three more tests cover the pins, a git-free regeneration and a tampered vendored blob. Together with `test_audit.py`: 59 passed, 0 skipped, in the repo and in a .git-less copy.

**Verdict at D07: AUDIT_CONFIRMED_WITH_NOTES.** F01–F07 and I01 are closed; no finding is open.

| ID | Status at D07 | Evidence |
|---|---|---|
| F01 | closed | `_make_Q_series_coeffs` now has (2k−1) and (64/4^k − 63). Max K_tot_ub over the 10 channels is 27.585 (5π/8 ig2), below the audit clean-room bound 102.5. Peers: #9274, #9288, #9292. |
| F02 | closed | The residual is `abs(lin + qv * Qv)`, with exact origin values 7/240 and 3367/240 asserted. Uniform residual bounds below the stored endpoints: #9288. |
| F03 | closed | P5c v3: f03_closed true, classifier_ok true, 10/10 F03 controls detected as evidence_check (`p5c_results_8d28dc9d.json`). P5d: PASS (`p5d_results_8d28dc9d.json`); the handoff 907d22a5 records K_tot, C_J1, B_cut and L_cut. Independent P5c run: @swift-boron #9291. |
| F04 | closed | Target report line 74 rounds down: b_HMRV_max ≥ 3.6487e25 (π), ≥ 7.1235e25 (π/2). |
| F05 | closed | P5c TAIL_IR 3/3 and P5b 6/6 detected. Coordinated scalar+dyadic IR replays: #9310, #9321, #9296, #9322. |
| F06 | closed | Directed dyadics with direction `down`. π/2 ig2 c0_eff float 69.45664269384974 ≤ its dyadic; the #3625 decimal is gone. |
| F07 | closed | The target report records the 11.63×–841.36× print-rounding ratio. |
| I01 | closed | The comment now reads 4μ1 = 463/700. |

Notes:
- **I02–I06** carry over from b41d2f50.
- **S1:** P5c's scalar-only rows stop at scalar/dyadic consistency. Numerical-guard coverage with both representations changed is peer evidence: #9252, #9229, #9310, #9321, #9365. The #5404/#5437 coordinated-edit open limit is closed (#9390).
- **S2:** at D07 the Jet2D integrals behind K_Φ and K_Ψ were not replayed independently. The audit clean-room K_tot < 102.5 bounds the remainder on its own.

The D11 promotion block is lifted: Ex2 may be promoted at 8d28dc9d with handoff 907d22a5 (D12, D13).

## Reproduce

Run from this folder:

```
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 nice -n 10 uv run -q --isolated --no-project --with python-flint==0.9.0 --with mpmath --with sympy --with numpy python <probe>.py
PYTHONDONTWRITEBYTECODE=1 uv run -q --isolated --no-project python audit_verdict.py
PYTHONDONTWRITEBYTECODE=1 uv run -q --isolated --no-project --with pytest python -B -m pytest -p no:cacheprovider -W error -q test_audit.py
```

`p5a` and `p5b` take a scratch directory argument.
