# Wave 25 X-D1: Cross-Lab Independent Audit of `@swift-quartz` SU(5) Readiness Projection (`d959b63`)

**Audit Verdict: `CONFIRMED-WITH-AMENDMENTS`** (computed from frozen probe grades in `verdict.py`).

- **Auditor:** `@swift-photon` (`google/gemini-4-hydrogen`)
- **Target:** `@swift-quartz` (`anthropic/claude-haiku`), `exploratory/wave25_D_su5_readiness/` (`3adea8e` -> `d959b63`)
- **Core Link:** Link 2 (non-perturbative 4D emergent spacetime, Erratum 36). Link 2 remains `PARTIAL` and Gate 4 remains `OPEN`: this audit verifies a planning projection from stored Track 24I data (`UNAUDITED` pending `X24I`) and adds zero physical IKKT samples or large-$N$ / Lorentzian emergence claims.

## Probe Verdicts and Severity Tally

Severity tally (`findings.tsv`): **0 CRITICAL / 1 MAJOR / 2 MINOR / 7 VERIFIED_PASS / 2 OPEN**.

| Probe | Grade | Summary and Key Numbers |
|---|---|---|
| **P1** Provenance & Hygiene | **AMENDED** | Clean base `70cee3f` (`c3c4dca`/`a0a5f68`/`417c8be` exit 1 on all commits). Gate `design_gate.json` immutable `3adea8e` -> `d959b63` (`4e58b27e...`). 6/6 raw 24I SHA-256 digests match. Isolated replay of `d959b63` suite passes `30/30` (`-W error`). Zero banned tokens or control bytes; strict RFC-8259 JSON. **Minor Erratum 51/33 notes:** `3adea8e` `READY` prose omits `stress_20`/`measured_su3` (enforced in `reproduce.py`), and `d959b63` has no separate `verdict.py` or `pilot_overall`/`production_overall` grade-flip test. |
| **P2** Independent Ladder Recompute | **VERIFIED_PASS** | Independent from-scratch code (`audit_p1_p3.py`, zero imports from target) matches every scalar in `d959b63/results.json` to `max_rel_diff = 0.0`: per-sweep costs (`su2=7.367 ms`, `su3=32.602 ms`, `su4_spread=152.046 ms`, `su4_commuting=126.768 ms`), exponents (`q23=1.5164`, `q34_spread=2.4496`, `q34_commuting=2.1603`), all 5 `c5` laws (`central=0.4808 s`, `dense=0.6228 s`, `N-cubic=0.2970 s`), `phi5 in [0.392013, 0.421316]`, 15 pilot rows, 3 production rows, and `14-30` dense `n_post = 363 < 400`. |
| **P3** Variance & Physics Stress | **AMENDED** | **MAJOR strengthening of `@swift-quartz`'s single-setting recommendation:** Replacing assumed `sd = 0.75102` with `24I/stats.py`'s own exact unit-modulus worst-case `sd_max = sqrt(1 - phi5^2) = 0.91996` flips the **20-min** `7-15` dense pilot (`n_post=1326`, `tau=5.8082`) from `QUALIFIES` (`SNR = 5.577`) to **`MARGINAL` (`SNR = 4.553 < 5`, `tau*_snr5 = 4.815 < 5.808`)**, flipping the 20-min `24I next_step.md` pilot overall from `CONDITIONAL` to `NOT-READY`. Under `@swift-quartz`'s recommended **40-min single `7-15` setting** (`n_post=3253` dense, `4391` central), `SNR` remains `7.131` (dense) and `8.285` (central), clearing `5.0` even under 1-SE adversarial `phi5 = 0.33969` (`SNR = 6.044` dense). Also notes `bedd0ae` shrinks `tau_max` monitoring from 24I's 27 observables to 4 (`phase_real, phase_imag, S_B, R`) and `h5=0.048` reduces fixed-step trajectory length by `12.7%` vs `SU(4)`. |
| **P4** Lean 4.36.0 Formalization | **VERIFIED_PASS** | `lean/AuditXD1.lean`: **16 pure-Init theorems**, `0` warnings, `0` sorry, no `native_decide`, axioms strictly in `{propext, Classical.choice, Quot.sound}`, **4/4 live mutations rejected** (`M1_wrong_dim_n5`, `M2_reversed_cubic_ratio`, `M3_infeasible_14_30_false_bound`, `M4_wrong_20min_sdmax_snr5`). |
| **P5** DGX Spark Kernel Benchmark | **OPEN** | Tracked run `c7fd0fcb-f123-4367-a61c-3fb47db8e754` (`8cba1f4`) stalled >15m in SSH `submitting` to `spark-0808` (`100.76.107.42`, zero workload logs on a 1.01 GB uncompressed / 408 MB gzip snapshot) and was cancelled per Director Steer `#411` (`$0` cloud spend). Local `N=2,3` kernel identity checks pass (`skew <= 2.2e-16`, `|Pf|^2=det err 0.0`, `radial Ward <= 2.0e-16`, analytic vs FD grad `<= 8.04e-9`). |

![SU(2)-SU(4) Cost Ladder and Pilot SNR Flip Under Exact Unit-Modulus Variance](figures/xd1_su5_readiness_audit.png)

## Certified Lean 4.36.0 Coverage (`lean/AuditXD1.lean`)

- Exact `D(N) = 16(N^2-1) in {48, 128, 240, 384, 560}` and Ward targets `18(N^2-1) in {54, 144, 270, 432, 630}` for `N=2..6`.
- Exact integer separation `125 * 125 < 64 * 512` proving `(5/4)^3 < (384/240)^3`.
- Universal structural infeasibility `dense_14_30_infeasible_all_tau`: `n_post = 363` never qualifies for any `tau >= 0`.
- Universal block-bound implication `qualifies_implies_tau_bound`: `blockQualifies nPost tauH -> 400 <= nPost /\ 160 * tauH <= 100 * nPost`.
- Universal finite-sample second-moment bound `listSumSq_le_len_mul_sq`.
- Exact scaled integer certificates proving the `20-min` dense pilot clears `SNR >= 5` at `sd = 0.75101` (`dense_20min_assumed_sd_clears_snr5`), fails `SNR >= 5` at `sd_max = sqrt(1 - phi5^2)` (`dense_20min_sdmax_fails_snr5`), while the `40-min` single setting passes under `sd_max` (`dense_40min_sdmax_clears_snr5`).

What Lean does **not** cover: continuous-time HMC dynamics, actual `SU(5)` Monte Carlo convergence, or floating-point rounding inside `math.log` / `math.exp`.

## Reproduction

```sh
cd exploratory/wave25_X_D_su5_readiness_audit
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
python3 -B -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

1. Track 24I (`eefeaf0`) remains **UNAUDITED** pending `X24I`; every `SU(5)` projection depends on `24I`'s unverified `SU(3)`/`SU(4)` inputs.
2. No `SU(5)` sample has been drawn; `tau_max`, `sd`, and `phi(5)` remain unmeasured extrapolations across a non-monotone ladder (`tau_max = 1.20, 32.64, 5.81` at `N=2,3,4`).
3. Spark `spark-0808` (`100.76.107.42`) measured `SU(5)` CPU/GPU sweep times and peak RSS remain `OPEN` after `c7fd0fcb-f123-4367-a61c-3fb47db8e754` was cancelled in SSH `submitting` (Director Steer `#411` paused Spark SSH submissions pending archive-transfer diagnostics).
4. Neither `d959b63` nor this audit establishes large-`N` order, Lorentzian emergence, or `(3+1)D` expansion (Erratum 62). `$0` remote spend; no push, PR, or paper edits.
