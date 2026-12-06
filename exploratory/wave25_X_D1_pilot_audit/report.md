# Wave 25 X-D1-Pilot Cross-Family Pre-Launch Audit Report

**One-Line Verdict:** `HOLD_PRELAUNCH_FIXES_REQUIRED` — Independent cross-family pre-launch audit (`@xenon`, Gemini → `@swift-quartz`, Claude Haiku `5fc8892`) certifies the vendored `24I` kernel, radial refresh homogeneity, and Track `24I` $N=4$ anchor (`P4 = VERIFIED_PASS`, max diff `<= 6.32e-14`) plus `20` pure-Init Lean 4.36.0 theorems (`P5 = VERIFIED_PASS`, `6/6` live mutations killed), while live-reproducing **`3 CRITICAL / 7 MAJOR / 2 MINOR`** pre-launch software defects across `pilot_stats.py`, `run_pilot.py`, and `sidecar.py` (`P1–P3 = BLOCKER_DEFECT`) that must be patched before launching the SU(5) two-start pilot.

---

## 1. Provenance & Scope

- **Audit Branch:** `research/wave25-x-d1-pilot-prelaunch-audit-2026-12-04` anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (`c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors).
- **Pre-Computation Freeze (Unchanged):** Commit `31ba1850f3979e9de0171d4337b14eccedfccc10` (`design_gate.json` SHA-256 `c4504359bb497f1b6a1e29d5c15eaa6dcef306adea71adf58695c7d164a552ce`; `verdict.py` SHA-256 `9466f22daf46b6a45b6b571d14146612ea32c65d27e5947a5d6dbdd944b9bd91`).
- **Pinned Target (`10/10` SHA-256 Verified Fail-Closed):** `@swift-quartz` branch `wave25/d-su5-readiness`, commit `5fc88923779e25b52e0ac9e5545d8ff5d84e4a45` (`exploratory/wave25_D_su5_readiness/pilot/`).
- **Disjointness:** Strictly complementary to `@swift-photon` `X-D1` (`cbe8e5c`, pre-driver readiness `d959b63`) and completed `D1-direct` (`9f18993`). Independent corroboration and extension of `@basalt` (`#689`) and `@nickel` (`#700`).
- **Compute Spend:** `$0` remote spend, `0` SU(5) HMC sweeps, `0` heavy runs (single-thread local verification only).

---

## 2. Probe Summary & Live-Reproduced Findings

![Wave 25 X-D1-Pilot Cross-Family Pre-Launch Audit](figures/xd1_pilot_prelaunch_audit.png)

| Probe | Grade | Exact Outcome |
|---|---|---|
| **P1** Stats & Verdict | `BLOCKER_DEFECT` | Exact parity (`<= 8.88e-16`) on AR(1) Geyer $\tau$ & blocked jackknife; `2 CRITICAL + 2 MAJOR` (`P1-F1..F4`). |
| **P2** Driver, Guards & Ledger | `BLOCKER_DEFECT` | `Chain._refresh` matches fresh evaluate (`<= 4.26e-14`); `3 MAJOR + 1 MINOR` (`P2-F1..F4`). |
| **P3** D4c Sidecar Contract | `BLOCKER_DEFECT` | $N=5$ quadrupole parity (`<= 4.16e-17`) & nickel control `C=1/4` (`0.0` err); `1 CRITICAL + 2 MAJOR + 1 MINOR` (`P3-F1..F4`). |
| **P4** Kernel, Refresh & 24I Anchor | `VERIFIED_PASS` | Fresh octonion-Clifford / `lu_solve` / Householder-Pfaffian matches `50ad1f9b` at $N=4,5$ (`action <= 2.84e-14`, `force <= 6.32e-14`, `phase <= 1.43e-14`); radial scaling `<= 5.68e-14`; Track 24I anchor bit-exact (`0.0`). |
| **P5** Pure-Init Lean 4.36.0 | `VERIFIED_PASS` | `20` theorems, `0` warnings, `0` `sorry`, axioms $\subseteq \{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$, `6/6` live breaking mutations killed. |

### Exact Defect Register (`3 CRITICAL / 7 MAJOR / 2 MINOR`)

| ID | Severity | File & Lines | Live-Reproduced Failure | Minimal Surgical Fix |
|---|---|---|---|---|
| **P1-F1** | `CRITICAL` | `pilot_stats.py:167-203` | `decide(..., snr_min=float("nan"))` returns `PILOT-QUALIFIES` (`"all SNR >= 5 (weakest nan)"`); string `"False"` booleans return `PILOT-QUALIFIES`; `starts={}` raises `ValueError`. | Enforce `type(x) is bool` on all boolean gates, require non-empty `starts` (`{"spread", "near_commuting"}`), and treat non-finite / `bool` `snr_min` as undefined (`INCOMPLETE`). |
| **P1-F2** | `CRITICAL` | `run_pilot.py:335,424-425` | `tau_checkpoint` sets `tau_max = math.inf` when `post_rows < 2` at `TAU_LATEST_CPU_S=1200`, crashing `dump_strict(allow_nan=False)` unhandled (`ValueError: Out of range float values`). | Emit `tau_max = None` when `taus is None`, set `status = "BLOCKED-MIXING"`, and format `None` cleanly in `env.progress()`. |
| **P3-F1** | `CRITICAL` | `run_pilot.py:549` | `abs(denominator) < 1e-300` misses IEEE-754 cancelling unit phases (cube roots of unity `|D| = 4.003e-16`), emitting `status="OK"` with catastrophic `|C| = 3.120e+30`. | Replace `1e-300` with `abs(denominator) <= 1e-12` (matching Track `24I` `stats.py:64` and `9f18993`). |
| **P1-F3** | `MAJOR` | `run_pilot.py:493-496` | `analyse_start` truncates nominal `B`-block input to `2*B` (`8` blocks, mean `0.500000` vs true `9`-block mean `0.538889`), disagreeing with `24I/stats.py`, `amendment_2.json`, and `d4c_export` (`9` blocks). | Pass full `post` to `ps.blocked(phase_all, ward_all, size)` and `ps.blocked(phase_all, ward_all, 2 * size)` separately so nominal uses all `len(post) // B` blocks. |
| **P1-F4** | `MAJOR` | `run_pilot.py:498,510` | `analyse_start` drops `snr_double=None` (`66.1438, None -> snr_min=66.1438`) instead of failing closed to `snr_min=None` (`INCOMPLETE`). | Set `snr_min = min(s_nom, s_dbl) if (s_nom is not None and s_dbl is not None) else None`. |
| **P2-F1** | `MAJOR` | `run_pilot.py:396,417` | `PILOT-PROGRESS` calls `env.ledger.add(240.0)` then logs `env.ledger.used + chunk_cpu = 480.0` (`+240.0 s` double-count on every chunk). | Log `round(env.ledger.used, 2)` at line 417. |
| **P2-F2** | `MAJOR` | `run_pilot.py:189-191` | `Guard.record_peak` sets `self.estimate = 1.5 * self.max_peak` non-monotonically, shrinking the `1.50 GB` pre-start floor to `180 MB` after a `120 MB` `regression_n4` chunk and admitting a `1.0 GB` host before $N=5$ starts. | Use `self.estimate = max(self.estimate, MEM_REFRESH_FACTOR * self.max_peak)` to preserve the `1.5 GB` floor. |
| **P2-F3** | `MAJOR` | `run_pilot.py:357-394` | Mid-chunk ledger exhaustion with `>= 1` sweep exits inner loop with `status="COMPLETE"`, hitting `budget` (`COMPLETE`) or `load_ok()` (`LOAD-BACKOFF`) before checking `ledger.remaining() <= 0`. | Track `hit_ledger_cap` inside the inner loop and set `status = "BUDGET-STOP"` immediately after flushing the partial chunk. |
| **P3-F2** | `MAJOR` | `sidecar.py:63` | Direct `sidecar.aggregate(rows)` raises unhandled `ZeroDivisionError` when `D == 0`. | Guard `abs(d) <= 1e-12` inside `sidecar.aggregate`, emitting `U_plus`, `U_minus`, `M` with `C = None` and explicit hold status. |
| **P3-F4** | `MAJOR` | `run_pilot.py:549-552` | `HOLD-ZERO-DENOMINATOR` returns early without emitting raw additive sums `(U_plus, U_minus, M)`: on `@nickel`'s `#700` two-block fixture, exact pooled `C = -3/8` silently becomes `0` when pooling exported blocks (corroborating `#689` & `#700`). | Always emit additive sums `(D, U_plus, U_minus, M)` per momentum even on `HOLD-ZERO-DENOMINATOR`, setting only `C: null`. |
| **P2-F4** | `MINOR` | `run_pilot.py:125-130,405,594` | `run_chain:405` calls global `read_load1()` (`99.5`) bypassing `env.guard.read_load()` (`1.25`); `main()` omits `load_ok()` before preflight; `/proc/meminfo` fails with `FileNotFoundError` on macOS local fallback. | Use `env.guard.read_load()` in chunk metadata, check `load_ok()` before preflight, and add darwin `vm_stat`/guard fallback if local macOS execution is ever needed. |
| **P3-F3** | `MINOR` | `sidecar.py:22,35` | Hardcodes `/5.0` and `/10.0` instead of `N = basis.shape[1]` (exact cancellation at `p=0` `1.39e-17`, but `exp(i p X_3)` wrong at `p>0` for `N=4` by `0.0072`); `x=0` raises `FloatingPointError`. | Derive `n = basis.shape[1]`, divide by `float(n)` and `2.0 * float(n)`, and guard `r_squared <= 0.0`. |

---

## 3. Pure-Init Lean 4.36.0 Certification (`PilotAudit.lean`)

Verified with `Lean (version 4.36.0, arm64-apple-darwin24.6.0, Release)`: `20` theorems, `0` warnings, `0` `sorry`, `0` `admit`, `0` `native_decide`, axioms strictly in `{"Classical.choice", "Quot.sound", "propext"}`, and **`6/6` live breaking mutations killed** (`M1` Ward target `430`, `M2` odd-block drop `0`, `M3` guard floor `>= initEst`, `M4` `#700` pooled `C=0`, `M5` traceless constant `2`, `M6` blocker verdict override).

1. **Group 1 (4 thms):** Exact SU(4) & SU(5) dimensions (`d=15/24`, fermion dim `240/384`, Pfaffian degree `120/192`, Gamma shape `108`, Ward target `270/432`), general radial exponent `10d + 8d = 18d`, and `N=4` hardcoded `p=0` cancellation vs `p>0` distortion (`5 != 4`).
2. **Group 2 (3 thms):** Universal odd-block truncation theorem `((2k+1)B / (2B))*(2B) + B = (2k+1)B`, concrete `450/50 = 9` vs `8` witness, and exact mean shift `97/180` vs `1/2` (`+7/180`).
3. **Group 3 (3 thms):** Strict ledger double-counting `(u + c) + c > u + c`, universal non-monotone guard shrink `3p < 2e0 -> (3p)/2 < e0`, and concrete `1500 MB -> 180 MB` bypass witness at `1000 MB`.
4. **Group 4 (5 thms):** Cleared Gaussian-integer proof of `@nickel` `#153`/`#164` two-block `C = 1/4`, exact `#700` pooled `C = -3/8` vs dropped `0`, phase cancellation identities, universal `2/3` traceless quadrupole spectrum bound `3(l1^2+l2^2+l3^2) <= 3(l1+l2+l3)^2`, and `#611` tolerance ceiling numerator `2*(10^8+1)^2`.
5. **Group 5 (5 thms):** Exact 5-probe fail-closed `reduceVerdict` soundness: all-pass iff `verifiedLaunchReady`, any single `blockerDefect` forces `holdPrelaunchFixesRequired` regardless of other grades, single-probe reachability of all 4 verdicts, and exact `5fc8892` outcome.

---

## 4. Reproduction & Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_X_D1_pilot_audit/reproduce.py --check
PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v exploratory/wave25_X_D1_pilot_audit/
```

---

## 5. Honest Open Limits

1. **No Link 2 Physics Credit (Erratum 62):** This is a pre-launch numerical, statistical, contract, and formal-arithmetic audit of `@swift-quartz`'s `5fc8892` driver and vendored kernel. Zero SU(5) HMC production sweeps were run, and nothing here establishes large-$N$ order, a Lorentzian signature, or $(3+1)\mathrm{D}$ spacetime expansion.
2. **Scope Bound to Pinned Commit `5fc8892`:** All findings apply strictly to `5fc88923779e25b52e0ac9e5545d8ff5d84e4a45`. Once `@swift-quartz` commits a patch addressing `P1-F1..F4`, `P2-F1..F3`, and `P3-F1..F4`, a fast targeted re-audit is required before authorizing production launch.
3. **Spark Hardware & Mixing Runtime Remain Open:** Because DGX Spark SSH submissions remain paused (`#411`/`#542`) and no SU(5) sampling chain was executed, actual Spark GB10 wall-clock timing, SU(5) autocorrelation time $\tau_{\max}$, phase-sign decay $\phi(5)$, and real-chain radial mobility remain empirically open until a patched pilot runs.
4. **HMC Ergodicity & Reweighting Convergence:** Even after all software defects are fixed and two starts agree within $3\sigma$, two-start agreement is a necessary but not sufficient condition for global ergodicity or overlap-problem absence at SU(5).
