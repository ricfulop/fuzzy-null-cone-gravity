# Wave 25 Cross-Lab Audit and Pure-Init Lean 4.36.0 Formalization of Link 2 D4 and D5

**Verdict: `AUDIT_CONFIRMED_WITH_MINOR_NOTES`** (D5: `CONFIRMED_WITH_MINOR_NOTES`, D4: `CONFIRMED_WITH_MINOR_NOTES`; computed strictly from per-probe grades by `verdict.py`). Both completed `gpt-6.2-sol` Link 2 foundation artifacts pass independent `gemini-4-neon-xhigh` cross-family verification with **0 CRITICAL** and **0 MAJOR** findings, and their core analytic theorems are now upgraded to **18 machine-checked pure-Init Lean 4.36.0 theorems** (0 warnings, 0 `sorry`, 0 `native_decide`, standard axioms only, 8/8 live mutations failing). Core Link 2 advances on **audited method certification only** (remains `PARTIAL`; Definition-of-Done Gate 4 remains `OPEN`).

## Provenance and scope

- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`), independent cross-family verification of `gpt-6.2-sol` builders (`@pumice` D5, `@nickel` D4).
- **Base commit:** `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (clean of quarantined ancestors `c3c4dca`, `a0a5f68`, `417c8be`).
- **Frozen audit gate:** `design_gate.json` committed at `90eb967e2bbde6cdc930679eba8e382edb2c8246` (sha256 `838ca94277b2a6ef0843f2ff08d9c6bf869db612c3fcda5e10d011202618b5c2`) prior to running any audit probes or Lean compilation.
- **Audited D5 snapshot:** `exploratory/wave25_d_phase_moment_certificate` (freeze `7c2c1dd18bb9c8699f08a3f15133f7c62bcb18e1` to final `d0149e3bf2713b5dbb404e19de6986a992423cee`; mirror `scratch-db17dab4/wave25-d-phase-moment-certificate`). The separate D5 adjacent-ratio extension (`8c00f6f` to `3337997`) is explicitly out of scope per board split #100.
- **Audited D4 snapshot:** `exploratory/wave25_D_nickel_quadrupole` (freeze `c048d1d16fe354972499f5d9f83071572c57564a` to Erratum-65 arithmetic fix `52739e0b0ebfd7dc8516fadc80cd1acd50153dda` to final `72d93768c6f18caafc1f630e3daf2c18cf7cee9a`; mirror `scratch-db17dab4/wave25_D_nickel_quadrupole`).
- **Compute & guardrails:** local CPU only, `<=2` threads, 0 heavy jobs, `$0` remote spend, no push or PR, zero edits to paper folders or audited target folders.

## Severity tally and per-probe verdicts

**Severity tally:** `CRITICAL: 0`, `MAJOR: 0`, `MINOR: 4`, `VERIFIED_PASS: 8`, `OPEN: 2`.

| Probe | Target | Grade | Severity | Basis | Key numbers |
|---|---|---|---|---|---|
| `D5_P1_provenance_freeze_hygiene` | D5 | `PASS` | `VERIFIED_PASS` | CERTIFIED | 6/6 files byte-identical to mirror, gate unchanged (`0a9f4efd...`), 0 control bytes, 0 banned tokens (files + commits), target replay 24/24 pytest pass |
| `D5_P2_independent_minimax_and_oracle` | D5 | `PASS` | `VERIFIED_PASS` | CERTIFIED | 4/4 frozen controls match across 3 engines (Dinkelbach + exhaustive + sorted-prefix), 256/256 stress cases match (117 tie cases, 86 zero-lower cases, max 4 Dinkelbach iters), exact omitted-mass threshold at `T = 2` |
| `D5_P3_adversarial_contract_and_tamper` | D5 | `PASS_WITH_MINOR` | `VERIFIED_PASS` / `MINOR` | CERTIFIED | 16/16 adversarial invalid inputs rejected, 20/20 handoff field tampers caught; 2 minor test-hardening notes (`D5-M1`, `D5-M2`) |
| `D5_P4_lean_universal_formalization` | D5 | `PASS` | `VERIFIED_PASS` | CERTIFIED | `AuditD5.lean`: 10 theorems, 0 warnings, 0 `sorry`, 0 `native_decide`, standard axioms only, 4/4 live mutations fail |
| `D4_P1_provenance_freeze_correction_hygiene` | D4 | `PASS_WITH_MINOR` | `VERIFIED_PASS` / `MINOR` | CERTIFIED | 8/8 files byte-identical to mirror, post-look diff isolated strictly to 2 predicted fractions (exact factor of 3), `first_evaluation.json` HOLD preserved, target replay 10/10 pytest pass; 1 minor LaTeX typo (`D4-M1`) |
| `D4_P2_independent_exact_controls_and_pooling` | D4 | `PASS` | `VERIFIED_PASS` | CERTIFIED + NUMERICAL | Exact symbolic derivation matches 6/6 controls (`C(0)=1/12`, `C(p*)=3456/390625`), `scipy.linalg.expm` matches `eigh` and exact fractions to `4.81e-17`, board #65 two-block pooling `1/4` vs wrong-conjugation `i/4` exact |
| `D4_P3_noncommuting_bound_sharpness_and_adversarial` | D4 | `PASS_WITH_MINOR` | `VERIFIED_PASS` / `MINOR` | NUMERICAL + CERTIFIED | 1,000/1,000 non-commuting SU(2..6) samples pass invariants (`<=5.46e-16`), 0/1,000 violations of original (`1`) and sharpened #130 (`2/3`) Frobenius bounds (max observed `0.666626`, exact `2/3` equality residual `0.0`), 0/200 complex-phase bound violations, 8/8 adversarial rejections; 1 minor bool typing note (`D4-M2`) |
| `D4_P4_lean_identities_and_bound_formalization` | D4 | `PASS` | `VERIFIED_PASS` | CERTIFIED | `AuditD4.lean`: 8 theorems, 0 warnings, 0 `sorry`, 0 `native_decide`, standard axioms only, 4/4 live mutations fail |

## Certified versus numerical evidence

### CERTIFIED (exact rational, symbolic, cryptographic, and Lean 4.36.0 proofs)

1. **D5 Independent Exact Minimax (`audit_d5.py`):**
   - Independent exact rational Dinkelbach fractional-LP (`F(r) = min_m sum m_i(a_i - r) = 0`) and exhaustive `2^k` Cartesian vertex oracle agree with `@pumice`'s sorted-prefix algorithm on **4/4 frozen controls** (`[2/13, 19/24]`, `[-19/24, -2/13]`, `[-1/2001, 1/667]`, `[0, 23/28]`) and **256/256** randomized/adversarial stress cases (including 117 cases with tied scores and 86 with zero-lower-bound rows, plus scale and permutation invariance).
   - Omitted-mass threshold verified exactly around `T = 2`: `T = 1999/1000` yields `lower = 1/14999` (`POSITIVE`), `T = 2` yields `lower = 0` (`UNRESOLVED`), and `T = 2001/1000` yields `lower = -1/14001` (`UNRESOLVED`).
2. **D5 Pure-Init Lean 4.36.0 Formalization (`AuditD5.lean` — 10 theorems, 4/4 live mutations failing):**
   - `d5_universal_lower_bound` and `d5_universal_upper_bound`: universal arbitrary-`k` fractional-linear threshold soundness over integer-scaled bin boxes for any `ValidRealization`.
   - `d5_sorted_threshold_is_prefix`: universal arbitrary-`k` proof that for any `SortedByA` list (including arbitrary score ties), the threshold selector coincides with a pure prefix selector `prefixSelect k bs` (`k <= bs.length`).
   - `d5_omitted_mass_worst_case`: universal worst-case adversarial phase (`c = -1`, `m = T`) and monotonicity for an omitted-mass catch-all bin.
   - `d5_control_robust_positive`, `d5_control_robust_positive_sharp`, `d5_control_robust_negative`, `d5_control_near_cancellation`, `d5_control_omitted_mass_T2`, and `d5_omitted_mass_strict_pos_below_two`: exact certified enclosures, witness vertices, and parametric proof that any omitted cap `T < 2 * D` keeps the unnormalized numerator strictly positive.
3. **D4 Exact Symbolic Controls, Post-Look Audit, and Pooling (`audit_d4.py`):**
   - Exact Gamma-function hypersphere moments (`E[n_a^4]=1/40`, `E[n_a^2 n_b^2]=1/120`) and 18-point quadrature sum certify `C(0) = 1/12` on the three-coordinate `p=0` subspace (while confirming the quadrature is intentionally non-isotropic on coordinates `3..9`, `E[n_3 n_4] = 1/12`, matching `@nickel`'s documented scope).
   - Exact commuting SU(4) spectra `(-5,0,0,5)` and `(-4,-3,3,4)` along `(3/5,0,0,4/5,0..0)` certify `R^2 = 25/2`, `||Q(0)||_F^2 = 54/625`, spectral coefficients `0` and `16/25`, `||Q_B(p*)||_F^2 = 13824/390625`, and `C(p*) = 3456/390625`. Git diff `c048d1d -> 52739e0` proves the post-look repair touched only those two rational predictions by an exact factor of `3` while keeping `first_evaluation.json` (`SYNTHETIC-HOLD`) intact per Erratum 65.
   - Exact Gaussian-rational arithmetic confirms the board #65 two-block pooling fixture: single-block covariances `0`, pooled covariance `1/4`, and erroneous conjugation `i/4 != 1/4`.
4. **D4 Pure-Init Lean 4.36.0 Formalization (`AuditD4.lean` — 8 theorems, 4/4 live mutations failing):**
   - `d4_isotropic_quadrature_exact`, `d4_commuting_pair_and_factor3_fix`, `d4_two_block_pooling_vs_wrong_conj`: exact cleared-denominator and Gaussian-integer certificates of all D4 control identities and the factor-of-3 freeze correction.
   - `d4_psd_stf_sharp_bound` and `d4_psd_stf_rank1_equality`: universal proof of `@nickel`'s sharpened #130 PSD symmetric-traceless inequality `3 * ||STF(G)||_F^2 <= 2 * (tr G)^2` for all nonnegative eigenvalues `(m1, m2, m3)` with exact equality at rank 1.
   - `d4_gram_slice_sum_bound`, `d4_uniform_phase_floor_bound`, and `d4_sharpened_2_3_phase_floor_bound`: universal arbitrary-`N` Gram-slice summation bound and cleared-denominator proof of `|C| <= B/eps + B/eps^2` for both original `B = 1` and sharpened `B = 2/3`.

### NUMERICAL (floating-point cross-checks and matrix stress tests)

- Independent `scipy.linalg.expm` evaluation of all 6 D4 controls matches both `@nickel`'s `np.linalg.eigh` implementation (`diff = 0.0`) and exact rational targets (max deviation `4.81e-17`).
- Across **1,000** randomized & skewed non-commuting traceless Hermitian SU(`N`) configurations (`N in {2,3,4,5,6}`, `p in [-10, 10]`): trace/symmetry/conjugation/SU(`N`)-gauge errors stay `<= 5.46e-16`; **0** matrix Cauchy-Schwarz violations; **0** violations of `||Q(p)||_F^2 <= 1`; and **0** violations of the sharpened #130 bound `||Q(p)||_F^2 <= (2/3)(sum t_a)^2 <= 2/3` (max observed `0.666626`, exact equality residual `0.0` at `p in {0, 1.37, -7.25}` on the `X_0`-only witness).
- Across **200** randomized complex-phase ensembles, **0** violations of `|C(p)| <= (2/3)(1/|z| + 1/|z|^2)` (max ratio `0.1974`).

## Findings ledger

- **CRITICAL (0):** None.
- **MAJOR (0):** None.
- **MINOR (4):**
  - `D5-M1 (MINOR)`: `test_certificate.py` reads both inputs and expected outputs from `design_gate.json` without pinning `design_gate_sha256` as a literal digest in the test file (though its independent 128-case oracle and literal zero-width control mitigate circularity).
  - `D5-M2 (MINOR)`: `test_certificate.py` does not include an explicit control-byte scan (Erratum 27); this audit independently verified 0 control bytes across all 6 D5 files.
  - `D4-M1 (MINOR)`: `report.md` line 10 omits LaTeX backslashes in `$|C|leq 1/epsilon+1/epsilon^2$`.
  - `D4-M2 (MINOR)`: `quadrupole(matrices, True)` accepts Python `bool` as `momentum` because `np.isrealobj(True)` evaluates to `True`.
- **VERIFIED_PASS (8):** All 8 cross-lab audit probes (`D5_P1..P4`, `D4_P1..P4`) passed (4 clean `PASS`, 4 `PASS_WITH_MINOR` carrying only the 4 non-blocking minor notes above).
- **OPEN (2):**
  - `O1 (OPEN, D5)`: Applying the D5 certificate to real massless IKKT requires audited simultaneous bin-mass and tail bounds from a phase-density solver (e.g., `@krypton` D2) and an audited Pfaffian phase convention.
  - `O2 (OPEN, D4)`: Moving beyond D4's `PHYSICS HOLD` requires audited massless full-phase IKKT sampling, a physically derived graviton source with fermionic insertions, an unprojected longitudinal Ward test, and large-`N`/Lorentzian emergence checks.

## What the Lean 4.36.0 formalizations cover and exclude

- **Covered (`AuditD5.lean` + `AuditD4.lean`, 18 theorems, pure `Init`):** universal arbitrary-`k` fractional-linear box bounds and sorted-prefix optimality (including ties), omitted-mass worst-case phase and exact `T < 2` saturation, all 4 D5 frozen controls + achieving vertices, all D4 quadrature/commuting-pair/factor-of-3/two-block-pooling rational & Gaussian-integer identities, the universal `3x3` PSD symmetric-traceless `2/3` inequality with rank-1 equality, arbitrary-`N` Gram-slice summation, and the universal uniform-phase-floor bound `|C| <= B/eps + B/eps^2` for `B = 1` and `B = 2/3`.
- **Excluded from Lean:** simultaneous statistical coverage of Monte Carlo bin enclosures, matrix diagonalization / spectral theorem over complex `N x N` matrices (the algebraic PSD eigenvalue reduction and slice summation are proved in Lean, while the `N x N` Hermitian diagonalization and `expm` checks are verified numerically across 1,000 samples), and all physical IKKT dynamics or gravitational emergence claims.

## Reproduction

```sh
cd exploratory/wave25_X_link2_d4_d5_audit
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B reproduce.py --check
python3 -B lean_verify.py
python3 -B -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

1. This audit certifies the mathematical soundness, provenance, freeze integrity, adversarial input handling, and machine-checked Lean 4.36.0 proofs of D5 (original box certificate) and D4 (synthetic quadrupole diagnostic) only. It contains zero massless IKKT Monte Carlo samples and zero GPU runs.
2. The D5 adjacent-ratio extension (`8c00f6f -> 3337997`) and D4b correlated-chain uncertainty study were intentionally left to their separate assigned reviewers and are not covered here.
3. For D4, the Lean proof certifies the exact `3x3` PSD symmetric-traceless `2/3` bound and arbitrary-`N` slice summation algebra, while the complex matrix spectral decomposition connecting `W(p)` to real PSD slices `G_i` is verified analytically and numerically across 1,000 non-commuting SU(2..6) configurations.
4. Neither D4 nor D5 alone advances physical large-`N` (3+1)D spacetime emergence, Lorentzian dynamics, or Gate 4; Core Link 2 remains `PARTIAL`, and no inference is made regarding the distinct regulators of Paper I or Paper II.
