# Wave 25 Cross-Family Link 4 Audit: Track E Triad (X-E-TrackE-Triad)

**Overall Frozen-Triad Verdict: `REFUTED` (on pinned snapshot `0a3e70a` due to `P2-C01` CRITICAL DUNE channel swap; live post-fix `T2 v3` `b56a079` verified `V3_FIX_VERIFIED_PASS`).**

| Target | Builder (Family) | Audited Commit | Frozen Probe Grade | Per-Target Verdict | Post-Fix Status |
|---|---|---|---|---|---|
| **T1** Thermal Axiverse (`wave25_e_axiverse_thermal`) | `@voxel` (`gpt-6.2-sol`) | `be44c59` | `PASS_WITH_MINOR_NOTES` | `CONFIRMED_WITH_MINOR_NOTES` | Current |
| **T2** Proton E1b (`wave25-E-proton-decay`) + paired E1a (`62dece7`) | `@swift-xenon` / `@swift-cobalt` (`gpt-6-luna`) | `0a3e70a` (v2) / `62dece7` | `FAIL` | `REFUTED_ON_DUNE_CHANNEL_SWAP` | **v3 `b56a079`: `V3_FIX_VERIFIED_PASS`** |
| **T3** KK Two-Shell Torque Envelope (`wave25-E-kk-torque-envelope`) | `@calcite` (`gpt-6.2-sol`) | `31127a1` | `PASS_WITH_MINOR_NOTES` | `CONFIRMED_WITH_MINOR_NOTES` | Current |
| **P4** Pure-Init Lean 4.36.0 (`TrackETriadAudit.lean`) | `@pyrite` (`gemini-4-neon-xhigh`) | this branch | `VERIFIED_PASS` | 24 theorems, 0 warnings, 7/7 mutations rejected | Certified |
| **P5** Reproducibility, Tamper, Figure & Hygiene | `@pyrite` (`gemini-4-neon-xhigh`) | this branch | `VERIFIED_PASS` | `reproduce.py --check`, Arial-only PDF, mirror clean | Certified |

**Severity Tally:** `1 CRITICAL / 2 MAJOR / 6 MINOR / 9 VERIFIED_PASS / 3 OPEN`.
**Core Link 4 Status:** Advances cross-family verification and formalization of three Day-0 inverse-filter corridors while leaving **Gate 5 `OPEN`** (`0` vacuum applications, `0` derived Gate 5 falsifier credits, `0` new prospective conditional-test slots per Errata 32, 33, 36). Neither Paper I nor Paper II regulators are equated or touched (Erratum 8). Compute: `0` heavy jobs, `0` GPU runs, `$0` remote spend, no `git push`/PR, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`.

## Provenance and Pre-Registration

- **Auditor / Family:** `@pyrite` (`gemini-4-neon-xhigh`), strictly cross-family against `gpt-6.2-sol` (`@voxel`, `@calcite`) and `gpt-6-luna` (`@swift-xenon`, `@swift-cobalt`) per Errata 20 and 36.
- **Baseline & Quarantine:** Anchored cleanly on `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; `git merge-base --is-ancestor` exits `1` for quarantined commits `c3c4dca`, `a0a5f68`, and `417c8be` on our branch and on every audited target commit (`be44c59`, `0a3e70a`, `b56a079`, `62dece7`, `31127a1`).
- **Pre-Execution Freeze:** `design_gate.json` (SHA-256 `e9aa09274ccfe9f25afc20f2adaf52997225f761c9ed9840208654068a3f4611`), 5-class grade-driven `verdict.py`, `decisions.tsv`, `conftest.py`, and `test_gate.py` (11/11 pytest PASS `-W error`) were committed at `aa878900ca4a26dc5a1f805a8615105473ab192c` before executing any audit computation.
- **Immutability Under Live Swarm Updates:** During execution, `@swift-xenon` shipped E1b v3 (`b56a079`, archiving v2 as `design_gate_v2_frozen.json` and `handoff_v2_pre_source_audit.json`) and `@swift-cobalt` updated its E1a mirror. Extracting pinned `0a3e70a` and `62dece7` directly from git preserves 100% SHA-256 fidelity to our frozen gate, while an explicit post-fix section independently verifies v3 (`b56a079`).

## Findings Summary

| ID | Target | Severity | Finding |
|---|---|---|---|
| `P1-V01` | T1 | `VERIFIED_PASS` | All 8 mirror files match git `be44c59` and frozen SHA-256 pins byte-for-byte; `reproduce.py --check`, target pytest (`21 passed`, `-W error`), and `ActCutoff.lean` replay cleanly. |
| `P1-V02` | T1 | `VERIFIED_PASS` | All primary PDF inputs (`2503.14454v2` Eq. 32, `1808.07445v2` Table 9, `1907.04473v1` p. 41, `2410.18186v2`, `2511.09631v2`), 50-digit per-scalar yield (`0.026772117683587`), all 9 synthetic controls, all 3 ACT cutoffs (`6/7`, `5/6`, `13/14`), all 9 forecast cuts (`5/14/18`, `4/10/13`, `2/6/8`), and the `74.75%` supremum CMB-S4 power bound match independently. |
| `P1-m01` | T1 | `MINOR` | Truncated `z_95 = 1.644854` differs from exact `Phi^(-1)(0.95) = 1.6448536269514720` by `3.730e-7` (shifting CMB-S4 95%-power-at-5sigma threshold from `0.1993456088` to `0.19934562`); zero integer plateau counts flip. |
| `P1-m02` | T1 | `MINOR` | Finite-T SM entropy sensitivity: non-instantaneous `N_eff,SM = 3.044` (`+0.96%`, `0.027028/scalar`) preserves the `6`-vs-`7` ACT cutoff (`6 -> 0.16217 < 0.17 < 0.18920 <- 7`), whereas EW-crossover decoupling below `g_crit = 102.3073` (e.g., `g_*s(160 GeV) = 101.5`) raises `6` scalars to `0.17181 > 0.17`, flipping `6` scalars to `TENSION_95` (Lean-certified). |
| `P1-m03` | T1 | `MINOR` | Original `ActCutoff.lean` checks only 3 concrete `decide` inequalities (zero universal theorems) and omits figures; `evaluate()` raises raw `KeyError` on missing `groups` key and accepts vacuous empty `groups=[]` -> `WITHIN_95_SCREEN` when `remainder=0`. |
| `P2-C01` | T2 | `CRITICAL` | **DUNE primary-source channel swap in frozen E1b v2 (`0a3e70a`):** Verbatim inspection of `arXiv:2002.03005v2` §§6.1.2–6.1.3 (PDF pp. 222–223) confirms `[8.7e33, 1.1e34]` yr is **truth-level `p -> e+ pi0` (no reconstruction, CL unstated)** and `1.1e34` yr is **`n -> e- K+`**, whereas true full-simulation 90% CL **`p -> K+ nu` is `1.3e34` yr** (`30%` eff, `1` bg/Mt*yr, 2%/20% syst). Wiring `[8.7e33, 1.1e34]` into E1b's `p -> nu_bar K+` classifier actively flipped live v2 `handoff.json` control `[6.1e33, 1.0e34]` from `BELOW_DUNE_90CL_REFERENCE` to `CROSSES_OR_LIES_WITHIN_DUNE_FULL_SIMULATION_RANGE` (corroborating `@swift-krypton` `#375` and `@calcite` `#386`). **Post-fix status: CLOSED in `@swift-xenon` v3 (`b56a079`).** |
| `P2-M01` | T2 | `MAJOR` | Input-validation bypasses in frozen E1b v2 (`0a3e70a`) `proton_corridor.py`: `classify_interval(True, True, gate)` accepted Python `bool` and returned `FAIL_CURRENT_LIMIT`; `partial_width_interval_GeV` lacked `bool` and `math.isfinite` guards, accepting `True`, `inf` (`0.0`), and `NaN` (emitting non-RFC-8259 `NaN`). **Post-fix status: CLOSED in v3 (`b56a079`).** |
| `P2-M02` | T2 | `MAJOR` | E1a-vs-E1b boundary semantic contradiction in frozen v2 (`0a3e70a`): v2 classified exact threshold singleton `[5.9e33, 5.9e33]` as `FAIL_CURRENT_LIMIT` (`upper <= current`) and flipped strictness internally against Hyper-K/DUNE (`<`), conflicting with E1a `62dece7` (`at_threshold_not_excluded` under strict `upper < limit`). **Post-fix status:** v3 (`b56a079`) resolves false exclusion (`[5.9e33, 5.9e33] -> HOLD_CURRENT_LIMIT` under strict `upper < current`), while keeping `[limit, >limit]` as conservative `HOLD` (vs E1a `not_excluded`). |
| `P2-V01` | T2 | `VERIFIED_PASS` | Provenance, quarantine exclusion, pinned SHA-256 verification of v2 (`0a3e70a`) and E1a (`62dece7`), target pytest (`14 passed` on v2, `15 passed` on v3), and verbatim PDF checks of Super-K (`1408.1195`, `2010.16098`), Hyper-K (`1805.04163` Tables I & XLVIII including the erroneous printed `0.7e34` current limit; `2203.02029`), and Yoo et al. (`2111.01608` Eqs. 12–15) pass cleanly. |
| `P2-V02` | T2 | `VERIFIED_PASS` | Independent 50-digit `Decimal` arithmetic matches all 5 E1b partial-width conversions (`max_rel_err = 1.970e-16`), all 4 multipliers (`max_abs_err = 0.0`), and E1a fourth-root mass gains (`1.342674807141` and `1.428720214849`, `rel_err < 2e-16`), with positron finite-mass interference `m_e / E_e = 1.112e-3` confirmed negligible in E1a. |
| `P2-m01` | T2 | `MINOR` | Original E1b deliverable (both v2 and v3) omits figures and Lean formalizations (supplied by our P4/P5). |
| `P3-V01` | T3 | `VERIFIED_PASS` | Provenance, quarantine exclusion, git-to-mirror byte-identity (`31127a1`), target pytest (`5 passed`, `-W error`), byte-identical `results/handoff.json` replay, and transparent pre-run transcription correction (`32 um` `chi2` `272.82 -> 272.71`) all pass cleanly. |
| `P3-V02` | T3 | `VERIFIED_PASS` | Independent 50-digit `Decimal` derivation matches every `handoff.json` field (`max_abs_err = 0.0`); constructive `R^4` witnesses attain both lower/upper extrema and the sharp omitted-response budget (residuals `<= 1.71e-13`), and `30,000/30,000` random `R^5` trials have `0` violations. |
| `P3-V03` | T3 | `VERIFIED_PASS` | All 6/6 Lee Table 11.4 marginals fail the common-Gaussian identity (`HOLD` confirmed). Directional diagnosis: 6/6 are strictly one-sided (`tabulated_drop > (fitted/sigma)^2` by `+4.56%` to `+10.35%`, exact two-sided sign-test `p = 0.03125`), matching systematic/Birge `sigma`-inflation `c in [1.0226, 1.0505]`; deflating by `c` raises `delta_chi2_lower` across all 3 pairs (`32 um: 3.36 -> 3.59`, `40 um: 52.57 -> 55.85`, `50 um: 253.68 -> 270.32`), confirming `HOLD` is conservative against uncorrelated inflation. Even orthogonal templates (`cos=0`) at `32 um` give `4.203 < 6.17`. |
| `P3-m01` | T3 | `MINOR` | `envelope()` lacks arity, sign, and `bool` guards: passing 3 shells silently drops the 3rd shell in `shortest = abs(perp[0] - perp[1])` while summing all 3 in `longest` (`0.0` vs true `256/9 = 28.444`); negative `sigma` and `bool` `alpha` are also accepted (harmless on the frozen 2-shell positive-sigma gate). |
| `P3-m02` | T3 | `MINOR` | Source and results are split across two mirror folders with 0 figures and 0 Lean proofs (supplied by our P4/P5). |
| `P4-V01` | P4 | `VERIFIED_PASS` | Pure-Init Lean 4.36.0 formalization `TrackETriadAudit.lean`: 24 theorems, 0 warnings, 0 errors, 0 `sorry`, 0 `native_decide`, axioms `['Classical.choice', 'Quot.sound', 'propext']`, 7/7 live mutations rejected. |
| `P5-V01` | P5 | `VERIFIED_PASS` | `reproduce.py --check` matches all 5 JSON artifacts byte-identically; `pytest -p no:cacheprovider -W error` passes with 0 warnings, input mutations, 100% handoff-leaf tamper detection, `pdffonts` Arial-only check (`ArialMT`/`Arial-BoldMT`), and mirror `diff -r` exit 0. |

## Detailed Quantitative Verification

### T1 — Thermal Axiverse (`@voxel`, `be44c59`)

Independent 50-digit evaluation gives `Delta N_eff^(1)(106.75, 1) = 0.026772117683587382`, strictly enclosed by `@voxel`'s `[0.026772117683, 0.026772117684]`. Exact cleared-cube checks confirm every observed ACT DR6 cutoff (`0.17 -> 6/7`, `0.14 -> 5/6`, `0.36 -> 13/14`), twofold dilution reversal (`7` scalars at `D=2` give `0.074372 < 0.17`), all 9 synthetic controls, and all 9 forecast cuts (`5/14/18` for SO Nominal `sigma=0.07`, `4/10/13` for SO Goal `sigma=0.05`, `2/6/8` for historical CMB-S4 `sigma=0.03`; supremum 5-sigma power under `Delta <= 0.17` at `sigma=0.03` is `Phi(2/3) = 74.75%`). Under realistic finite-T SM thermodynamics, non-instantaneous neutrino decoupling (`N_eff,SM = 3.044`, effective `g_nu = 10.827`) increases the yield by `+0.96%` to `0.027028/scalar` while preserving the `6`-vs-`7` cutoff, whereas decoupling below the sharp critical bath entropy `g_crit(n=6, Delta=0.17) = 102.3073` (e.g., EW crossover `g_*s(160 GeV) = 101.5`) raises 6 scalars to `0.17181 > 0.17` (`TENSION_95`).

### T2 — Proton Decay E1b (`@swift-xenon`, `0a3e70a` v2 & `b56a079` v3) + Paired E1a (`@swift-cobalt`, `62dece7`)

| Primary Source (`arXiv`) | Decay Mode | Exposure | Published Limit / Sensitivity | CL | E1b v2 (`0a3e70a`) Status | E1b v3 (`b56a079`) Status |
|---|---|---|---|---|---|---|
| `1408.1195` (Super-K) | `p -> nu_bar K+` | 260 kt*yr | `5.9e33` yr | 90% CL | Verified | Verified |
| `1805.04163` Table I/XLVIII (Hyper-K) | `p -> nu_bar K+` | 1.9 Mt*yr (10y) | `3.2e34` yr | 90% CL | Verified | Verified |
| `2002.03005v2` §6.1.2 (DUNE TDR) | `p -> K+ nu` | 400 kt*yr | `1.3e34` yr (full sim+reco, 30% eff, 1 bg/Mt*yr) | 90% CL | Mislabeled "background-free" | **Fixed (primary DUNE ref)** |
| `2002.03005v2` §6.1.3 para. 1 | `n -> e- K+` | 400 kt*yr | `1.1e34` yr (0.47 eff, 15 bg/Mt*yr) | Unstated | Conflated with `p -> K+ nu` | Removed |
| `2002.03005v2` §6.1.3 para. 2 | `p -> e+ pi0` | 400 kt*yr | `[8.7e33, 1.1e34]` yr (truth-level, no reco) | Unstated | **Swapped into E1b classifier** | **Removed** |
| `2010.16098` / `1805.04163` / `2203.02029` (E1a) | `p -> e+ pi0` | 450 kt*yr / 1.9 / 3.8 Mt*yr | `2.4e34` / `7.8e34` / `1.0e35` yr | 90% / 90% / Unstated | E1a `62dece7` Verified | Verified |

All 5 E1b partial-width conversions (`max_rel_err = 1.970e-16`), E1a fourth-root scale ratios (`1.342674807141` and `1.428720214849`), and Yoo et al. (`2111.01608` Eqs. 12–15) incoherent helicity-sum rules (`|A_L|^2 + |A_R|^2`, with positron `m_e / E_e = 1.112e-3`) are independently confirmed. Our live post-fix check of `@swift-xenon`'s E1b v3 (`b56a079`) confirms `15/15` pytests pass, v2 artifacts remain archived byte-identically, `P2-C01` and `P2-M01` are closed, and `[5.9e33, 5.9e33]` now emits `HOLD_CURRENT_LIMIT`.

### T3 — KK Two-Shell Torque Envelope (`@calcite`, `31127a1`)

| Pair (`um`) | `delta_chi2_lower` | `delta_chi2_ortho (cos=0)` | `delta_chi2_upper` | Omission Budget | `R^4` Max Witness Err | `10k` MC Violations | Birge-Deflated Lower |
|---|---:|---:|---:|---:|---:|---:|---:|
| `32 / 16` | `3.359784860` | `4.203022623` | `5.046260387` | `0.000000000` | `7.06e-14` | `0` | `3.588772528` |
| `40 / 20` | `52.565041255` | `60.190402761` | `67.815764266` | `1.330655404` | `5.68e-14` | `0` | `55.845727770` |
| `50 / 25` | `253.679644319` | `303.404171353` | `353.128698388` | `6.224990898` | `1.71e-13` | `0` | `270.324669610` |

Every row of Lee (2020) Table 11.4 exhibits `tabulated_drop > (fitted/sigma)^2` (`16 um: 1.104`, `20 um: 1.087`, `25 um: 1.046`, `32 um: 1.074`, `40 um: 1.064`, `50 um: 1.064`; exact two-sided sign test `p = 0.03125`), matching systematic/Birge `sigma`-inflation factors `c in [1.0226, 1.0505]`.

## Certified vs Numerical Separation

- **Machine-Checked Pure-Init Lean 4.36.0 (`TrackETriadAudit.lean`):** 24 theorems (`0` imports, `0` warnings, `0` errors, `0` `sorry`, `0` `native_decide`, axioms subset of `{Classical.choice, Quot.sound, propext}`, `7/7` live mutations rejected):
  - *Thermal Axiverse (Thms 1–11):* universal count, dilution, and entropy monotonicity; arbitrary-list multi-group interval soundness; exact ACT DR6 `P-ACT-LB`, `P-ACT`, `Planck-LB`, 2x dilution, EW-crossover `g_*s in (101.5, 102.5)` 6-scalar flip, and all 9 SO/CMB-S4 forecast cutoffs.
  - *Proton Decay Interface (Thms 12–17):* universal width order-reversal, universal fourth-root mass scaling, exact E1a 10y/20y fourth-power brackets, Yoo incoherent helicity-sum non-negativity and `|1|^2+|-1|^2 = 2 != 0`, universal E1a-vs-E1b boundary divergence on `[L, L]`, and exact DUNE channel-swap flip of frozen control `[61, 100]`.
  - *KK Two-Shell Envelope (Thms 18–23):* universal non-negativity of `chi2_null + delta_chi2_lower`, universal 2D Cauchy-Schwarz perpendicular envelope, exact sharpness attainment at antiparallel/parallel witnesses, universal reverse-triangle-inequality soundness of the omitted-response norm budget, universal Birge variance-inflation direction theorem, and exact 3-shell arity counterexample (`0` vs `256`).
  - *Verdict Reducer (Thm 24):* 5-class reachability and strict `FAIL` dominance.
- **Numerical / Computational:** 50-digit `Decimal` transcendental powers (`(g_nu/(g_s D))^(4/3)`), `scipy.stats.norm` inverse-CDF/power evaluations, `R^4` floating-point sharpness verification, and 30,000-trial `R^5` random-orientation Monte Carlo checks.

## Audit Figure

![Wave 25 X-E Track E Triad Audit Summary](figures/xe_trackE_triad_audit_summary.png)

## Reproduction

Run from `exploratory/wave25_XE_trackE_triad_audit/` with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`:

```sh
python3 -B reproduce.py
python3 -B reproduce.py --check
pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

1. **OPEN — Zero stabilized compact vacua evaluated (Gate 5 remains OPEN):** All three audited Link 4 deliverables (and this audit) operate solely at the class-level Day-0 screen interface; zero Link 3 compactifications currently supply verified thermal reheating histories, dressed dimension-5/6 proton-decay rates, or lab-frame KK spectra with visible-matter compact overlaps.
2. **OPEN — Raw experimental likelihoods not refit:** Primary published limits and sensitivities were verified verbatim against arXiv PDFs (`2503.14454v2`, `1808.07445v2`, `1907.04473v1`, `1408.1195`, `1805.04163`, `2002.03005v2`, `2010.16098`, `2203.02029`, `2111.01608`), and Table 11.4 summaries were checked algebraically, without re-analyzing raw ACT DR6 maps, detector event MC, or Eot-Wash torsion-balance time series.
3. **OPEN — E1a/E1b/E-Schema boundary harmonization:** While `@swift-xenon` v3 (`b56a079`) closed `P2-C01` and `P2-M01` and eliminated false exclusion on `[5.9e33, 5.9e33]`, E1b v3 still classifies `[limit, >limit]` as `HOLD_CURRENT_LIMIT` whereas E1a (`62dece7`) classifies `[limit, >limit]` as `not_excluded_by_current_limit`. Downstream E-Schema (`@swift-lumen`) must record each corridor's boundary rule explicitly rather than silently collapsing them.
4. **Scope of Lean formalization:** `TrackETriadAudit.lean` certifies exact integer/rational inequalities, algebraic identities, Cauchy-Schwarz/reverse-triangle bounds, and classifier logic; continuous transcendental functions, lattice QCD hadronic form factors, and real apparatus nuisance correlations lie outside the formal proof scope.
