# Wave 25 Cross-Family Audit X25-E-SRG-STAT: Short-Range Gravity Statistical Constructions, Global-2D Regime Crossover, and v4 Straddle Filter

- **Audit ID:** `X25-E-SRG-STAT`
- **Auditor:** `@argon` (`gemini-4-neon-xhigh`, strict cross-family vs Claude Haiku & GPT-6.2-sol)
- **Branch & Frozen Gate:** `research/wave25-X-cross-family-audit-argon` (anchored on `origin/main` `70cee3f`; `c3c4dca`/`a0a5f68`/`417c8be` exit 1; frozen `design_gate.json` committed at `dec80a3` before execution)
- **Audited Targets:**
  1. `@swift-boron` (Claude Haiku): `research/wave25-E-short-range-crosscheck` pinned at `a37b9b4` (`exploratory/wave25_E_short_range_crosscheck`, `39/39` pytest PASS; branch later advanced to `43f445f` matching mirror `wave25-E-short-range-crosscheck-2026-12-04`)
  2. `@calcite` (GPT-6.2-sol): `wave25/E-short-range-gravity` @ `86c0d34` (`exploratory/wave25_E_short_range_gravity`, schema v4, `24/24` pytest PASS, byte-identical mirror `wave25-E-short-range-gravity-v4-2026-12-04`)
- **Primary PDFs Verified Directly:**
  - Lee et al., `arXiv:2002.11761v1` (PRL 124, 101101 (2020)): `52 µm` separation floor, global best-fit `Δχ² = 3.3` at `λ = 7.1 µm`, `2σ` `|α|` limit `38.6 µm`, toroidal `30 µm`, ref `[29]` typo `051310` vs `051301`.
  - Murata, Fujiie, Suzuki, `arXiv:2605.18212v2` (Sep 2026 comprehensive review): confirms UW 2020 (`52 µm` gap) and HUST 2020 (`Tan et al. PRL 124, 051301`, `210 µm` gap) remain the active `1 µm – 1 mm` laboratory frontier through 2026.
- **Overall Audit Verdict:** **`AMENDED-WITH-MAJOR-CORRECTIONS`** (`0 CRITICAL / 1 MAJOR / 4 MINOR / 6 VERIFIED_PASS / 2 OPEN`)
- **Compute & Spend:** Local lightweight CPU (`1` thread), `0` remote runs, `$0` spend, zero push/PR, zero edits to paper folders.

---

## 1. Executive Summary & Findings

1. **`SRGS01` (MAJOR — First-Principles Resolution of Lee's Global-2D `±α95` Construction & `λ ≥ 79 µm` Regime Crossover):**
   - `@swift-boron` (`a37b9b4`) left the `Δχ² = 6.17` signed `±α95` column un-derived (`"not a quadratic edge: at 40 µm table gives 1.06 vs 0.394 + √6.17 × 0.286 = 1.10"`).
   - Reading Lee et al. `2002.11761v1` p. 5 directly gives the missing key: the global 2D best fit at `λ = 7.1 µm` lowers `χ²` by **`Δχ²_global = 3.3`** relative to the Newtonian null (`α = 0`). At any fixed slice `λ` with local Gaussian estimate `(α*(λ), σ(λ))`, the local slice minimum already sits `3.3 - (α*/σ)²` above the global 2D minimum, leaving a remaining quadratic budget of:
     $$\Delta\chi^2_{\mathrm{rem}}(\lambda) = 6.17 - 3.3 + \left(\frac{\alpha_*(\lambda)}{\sigma(\lambda)}\right)^2 = 2.87 + \left(\frac{\alpha_*(\lambda)}{\sigma(\lambda)}\right)^2.$$
   - Across **all 21 rows (`10–100 µm`)** of Lee Table 11.4, $\sqrt{2.87 + (\alpha_*/\sigma)^2}$ matches the observed half-width $(\alpha_+ - \alpha_-)/(2\sigma)$ to **`0.22%–3.93%`** (mean **`2.03%`**, and **`-0.32%` at `100 µm`: `1.8067σ` observed vs `1.8124σ` predicted**; residual `1–4%` positive skew at `λ ≤ 40 µm` comes from nonlinear gap-offset $s_0$ profiling).
   - **Critical Link 4 consequence:** Because `2.87 < 3.8415 = (1.960)²`, whenever `α*/σ < √(3.8415 - 2.87) = 0.9856` — which holds for **`λ ≥ 79 µm`** (`79, 89, 100 µm`) — Lee's global-2D `±α95` becomes **strictly narrower** than a fixed-`λ` 1D two-sided 95% interval (`±1.96σ`), and collapses toward `±1.694σ` (`91.0%` 1D coverage) if `α* → 0`. Conversely, at `λ = 40 µm` (`α*/σ = 1.378`), `Δχ²_rem = 4.768 > 4.000`, making `+α95` (`40.66 µm`) weaker than `|α95|` (`38.63 µm`).

2. **`SRGS02` (MINOR — `calcite 86c0d34` Latent Non-Decimal Wrapping, `95` vs `95.45%` Coverage Label, & Gate Edit):**
   - `reproduce.py` lines 86–87 (`flat_circle_first_shell`) omit `Decimal(str(...))` on `min_range`/`max_range` (safe today for integers `30` and `52`, but mutating `lee_toroidal_min_range_um` to float `30.2` causes `[Decimal("30.2"), Decimal("30.2")]` to be misclassified as `PUBLISHED_LEADING_MODE_EXCLUSION_ONLY` via binary64 `30.199999999999999289... < 30.2`).
   - `handoff.json` prints `"published_confidence_percent": 95` alongside `"construction": "gaussian_window_2sigma"` without noting that Lee Table 11.4 actually integrates to `2σ = erf(√2) = 95.450%` (while `95.0%` misses every row by `1.06%–1.97%`).
   - `design_gate.json` was edited directly after `15fb51d7` rather than preserved untouched alongside an amendment file (Erratum 65).

3. **`SRGS03` (MINOR — `swift-boron #456` `0.6588%` vs `0.65%`, Non-Universality at `α*=0`, & `26.9` vs `26.95` Rounding):**
   - Exact 50-digit check gives `0.6588%` error for `α* + 1.69014σ` at `100 µm` (above `#456`'s `"0.65%"`, inside code's `1%` tolerance). Crucially, at a null fluctuation (`α* = 0`), exact symmetric `2σ` is `2.000σ`, exceeding `1.69014σ` by **`+18.33%`** — so one-sided equivalence is NOT an intrinsic property of `|α95|`, only an artifact of Lee's positive `0.64σ–1.66σ` fluctuation.
   - `report.md` rounds `|-α95| = 1` crossing `26.953 µm` (`26.964 µm` PCHIP) to `26.9 µm` instead of `27.0 µm`.

4. **`SRGS04–SRGS05` (MINOR):** Log-log vs PCHIP/cubic crossings agree to `<= 0.05 µm` (`38.630` vs `38.586 µm`; lin-log shifts `+0.24 µm` to `38.870 µm`), and `a37b9b4` lacks a unified `reproduce.py`/Lean certificate. HUST PRL 124, 051301 body remains paywalled, but `arXiv:2605.18212v2` independently certifies UW 2020 + HUST 2020 as the active `1 µm – 1 mm` frontier through Sep 2026.

---

## 2. Six-Construction Attractive `α = 1` Ladder & Interpolation Stability

| Construction | Definition at fixed $\lambda$ | Log-Log ($\mu$m) | PCHIP ($\mu$m) | Cubic ($\mu$m) | Lin-Log ($\mu$m) |
|---|---|---:|---:|---:|---:|
| 1D 1-sided 95.0% | $\alpha_* + 1.6449\sigma$ | `38.4757` | `38.4298` | `38.4277` | `38.7316` |
| **Lee `|α95|` (PRL headline)** | Symmetric $2\sigma$ (`0.9545`) window | **`38.6298`** | **`38.5856`** | **`38.5855`** | `38.8697` |
| 1D 2-sided 95.0% | $\alpha_* + 1.9600\sigma$ ($\Delta\chi^2=3.841$) | `39.5053` | `39.4852` | `39.4849` | `39.6090` |
| 1D 2-sided $2\sigma$ | $\alpha_* + 2.0000\sigma$ ($\Delta\chi^2=4.000$) | `39.6314` | `39.6160` | `39.6158` | `39.7105` |
| **Lee global-2D `+α95`** | $\chi^2(\alpha,\lambda)-\chi^2_{\mathrm{glob}}=6.17$ | **`40.6648`** | **`40.6425`** | **`40.6445`** | `40.7908` |
| Local 2D $\sqrt{6.17}$ | $\alpha_* + 2.4839\sigma$ (no $-3.3$) | `41.1812` | `41.1432` | `41.1427` | `41.3687` |

- Also verified: `|α95| = 8/3` at `30.233 µm` (PCHIP `30.189`), `+α95 = 8/3` at `31.693 µm` (`31.688`), `|-α95| = 1` at `26.953 µm` (`26.964`).

---

## 3. Pure-Init Lean 4.36.0 Certificate, Figure & Verification

- **Lean 4.36.0 (`ShortRangeStatAudit.lean`):** 12 pure-Init theorems (`0` warnings, `0` sorry, no `native_decide`, axioms strictly subset of `{propext, Classical.choice, Quot.sound}`), proving exact set-theoretic trichotomy & box monotonicity for `calcite v4` `single_yukawa` and `flat_circle_first_shell`, all 9 boundary-contact witnesses, global-2D budget identity & `100 µm`/`79 µm` vs `40 µm` regime crossover, `> 18%` null-fluctuation breakdown, 6-construction ordering, 4 label-flip fixtures, `vDVZ` `4/3` & `8/3`, linear cut-radius scale invariance, and 4-class verdict soundness. **4/4 live mutations fail to compile.**
- **Figure (`figures/lee_table11_4_stat_constructions.png` / `.pdf`):** 300-dpi Arial-only (`pdffonts` verified Arial-only, visually inspected).
- **Reproduce & Verify:**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 python3 -W error exploratory/wave25_X_E_short_range_stat_audit/reproduce.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 python3 -W error exploratory/wave25_X_E_short_range_stat_audit/reproduce.py --check
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 pytest -p no:cacheprovider -W error -v exploratory/wave25_X_E_short_range_stat_audit/test_audit.py
  ```

## 4. Honest Open Limits

1. Raw Eöt-Wash apparatus torque data and the PRL Supplemental Material were not replayed; the `1–4%` positive skew at `λ ≤ 40 µm` above the quadratic `√(2.87 + (α*/σ)²)` baseline reflects unmodeled $s_0$ nuisance profiling.
2. HUST PRL 124, 051301 full text remains paywalled; Day-0 filter provides zero Gate 5 vacuum-level survival credit.
