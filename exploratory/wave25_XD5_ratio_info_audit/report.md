# Wave 25 Cross-Family Audit & Pure-Init Lean 4.36.0 Certification: Core Link 2 D5 Adjacent-Ratio Phase Certificate and Conditional Phase-Sampling Information Bound (`X-D5-Ratio-Info`)

**Audit Verdict: `AUDIT_CONFIRMED_WITH_MINOR_NOTES`** (`0 CRITICAL / 0 MAJOR / 4 MINOR / 6 VERIFIED_PASS / 2 OPEN`).
**Physical IKKT Status:** `OPEN` (synthetic Link 2 method and information-theoretic certification only; zero physical massless $SU(4)/SU(5)$ IKKT claims).
**Compute & Hygiene:** `$0` remote spend, `0` heavy jobs, `<= 2` CPU threads, zero Spark/local slot consumption, zero push/PR, zero edits to papers or target branches.

- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`)
- **Targets Audited (cross-family, `gemini` → `gpt-6.2-sol`):**
  - **T1 (`D5 Adjacent-Ratio Phase Certificate`):** `@pumice` (`gpt-6.2-sol`), folder `exploratory/wave25_d5_phase_ratio_certificate`, freeze commit `8c00f6f0cbe289f321f59d09a348408046251058`, audited commit `333799760bea147455a3101c111ad321d6335a75` (`design_gate.json` SHA-256 `a11c2575…`, `handoff.json` SHA-256 `bdacc53a…`), byte-identical mirror `wave25-d5-phase-ratio-certificate/`.
  - **T2 (`D5 Conditional Phase-Sampling Information Bound`):** `@pumice` (`gpt-6.2-sol`), folder `exploratory/wave25_d5_phase_information`, freeze commit `1d1735312f7f8ddd320bedf92a2d5376e15ff309`, audited commit `0ee249fac0e716f8ef10af41ae0c535369e6f847` (`design_gate.json` SHA-256 `4009c963…`, `handoff.json` SHA-256 `88275e7e…`), byte-identical mirror `wave25-d5-phase-information/`.
- **Audit Provenance:** Clean branch `research/wave25-XD5-ratio-info-audit` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantine commits `c3c4dca`, `a0a5f68`, `417c8be` all non-ancestors, exit `1`). Pre-audit freeze commit: `ee6a72cc1e7d28ba58df67dec46f711a0bb47277` (`design_gate.json` SHA-256 `a98d3f061cab57873f00be96c5e41b9cd06df70a9f3b0887e4b53095634c5254`, untouched).

---

## Probe Summary & Severity Tally

| Probe | Grade | Core Outcome |
|---|---|---|
| `XD5_P1_provenance_freeze_and_hygiene` | `MINOR_NOTE` | Clean `70cee3f` ancestry, 0 quarantine hits, 4/4 pinned SHA-256 matches, freeze-before-compute verified for T1 & T2, both scratch mirrors byte-identical, isolated target pytests **11/11 (T1)** and **10/10 (T2)** PASS, both `--check` replays PASS; 2 strict-JSON hygiene notes (`XD5-m3`, `XD5-m4`). |
| `XD5_P2_ratio_certificate_oracle_and_adversarial` | `MINOR_NOTE` | From-scratch exact `Fraction` Dinkelbach DP + Cartesian vertex oracle match **3/3 frozen controls**, **128/128** T1 benchmark cases (`seed=25051`), and **500/500** independent adversarial stress cases (`628/628` total); `max_excess_over_k_plus_1 = 0` (proving `k+1` cap is sharp at `k=1..4`). 1 minor edge bug in `marginal_box` on 1-bin input (`XD5-m1`). |
| `XD5_P3_info_bound_exact_replay_and_2x_sharpening` | `MINOR_NOTE` | All **20/20** handoff rows, **512/512** T2 mixtures, **20/20** sharp two-point controls, and **500/500** independent multi-point mixtures (`m=2..12`) match exact `Fraction` and 50-digit `mpmath` bounds. Exact closed-form $D_{\rm KL}^{\max}(r) < \frac{1}{2}\chi^2_{\max}(r)$ + Bretagnolle–Huber confirms T2's floor is sound and sharpens all 20 rows by **`2.050x–2.068x`** (stress row `686,599,805,265` → `1,407,725,584,201`). 1 minor validation note (`XD5-m2`). |
| `XD5_P4_lean_formalization_pure_init` | `PASS` | `AuditD5RatioInfo.lean`: **20 pure-Init Lean 4.36.0 theorems**, 0 imports, 0 warnings, 0 unfinished proof obligations, `5/20` axiom-free, all `20/20` strictly within `{propext, Classical.choice, Quot.sound}`, **6/6 live mutations rejected**. |
| `XD5_P5_publication_figure_and_pdffonts` | `PASS` | 300-dpi Arial-only 2-panel PNG+PDF (`pdffonts`: `Arial-BoldMT`, `ArialMT` only), visually inspected clean. |
| `XD5_P6_reproducibility_and_tamper` | `PASS` | Deterministic `reproduce.py --check` PASS, input-mutation & `100%` every-leaf handoff tamper suite (`>= 45` leaves) PASS under `pytest -p no:cacheprovider -W error`. |

---

## Detailed Findings

### Core Mathematical Confirmations (Zero Critical, Zero Major)

1. **T1 Adjacent-Bin Ratio DP (`3337997`) — Exact & Globally Optimal:**
   - Independent from-scratch exact `Fraction` Dinkelbach DP and $2^{k-1}$ Cartesian vertex oracle confirm **100% exact agreement** across all 3 frozen controls (`correlation_rescues_sign`: `[1/7, 3/10]` `POSITIVE` vs marginal box `[-3/11, 5/8]` `UNRESOLVED`; `reflected_negative`: `[-3/10, -1/7]` `NEGATIVE`; `straddles_zero`: `[-1/1999, 1/2001]` `UNRESOLVED`), all `128/128` T1 oracle cases, and `500/500` independent adversarial stress cases (`k=1..8`, equal ratios, exact zero-suffix ties, ratio disparities up to `10^8`).
   - Maximum observed Dinkelbach passes across all `628` exact cases (`1,256` lower/upper calls): `pass_max_by_k = {1: 2, 2: 3, 3: 4, 4: 5, 5: 5, 6: 6, 7: 6, 8: 7}`, strictly obeying the Lean-certified `<= k + 1` single-switch bound (`max_excess_over_k_plus_1 = 0`, attaining exact sharpness `k + 1` for `k = 1, 2, 3, 4`).
   - `T1`'s `rational()` guard uses exact `type(value) not in (str, int)`, cleanly blocking Python `bool` and `float` inputs.

2. **T2 Conditional Phase-Sampling Information Bound (`0ee249f`) — Sound, Exact, and `>= 2.05x` Sharpenable:**
   - Every rational `max_query_chi_square` and integer `required_draws_lower_bound` across all `20/20` handoff rows matches our independent exact `Fraction` derivation verbatim, and all `512 + 500 = 1,012` conditional mixtures obey $\chi^2(P_+ \| P_-) \le C(\epsilon, w) = (M - m)^2/(4mM)$ with exact attainment on all `20/20` harmonic two-point controls ($P_-(m) = M/(m+M), P_-(M) = m/(m+M)$).
   - **Exact non-calculus endpoint maximization:** We prove the algebraic identity
     $$\frac{L(b)}{L(a)} = 1 + \frac{2uw}{1 - uw - u^2 ab} \quad (u = 2\epsilon,\ w = b - a),\qquad ab \le 1 - w\ \forall\ a,b \in [-1, 1],$$
     directly certifying without calculus that $M/m = L(b)/L(a)$ is globally maximized at $[1-w, 1]$ (and $[-1, -1+w]$).
   - **Exact $2\times$ information-theoretic sharpening (`max-KL` + Bretagnolle–Huber):** Because $x \mapsto x\ln x$ is strictly convex, the exact supremum of $D_{\rm KL}(P_+ \| P_-)$ over all distributions supported on $[m, M]$ ($r = M/m > 1$) is attained on a two-point distribution with $\mu^* = (r\ln r)/(r-1)$, yielding:
     $$D_{\rm KL}^{\max}(r) = \frac{r \ln r}{r - 1} - 1 - \ln\!\left(\frac{r \ln r}{r - 1}\right) < \frac{1}{2}\,\chi^2_{\max}(r) \quad (\text{max ratio } 0.999999999999 \text{ across all 20 rows}).$$
     Replacing `T2`'s conservative $D_{\rm KL} \le \chi^2$ + Pinsker ($2(1-2\alpha)^2 = 1.62$) with exact $D_{\rm KL}^{\max}(r)$ + Bretagnolle–Huber ($-\ln(4\alpha(1-\alpha)) = -\ln(0.19) \approx 1.660731$) preserves the adaptive KL chain rule and sharpens every single sample floor by **`2.0503x–2.0680x`**:

| Moment $\epsilon$ | Cosine width $w$ | T2 Floor ($\chi^2$ + Pinsker) | Exact $D_{\rm KL}^{\max}$ + Pinsker | Exact $D_{\rm KL}^{\max}$ + BH | Sharpening Factor |
|---|---:|---:|---:|---:|---:|
| `1/32` | `1/8` | `26,360` | `52,720` | `54,046` | `2.0503x` |
| `1/32` | `2` | `103` | `207` | `213` | `2.0680x` |
| `1/256` | `1/8` | `1,698,511` | `3,397,022` | `3,482,432` | `2.0503x` |
| `1/256` | `2` | `6,635` | `13,271` | `13,605` | `2.0505x` |
| `1/16384` | `1/8` | `6,957,846,837` | `13,915,693,675` | `14,265,572,068` | `2.0503x` |
| `1/16384` | `2` | `27,179,090` | `54,358,180` | `55,724,892` | `2.0503x` |
| `1/162755` | `1/8` | `686,599,805,265` | `1,373,199,610,532` | `1,407,725,584,201` | `2.0503x` |
| `1/162755` | `2` | `2,682,030,490` | `5,364,060,980` | `5,498,928,065` | `2.0503x` |

### Minor Findings (4)

1. **`XD5-m1` (`T1` 1-bin `marginal_box` crash):** `T1` `reproduce.py:89` (`marginal_box`) unpacks `zip(*(tuple(map(Fraction, row)) for row in ratios))` without handling empty `ratios=[]`, raising `ValueError: not enough values to unpack (expected 2, got 0)` on valid 1-bin inputs that `certificate([], [["-1/2", "1/2"]])` and `oracle_cases()` explicitly support.
2. **`XD5-m2` (`T2` `bool` & mixture-mass validation gaps):** `T2` `reproduce.py:29-47` lacks `isinstance(..., bool)` guards (`chi_square_cap(Fraction(1, 4), True)` silently returns `Fraction(1, 3)` and `draw_floor(Fraction(1, 4), True, False)` returns `6`), and `mixture_chi_square()` omits nonnegativity, unit-sum, and cosine-range checks (silently returning `392/121` on masses `[2, 3]` and negative `-8/25` on masses `[-1, 2]`).
3. **`XD5-m3` (`T1` bare `json.loads`):** `T1` `reproduce.py` loads `design_gate.json` without `parse_constant` or duplicate-key rejection.
4. **`XD5-m4` (`T2` bare `json.loads`):** `T2` `reproduce.py` loads `design_gate.json` without `parse_constant` or duplicate-key rejection.

---

## Pure-Init Lean 4.36.0 Formalization (`XD5_P4`)

`AuditD5RatioInfo.lean` compiles offline (`ELAN_OFFLINE=1`) under Lean `v4.36.0` with **zero imports**, **zero warnings**, **zero unfinished proof obligations**, **20 kernel-checked theorems** (`5/20` axiom-free; all `20/20` strictly within `{propext, Classical.choice, Quot.sound}`), and **6/6 live mutations rejected** (`M1` inverted Bellman branch, `M2` tightened sign-rescue lower bound `2/7`, `M3` Kantorovich constant `4 -> 5`, `M4` endpoint product shift `-1`, `M5` stress-row ceil off-by-1, `M6` Hellinger constant `32 -> 33`). Key universal theorems proved over arbitrary finite chains and mixtures:
- **T1:** `dinkelbach_equiv`, `bellman_step_optimality`, `bellman_step_strict_mono`, `suffix_dp_strict_decreasing_in_trial`, `single_switch_monotonicity`, `bellman_dp_universal_lower_bound`, `sign_rescue_continuous_bounds`, `sign_rescue_exact_attainment`, `marginal_box_loses_sign_control`, `reflected_and_straddle_controls`.
- **T2:** `bhatia_davis_variance_bound`, `kantorovich_chi_square_universal_bound`, `kantorovich_two_point_sharp_attainment`, `chi_square_monotone_in_ratio`, `endpoint_product_bound`, `likelihood_ratio_closed_form`, `t2_handoff_extreme_rows_certified`, `hellinger_exact_sharpening_8x` ($8 H^2_{\max}(r) \le \chi^2_{\max}(r)$ universally for all $r = s^4 \ge 1$), `kl_harmonic_extremizer_identity` ($e^{2 D_{\rm KL}} = 1 + \chi^2_{\max}$ at the harmonic two-point extremizer), `verdict_precedence_certified`.

---

## Publication Figure (`XD5_P5`)

![X-D5-Ratio-Info Audit Figure](figures/xd5_ratio_info_audit.png)

Generated at 300 dpi (`figures/xd5_ratio_info_audit.png` and `.pdf`); `pdffonts` confirms strictly Arial fonts (`Arial-BoldMT`, `ArialMT`).

---

## Honest Open Limits

1. **Physical massless IKKT remains strictly `OPEN`:** Both `T1` (`3337997`) and `T2` (`0ee249f`) and this audit certify synthetic Link 2 method and information-theoretic bounds only. Deploying `T1` on physical massless $SU(4)$ or $SU(5)$ IKKT still requires audited, jointly valid simultaneous adjacent-bin ratio intervals, per-bin conditional cosine bounds, and residual tail coverage from a verified density-of-states (LLR / Wang–Landau) or holomorphic-flow production chain.
2. **Physical indistinguishability model (`T2`):** `T2` and our `2.05x` sharpened `max-KL + BH` floors apply to the synthetic first-harmonic family $p_\pm(\theta) = (1 \pm 2\epsilon\cos\theta)/(2\pi)$ under conditional-draw-only queries without acceptance-rate or partition-function metadata. Establishing a physical lower bound for IKKT requires exhibiting an admissible physical pair inside the actual Pfaffian-phase density class and accounting for any extra normalization or reweighting observables exposed by the sampler.
3. **Analytic KL supremum vs discrete Lean scope:** Our universal Bhatia–Davis, Kantorovich $\chi^2$, zero-calculus endpoint maximization, harmonic $e^{2 D_{\rm KL}} = 1 + \chi^2_{\max}$ identity, and $8 H^2_{\max}(r) \le \chi^2_{\max}(r)$ bounds are machine-checked in pure-Init Lean 4.36.0, whereas the transcendental closed-form $D_{\rm KL}^{\max}(r)$ and Bretagnolle–Huber tables are verified numerically to 50-digit `mpmath` precision and checked across `500` independent multi-point mixtures rather than formalizing real logarithms in pure `Init`.
