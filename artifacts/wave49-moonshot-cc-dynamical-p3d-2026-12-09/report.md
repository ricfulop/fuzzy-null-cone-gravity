# Wave 49 Track 4 (`W49-MOONSHOT-CC-DYNAMICAL-P3D`): four dynamical attacks on the cosmological-constant problem

**Frozen verdict: `PARTIAL_PROGRESS_WITH_NOGOS`** (W1 OBSTRUCTED, W2 OBSTRUCTED, W3 PARTIAL, W4 PARTIAL). Integrity and ledger check: passed (`results/verdict.json`: `integrity.ok` = true, `integrity.error` = null).

This lane asks whether any of four mechanisms can make the observed vacuum energy density $\rho_\Lambda$ = 2.51e-47 GeV$^4$ natural on the C1a-N1 particle content. The four are: (W1) unimodular / Weyl-transverse-diffeomorphism (WTDiff) trace-free gravity; (W2) a non-local Type II$_1$ / Principal3D q-deformed mode-density (CKN) regulator; (W3) a $C^\infty$ ramp of the Principal3D shell compression with a dynamical INV-1 back-reaction; and (W4) Kaloper–Padilla 4-form sequestering with the discrete Bridge A $k_{dS}$ level. Each mechanism has numeric pass rules frozen at Task-0 in `design_gate.json`, and the frozen reducer `verdict.py` assigns every label. W1 is OBSTRUCTED because the frozen wrong-coefficient control statistic is structurally zero. Every other PARTIAL condition holds: 26.52 decades decoupled against 10, WTDiff vs GR 1.41e-12 against 1e-10, and the live gate ADMISSIBLE. W2 is OBSTRUCTED: the best natural, $\rho_\Lambda$-matched regulator rows pass 3 of the 5 tests. W3 is PARTIAL: at $A = 2^{21}$ the ramp cuts the four-shell exchange error at least in half compared with hard truncation for $\Delta = 1, 2$. No setting reaches the 1e-08 pass level, and the dynamical back-reaction is non-coboundary but falls only as $A^{-1}$. W4 is PARTIAL: the early vacuum jumps are sequestered (at most $10^{-15.97}\,\rho_\Lambda$), but the graviton-loop, eternal-inflation and non-circularity traps fire, and the $k_{dS}$ level is unobservable. The overall label follows the frozen rule: no mechanism reached BREAKTHROUGH and at least one is PARTIAL. Every check in this lane is a finite-system, EFT or likelihood computation. None is evidence for full nonperturbative 4D quantum-gravity consistency.

## Provenance and custody

- Baseline: `main` at `9a33928b676bd7ec4837b9d476d052d52b399371`; lane branch `research/wave49-moonshot-cc-dynamical-p3d-2026-12-09`.
- Task-0 freeze `46121737501c6bd94027eb7fee01502ed2c287f7`: `design_gate.json` (sha256 `6d3b5b2b049321aa7be35f727250f6a7001dd676e7678dc5c9d2c619c3d27c9f`), `verdict.py` (sha256 `cd4f142328c9e0ed110831ae2b3ff938d49c07a64b3a2a031a8e4914c5dcee91`) and `tests/test_gate.py` (sha256 `65bbf0d5c63b7123fae2e2e406300c594a2567d3502a5b25e677ee76769d8f12`). All three are byte-identical at `feebde925d472120c7dc800855e705b7a64ca3d9` (`git diff 46121737 feebde92` is empty for each).
- Code commits after the freeze:
  - `014dd97fbd25018f4c29c80cb477b3b5678ba279`: W1–W4 modules, Spark driver, harvest, Lean and replay tooling;
  - `e50801fd8f90f94ddc7dec6ab76b4307f186e3a5`: summed RSS and per-part rows reported during the Spark sweep;
  - `5abcff606dbd9eccbeaf6c8c0bad635fa9d20b6a`: Arial-only deterministic figure script;
  - `f4aa287072d368d354fc80772722e80c865d345b`: replay compares difference diagnostics with the absolute roundoff tolerance;
  - `071b7919baedc9bb8c17110d6676679b472b6a88`: report-only W2 rescan for the roots the frozen 0.25-dex bracket misses, scored by the unchanged reducer;
  - `7869428f91b2cb8e2074260abeed4a12387fe30f`: figure labels made to match the code and the reducer after inspecting the Spark figures: the $(\beta, \gamma, \delta)$ family order in Figure 1d, "at most $\rho_\Lambda$" in Figure 4a and the TRACE_NORM row in Figure 5b (labels only);
  - `feebde925d472120c7dc800855e705b7a64ca3d9`: the replay compares the normalised Weyl zero-mode residuals with the absolute roundoff tolerance and the crunch-field turnaround time and field value with the optimizer tolerance (decision D15; no computed value, threshold or label changes).
- The final commit adds only the harvested results, the generated outputs (verdict, Lean source, Lean check, figures, replay record, missed-roots rescan), the documents (this report, `README.md`, `report_numbers.json`, `decisions.tsv`) and the byte-identical mirror of the lane.
- Quarantine: none of the 4 commits in `custody.must_not_be_ancestors` is an ancestor of the final commit (checked with `git merge-base --is-ancestor` before committing).
- Spark run: run id `e00a5859-1d4d-493c-adab-17f835978301`, snapshot commit `af420cae8c6cd2402728000136a657d3257847dd`, host `spark-0808` (aarch64), wall time 19944 s (5.54 h), peak RSS 2002 MB (the parent's plus every worker's high-water mark, an upper bound; sampled concurrent peak 1206 MB), 3 workers × 4 threads, paid 0.0 USD, software Python 3.12.3, NumPy 1.26.4, SciPy 1.11.4, mpmath 1.2.1. Raw log sha256 `c63ef37b7dcbeb4d2c8a7857e3401110dda5d813846f0004a12a0fc8b29a78e6` (145507 bytes).
- The gate's required ledger: host `spark-0808`, architecture `aarch64`, paid exactly 0 USD, exactly 4 threads, 1 to 3 workers, peak RSS below 3000 MB and a complete summary, checked by `verdict.py:742-764`.
- Mirror: `artifacts/wave49-moonshot-cc-dynamical-p3d-2026-12-09`, parity exact (`diff -rq` between the lane and the mirror is empty, 47 files each; `hygiene.py` reports `mirror_parity=True`).
- Decision log: `decisions.tsv` (D01–D15).

## 1. Verdict table

| Mechanism | Pre-registered expectation (non-binding) | Frozen label | Deciding metrics (gate rule) |
|---|---|---|---|
| W1 unimodular / WTDiff | PARTIAL | **OBSTRUCTED** | `wtdiff_ok` is False because the wrong-coefficient statistic is 0.0 (rule: at least 0.001). Every other part of the PARTIAL rule holds: 26.52 decades decoupled (rule: at least 10); WTDiff vs GR 1.41e-12 (rule: at most 1e-10); W26-1R2 gate ADMISSIBLE at all 4 point and baseline pairs. BREAKTHROUGH needs leak log10 at most 0; observed 92.94. |
| W2 CKN regulator | OBSTRUCTED | **OBSTRUCTED** | Highest pass count among the 54 natural, $\rho$-matched UNIV/GRAV rows: 3 of 5 (PARTIAL needs at least 4; BREAKTHROUGH needs all 5 with $\rho > 0$). Rows with at least 4 passes: 0. |
| W3 ramp + back-reaction | no label; exchange "unknown"; back-reaction "non-coboundary near slope −1" | **PARTIAL** | `exchange_partial` holds for $\Delta = 1, 2$: largest ramp $\varepsilon$ at $A = 2^{21}$, $N = 4$ is 1.510e-08 and 1.490e-08, at most 1.788e-08, half the larger hard value; $\varepsilon_{IR}$ at most 1e-13; single-particle IR Hermiticity 1.21e-15 (rule: at most 1e-13). Not BREAKTHROUGH: worst pass-set $\varepsilon$ for $\Delta = 1$ is 3.05e-08 (rule: below 1e-08); the $\alpha$ band fails; dynamical slopes -1.0000 and -1.0001 lie outside the window -2.3 to -1.7. |
| W4 sequestering + $k_{dS}$ | PARTIAL | **PARTIAL** | Sequestered: largest log10($\sum r_i/\rho_\Lambda$) is -15.97 (rule: at most 0). Traps fire, so not BREAKTHROUGH: graviton loop 110.51 (fires above 0), log10 of the largest $P_\zeta$ 58.46 (fires at 0 or above), $n_{\rm fitted}$ = 1 (fires at 1 or above). Best accelerating DESI $\Delta\chi^2$ 3.444 (rule: at most 5.991). |

Overall rule (gate `overall_rule`): INVALID if any integrity or control check fails; otherwise the breakthrough label if any mechanism is BREAKTHROUGH; otherwise the partial label if any mechanism is PARTIAL; otherwise the obstructed label. Reducer: `verdict.py:767-773` and `verdict.py:776-798`.

## 2. W1: unimodular / WTDiff trace-free gravity

**What was computed.** The C1a-N1 radiative vacuum ladder is taken from the pinned W48 rungs: tree, one-loop Coleman–Weinberg and two-loop shifts, with the one-loop RG piece to $M_U$ treated as decoupled. In trace-free gravity a constant vacuum piece that exists before the initial-data surface becomes an integration constant. Only symmetry-breaking jumps after that surface can leak. The frozen post-inflation rule is: a rung leaks if it breaks a symmetry and its vev is below $H_{\rm inf}/2\pi$ or below $T_{rh}$ (`w1_unimodular.py:111-119`). The reheating grid has 41 log-spaced points from 0.004 GeV to $T_{rh,\max}$ = 2.848e+15 GeV (`w1_unimodular.py:144-149`). With $H_{\rm inf}$ = 1.500e+13 GeV, $H_{\rm inf}/2\pi$ = 2.388e+12 GeV, which lies above the QCD (0.15 GeV), EW (246.22 GeV), singlet (1e+10 GeV) and PQ (1e+12 GeV) vevs. All 4 symmetry-breaking rungs are therefore post-inflation at every $T_{rh}$.

**Leak and decoupling.** The leak is $L = \lvert\sum_{\rm post}(\text{tree} + \text{CW} + \text{2-loop})\rvert$ = $\lvert$-2.186e+46$\rvert$ GeV$^4$, dominated by the PQ rung (tree -1.000e+46, CW -1.187e+46 GeV$^4$). Then log10($L/\rho_\Lambda$) = 92.94 at every $T_{rh}$ (minimum over the grid 92.94), and the two-loop sum alone gives 89.63. Against the pinned GR overshoot of 119.46 decades, trace-free gravity decouples 26.52 decades (the PARTIAL rule needs at least 10). The trace anomaly uses $c$ and $a$ from the frozen field counts: $c$ = 73/30 and $a$ = 253/90 for SM48, and $c$ = 137/40 and $a$ = 407/120 for the C1a-N1 UV content. Its value today gives log10($\lvert T_{\rm anom}\rvert/4\rho_\Lambda$) = -121.94, within the BREAKTHROUGH rule (at most 0). The FLRW conservation residual of the anomalous stress is 2.29e-13 (`w1_unimodular.py:198-231`). The $g_*$ input is 185 = 106.75 (SM) + 78.25 (C1a-N1 desert: 10 bosonic + 78 fermionic dof), with UV totals $n_B$ = 38 and $n_F$ = 168 (`w1_unimodular.py:126-135`); W4 counts one more bosonic dof (Open Limit 7). The ladder and grid are assembled in `w1_unimodular.py:234-269`; the reducer recomputes them in `verdict.py:184-284`.

**WTDiff amplitude check.** For the Euclidean family $\mathcal L = \tfrac14 k^2 h\cdot h - \tfrac{\beta}{2}(k\cdot h)^2 + \tfrac{\gamma}{2}(k\cdot h\cdot k)\,h - \tfrac{\delta}{4}k^2 h^2 = \tfrac14 h^T K h$ (`w1_unimodular.py:298-314`), 2000 random conserved source pairs (seed 4901) are contracted with the Moore–Penrose pseudo-inverse of $K$ (`w1_unimodular.py:337-341`, `w1_unimodular.py:349-416`). Results:
- WTDiff $(1, \tfrac12, \tfrac38)$ on traceless sources reproduces the GR amplitude to 1.41e-12 (rule: at most 1e-10).
- The GR control $(1,1,1)$ reproduces it to 2.05e-12.
- $K$ equals twice the Hessian of the literal Lagrangian to 7.1e-16. The Hessian convention doubles every amplitude, giving relative deviation 1.000, as expected.
- Source conservation holds to 1.2e-15.

**Why the control statistic is zero.** The wrong-coefficient control $(1, \tfrac12, \tfrac12)$ differs from WTDiff only in $\delta$. In the orthonormal 10-dimensional basis, the $\delta$ term is $-\delta k^2 \lvert I\rangle\langle I\rvert = -4\delta k^2 \lvert\hat\eta\rangle\langle\hat\eta\rvert$, where $\hat\eta = I/2$ is the normalised Weyl direction (`w1_unimodular.py:291`). So $K_{\rm wrong} = K_{\rm WTDiff} - \tfrac12 k^2 \lvert\hat\eta\rangle\langle\hat\eta\rvert$. Because $\hat\eta$ is a zero mode of $K_{\rm WTDiff}$, and $K$ is symmetric, the two terms have orthogonal supports. The pseudo-inverse therefore changes only along $\hat\eta$: $K_{\rm wrong}^{+} = K_{\rm WTDiff}^{+} - (2/k^2)\lvert\hat\eta\rangle\langle\hat\eta\rvert$. A traceless source $y$ satisfies $\langle\hat\eta, y\rangle = 0$, so $y^T K_{\rm wrong}^{+} y = y^T K_{\rm WTDiff}^{+} y$ exactly. The statistic the gate uses (`wrong_coefficient_min_rel_dev`, the minimum over samples of the traceless-source deviation, `w1_unimodular.py:388`) is therefore zero by construction: 0.0, with the maximum over samples at roundoff (3.07e-12). The frozen `wtdiff_ok` (`verdict.py:290-291`) requires it to be at least 0.001. `wtdiff_ok` is therefore false, and the PARTIAL branch (`verdict.py:301-303`) cannot fire. The Lean certificate states the same algebra (`weyl_zero_mode`, `delta_blind`, `traceless_pairing`, `wrong_delta_breaks_weyl`). The label comes from the control, not from the physics.

**Report-only diagnostics** (written by `w1_unimodular.py:349-416`; the reducer ignores them):

| Family $(\beta,\gamma,\delta)$ | Weyl zero-mode residual $\lVert K\hat\eta\rVert/\lVert K\rVert_2$ (max) | Zero modes (relative eigenvalue cut 1e-09) |
|---|---|---|
| GR_FP $(1,1,1)$ | 0.8660 | 4 (diffeomorphisms) |
| WTDiff_n4 $(1,\tfrac12,\tfrac38)$ | 2.6e-16 | 4 (3 transverse diffeomorphisms + Weyl) |
| wrong coefficient $(1,\tfrac12,\tfrac12)$ | 0.5000 (min) | 3 |
| $\beta$-$\gamma$ breaking $(1, 0.6, 0.375)$ | 0.2646 | 3 |

The wrong-coefficient family loses the Weyl zero mode (residual 0.5000, 3 zero modes instead of 4), but traceless sources cannot see it. Sources that carry a trace do see it: the full-coupling relative deviation of the wrong-coefficient family is 8.31e-05 (min), 0.437 (median), 2209.7 (max). A $\beta$-$\gamma$-breaking family shows that the traceless statistic does respond when the breaking is not along $\hat\eta$: 6.40e-06 (min), 0.0336 (median), 169.98 (max).

**Live W26-1R2 gate.** The W26-1R2 gate (W43 `uv_eft_gate.py`, unchanged) was re-evaluated at the 2 pinned W48 points of the singlet benchmark, for 2 UV baselines and both unit conventions (`w1_unimodular.py:443-495`). Every pair is ADMISSIBLE, with smallest single-channel margin 108.05 and smallest coupled margin 285.73. The largest relative margin difference from W48 is 4.06e-11, with 0 status mismatches. All 5 negative controls fall in their expected sets (0 mismatches).

**AMD-01 (post hoc proposal; not applied).** After the results were seen, the lane proposes judging the wrong-coefficient control by a statistic that can detect it. One option is the Weyl zero-mode residual (rule: at least 0.001); another is the full-coupling deviation. Neither is applied, and the frozen label **OBSTRUCTED** stands. For the record only: the unchanged `verdict.py:287-309` would return PARTIAL with the Weyl residual (min 0.5000) in place of the frozen statistic. It would still return OBSTRUCTED with the full-coupling minimum (8.31e-05, below 0.001). The overall verdict is the same either way.

## 3. W2: non-local CKN mode-density regulator

**What was computed.** The vacuum energy $\rho(\kappa) = \sum_i n_i\, k_c^4\, G(m_i/k_c)/(4\pi^2)$ is cut off at $k_c = \kappa\, p_H^{\gamma} H_0$ with $p_H = 8\pi^2 M_P^2/H_0^2$ (`w2_ckn_regulator.py:506-519`, `w2_ckn_regulator.py:528-529`, `w2_ckn_regulator.py:352-415`). The grid covers 5 mode-density shapes (Q, GAUSS, HARD, GAMMA1, GAMMA2), two arguments ($k$, $\omega$), $\gamma \in \{\tfrac14, \tfrac13, \tfrac12\}$, two dof variants (free, confined) and two coupling classes. UNIV couples the regulated modes to all matter; GRAV couples them only gravitationally. A TRACE_NORM control profile brings the total to 121 profiles and 1440 stored rows. The $\kappa$ grid has 321 points over log10 $\kappa \in$ [-40, 40] (step 0.25 dex). A row counts as natural for $\kappa \in$ [0.1, 10] and as matched when $\rho$ is within 1 dex of $\rho_\Lambda$. Rows are stored at natural or matched grid points and at bracketed roots $\lvert\rho\rvert = \rho_\Lambda$ (`w2_ckn_regulator.py:1105-1176`). The five tests:
- T1: electron $g-2$ shift, $\lvert\delta a_e\rvert \le$ 1e-13 (`w2_ckn_regulator.py:582-587`).
- T2: Casimir ratio at 100 nm within 0.01 of 1 (`w2_ckn_regulator.py:746-748`).
- T3: MICROSCOPE, $\eta \le$ 1e-15 (`w2_ckn_regulator.py:782-783`).
- T4: Minkowski continuation of $w/k_E^2$ plus the live W26-1R2 gate (`w2_ckn_regulator.py:789-840`, `w2_ckn_regulator.py:843-885`). The reducer's T4 rule is `verdict.py:335-348`: UNIV needs continuability, no negative-weight poles, minimum cut spectral weight at least -1e-12 and growth excess at most 2.303; GRAV needs only the gate status.
- T5: a self-consistent Friedmann closure through each root fitted to DESI DR2 BAO + Planck, requiring $\Delta\chi^2 \le$ 5.991 relative to CPL and $q_0 < 0$ (`w2_ckn_regulator.py:907-1063`, `w2_ckn_regulator.py:1075-1080`, `lane_common.py:85-162`).

Labels come from `verdict.py:351-428` and `verdict.py:431-443`.

**What decided the label.** There are 54 natural, matched UNIV/GRAV rows (27 UNIV, 27 GRAV). All 54 have argument $\omega$ and $\gamma = \tfrac14$, the only combination for which $\rho$ comes within 1 dex of $\rho_\Lambda$ inside the natural window ($k_c$ = 5.58e-13 to 5.58e-11 GeV at $\gamma = \tfrac14$).
- **UNIV rows pass 1 test (T3 only).** T1 fails: $\delta a_e$ = -1.161e-03. T2 fails: the Casimir ratio is -3.93e-10 to -1.96e-12, so the force is removed rather than kept. T4 fails for every shape: 0 of 5 UNIV shapes pass. Q has 2 negative-weight poles; GAUSS has growth excess 90.79; GAMMA1 and GAMMA2 have minimum cut spectral weight -318.31 and -0.1388; HARD is not continuable. T5 fails.
- **GRAV rows pass 3 tests.** T1 and T2 pass trivially (largest $\lvert\delta a_e\rvert$ = 0, largest $\lvert$ratio − 1$\rvert$ = 0), and T4 passes (5 of 5 shapes are gate-ADMISSIBLE). T3 fails with $\eta$ = 6.824e-06, 9.8 orders of magnitude above 1e-15. T5 fails.
- **T5 at the natural matched rows.** There are 20 root rows. The 10 with $\rho > 0$ give $\Delta\chi^2$ = 1184.99 to 1415.11 with $q_0$ = +0.478 to +0.500: the regulated universe decelerates today. The 10 with $\rho < 0$ have no closure (`RootClosure.ok` requires $\rho > 0$, `w2_ckn_regulator.py:933`). The 34 non-root grid rows carry no T5 by the rows rule.

All 12 rows of the reducer's `best_natural_matched_rows` list are GRAV, and the first is GRAV HARD free at $\kappa$ = 0.7008. These rows describe a gravity-only regulator. It leaves QED observables untouched and is gate-admissible, but it violates MICROSCOPE and does not accelerate.

**T5 at positive-$\rho$ roots** (UNIV and GRAV together):

| argument | $\gamma$ | roots | $\Delta\chi^2$ | $q_0$ |
|---|---|---|---|---|
| $k$ | 1/4 | 20 | 403.85 | +0.109 |
| $k$ | 1/3 | 20 | 107.59 | -0.218 |
| $k$ | 1/2 | 20 | 3.79 | -0.548 |
| $\omega$ | 1/4 | 10 | 1184.99 to 1415.11 | +0.478 to +0.500 |
| $\omega$ | 1/3 | 12 | 70.68 to 263.67 | -0.042 to -0.016 |
| $\omega$ | 1/2 | 12 | 3.79 | -0.548 |

**$\gamma = \tfrac12$ needs an unnatural $\kappa$.** All 32 T5-passing roots have $\gamma = \tfrac12$ (0 at other $\gamma$) and $\rho > 0$, with $\Delta\chi^2$ = 3.787 and $q_0$ = -0.548. This is the $\Lambda$CDM fit itself: the largest $\lvert\Delta\chi^2 - (\chi^2_{\Lambda\rm CDM} - \chi^2_{\rm CPL})\rvert$ over these rows is 1.36e-12. These roots need $\kappa$ = 7.83e-40 to 3.67e-31 ($k_c$ = 1.69e-20 to 7.93e-12 GeV), and 0 of them are natural. Rows with at least 4 passes exist, 232 of them among UNIV/GRAV, but each misses one of the two conditions. 216 are natural but unmatched GRAV rows ($\gamma = \tfrac13$: 36, $\gamma = \tfrac12$: 180), whose $\rho$ misses $\rho_\Lambda$ by more than 1 dex. 16 are matched but unnatural GRAV roots at $\gamma = \tfrac12$. 0 satisfy both.

**Obstruction bounds** (`w2_ckn_regulator.py:1249-1268`): the lowest $k_c$ above which a test passes up to the top of a log10 $k_c \in [-60, 60]$ scan, in GeV. Null means the test fails even at the top of the scan.

| shape | UNIV T1 | UNIV T2 | GRAV T3 |
|---|---|---|---|
| Q | 18.36 | 1.76e-08 | 34.47 |
| GAUSS | 44.96 | 4.3e-08 | 84.43 |
| HARD | 0.1677 | null | 0.001022 |
| GAMMA1 | 3.165e+06 | 3.02e-08 | 6.974e+06 |
| GAMMA2 | 31.79 | 3.01e-08 | 59.7 |

The natural $k_c$ windows are 5.58e-13 to 5.58e-11 GeV ($\gamma = \tfrac14$), 8.76e-03 to 8.76e-01 GeV ($\gamma = \tfrac13$) and 2.16e+18 to 2.16e+20 GeV ($\gamma = \tfrac12$). The $\gamma = \tfrac14$ window, the only one with natural matched rows, lies below every bound in the table.

**Controls.** The $g-2$ massive-photon kernel reproduces its closed form to 2.41e-16. The Casimir Poisson-sum control holds to 2.35e-10. The CPL reference ($\chi^2$ = 6.765) fits better than $\Lambda$CDM ($\chi^2$ = 10.551). The TRACE_NORM control has 5 natural matched rows, and 5 of them pass T1–T4 and fail T5: at its root $\kappa$ = 0.8266, $\Delta\chi^2$ = 1415.10 and $q_0$ = +0.500. This control is excluded from the label by design.

**Roots the frozen grid misses (report-only).** The rows rule finds roots by bracketing sign changes of log$\lvert\rho\rvert$ − log $\rho_\Lambda$ between adjacent grid points, so an even number of crossings inside one grid cell is invisible to it. `w2_missed_roots.py` (`w2_missed_roots.py:61-167`) rescans the natural window of all 60 $\rho$ profiles at 0.0002 dex (10001 points), bisects every crossing and keeps those that match no stored root row. It writes `results/w2_missed_roots.json`, which `verdict.py` does not read. In the natural window the grid stores 10 roots and the scan finds 12; 0 stored roots are absent from the scan, so 2 roots are missed. Both belong to HARD / $\omega$ / $\gamma = \tfrac14$ / confined, have $\rho > 0$, and lie in the grid cell log10 $\kappa \in$ [0, 0.25]. That cell holds 2 scan crossings, so its ends have the same sign (the stored grid rows give log10($\lvert\rho\rvert/\rho_\Lambda$) = -0.613 at log10 $\kappa$ = 0 and -0.038 at 0.25) and the bracket test sees nothing. The root the grid does bracket in this profile, at $\kappa$ = 1.9997 (log10 $\kappa$ = 0.301, $\rho < 0$), lies in the next cell, [0.25, 0.5], whose ends give -0.038 and +1.672.

| missed root | $\kappa$ | $k_c$ (GeV) | T5 |
|---|---|---|---|
| 1 | 1.4229 | 7.93e-12 | closure feasible; $\Delta\chi^2$ = 453.20, $q_0$ = +0.500: fails |
| 2 | 1.7624 | 9.83e-12 | closure ok (True) but no feasible fit (`t5_feasible` = False): fails |

Scored with the module's own `_tests` and the unchanged reducer, the added rows pass 1 test as UNIV (T3 only; T1 fails with $\delta a_e$ = -1.161e-03, T2 with ratio -1.89e-10 to -8.05e-11, T4 because HARD is not continuable) and 3 as GRAV (T3 fails with $\eta$ = 6.824e-06). The frozen `w2_metrics` and `w2_label`, re-run with the missed rows added, give label OBSTRUCTED → OBSTRUCTED, highest pass count 3 → 3, and natural matched UNIV/GRAV rows 54 → 58. The frozen rows rule is kept unchanged. The rescan has its own limit: two crossings closer than 0.0002 dex can still be missed.

## 4. W3: $C^\infty$-ramped Principal3D compression and dynamical back-reaction

**What was computed** (`w3_p3d_ramp.py:571-602`, `w3_p3d_ramp.py:610-634`). The method has four parts.
- A $C^\infty$ ramp $\psi$ / $\chi$ (`w3_p3d_ramp.py:95-101`, `w3_p3d_ramp.py:104-111`) replaces the hard shell edge of the Principal3D compression over $\Delta$ shells (`w3_p3d_ramp.py:121-182`).
- The exchange error is $\varepsilon = \lVert R^\dagger R - 1\rVert_2$, with $R = R_A (R_B)_{21}^{-1}$, on $g\otimes f$ (gf) and $g\otimes g$ (gg) (`w3_p3d_ramp.py:245-265`, `w3_p3d_ramp.py:236-242`). The IR leak $\varepsilon_{IR}$ is measured on the first two K-types. A resolution guard requires each ramp $\varepsilon$ to beat hard truncation at $\lfloor n_{\rm eff}(N, \Delta)\rfloor$ shells (`w3_p3d_ramp.py:114-115`, `verdict.py:588-591`).
- The single-particle IR Hermiticity (`w3_p3d_ramp.py:289-298`) and the horizon-entropy exponent $\alpha(A)$ (`w3_p3d_ramp.py:338-341`) are computed.
- Three back-reaction models of the 16-state INV-1 Weyl Fock block on the q-deformed graviton are computed: BR_MIN, BR_STRESS, and BR_DRESS, which is a coboundary control (`w3_p3d_ramp.py:400-412`, `w3_p3d_ramp.py:442-451`, `w3_p3d_ramp.py:458-472`, `w3_p3d_ramp.py:475-484`).

The results file holds 300 exchange, 60 single-particle, 168 $\alpha$ and 42 dynamical rows. The largest exchange matrix has dimension 3600 (gg, $N = 5$), and the largest area is $2^{21}$ ($p$ = 524290). Single-particle rows reach 19 shells and dynamical rows reach 6 shells. The labels come from `verdict.py:509-580` and `verdict.py:583-642`.

**Exchange at $A = 2^{21}$, $N = 4$** (partial rule `verdict.py:593-604`):

| $\Delta$ | $n_{\rm eff}$ | $\varepsilon$ gf | $\varepsilon$ gg | $\varepsilon_{IR}$ (max) | guard ratio gf / gg | partial |
|---|---|---|---|---|---|---|
| 0 (hard) | 4 | 2.369e-08 | 3.575e-08 | 1.23e-15 | n/a | n/a |
| 1 | 3.5 | 9.441e-09 | 1.510e-08 | 1.47e-15 | 0.901 / 0.893 | True |
| 2 | 3 | 9.279e-09 | 1.490e-08 | 2.26e-14 | 0.886 / 0.881 | True |
| 3 | 2.5 | 4.164e-09 | 6.517e-09 | 4.94e-11 | 1.103 / 0.975 | False |

The guard ratio is the ramp $\varepsilon$ divided by the hard $\varepsilon$ at $\lfloor n_{\rm eff}\rfloor$ shells ($N = 3$ for $\Delta = 1, 2$; $N = 2$ for $\Delta = 3$, where hard gf is 3.776e-09). The rule requires a ratio below 1. The partial threshold is half the larger hard value, 1.788e-08.
- $\Delta = 1$ and $\Delta = 2$ meet every condition.
- $\Delta = 3$ has the smallest $\varepsilon$, but fails both the guard (gf ratio 1.103) and the IR rule: $\varepsilon_{IR}$ = 4.94e-11 here and 1.98e-10 at $A = 2^{20}$, against at most 1e-13.

`exchange_pass` is False. The worst $\varepsilon$ over $N \in \{4, 5\}$ and both products at $2^{21}$ is 3.05e-08 ($\Delta = 1$), 3.13e-08 ($\Delta = 2$) and 1.48e-08 ($\Delta = 3$), none below 1e-08. Every exchange series falls as $A^{s}$, with OLS slopes $s$ = -1.9999 to -1.9998 over $2^{14}$–$2^{21}$ for hard and ramped edges alike. The ramp changes the prefactor, not the power. The W48 hard four-shell control agrees to 1.94e-08 over all areas and 1.94e-08 at $2^{21}$ (rule at $2^{21}$: relative difference at most 1e-06).

**Single particle and $\alpha$.** The largest single-particle IR Hermiticity over ramped rows is 1.21e-15 (rule: at most 1e-13), so `single_ok` holds. $\alpha$ fails the band: $\lvert\alpha_{\rm species} - 1\rvert$ at $2^{20}$ / $2^{21}$ is 0.361 / 0.143 for $\Delta_{\rm cell} = 1$ (monotone: False), 0.343 / 0.261 for 2 (monotone: True) and 0.474 / 0.384 for 4 (monotone: True), against the band (at most 0.02). `alpha_pass` is False. The hard W48 control $\alpha_{\rm species}(2^{21})$ = 1.162 matches the pinned 1.162012151207426 (difference 0; rule: at most 1e-09).

**Dynamical back-reaction** (rule `verdict.py:616-631`):

| model | OLS slope of ln(defect) on ln $A$, $2^{14}$–$2^{20}$ | min cocycle residual | defect at $2^{20}$ in units of $\lambda = 4\pi/A$ | IR Hermiticity | ghosts |
|---|---|---|---|---|---|
| BR_MIN | -1.0000 | 1.528 | 12.22 | 5.7e-16 | 0 |
| BR_STRESS | -1.0001 | 1.000 | 10.00 | 5.7e-16 | 0 |
| BR_DRESS (coboundary control) | -1.9998 | 2.39e-15 | – | 2.4e-15 | 0 |

BR_MIN and BR_STRESS are non-coboundary by the frozen test (residual at least 0.001 at every area). Their IR commutator defect, however, falls only in proportion to $\lambda$ (slope −1, rigidity), outside the window -2.3 to -1.7. This is what the pre-registration expected. BR_DRESS falls as $A^{-2}$, but it is a coboundary (residual 2.39e-15, at most 1e-08 as required of the control) and is excluded from `dyn_pass`. `dyn_pass` is False ($\lambda$: `w3_p3d_ramp.py:361-362`).

**Which branch fired.** PARTIAL comes from `(exchange_pass or exchange_partial) and single_ok` with `exchange_partial` true for $\Delta = 1, 2$ (`verdict.py:632-634`). The `dyn_pass` branch did not fire.

## 5. W4: Kaloper–Padilla sequestering, threshold jumps and the Bridge A $k_{dS}$ level

**What was computed** (`w4_sequester.py:398-407`, `w4_sequester.py:554-598`). A thermal history with $g_*(T)$ of the C1a-N1 spectrum (`w4_sequester.py:173-181`, `w4_sequester.py:203-237`) starts at W1's instant-reheating temperature $T_{rh,\max}$ (`w4_sequester.py:250`) and runs down to the temperature at which $\ln a$ reaches the largest $N_{\rm turn}$ ($a = 1$ today; `w4_sequester.py:211`), recording the 4-volume at each $\ln a = N_{\rm turn}$. Along it the code integrates one flat Friedmann equation, $E^2 = \Omega_m a^{-3} + \Omega_\Lambda + \rho_r(T)/\rho_{c0}$ (`w4_sequester.py:225`), with the Planck 2018 values $h$ = 0.6736 and $\Omega_m$ = 0.3153, radiation from $g_\rho(T)$ and $\Omega_\Lambda = 1 - \Omega_m - \Omega_r$ (`w4_sequester.py:91-100`), so the history passes through the radiation, matter and $\Lambda$ eras. The total 4-volume is twice that of this expanding half: the history is mirrored time-symmetrically to a crunch (`w4_sequester.py:273`). Each threshold jump $\Delta V_i$ at $T_c$ = vev is weighted by the fraction $f_i$ of the total 4-volume that precedes it. The jumps are sequestered if log10($\sum_i \lvert\Delta V_i\rvert f_i/\rho_\Lambda$) ≤ 0 for every $N_{\rm turn} \in \{0.5, 1, 2, 5\}$ (`w4_sequester.py:248-327`, `w4_sequester.py:294-300`). The reducer is `verdict.py:655-717` and `verdict.py:720-736`.

**Sequestering.** The jumps are QCD -1.763e-03, EW -9.250e+07, singlet -1.250e+33 and PQ -2.186e+46 GeV$^4$. log10($\sum r_i/\rho_\Lambda$) is -15.97, -16.66, -17.99 and -21.90 at $N_{\rm turn}$ = 0.5, 1, 2, 5, so `sequestered` is True. The latest jump dominates: at $N_{\rm turn} = 0.5$, log10 $f$ is -59.81 for QCD and -124.84 for PQ, and QCD carries a fraction 0.999999 of $\sum r_i$. Across the 5 $g_*$ variants, log10 $f$ moves by at most 0.553 dex, and the largest sum at $N_{\rm turn} = 0.5$ is -15.41.

**Traps** (`w4_sequester.py:347-383`):
- **Graviton loop (fires).** $\rho_{\rm grav} = 2\Lambda_{sp}^4/(64\pi^2)$ with $\Lambda_{sp}$ = 3.994e+16 GeV gives log10($\rho_{\rm grav}/\rho_\Lambda$) = 110.51. Sequestering cancels matter vacuum energy, not graviton loops.
- **Eternal inflation (fires).** On the singlet plateau, the largest log10 $P_\zeta$ is 58.46 at $\chi$ = 100 $M_P$, and $P_\zeta = 1$ is reached at $\chi$ = 17.57 $M_P$ (`verdict.py:648-652`).
- **Retrocausal (quiet, fired = False).** The W48 +2σ Higgs quartic minimum is $\lambda_{H,\min}$ = 0.0206 > 0.
- **Non-circularity (fires).** The Kaloper–Padilla $\Lambda_{\rm eff} = \tfrac14\langle T^\mu{}_\mu\rangle$ of matter gives log10($\lvert\Lambda_{\rm eff}\rvert/\rho_\Lambda$) = -0.95, -1.51, -2.63 and -6.22 at $N_{\rm turn}$ = 0.5, 1, 2, 5. It is within 1 dex of $\rho_\Lambda$ only for $N_{\rm turn} = 0.5$, so the turnaround must be fitted: $n_{\rm fitted}$ = 1 (`w4_sequester.py:403`, recomputed at `verdict.py:699-702`).

**DESI DR2 + Planck** (`lane_common.py:85-162`; $\Delta\chi^2$ relative to CPL, whose fit is $\chi^2$ = 6.765 with $w_0$ = -0.518 and $w_a$ = -1.408):

| variant | $\Delta\chi^2$ | $q_0$ | $\Omega_m$ | $h$ | extra |
|---|---|---|---|---|---|
| $k_{dS}$ lattice ($\Lambda$CDM-like) | 3.787 | -0.548 | 0.3009 | 0.6888 | none |
| linear crunch field | 3.444 | -0.479 | 0.3076 | 0.6808 | slope $s$ = 0.574, $V_0/(3H_0^2M_P^2)$ = 0.7491; $N_{\rm turn}$ = 1.955, $t_{\rm turn} - t_0$ = 3.353/$H_0$ |

Both variants accelerate and pass, so `desi_pass` is True with best $\Delta\chi^2$ = 3.444. The crunch field's $\chi^2$ differs from $\Lambda$CDM's by -0.343 for one extra fitted parameter ($s$); $V_0$ is fixed by flatness (`w4_sequester.py:445-488`). Its result is insensitive to the start redshift ($z_{\rm init}$ = 10000; relative change 1.8e-13 at $10^5$) (`w4_sequester.py:433-442`, `w4_sequester.py:526-551`).

**$k_{dS}$ level.** With $k_{dS}$ = 1.190741e+123, the fractional level spacing is 8.398e-124 and the largest $\lvert 1+w\rvert$ is 2.02e-124, far below the observability rule (at least 0.001; observable: False; `w4_sequester.py:386-395`).

**Label.** PARTIAL needs only sequestering; BREAKTHROUGH also needs every trap quiet and the DESI pass (`verdict.py:720-736`). Three traps fire.

## 6. Verification

- Tests: `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -B -W error -m pytest -p no:cacheprovider tests` over the 5 test files gives 148 passed, 0 failed.
- Frozen reducer: `python3 -B verdict.py --check` gives `check PASS` (overall PARTIAL_PROGRESS_WITH_NOGOS).
- Lean: `make_lean.py` writes `lean/W49CCDynamical.lean` with 30 theorems (`make_lean.py:42-232`, `make_lean.py:235-276`). `lean_check.py` checks Lean 4.36.0, pure `Init` (no `import`), no `sorry`, `admit`, `axiom` or `native_decide`, zero warnings, and axioms within {`propext`, `Classical.choice`, `Quot.sound`} (`lean_check.py:77-119`). It applies one semantic mutation per theorem (30 in `lean_check.py:25-56`); mutations killed: 30 of 30 (`results/lean.json`: `all_mutations_killed` = true; it also records 30 theorems, 0 sorry, 0 warnings, 0 imports, Lean 4.36.0). Source check: `make_lean.py --check` PASS and `lean_check.py --check` PASS.
- Hygiene: `python3 -B hygiene.py` (add `--lane-only` to skip the mirror) checks for the banned token, host paths, the refuted prefix, consistency and regulator wording, network imports, strict JSON, droppings and mirror parity (`hygiene.py:265-274`). Result: `hygiene_clean=True`: lane 47 files and mirror 47 files (92 PDF streams decoded in each), 0 findings, mirror parity True.
- Replay: `python3 -B reproduce.py --check` re-verifies custody and replays W1 and W4 in full. It replays W3 single, $\alpha$, dynamical and exchange at $2^7$–$2^9$, and W2 common plus the $\gamma = \tfrac14$, $\omega$ profiles (`reproduce.py:139-158`, `reproduce.py:161-183`). Tolerances: roundoff 1e-08 absolute, physical 1e-06 relative, optimizer 0.0001 (`reproduce.py:41`). The first full replay against the Spark results flagged three leaves: the WTDiff Weyl zero-mode residual maximum, a roundoff-level number compared relatively because its own key is only `max`, and the crunch-field turnaround time and field value. Commit `feebde92` reclassifies exactly these (decision D15 gives the values and the measured noise floor); no computed value, threshold or label changes. Result after it: `check PASS` over 4117 numeric leaves (W1 349, W4 314, W3 2022, W2 1432) with 0 failures; largest differences: physical 7.27e-09 relative (W4), roundoff 9.58e-10 absolute (W1) and optimizer 5.58e-06 (the W4 turnaround field value), recorded in `results/replay.json`.
- Missed-roots rescan: `python3 -B w2_missed_roots.py --check` recomputes the rescan and compares it with `results/w2_missed_roots.json` under `reproduce.py`'s tolerances (`w2_missed_roots.py:174-193`). Result: 52 leaves compared, largest difference 0, 0 failures.
- Mirror parity: exact (`diff -rq` between the lane and the mirror is empty, 47 files each; `hygiene.py` reports `mirror_parity=True`).

## 7. Figures

All figures are written by `make_figures.py` (`make_figures.py:1106-1123`) in Arial only, from the results files and the frozen reducer.

![W1](figures/fig1_w1_unimodular.png)
*Figure 1 (W1; `make_figures.py:280-445`).* (a) Per-rung vacuum shifts (tree, CW, two-loop) over $\rho_\Lambda$; open markers are negative; reference lines at the leak and at the GR overshoot. (b) Leak and two-loop log10 vs $T_{rh}$ with the anomaly level, the thresholds and the $H_{\rm inf}/2\pi$ marker. (c) WTDiff deviations: WTDiff vs GR and GR control against the pass level; the wrong-coefficient statistic (zero) against its 0.001 threshold; context bars for the traceless maximum and the full-coupling minimum and median. (d) Largest Weyl zero-mode residual per family with $(\beta,\gamma,\delta)$ and zero-mode counts. [PDF](figures/fig1_w1_unimodular.pdf)

![W2](figures/fig2_w2_ckn.png)
*Figure 2 (W2; `make_figures.py:459-653`).* (a) UNIV, argument $\omega$, $\gamma = \tfrac14$: $\lvert\rho\rvert/\rho_\Lambda$ vs $\kappa$ per shape and dof, with roots, the natural band and the ±1 dex band. (b) Obstruction-bound $k_c$ ranges per class and shape, with the natural $k_c$ band for each $\gamma$. (c) T5 $\Delta\chi^2$ and $q_0$ at the roots against 5.991. (d) Histogram of passes over the natural matched rows, with the PARTIAL and BREAKTHROUGH zones. [PDF](figures/fig2_w2_ckn.pdf)

![W3](figures/fig3_w3_ramp.png)
*Figure 3 (W3; `make_figures.py:675-829`).* (a, b) $\varepsilon$ vs $A$ for gf and gg, hard and ramped, with OLS slopes, the pass line, the pass areas shaded and a zoom inset. (c) $\lvert\alpha - 1\rvert$ (species and bh_min) with the band and a monotonicity arrow. (d) IR commutator defect per back-reaction model vs $A$, with slopes, the smallest cocycle residual, ghosts and the slope-window guides. [PDF](figures/fig3_w3_ramp.pdf)

![W4](figures/fig4_w4_sequester.png)
*Figure 4 (W4; `make_figures.py:835-970`).* (a) log10($r_i/\rho_\Lambda$) per jump and their sum vs $N_{\rm turn}$. (b) Matter-trace $\Lambda_{\rm eff}/\rho_\Lambda$ with the ±1 dex band and $n_{\rm fitted}$. (c) Trap statistics against their thresholds (graviton loop, largest $P_\zeta$, $k_{dS}$ $\lvert 1+w\rvert$), with $\lambda_{H,\min}$ as text. (d) DESI variants: $\Delta\chi^2$ with $q_0$ and turnaround against 5.991. [PDF](figures/fig4_w4_sequester.pdf)

![Verdict](figures/fig5_verdict.png)
*Figure 5 (`make_figures.py:1059-1100`).* Verdict matrix: each mechanism's criteria as evaluated by the frozen reducer, with its label. [PDF](figures/fig5_verdict.pdf)

## 8. Open limits

1. **W1 control flaw.** The frozen wrong-coefficient statistic cannot detect the wrong coefficient on traceless sources (Section 2), so W1's label records a control failure, not a physics failure. AMD-01 was proposed after the results were seen and is not applied. A future gate must pre-register a control that is sensitive along the Weyl direction.
2. **W2 T4 regulator independence** was tested only across the 5 shapes in the grid. For GRAV, T4 is only the live gate status (`verdict.py:335-348`), with no continuation test.
3. **Missed roots.** The 0.25-dex rows rule misses 2 positive-$\rho$ roots of HARD / $\omega$ / $\gamma = \tfrac14$ / confined (Section 3; `w2_missed_roots.py`, `results/w2_missed_roots.json`). They fail T5, and the frozen reducer with them added still gives OBSTRUCTED (highest pass count 3), but the stored root set is incomplete. The rescan itself can still miss two crossings closer than 0.0002 dex.
4. **$\gamma = \tfrac12$** passes T5 only at $\kappa \le$ 3.67e-31. That is the ordinary $\Lambda$CDM fit with an unnatural regulator scale, not a natural solution.
5. **W3 caveats.**
   - The cocycle residual measures failure of a first-order derivation (coboundary) property. It does not show that the back-reaction is physical.
   - $\Delta = 3$ leaks into the IR ($\varepsilon_{IR}$ up to 1.98e-10).
   - All results are finite truncations: exchange matrices up to dimension 3600, areas up to $2^{21}$, dynamical rows up to 6 shells. $\varepsilon$ is computed as a Hermitian operator norm via `eigvalsh`.
6. **W4 scope.**
   - Sequestering removes the matter-loop vacuum jumps but not the graviton loop (110.51 decades).
   - The eternal-inflation and non-circularity traps fire.
   - The DESI pass does not discriminate: $\Lambda$CDM itself passes (3.787). Fit freedom: the $k_{dS}$ lattice ($\Lambda$CDM) fits $\Omega_m$ and $h$ with $r_d$ profiled; the crunch field adds the slope $s$ ($V_0$ is fixed by flatness); the CPL reference adds $w_0$ and $w_a$.
   - The $k_{dS}$ level is unobservable (largest $\lvert 1+w\rvert$ 2.02e-124).
   - The crunch-field turnaround time and field value are located at $H = 0$, where $E = \sqrt{E^2}$ limits the integrator: across platforms they agree only to a few parts in $10^{6}$ (decision D15). The report prints them to 4 significant figures.
   - The likelihood is the compressed 13-point DESI DR2 BAO vector with Planck priors on $r_d$ and $\Omega_m h^2$.
7. **$g_*$ = 185 = 106.75 (SM) + 78.25 (C1a-N1 desert)** is an input, not a derivation, and the lane uses two bosonic counts. W1's $g_*$ takes the pinned W48 count $n_B$ = 38, built in `exploratory/wave48_cosmo_dm_inflation_cc/pillar_m3.py:225-230`. There, rung 4 (`Axion_PQ_and_Phi1`) adds `delta_nB = 1 + 4`, so it counts the complex PQ scalar as one real dof. The frozen W2 field table lists both `axion` (1 dof, 2.57e-14 GeV; `design_gate.json:432-436`) and `PQ_radial` (1 dof, 1e+12 GeV; `design_gate.json:437-441`). W4's `species()` (`w4_sequester.py:140-151`) takes that table, so it counts 39 bosonic dof without the graviton, and its history reaches $g_\rho$ = 186 at $T_{rh,\max}$, against 185 in W1. W4 starts from W1's $T_{rh,\max}$; had its own count set the instant-reheating temperature, $T_{rh,\max}$ would change by $(185/186)^{1/4} - 1$ = -0.13%. That is negligible against the 0.553-dex spread of log10 $f$ across the $g_*$ variants, and no label depends on it.
8. **Nothing here is promoted.** The four mechanisms are finite-system, EFT and likelihood checks on fixed grids. None is evidence for full nonperturbative 4D quantum-gravity consistency. The W2 regulator scale $k_c$ is not identified with the Paper I or the Paper II nonlinear regulator. Those two regulators are distinct from each other and from the running scale $k$.
9. **Pinned inputs.** The W1 rung values, the inflation benchmark, the live-gate points, $\Lambda_{sp}$ and $\lambda_{H,\min}$ are copied from pinned W48 / W43 files, so errors there propagate unchanged.
10. **Stored W2 rows** are only the natural, matched and root rows. The obstruction scan covers log10 $k_c \in [-60, 60]$ only, and HARD T2 fails even at the top of that scan.
