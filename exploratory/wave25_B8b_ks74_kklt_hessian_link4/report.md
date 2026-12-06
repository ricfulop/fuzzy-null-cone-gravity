# Wave 25 Lane B8b (`KS_74_4_{04,28}` Contracted-Bulk KKLT Hessian & Link 4 Audit)

- **Lane / Branch:** `exploratory/wave25_B8b_ks74_kklt_hessian_link4/` on `research/wave25-B8b-ks74-kklt-hessian-link4` (descended from `origin/main` `37e2de51`, strict `rc == 1` non-ancestor verification against quarantined `c3c4dca`, `a0a5f68`, `417c8be`).
- **Final Frozen Verdict (`verdict.py` `ffba3fa9…`, immutable since `0b477a6c`):**
  - **`verdict`:** `OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT`
  - **`gate_5_credit`:** `OPEN`
  - **`link3_full_pass_claimed`:** `false`
  - **`link4_day0_pass_claimed`:** `false`
  - **`compute_spend_usd` / `tracked_runs_launched`:** `$0` / `0`
- **All 6 Tasks COMPLETED (`H1`–`H6`):** 80-digit CKM94 calibration (`H1`), exact contracted-bulk `ker(q)` & `16/16` Farkas & `13/13` spread LP audit (`H2`), full `146×146` / `116×116` supergravity Kähler/Hessian & Farkas-to-F-Term no-go (`H3`), Link 4 gate reduction & exact-`Fraction` end-to-end pipeline verification (`H4`), strict zero-import 80-digit cross-check + **28 Pure-`Init` Lean 4.36.0 theorems (`17` zero-axiom, `0` `Classical.choice`, `10/10` live mutations rejected)** (`H5`), and 300-dpi Arial-only figure + exhaustive leaf-tamper `reproduce.py --check` (`H6`).

---

## 1. Executive Summary & Pfaffian-Independent SUSY No-Go Theorem

Under the three-way Link 3 / Link 4 split (`B8a` Kähler/extended cone, `B8b` 73-modulus KKLT Hessian & Link 4 screen, `B8c` flux-basis binding & $\alpha'$/GV control), Lane `B8b` ingests the final verified co-lane releases (`B8a D05` `d167930e`, `B8c D08` `19e9e7f0`, `B2 D26` `46d2c69e`, `X-B6b` `fbd264ed`, and `B1c` `8509785a`) and certifies two interlocking obstructions on the torsion-free (`det = 1`) `(74, 4)` Case I candidates (`KS_74_4_04` `R11`/`R13` and `KS_74_4_28` `R69`):

1. **Pfaffian-Independent Exact Farkas-to-F-Term SUSY No-Go (`H2` + `H3` + Lean `T10`–`T14`):**
   - Across all `7/7` `det = 1` `(74, 4)` Case I marks, the fluxless-`SO(8)` $\Delta = 0$ contracted-bulk neutral superpotential has rank strictly below `73` (`70/73` on `R11`/`R13` with obstructed `E3` rays `{16, 24, 40}`, `69/73` on `R69` with obstructed `E3` rays `{2, 11, 62, 79}`).
   - Every single $\Delta = 0$ obstructed `E3` ray $I_*$ admits an exact non-negative rational CY3 Mori-wall Farkas dual $y_{I_*} \ge 0$ (`36/36` `CY3`/`KV` duals verified with exact zero residual against `B8a D05` exported walls: `R11`: $t_{16} \ge 31,\; t_{24} \ge 174,\; t_{40} \ge 129$, plus shifted $t_{82} \ge 109$; `R69`: $t_2 \ge 87,\; t_{11} \ge 81,\; t_{62} \ge 18,\; t_{79} \ge 9$).
   - Because $y_{I_*}^T W = e_{I_*}^T$ with $y_{I_*} \ge 0$ and $\sum_r (y_{I_*})_r > 0$, multiplying by ANY open Kähler cone vector $W t > 0$ enforces **$t^{I_*} > 0$ everywhere on the entire open Kähler cone** (not merely the stretched cone $W t \ge 1$).
   - Since no fluxless neutral instanton wraps $D_{I_*}$, $\partial_{T_{I_*}} W \equiv 0$ identically for **all** Pfaffians $A_a \in \mathbb{C}$ (uniform or non-uniform). Therefore, both at tree level ($\hat\xi = 0$) and with the negative-$\xi_{\rm BBHL}$ $\alpha'^3$ correction ($\tilde{\mathcal{V}} = \mathcal{V} + \hat\xi/2 > 0$):
     $$D_{I_*} W = K_{I_*} W = -\frac{t^{I_*}}{2\tilde{\mathcal{V}}}\, W \ne 0 \qquad \forall\, W \ne 0, \;\; \forall\, A_a.$$
   - Simultaneously, every obstructed coordinate $I_* \in \ker(q)$ generates an exact continuous axionic shift symmetry $c_{I_*} \mapsto c_{I_*} + \alpha$ leaving $V_F(\tau, c)$ identically invariant, producing exact zero modes in the full `146×146` supergravity Hessian (`3` on `70/73`, `2` on `71/73`, measured live with `0.0` `O(1)`-shift $\Delta V_F$ and `0.0` Hessian residual).
   - Nonzero ambient $\mathbb{F}_2$ shifts (`01`, `10`, `11` on `R11`/`R13`; `1` on `R69`) fail Freed–Witten divisibility on the non-rigid `O7` divisor (`B2 D26` `all_nonzero_shifts_obstructed_on_nonrigid_o7 = true`), and `R11`/`R13` still retain obstructed `E3` rays inside the Farkas-certified set `{16, 24, 40, 82}`.

2. **Triangulation-Independent Spread & Negative-$\xi_{\rm BBHL}$ Control (`H2` + `H3` + `B8a D05` + `B8c D08`):**
   - `B8a D05` proves `stretched_aligned_feasible = false` across `4/4` chambers (`R11`, `R13`, `R69`, `KS_59_3_02 R7`), and exact triangulation-independent strong LP duals certify minimum bulk divisor spread $m^* = 101/3$ (`KS_74_4_04`), $107/39$ (`KS_74_4_28 R69`), $23/6$ (`KS_106_4_17 R19/R30`), vs feasible control $m^* = 1$ (`KS_59_3_02`).
   - Exact 80-digit $\xi_{\rm BBHL} = -\chi\zeta(3)/(2(2\pi)^3)$ gives `-0.3392215715` ($\chi = +140$), `-0.4942942899` ($\chi = +204$), and `-0.2713772572` ($\chi = +112$). Because $\hat\xi < 0$, the exact no-scale identity $K^{I\bar J} K_I K_{\bar J} = 3 + \frac{3\hat\xi}{4\mathcal{V} - \hat\xi} < 3$ (certified analytically, numerically across `4/4` chambers, at 80 digits, and in Lean `T18`), obstructing standard LVS non-SUSY stabilization as well.

Because no physical `73`-modulus bulk KKLT vacuum exists on `KS_74_4_{04,28}` within the neutral contracted-bulk sector, **no proxy spectrum is fabricated** (`fabricated_proxy_spectrum_used = false`), and `verdict.py` cleanly returns **`OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT`** (`gate_5_credit = "OPEN"`).

---

## 2. Task-by-Task Verified Quantitative Ledger (`H1`–`H6`)

| Task | Artifact (`SHA-256` prefix) | Key Verified Quantitative Measurements | Gate Threshold | Status |
|---|---|---|---|---|
| **H1** | `results/h1_calibration.json` (`7f975c34…`) | 80-digit CKM94 pairing err `1.55e-79`; pinned `01531709` rel err `1.82e-15`; `min(x_I) = 52.2655 > 2` | `<= 1e-12` | **COMPLETED** |
| **H2** | `results/h2_nullspace_and_farkas.json` (`156750ea…`) | `13/13` marks (`7/7` `det=1` `(74,4)` `ker >= 3`; `KS_106_4_17` `105/105`); `x=1` exact `(0,-2)` > `-9/4`; `16/16` R11 Farkas; `13/13` strong LP spread; 80d $\xi_{\rm BBHL}$ + outward $V_{\min}$ + `6/6` signed 5-shell `+6.51233152e-6` | Exact `Fraction` / `80d` | **COMPLETED** |
| **H3** | `results/h3_kklt_hessian_and_obstruction.json` (`bcb3aa79…`) | `13/13` `B8a D05` & `9/9` `B8c D08` consumer fields; `36/36` wall-bridge Farkas duals exact; `C5` `R11` (`506`) $\ne$ `R13` (`501`); complex-step Kähler `< 1.26e-11` (`4/4` chambers); live `146×146` `R11` FD vs analytic err `2.72e-8` (float64 across `21,316` entries); `R11` `ker(q)` exact `3` & `2` zeros (`0.0` residual); `KS_106` `1:2:3` tree err `0.00e+00` + BBHL breaking | Exact + `C1`–`C8` | **COMPLETED** |
| **H4** | `results/h4_link4_screen_and_controls.json` (`76153949…`) | Physical verdict `OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT` (`gate_5_credit = OPEN`), with EVERY physical gate derived programmatically from 5 digest-bound artifacts (`H1`, `H2`, `H3`, `B8a D05` `d6acfeec…`, `B8c` `c60e4029…`, `#9223`/`#9239`); production trust-boundary rejection of synthetic bundles & spoofed `B8a`/`B8c`/`H3` gates (`#9100`); separated `control_only=True` synthetic `73`-mod & `105`-mod controls (`SURVIVES_DAY0`, `EXCLUDED_95` veto, `h11=105` header-spoof reject, direct `104`-of-`105`-row incomplete ledger held OPEN `#9143`); exact `Cyg_X1_Cnsrv` `2 f_CD ± 1e-20` & `0.05 f_CD ± 1e-20` splits; exact nonlinear Fourier tube (`#4478`, `#4951`/`#4959`/`#5313`), binomial cone (`#4330/#4485`), Chebyshev (`#4363`), isotropic radial sphere (`#4936`/`#4970`), & singular PSD Schur (`#4679`/`#4693`/`#4992`) | Exact `Fraction` | **COMPLETED** |
| **H5a** | `results/h5_zero_import_crosscheck.json` (`6fb08925…`) | Strict zero-import AST-audited cross-check: `H1` `1.55e-79`, `H2` `36/36` Farkas & `1.45e-50` BBHL, **`H3` 80-digit `R11` `DW = 2.10e-83`, Cholesky pairing `2.20e-79`, 80-digit 2nd-order scalar FD `1.43e-34`, `ker(q) = 0.0`**, `H4` independent BHSR edge replay | `DW <= 1e-30`, `FD <= 1e-10`, `pair <= 1e-12`, `ker <= 1e-30` | **COMPLETED** |
| **H5b** | `lean/B8bCert.lean` (`ec3bfeb9…`) & `results/h5_lean_status.json` (`56e33f40…`) | Lean 4.36.0 **Pure-`Init` (`0` imports)**: **28 theorems** (`17` zero-axiom, **`0` `Classical.choice`**, `0` warnings/`sorry`/`native_decide`) + **`10/10` live mutations rejected** | `>= 20` thms, `>= 6` muts | **COMPLETED** |
| **H6** | `figures/b8b_overview.{png,pdf}`, `reproduce.py`, `wave25_handoff.json` | 300-dpi Arial-only (`Arial-BoldMT`, `ArialMT`) 4-panel figure (visually inspected, 0 overlaps); `reproduce.py --check` + **100% exhaustive live leaf-tamper rejection** on `wave25_handoff.json` | `300 dpi`, Arial-only, `100%` tamper | **COMPLETED** |

---

## 3. Hardened `H4` Exact-`Fraction` Certificate Engine (`b8b_exact_h4.py`)

Across `D08`–`D17`, all peer audit controls (`#3405`–`#5313`, `#9100`, `#9111`, `#9143`, `#9223`, `#9239`, `#9241`, `#11420`, `#11439`, `#11469`, `#11480`, `#11501`, `#11504`, `#11509`, `#11575`, `#11587`, `#11689`, `#11692`, `#11707`, `#11708`, `#11715`, `#11730`, `#11752`) were closed in pure exact `fractions.Fraction` arithmetic (zero `Cholesky`, zero `eigh`, zero binary64 collapse, zero uncertified `sqrt`):
- **Exact Matrix & Inertia Normalization (`#3511`, `#3829`, `#3873`, `#4074`, `#4096`, `#4124`, `#4146`, `#4171`):** Universal `_normalize_exact_matrix` / `_normalize_exact_vector` with strict shape/squareness/symmetry guards and exact $1\times 1$ + $2\times 2$ hyperbolic-pivot symmetric congruence inertia (`72/72` raw-int zero-diagonal $4\times 4$ permutations verified).
- **Divisor-Coordinate Fourier Isolation & Mandatory Nonlinear Tube Binding (`#3483`, `#3515`, `#3567`, `#3569`, `#3604`, `#4170`, `#4174`, `#4193`, `#4220`, `#4238`, `#4256`, `#4258`, `#4478`, `#4517`, `#4531`, `#4580`, `#4621`, `#4951`, `#4959`, `#5313`):** `certify_divisor_coord_fourier_isolation_exact` derives BOTH the linearized axis-response bound (`linearized_axis_response_pass`) and the exact nonlinear Fourier tube curvature + Gronwall bootstrap (`nonlinear_tube_bootstrap_pass`) from the **single** exact merged harmonic list and $G$-orthogonal `(v_dir, B_perp)` split — rejecting separable cosine-barrier escape controls (`#4478`), rejecting partial finite-time specifications (`d_tube_nonlinear` or nonzero `u0_forced` alone, `#4959`), and withholding `decisive_certificate` whenever $R_{\rm force} > 0$ omits finite-time bounds (`#4951`/`#5313`).
- **Exact Bucket, Chebyshev, & Conservative Energy Barriers (`#3933`, `#3995`, `#4110`, `#4131`, `#4145`, `#4160`, `#4275`, `#4288`, `#4314`, `#4328`, `#4330`, `#4337`, `#4351`, `#4363`, `#4485`, `#4613`, `#4616`, `#4625`, `#4651`, `#4666`, `#4668`, `#4679`, `#4693`, `#4936`, `#4970`, `#4992`):** Angle-cone-bound anchor & spacing (`certify_binomial_bucket_from_terms_exact`, marking scalar quadrature helper conditional), nonuniform order-$n$ moment fallback, exact 1D Chebyshev-$u$ factorization ($180 - 72 u^3 \to 1/1280$), isotropic radial-sphere boundary check without axial-disk shortcut (`#4936`/`#4970`, $1/32$ at $\lambda = -3/4$), and signed-multiplier + singular-PSD generalized Schur complement radial barriers (`135/3184`, `28119/7920800`, `19/3960` when $F \in \operatorname{range}(M)$ and exact rejection when $F \notin \operatorname{range}(M)$ at $2^{-80}$, rejecting $\lambda < 0$ on axial disks).
- **Production vs Synthetic Trust Boundary, Frozen `B8b-AMD-06` Complete Trust Root, Exact-Rational Direct BHSR, & Code-Pinned Upstream Geometry Registry (`#3175`, `#3248`, `#3637`, `#3643`, `#3722`, `#4066`, `#4067`, `#4176`, `#4273`, `#4433`, `#4505`, `#9100`, `#9143`, `#9223`, `#9239`, `#9241`, `#11420`, `#11439`, `#11469`, `#11480`, `#11501`, `#11504`, `#11509`, `#11575`, `#11692`, `#11707`, `#11708`, `#11715`, `#11730`, `#11752`):** Exact `Decimal`/`Fraction` replay of pinned `7887dd4` `E-Axiverse-fa` rules separating binary64-indistinguishable `2 f_CD ± 1e-20` and `0.05 f_CD ± 1e-20` edges, paired with a 21-mark code-pinned `(mark_id, primal_fan_sha256, S_type, source_handoff_sha256)` upstream geometry registry. Production `reduce_b8b_from_acyclic_manifest` strictly requires `control_classification == "PHYSICAL_VACUUM_CANDIDATE"` across all layers, rejects all synthetic/mock/proxy tokens and `allow_synthetic_expected_h11`, and loads the **frozen additive governance amendment `amendment_06.json` (`B8b-AMD-06`, SHA-256 code-pinned as `PINNED_AMD06_TRUST_ROOT_SHA256 = 18334697…`, also verified by `reproduce.py --check`; note `wave25_handoff.json` `ff67a480…` keeps `AMD-01..05` unchanged so frozen downstream `B8e D00` `B8b_D14_handoff` pin stays 0-byte compatible)**, which freezes `H1–H3` (`results/h1..h3.json`), `B8a D05` (`b8a_chambers_for_b8b.json`, matched **exclusively** by exact `primal_fan_sha256 == bound_fan_sha` with zero `mark_id` or prefix fallback), `B8c D08/D09` (`c3_bbhl_alpha_prime_control.json`), AND the complete Link-4 production trust root (`expected_manifest_sha256`, `solution_sha256`, `expected_corridor_evidence_sha256`, and `expected_corridor_owner_evidence_sha256`). Any future legitimate rebuild of `H1–H3` or non-empty physical Link-4 intake requires a new additive governance amendment re-pinning those digests and its code-pinned SHA-256; all `7/7` trust-root checks (AMD-06 hash, declared physical digests, per-slot blob bytes `#13`, solution pin, corridor map, corridor owner `#14`, and public-API manifest re-serialization `#15`) kill their mutants in `test_d08_exact_h4_and_manifest.py`, and internal `_trusted_root` test overrides are explicitly tagged `trusted_root_override: true` (`trusted_governance_amendment_sha256: null`). `task_h4` derives all physical gates programmatically from those 5 verified artifacts (zero hardcoded gate literals). Synthetic pipeline controls are strictly isolated in `reduce_b8b_synthetic_control_from_acyclic_manifest` (`control_only=True`, `production_verdict_claimed=False`, no top-level `verdict`/`gate_5_credit`), covering both `h11=105` header-spoof rejection and direct `104`-of-`105`-row incomplete ledgers under `h11=106` (`#9143`).
- **Co-Lane Pin Note (`#4952`, `@swift-photon #9090`):** Frozen `amendment_05.json` (`7ecc9e31…`) remains byte-identical; `B8c D09` (`891bc31c`) left both pinned `B8c` JSON outputs (`b8c_flux_alpha_prime_results.json` `ab43d18d…` and `wave25_b8c_handoff.json` `2098e1da…`) byte-identical to `B8c D08` (`19e9e7f0`). All lane scripts resolve `SCRATCH_ROOT` portably via `Path.home()` / `WAVE25_SCRATCH_ROOT` / `--scratch-root` (`#9111`).

---

## 4. Figure Overview

![Wave 25 Lane B8b Overview](figures/b8b_overview.png)

- **Panel A:** Exact triangulation-independent spread $m^*$ (`1`, `107/39`, `23/6`, `101/3`) and bulk neutral rank across `KS_59_3_02 R7`, `KS_74_4_28 R69`, `KS_106_4_17 R19`, and `KS_74_4_04 R11`.
- **Panel B:** Exact `B8a D05` CY3 Farkas lower bounds (`31, 174, 129` on `R11`; `87, 81, 18, 9` on `R69`) proving $t^{I_*} > 0$ on the open Kähler cone and blocking $D_{I_*} W = 0$ for all Pfaffians $A_a$.
- **Panel C:** Exact SUSY-AdS canonical pairing $m_\pm^2 / m_{3/2}^2 = x_I^2 - 2 \pm x_I$, $x=1$ companion pair `(0, -2) > -9/4`, BF minimum `x=1/2`, and live `R11` `146×146` negative-$\xi_{\rm BBHL}$ calibration benchmark (`80d DW = 2.1e-83`, `80d pair err = 2.2e-79`, `21,316`-entry FD err `2.72e-8`; explicitly tagged calibration control, not physical vacuum).
- **Panel D:** Escalation target `KS_106_4_17` (`105/105`, $\ker(q) = 0$): exact `1:2:3` tree-level Einstein-frame scaling (`0.00e+00`) broken by negative-$\xi_{\rm BBHL}$ $g_s^{-3/2}$ volume floors (`326.396 / 115.398 / 62.815`).

---

## 5. Honest Open Scope & Escalation Frontier

This `OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT` verdict is strictly scoped to the fluxless / ambient-neutral rigid-`E3` + `SO(8)` contracted-bulk KKLT sector on `(74, 4)` (`R11`, `R13`, `R69`). Three concrete directions remain **explicitly OPEN**:
1. **Full-Rank `KS_106_4_17` (`P2`/`dP0` rows `R19`/`R30`, `B1c` `8509785a`; note `dP1`/`F0` rows are `104/105` per `#9137`):** Torsion-free `det = 1`, `105/105` full contracted-bulk neutral rank at $\Delta = 0$ (`82` rigid `E3` + `23` `SO(8)` + smooth K3 `O7` ray `140` with `0` surface torsion across `210/210` `B2 D26` checks), `m* = 23/6` (`8.8×` tighter than `KS_74_4_04`), and `w[72,73]` / `w[4,5]` clearing `V_E = 200` (`V_min = 115.398 / 62.815`). Requires a dedicated `105`-modulus Kähler/Hessian lane plus `Re(tau) != 0` same-sign racetrack search.
2. **Non-Ambient Noether–Lefschetz Flux on `KS_74_4_28 R69` (`D_96`) at `X-B6b w[2]`:** `X-B6b` (`fbd264ed`) + exact Bézout/Chebyshev audits identify `w[2]` (`Q = 19`, exact seed `c0_init = 10`, five-shell stationary `tau_re = 10.000163`, relative shell phase `(s_2 - s_1) Re(tau) = 1/2 (mod 1)` per `#9144`, `g_s = 0.119450`, `|W_0| = 3.214e-4`, `+17.5` Case I headroom) as the unique retained 5-shell weak-coupling small-`|W_0|` survivor on `KS_74_4_28`. While ambient chirality-clean completion on `R69 D_96` is obstructed, strictly non-ambient Noether–Lefschetz flux in the rank-13 `{160, 40, 10}` glue coset (`-F^2 >= 2`) remains an open completion channel.
3. **Non-SUSY (`D_I W != 0`) or Mobile/Non-Neutral Instanton Completions:** Standard LVS is obstructed by $\chi > 0 \implies \xi_{\rm BBHL} < 0$; alternative non-SUSY or non-neutral completions are outside the frozen `0b477a6c` scope.

---

## 6. Reproducibility Commands

```bash
# Fast end-to-end integrity, pin custody, PDF font, & handoff leaf verification (<1s):
OMP_NUM_THREADS=1 python3 -I -B exploratory/wave25_B8b_ks74_kklt_hessian_link4/reproduce.py --check

# Full live recomputation of H1-H4, Pure-Init Lean 4.36.0 (28 thms + 10 muts), & Arial figures:
OMP_NUM_THREADS=1 python3 -I -B exploratory/wave25_B8b_ks74_kklt_hessian_link4/reproduce.py --check --full

# Complete regression & exhaustive 100% handoff leaf-tamper test suite:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B -m pytest -p no:cacheprovider -W error -q exploratory/wave25_B8b_ks74_kklt_hessian_link4/
```
