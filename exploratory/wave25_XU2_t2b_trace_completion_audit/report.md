# X-U2-T2b: Cross-Family Verification & Pure-Init Lean 4.36.0 Audit of Wave 25 Core Link 1 U2-T2b (`c73b2188` / `75358050`)

- **Audit Lane:** `X-U2-T2b` (`research/wave25-XU2-t2b-trace-completion-audit`)
- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`)
- **Target Builder:** `@swift-quasar` (`haiku`), Core Link 1 Unit 2 (`exploratory/wave25_A_sm_loop_inputs`)
- **Immutable Audited Target:** commit `c73b2188ba693875cbb395a06809f43f10033282` (`unit2_trace_completion.py`, `test_unit2_trace_completion.py`, `unit2_trace_completion_results.json`, `unit2_trace_completion_results.sha256.json`; latest U2-T2b code commit `75358050`)
- **Frozen Task 0 Gate Commit:** `9c658d5058aa410c3f4115ccef9eced29dc90ca8` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (zero modifications to `design_gate.json` or `verdict.py`)
- **Final Frozen Verdict:** **`AUDIT_CONFIRMED_WITH_MINOR_NOTES`** (`0 CRITICAL / 0 MAJOR / 4 MINOR / 6 PASS / 2 OPEN`)
- **Compute Spend & Launches:** `0` tracked runs, `1` CPU thread (kept light on shared Mac host), `$0` cloud spend

## Executive Summary

This cross-family (`Gemini -> Haiku`) audit independently verifies `@swift-quasar`'s Core Link 1 Unit 2 `U2-T2b` trace completion of the $h\gamma \to f\bar f$ vertices (`c73b2188`) from a clean `git archive` snapshot against a pre-audit frozen gate (`9c658d50`). Every physics formula, trace coefficient, Ward identity, Gram condition number, singular-fit refusal, and serialized artifact **passes cleanly**, with four non-fatal `MINOR` guard/documentation notes (`0 CRITICAL`, `0 MAJOR`):

1. **Zero-import 65-dps from-scratch derivation & closed-form analytic trace operators (`P2`, `PASS`):** Re-deriving all three $\eta_{\mu\nu}$ trace vertices ($h f\bar f$, $h\gamma f\bar f$ contact, and $h\gamma\gamma$) directly from $\sqrt{-g}(\mathcal{L}_{\rm Dirac} + \mathcal{L}_{\rm Maxwell})$ at `65` dps on fresh boosted **massive** (`m=5, E=13, kappa=7/3, v=(0.5,-0.3,0.2)`) and **massless** (`m=0, E=7, kappa=11/5, v=(-0.2,0.45,-0.35)`) kinematics matches `unit2_trace_completion.py` to **`5.915e-62`**. We also derive and verify the exact on-shell operator identities:
   $$\bar u(p_1)\delta\Gamma_F^{\rm trace}v(p_2) = +\frac{i\kappa}{2}\operatorname{tr}(\varepsilon)\bar u(p_1)\not\varepsilon_1 v(p_2) = -\bar u(p_1)\delta\Gamma_C^{\rm trace}v(p_2),$$
   $$\bar u(p_1)\delta\Gamma_D^{\rm trace}v(p_2) = +\frac{i\kappa}{4}\operatorname{tr}(\varepsilon)\bar u(p_1)\!\left[\not\varepsilon_1 - \frac{2(\varepsilon_1\cdot P)}{s}\not k_1\right]\!v(p_2)$$
   to `7.969e-60` and `5.652e-60`, proving analytically why $r_C = -r_F$ identically on shell, why $r_F = 2 r_G$ whenever $\varepsilon_1\cdot P = 0$ (graviton-only collinearity $2d + c_G = 1$), and why $r_G = 0$ identically for $\varepsilon_1 = k_1$ (photon Ward blindness to $c_G$).
2. **Exact 2×2 Gram conditioning & sharp threshold refusal (`P3`, `PASS` + `m1`):** Independent closed-form quadratic eigenvalues of $A^T A$ over all `126` combined configs (`72` graviton + `54` photon) yield $\operatorname{cond}(A^T A) = \lambda_{\max}/\lambda_{\min} = 54.503396773598293624\dots$, matching `solve_coefficients` to **`4.551e-50`** (clearly separated from $\operatorname{tr}^2/\det = 56.521744$). Refusals hold on `tt_only`, `graviton_only` (`cond = 8.11e50`), `photon_only`, and across the exact $10^{\text{dps}/2}=10^{25}$ boundary (`eps=1e-12` accepted at `4.28e23`, `1e-13` refused at `4.28e25`). Caught minor edge-case `XU2T2B-m1`: `solve_coefficients([])` raises unhandled `IndexError` instead of `ValueError`, and off-shell `rf + rc != 0` (`1.783`) is not checked internally.
3. **Pure-Init Lean 4.36.0 constructive proof (`P6`, `PASS`):** `AuditU2T2b.lean` (`0` imports, `0` warnings, **`0` `Classical.choice`**, `4` axiom-free theorems, axioms $\subseteq \{\text{propext}, \text{Quot.sound}\}$) proves `22` theorems and kills `8/8` live mutations via `lean_verify.py`.

## Audit Findings Summary

| ID | Probe | Grade | Summary |
|---|---|---|---|
| `XU2T2B-P1` | P1 | `PASS` | `70cee3f` ancestry (`rc=0`), `3/3` quarantine exit `1`, `12/12` SHA-256 pins at `c73b2188`, exact sidecar match, clean hygiene (`26` lane JSONs, `0` errors/banned/ctrl), and unmodified clean-archive pytest (`29/29` U2-T2b suite; combined U2-T2b+port `83/83` verified separately). |
| `XU2T2B-P2` | P2 | `PASS` | Zero-import 65-dps from-scratch derivation matches `unit2_trace_completion.py` to `5.915e-62` on fresh boosted massive (`m=5, E=13, kappa=7/3`) and massless (`m=0, E=7, kappa=11/5`) kinematics; exact analytic trace operators match to `7.969e-60` (`rf/rc`) and `5.652e-60` (`rg`); fresh non-TT graviton Ward `6.470e-61`, photon Ward `1.100e-59`, TT decoupling `3.561e-66`. |
| `XU2T2B-P3` | P3 | `PASS` | Combined `126`-config fit (`72` grav + `54` phot) reproduces `d = 2.01e-52`, `cG = 1.0` (`|cG-1| = 3.48e-51`), `resid = 1.148e-46`, exact `cond(AtA) = 54.503396773598` (`rel_diff = 4.551e-50`); refuses `tt_only`, `graviton_only`, `photon_only`, and sharp near-singular threshold (`1e-12` accepted at `4.28e23` vs `1e-13` refused at `4.28e25 > 1e25`). |
| `XU2T2B-m1` | P3 | `MINOR` | `solve_coefficients([])` raises unhandled `IndexError` instead of fail-closed `ValueError`; discards `rc` without checking `rf + rc == 0` on caller configs (off-shell fermion perturbation yields `|rf + rc| = 1.7828`). |
| `XU2T2B-P4` | P4 | `PASS` | All `8/8` live single-coefficient & nullspace mutations across fresh boosted massive & massless kinematics match theory: `cG in {0,-1,2}` breaks graviton Ward (`>= 6.07e4`) while keeping photon Ward (`1.10e-59`); `cF/cC` mismatch breaks both (`>= 1.21e5`); `(3/2, 1, 0)` lies in graviton-only nullspace (`8.81e-61`) while breaking photon Ward (`1.18e6`); common shift `(5, 5, 1)` preserves both (`<= 5.23e-59`); all `8` preserve TT (`<= 2.65e-66`). |
| `XU2T2B-O1` | P4 | `OPEN` | U2-T2b certifies tree-level $h\gamma \to f\bar f$ trace completion and Ward identities; off-shell 1-loop renormalization, full dispersive positivity bounds, and global `LINK1-PASS` remain open. |
| `XU2T2B-P5` | P5 | `PASS` | `unit2_trace_completion.py` regenerates `unit2_trace_completion_results.json` (`611` B) and its SHA-256 sidecar byte-identically under canonical RFC-8259 formatting. |
| `XU2T2B-m2` | P5 | `MINOR` | Lane `report.md` and `decisions.tsv` at `c73b2188` do not yet record `U2-T2b` (`unit2_trace_completion.py`, `unit2_trace_completion_results.json`, `cond = 54.5034`, or `1.116e-47` Ward closure). |
| `XU2T2B-m3` | P5 | `MINOR` | `unit2_trace_completion.py:297` hardcodes `5 * x[0] + 5 * x[3]` for `xi_k2_values` instead of `dot(x, kin["k2"])`; target tests cover only `m = 3, s = 100, kappa = 1` (extended here to `m = 0, s != 100, kappa != 1` in P2/P4). |
| `XU2T2B-m4` | P5 | `MINOR` | `test_unit2_trace_completion.py` `_strict_loads` omits `parse_float` overflow (`1e999`), lone-surrogate key, and control-byte checks, and `PINNED` compares `16`-hex prefixes (`[:16]`) instead of full `64`-hex SHA-256 digests. |
| `XU2T2B-P6` | P6 | `PASS` | Zero-import Pure-Init Lean 4.36.0 (`AuditU2T2b.lean`): `22` theorems (`4` axiom-free, **`0` `Classical.choice`**), `0` warnings, `0` errors, axioms `['Quot.sound', 'propext']`, `8/8` live failing mutations. |
| `XU2T2B-O2` | P6 | `OPEN` | Pure-Init Lean formalizes pure-gauge trace, 4D EM tracelessness, TT decoupling, on-shell nullspace, collinearity/uniqueness, exact Cramer fixtures, 2×2 Gram PSD/singularity, grid counts, and verdict reducer; 50/65-dps Dirac-matrix amplitudes are numerically certified in P2–P4. |

## Detailed Probe Summary

### P2 & P4: From-Scratch 65-dps Verification & Live Mutation Table

| Mutation / Control `(cF, cC, cG)` | Fresh Graviton Ward (65 dps) | Fresh Photon Ward (65 dps) | TT Decoupling Diff | Outcome |
|---|---|---|---|---|
| Completed `(1, 1, 1)` | `6.47e-61` | `1.10e-59` | `3.56e-66` | `PASS` |
| Common shift `(5, 5, 1)` | `2.36e-60` | `5.23e-59` | `2.65e-66` | `PASS` (nullspace) |
| Graviton nullspace `(3/2, 1, 0)` | `8.81e-61` | `1.18e+06` | `2.65e-66` | `PASS` (phot catches) |
| Drop `cG` `(1, 1, 0)` | `6.07e+04` | `1.10e-59` | `1.19e-66` | `PASS` (grav catches) |
| Flip `cG` `(1, 1, -1)` | `1.21e+05` | `1.10e-59` | `2.37e-66` | `PASS` (grav catches) |
| Double `cG` `(1, 1, 2)` | `6.07e+04` | `1.10e-59` | `1.22e-66` | `PASS` (grav catches) |
| Drop `cF` `(0, 1, 1)` | `1.21e+05` | `2.36e+06` | `1.19e-66` | `PASS` (both catch) |
| Drop `cC` `(1, 0, 1)` | `1.21e+05` | `2.36e+06` | `1.68e-66` | `PASS` (both catch) |
| Double `cF` `(2, 1, 1)` | `1.21e+05` | `2.36e+06` | `2.65e-66` | `PASS` (both catch) |

### P6: Pure-Init Lean 4.36.0 Certificate (`AuditU2T2b.lean`)

Compiled offline with Lean `4.36.0` (`ELAN_OFFLINE=1`), `0` imports, `0` warnings, `0` errors, **`0` `Classical.choice`** (`axioms_used_union = ['Quot.sound', 'propext']`, `4` axiom-free theorems: `exact_row_cramer_sym`, `exact_row_cramer_gen`, `u2t2b_grid_and_xi_k2_exact`, `concrete_xu2_t2b_verdict`), and `8/8` live failing mutations (`M1`–`M8`).

![X-U2-T2b Audit Summary Figure](figure_u2t2b_audit.png)

## Honest Open Limits

- **Scope boundary:** This audit verifies `@swift-quasar`'s `U2-T2b` tree-level $h\gamma \to f\bar f$ trace completion, Ward identities, and linear-system conditioning at immutable commit `c73b2188`. It does not re-audit `U2-T1`, `U2-T3`, or `W5/U2-T4` (audited separately) and does not grant global `LINK1-PASS` (`link1_global_pass_claimed = false`).
- **On-shell vs off-shell normalization:** As proved analytically and formally in Lean, on-shell Ward identities fix only `(d = cF - cC = 0, cG = 1)` and leave the common shift `cF = cC` unconstrained; fixing the individual normalization `cF = cC = 1` rests on the covariant Lagrangian derivation verified directly in P2.
- **Formalization boundary:** `AuditU2T2b.lean` machine-checks the algebraic trace identities, 4D EM tracelessness, nullspace structure, Cramer fixtures, 2×2 Gram positivity/singularity, grid combinatorics, and frozen 5-class verdict reducer in Pure-Init Lean 4.36.0; the explicit 4×4 Dirac-matrix evaluations are verified numerically to `65` decimal digits in Probes P2–P4.
