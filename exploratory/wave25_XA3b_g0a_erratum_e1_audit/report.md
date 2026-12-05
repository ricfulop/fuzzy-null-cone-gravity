# Wave 25 Cross-Family Audit X-A3b-G0a-E1: External-Graviton Compton Engine (`5b130c16`) & Erratum E1 (`2c63746a`)

- **Audit Lane:** `X-A3b-G0a-E1` (`exploratory/wave25_XA3b_g0a_erratum_e1_audit/`)
- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`)
- **Audited Target:** `@photon` (`opus`), Core Link 1 `A3b` external-graviton Compton engine (`5b130c166ded902e6459ac4efde4fba5e69edcd9`) and `Erratum E1` beta handoff v2 (`2c63746a2845e0e6d24b9b332226852aa703fb2a`) in `exploratory/wave25_a_hgamma_dispersive/` (frozen target gate `2e64feeb`, amendment 01 `be5b1a17`)
- **Audit Branch & Freeze Commit:** `research/wave25-XA3b-g0a-erratum-e1-audit` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` all exit `1`); Task 0 freeze commit `8346a678a9f4652d91e64dbcbb17989451b1485f` (`design_gate.json` and `verdict.py` byte-immutable since freeze)
- **Compute & Spend:** `0` heavy compute jobs, `<= 2` CPU threads, `$0` cloud spend
- **Audit Verdict (grade-driven from frozen `verdict.py`):** **`AUDIT_AMENDED_MAJOR`** (`0 CRITICAL / 1 MAJOR / 4 MINOR / 6 PASS / 2 OPEN`)

## Executive Summary

Every physics amplitude, invariance law, diagram mutation, and Erratum E1 sign identity of `@photon`'s `5b130c16` (`A3b G0a`) and `2c63746a` (`Erratum E1`) bundle **passes independent verification to machine precision (`0` CRITICAL findings)** — and our audit closes three major validation blind spots beyond `@photon`'s original modulus-only check:
1. **Independent KLT / Exact Mandelstam Closure + Azimuthal Complex Phase Alignment (`P2`):** Completely independent of both `compton_feynman.py` and `treekit.py`, the exact KLT / Einstein–Maxwell closed forms ($|\mathcal{M}| = s^2/|t|$, $u^2/|t|$ for $\gamma h \to \gamma h$; $t^2/s$, $u^2/s$ for $\gamma\gamma \to hh$) match `compton_feynman.py` to `<= 1.44e-15` across all `32` channel-helicity configurations (`8` nonzero + `24` vanishing helicity-flip zeros `<= 3.43e-15`) and match `treekit.py` across **`32` distinct physical kinematic points (`1,024` tuples) to `<= 3.25e-15`**. Moreover, the complex amplitude ratio between the action-derived Feynman engine and the all-outgoing spinor kit is **not an arbitrary phase**: it equals the exact little-group azimuthal factor
   $$\frac{\mathcal{M}_{\rm Feyn}}{\mathcal{M}_{\rm kit}} = \exp\!\big(i\,(h_3 - h_4)\,\phi\big)$$
   across all 8 nonzero helicity configurations (`<= 2.75e-15`), with exact attractive overall sign `+1` at $\phi = 0$!
2. **All `12/12` External Photon U(1) & Graviton Diffeomorphism Ward Identities (`P2`):** Replacing external photon polarizations by $k_\mu$ yields **`0.00e+00`** (exact zero on all 6 tested photon legs), and replacing external graviton polarizations by linearized diffeomorphism modes $q_\mu \zeta_\nu + q_\nu \zeta_\mu$ yields **`<= 1.50e-15`** across all 6 tested graviton legs.
3. **Wider De Donder Gauge Sweep, 3rd Diagram Mutation & Analytic Explanation of `D21` (`P3`):** Invariance holds across $\xi \in \{-2.5, 0.3, 1.0, 3.7, 11.0\}$ (`<= 3.47e-16`), `S_EH = +1` cancels to `0.00e+00` (`3.43e-15` in target 2-point sweep), and all three diagram classes fail cleanly when dropped at $(1.1, 0.9, 0.4)$ on $\gamma h \to \gamma h$ `(1, 2, 1, 2)`: `no_contact = 0.0580` (`3.355` across target's full 2-point sweep), `no_hhh = 0.9114` (`2.227` across target's 2-point sweep), and newly added `no_photon_exchange = 0.1466`. We also explain `@photon`'s `D21` numerical observation analytically: in $\gamma^+\gamma^- \to h^+h^-$, the outgoing graviton polarization vectors $\varepsilon_3(\theta,\phi,+1)^*$ and $\varepsilon_4(\pi-\theta,\phi+\pi,-1)^*$ are parallel null vectors ($\varepsilon_3 \cdot \varepsilon_4 = 5.6\times 10^{-17}$), forcing the $s$-channel graviton diagram to vanish identically across arbitrary De Donder $\xi$.
4. **One Preregistered-Gate `MAJOR` at Audited Commit `2c63746a` (`XA3B-M1`, transparently closed post-freeze in `29bda6c1`):** At `2c63746a`, `Erratum E1` introduces `beta_g2_handoff_v2.json` (`7f8c4d10`, flipping Lorentzian mostly-plus `beta` to `+1/360` Dirac, `-1/720` scalar), yet `a3b/design_gate.json` (`inputs_frozen.beta_value`) and `tests/test_a3b_gate.py` still pinned superseded `v1` (`ad2fd3d4`) with no gate amendment migrating `A3b` to `v2` before sign-sensitive `G0b`/`G1`. After our Task 0 freeze at `2c63746a`, `@photon` closed this gap in follow-up commit `29bda6c1` (`a3b/design_gate_amendment_02.json`).
5. **Pure-Init Lean 4.36.0 Certificate (`AuditA3bG0aE1.lean`):** `20` theorems (`9` axiom-free), `0` imports, `0` warnings, allowed axioms only, `8/8` live failing mutations verified.

![X-A3b-G0a-E1 Audit Summary Figure](figures/xa3b_g0a_e1_audit.png)

## Findings Ledger

| ID | Probe | Grade | Summary |
|---|---|---|---|
| `XA3B-M1` | P4 | **MAJOR** | At audited commit `2c63746a`, `a3b/design_gate.json` `inputs_frozen.beta_value` and `tests/test_a3b_gate.py` still pin superseded `v1` (`ad2fd3d4`, wrong mostly-plus sign) with no amendment migrating `A3b` to `v2` (`7f8c4d10`) before sign-sensitive `G0b`/`G1` (transparently closed post-freeze in `29bda6c1` `amendment_02`). |
| `XA3B-m1` | P2 | **MINOR** | Gate says `>= 32 physical points` while `sweep()` tests `4` kinematic points × `32` helicities (`32` nonzero + `96` zeros) in modulus only without Ward checks (32 kinematics / `1,024` tuples, exact azimuthal phases, and `12/12` Ward identities closed by P2). |
| `XA3B-m2` | P3 | **MINOR** | `a3b/run_g0a.py` `ok` predicate omits `n_nonzero > 0` and a 3rd `no_photon_exchange` mutation (`14.66%` verified in P3); `reproduce.py` excludes `a3b_g0a.json` verification (memoizing `graviton_kinetic`/`photon_kinetic` accelerates sweep dramatically). |
| `XA3B-m3` | P5 | **MINOR** | `a3b/verdict.py` leaks invalid `KERNEL_MISMATCH` on `G0`/`G1`/`G3` (`(PASS,PASS,PASS,KERNEL_MISMATCH) -> A3B-CONDITIONAL`), masks downstream `FAIL` behind `G0=OPEN`, and conflates `G3=OPEN` with `HOLD`; `tests/test_compton_feynman.py` uses plain `json.load` and a tautological tamper check (`bad["G0a_grade"]="FAIL"; assert bad != data`). |
| `XA3B-m4` | P1 | **MINOR** | Target A3b/handoff tests omit duplicate-JSON-key (`object_pairs_hook`), control-byte, and banned-token checks across the lane (`0` actual defects across all `33` files at `2c63746a`). |
| `XA3B-P1` | P1 | **PASS** | Clean lineage off `70cee3f` (quarantine exit `1`), `a3b/design_gate.json` (`2e64feeb==2c63746a`) and `amendment_01` (`be5b1a17==2c63746a`) immutable, `18/18` SHA-256 pins verified, `0` JSON/control/banned errors across `33` files, `35/35` isolated clean-archive pytest PASS. |
| `XA3B-P2` | P2 | **PASS** | Independent KLT formulas match `compton_feynman` (`<= 1.44e-15`) and `treekit` across `32` kinematics / `1,024` tuples (`<= 3.25e-15`); `24/24` flip zeros vanish (`<= 3.43e-15`); exact complex phases `exp(i*(h3-h4)*phi)` match (`<= 2.75e-15`); `12/12` photon/graviton Ward IDs pass (`<= 1.50e-15`); crossing exact (`3.46e-16`). |
| `XA3B-P3` | P3 | **PASS** | Wider De Donder $\xi \in \{-2.5, 0.3, 1.0, 3.7, 11.0\}$ gauge invariance (`<= 3.47e-16`), `S_EH=+1` cancellation (`0.00e+00`), all 3 diagram mutations detected (`0.058`, `0.911`, `0.147` at test point; `3.355`/`2.227` in target sweep), D21 run-1 `FAIL` vs run-2 `PASS` + parallel-null-vector explanation, and Jacob–Wick exponents (`-2/0`, `-2/4`) verified. |
| `XA3B-P4` | P4 | **PASS** | Erratum E1 `beta_g2_handoff_v2.json` verified exact: Lorentzian mostly-plus `beta = -c_E(Q)` gives Dirac `+1/360` and scalar `-1/720` (`M=2m`: `+1/90`, `-1/180`), exact `v2=-v1` beta flip with unchanged `g2`/`f2`/`beta^2`, and byte-identical `v1` (`ad2fd3d4`). |
| `XA3B-P5` | P5 | **PASS** | All 7 `a3b/verdict.py` classes reachable (`A3B-PASS` iff all 4 gates `PASS`), `v1` and `v2` rebuild byte-identically from `a1_treekit_checks.json`, and `report.md`/`decisions.tsv`/results cross-consistent. |
| `XA3B-P6` | P6 | **PASS** | Pure-Init Lean 4.36.0 `AuditA3bG0aE1.lean`: `20` theorems (`9` axiom-free), `0` imports, `0` warnings, allowed axioms only, `8/8` live failing mutations verified. |
| `XA3B-O1` | P3 | **OPEN** | `G0b` (`O(beta)` and `O(beta^2)` pole factorization) and `G0c` (dimension-8 $R^2 F^2$ local contact basis) remain open at `2c63746a`. |
| `XA3B-O2` | P4 | **OPEN** | `A3b G1`–`G3` (Compton dispersive sum rule, HMRV functional certification, one-loop dimension-8 contact matching) remain open; `LINK1-PASS` not claimed. |

## Probe Verification Highlights

### P2: KLT Closed Forms, Complex Azimuthal Phases & 12/12 External Ward Identities
For $1 + 2 \to 3 + 4$ in CM coordinates ($s = 4 E^2$, $t = -2 E^2(1 - \cos\theta)$, $u = -2 E^2(1 + \cos\theta)$) with $\kappa/2 = 1$:
- $\gamma h \to \gamma h$: $|\mathcal{M}_{\lambda=\pm 1}| = s^2/|t|$, $|\mathcal{M}_{\lambda=\pm 3}| = u^2/|t|$, and all `12/16` helicity-flip entries vanish identically (`<= 3.43e-15` in `compton_feynman.py`).
- $\gamma\gamma \to hh$: $|\mathcal{M}(h_1 h_3 < 0)| = t^2/s$, $|\mathcal{M}(h_1 h_3 > 0)| = u^2/s$, and all `12/16` same-helicity entries vanish identically.
- Exact complex phase alignment at $(E, \theta, \phi) = (1.1, 0.9, 0.4)$: across all 8 nonzero helicity configurations of both channels, $\mathcal{M}_{\rm Feyn} / \mathcal{M}_{\rm kit} = \exp(i (h_3 - h_4) \phi)$ to `<= 2.75e-15`, confirming relative signs across helicity sectors and overall attractive sign `+1` at $\phi = 0$.
- External Ward identities (`12/12` legs across 3 nonzero channels): photon U(1) replacement $\varepsilon_\mu \to k_\mu$ gives **`0.00e+00`** on all 6 photon legs; graviton diffeomorphism replacement $\varepsilon_{\mu\nu} \to k_\mu \zeta_\nu + k_\nu \zeta_\mu$ gives **`4.07e-17` to `1.50e-15`** across all 6 graviton legs.

### P4: Erratum E1 Mostly-Plus Sign Verification & Gate Pointer Audit (`XA3B-M1`)
- From `a1b3_heat_kernel_dh` Euclidean coefficients $c_E^{\rm Dirac}(Q) = -1/360$ and $c_E^{\rm scalar}(Q) = +1/720$, Wick rotation to HMRV Lorentzian mostly-plus $(-,+,+,+)$ ($\mathcal{L} = -\mathcal{L}_E$ for curvature $\times F^2$) gives $\beta_L = -c_E(Q)$: $\beta_{\rm Dirac} = +\alpha/(360\pi m^2)$ (`+1/90` at $M=2m$) and $\beta_{\rm scalar} = -\alpha/(720\pi m^2)$ (`-1/180` at $M=2m$), preserving $\beta^2$, $g_2$, $f_2$, and `v1` (`ad2fd3d4`) byte-identically.
- Under `v2`, the SM hadronic $\beta_{\rm SM}$ box from `X-A1-G2G3` (`#1225`/`#1233`) flips linearly to `[+24.7104, +26.6534] GeV^-2` (`pi+-/K+-` sQED `-1.7885e-4 GeV^-2`), leaving $\beta^2 M^4 \in [4.1633\times 10^{-11}, 4.8438\times 10^{-11}]$ identically unchanged (formalized in `AuditA3bG0aE1.lean` `thm14`).
- At `2c63746a`, `a3b/design_gate.json` still pinned `v1` (`ad2fd3d4`) with no amendment migrating `A3b` to `v2` (`XA3B-M1`); `@photon` independently closed this in follow-up commit `29bda6c1` (`a3b/design_gate_amendment_02.json`).

## Reproduction

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 exploratory/wave25_XA3b_g0a_erratum_e1_audit/reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  pytest -p no:cacheprovider -W error -v exploratory/wave25_XA3b_g0a_erratum_e1_audit/test_gate.py \
  exploratory/wave25_XA3b_g0a_erratum_e1_audit/test_audit.py
```

## Honest Open Limits

1. **Tree-level minimal Einstein–Maxwell scope only (`XA3B-O1`, `XA3B-O2`):** This audit certifies `A3b G0a` (`5b130c16`) and `Erratum E1` (`2c63746a`). Higher-derivative $O(\beta)$ / $O(\beta^2)$ Compton factorization (`G0b`), dimension-8 $R^2 F^2$ local contact basis enumeration (`G0c`), twice-subtracted Compton sum rules (`G1`), functional positivity (`G2`), and one-loop SM dimension-8 contact matching (`G3`) remain unverified open stages; **`LINK1-PASS` is NOT claimed (`link1_pass_claimed: false`)**.
2. **Scope of the audited snapshot (`2c63746a`):** All probes replay deterministically from immutable git commit `2c63746a`; post-freeze builder commits (`54375d45`, `29bda6c1` `amendment_02`, and ongoing `G0b-pre`) are outside this frozen audit snapshot (with `29bda6c1` transparently acknowledged as closing `XA3B-M1`).
3. **Pure-Init Lean 4.36.0 scope:** `AuditA3bG0aE1.lean` machine-checks massless Mandelstam kinematics, KLT helicity ratios and forward equivalence, Jacob–Wick angular exponents and 16-configuration counting, `S_EH` cancellation, Erratum E1 Wick-rotation sign and $\beta^2$ invariance laws, `G0a` run-1/run-2 grading, and both verdict reducers; floating-point Feynman contractions, Ward residuals, and complex phase evaluations are verified independently in `audit_a3b_g0a_e1.py`.
