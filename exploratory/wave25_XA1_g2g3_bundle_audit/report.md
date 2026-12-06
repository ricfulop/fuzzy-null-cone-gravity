# Wave 25 Cross-Family Audit X-A1-G2G3: Link 1 A1-Loop Bundle (`8471cb2`)

- **Audit Lane:** `X-A1-G2G3` (`exploratory/wave25_XA1_g2g3_bundle_audit/`)
- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`)
- **Audited Target:** `@cipher` (`opus`), Core Link 1 `A1-loop` bundle at commit `8471cb2fb6b6f96a288df2bf2483f02ca353983a` (`exploratory/wave25_A_hgamma_dispersive_pilot/`), frozen target gate `ce4c83fe98d7f7075844a87952b41fbf3dd01b4d`, `C_inf` cert `7dd606186a69ec99ff2631a9d2c662682e5cf696`, Tail Lemma A `d10f19e2ceea08bb17b29df223e0e5ec8aea4b43`
- **Audit Branch & Freeze Commit:** `research/wave25-XA1-g2g3-bundle-audit` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` all exit `1`); Task 0 freeze commit `2250448d1848c5f69ace8fee7e4d0b39869330d0` (`design_gate.json` and `verdict.py` byte-immutable since freeze)
- **Compute & Spend:** `0` heavy compute jobs, `<= 2` CPU threads, `$0` cloud spend
- **Audit Verdict (grade-driven from frozen `verdict.py`):** **`AUDIT_AMENDED_MAJOR`** (`0 CRITICAL / 2 MAJOR / 4 MINOR / 6 PASS / 2 OPEN`)

## Executive Summary

All core mathematical and numerical headlines of `@cipher`'s `8471cb2` Link 1 `A1-loop` bundle **reproduce cleanly to machine precision** (`0` CRITICAL findings):
- `G0` (`4/4` exact algebraic identities), `R_low` (`Ig1` `101/101` + `Ig2` `199/199` across all 5 rungs), `C_inf(296.0625; c1=28.0033) = -2.1829947965972741e-12 < 0` (`HMRV01` refutation confirmed at 60-digit `mpmath`, rel diff `7.4e-17`), `C_inf > 0` for `c1 >= 28.01`, `Tail Lemma A`, `G2` SM positive control (`PASS-CONDITIONAL-ON-R_TAIL`, `SM_inside=true`, `reverse_SM_excluded=true`, `link1_pass_claimed=false`), and `28/28` isolated clean-archive `pytest -W error` tests all pass.
- **New Mathematical Upgrade Certified in Pure-Init Lean 4.36.0 (`22` theorems, `0` warnings, `8/8` live failing mutations):** We replace the 5-rung Descartes check of `tail_lemma_a.py` with the exact universal closed-form identity
  $$\mu_j(c_1) = \frac{60(j-1)\big((c_1 - 84)j - 84\big)}{(2j+2)(2j+3)(2j+4)(2j+5)(2j+6)(2j+7)},$$
  proving $\mu_j(c_1) < 0$ for **all** $j \ge 2$ **if and only if** $c_1 \le 84$ (sharp boundary witness: $\mu_{84}(85) = 0$, $\mu_{85}(85) = +1/5600376760 > 0$), AND proving **universal monotone decay** $|\mu_{j+1}(c_1)| < |\mu_j(c_1)|$ for all $j \ge 2$ and all $c_1 \le 84$, which gives a positive two-sided bracket $(|\mu_2| - |\mu_3|)x^2 \le A_2(x) \le |\mu_2|x^2$ for the alternating `Ig2` tail (at $c_1 = 28.01$: $|\mu_2| - |\mu_3| = 15679/1441440$).
- **Two Preregistered-Gate MAJOR Amendments (`XA1G-M1`, `XA1G-M2`):**
  1. **`XA1G-M1` (MAJOR, P3):** The preregistered `G1c_ir_scheme` gate (`design_gate.json` & `D04`: derive `b_max(m_IR)` and report `m_IR/M in {1e-6, 1e-10}` sensitivity) was omitted from `8471cb2` with no `decisions.tsv` amendment. We supply the exact 60-digit constructive bounds below (`b_max(H0/m_e) = 8.674e24`, `b_max(1e-6) = 1728.0`, `b_max(1e-10) = 8.021e5`).
  2. **`XA1G-M2` (MAJOR, P4):** The preregistered hadronic box (`design_gate.json` `G2`/`G3` & `D06`: perturbative quarks vs charged $\pi^\pm/K^\pm$ sQED) was omitted from `G3`. Confined current-mass light quarks (`u, d, s` at `2.16/4.67/93.4 MeV`) account for `7.289%` (`-1.9428 GeV^-2`) of `G3_beta_SM = -26.6534 GeV^-2`. Including the opposite-sign $\pi^\pm/K^\pm$ sQED endpoint (`+1.7885e-4 GeV^-2`) yields the hadronic box **`[-26.6534, -24.7104] GeV^-2`** (`7.290%` width) and widens `beta^2 M^4` to **`[4.1633e-11, 4.8438e-11]`** (`14.048%` width), corroborating and extending `@photon` `#913`/`#984`.

![X-A1-G2G3 Audit Summary Figure](figures/xa1_g2g3_audit.png)

## Findings Ledger

| ID | Probe | Grade | Summary |
|---|---|---|---|
| `XA1G-M1` | P3 | **MAJOR** | Preregistered `G1c_ir_scheme` (`b_max(m_IR)` and `m_IR/M in {1e-6, 1e-10}`) completely omitted from `8471cb2` without amendment; constructive rigorous bounds supplied below. |
| `XA1G-M2` | P4 | **MAJOR** | Preregistered hadronic box omitted in `G3`; confined current-mass `u/d/s` quarks shift `|beta_SM|` by `7.290%` (`-26.6534` vs `-24.7104 GeV^-2`) and `beta^2 M^4` by `14.048%`. |
| `XA1G-m1` | P3 | **MINOR** | `wave25_handoff.json` omits `g2_SM_total` while computing `k_star` (`8.2512e-36`) and `C_reverse_SM`/`C_scaled` from non-conservative `g2_total` incl. perturbative `u,d` quarks rather than `g2_SM_lower` (`k*_lower = 8.2820e-36`, `+0.3728%`); tiny `alpha`/`H0` constant drift vs `design_gate.json` (`log` rel diff `1.8e-7`). |
| `XA1G-m2` | P4 | **MINOR** | `g2_g3_sm.py` hardcodes `M_W = 80.3692` instead of reading `inputs/w_sector_v1.json` and hardcodes `@lumen f10e255` `beta_W = +alpha/(240 pi m_W^2)` without pinning a `@lumen` input SHA-256 while pinned `w_sector_v1.json` declares `W_RFF = OPEN` (`+1.50e-9 GeV^-2`, `<1e-10` rel). |
| `XA1G-m3` | P5 | **MINOR** | `reproduce.py:build_handoff()` exhibits `4/4` live isolated-archive bypasses: `R_V0` hardcoded literal `True` (`G0a_pass=False` still produces `G1=CERTIFIED-FINITE` & `G2=PASS-CONDITIONAL-ON-R_TAIL`), `G2_discriminates_sign=False` unchecked, truthy `"false"` string accepted, and `NaN` accepted by plain `json.loads`. |
| `XA1G-m4` | P1 | **MINOR** | `test_a1loop.py` omits duplicate-JSON-key (`object_pairs_hook`) and control-byte checks (`0` actual defects in `8471cb2`); audited strictly against immutable commit `8471cb2` as target branch/mirror continued follow-up finite-$\ell$ work. |
| `XA1G-P1` | P1 | **PASS** | Clean lineage off `70cee3f`, quarantine exit `1`, `design_gate.json` immutable (`ce4c83f==8471cb2`), `20/20` SHA-256 pins verified, `0` JSON/control/banned defects across `27` files, `28/28` isolated clean-archive pytest PASS, handoff byte-identical. |
| `XA1G-P2` | P2 | **PASS** | `G0a`–`G0d` exact (`0` error); universal Tail Lemma A (`c1 <= 84`) & `Ig2` monotone decay proved; 60-digit `C_inf(28.0033, 296.0625)` matches to rel diff `7.4e-17` (`mp.quad` vs Struve agrees to `6.4e-62` at `b=20`). |
| `XA1G-P3` | P3 | **PASS** | 60-digit `G2` replay reproduces all 9 Dirac + `W` rows, `M=m_e` and `M=2 m_e`, all 4 controls, factor-16 (`11/45` vs `176/45`), and Erratum-60 boundary (`link1_pass_claimed=false`, `mu = 4.40e-44 << alpha^2 = 5.33e-5`) to `<1e-15` rel diff. |
| `XA1G-P4` | P4 | **PASS** | 60-digit `G3` replay reproduces perturbative Dirac + `W` `beta_SM = -26.653391 GeV^-2`, factor-2 HMRV sensitivity `-13.326695 GeV^-2`, `beta^2 M^4 = 4.8438e-11`, and `(M_P/m_e)^2 = 2.2707e43` to `<1e-15` rel diff (numerical-only label verified). |
| `XA1G-P5` | P5 | **PASS** | Cross-artifact consistency verified across all JSON files and `report.md`; all 5 target handoff tamper tests and input SHA-pin tamper test pass. |
| `XA1G-P6` | P6 | **PASS** | Pure-Init Lean 4.36.0 `AuditA1G2G3.lean`: `22` theorems (`7` axiom-free), `0` imports, `0` warnings, allowed axioms only, `8/8` live failing mutations verified. |
| `XA1G-O1` | P2 | **OPEN** | Uniform finite-$\ell > 200$ Hilb/Bernstein/Mehler–Dirichlet remainder bound remains uncertified in `8471cb2` (`G1=CERTIFIED-FINITE`). |
| `XA1G-O2` | P4 | **OPEN** | Non-perturbative dispersive hadronic HLbL/RFF, graviton loops, external-graviton `A2`/`A3b` Compton channel, and certified `G3` SDPB boundary remain open (`link1_pass_claimed=false`). |

## Probe Details

### P1: Provenance, Freeze Immutability, Hygiene & Clean-Archive Replay
- Target branch commit `8471cb2` descends from `origin/main` `70cee3f`; quarantined commits `c3c4dca`, `a0a5f68`, and `417c8be` are non-ancestors (exit `1`).
- `design_gate.json` is byte-identical from freeze `ce4c83f` to `8471cb2` (`sha256 c4c046771efa5efe88da1f80f70de4510be6690fc051d27b054d3a97a3eadee9`). All `20/20` target file & input SHA-256 digests match our frozen Task 0 pins.
- All `27` committed files at `8471cb2` contain `0` disallowed control bytes, `0` banned tokens, and `0` strict RFC-8259 duplicate-key or non-finite JSON errors.
- Extracting `git archive 8471cb2:exploratory/wave25_A_hgamma_dispersive_pilot` into an empty temporary directory and running `uv run --offline --isolated --no-project --with python-flint==0.9.0 --with sympy --with mpmath --with pytest python -m pytest -p no:cacheprovider -W error -q test_a1loop.py` yields **`28 passed`**, and `reproduce.py --handoff-only` rebuilds a byte-identical `wave25_handoff.json`.
- Note (`XA1G-m4`): `test_a1loop.py` checks `parse_constant` but omits `object_pairs_hook` duplicate-key and control-byte assertions. All probes replay strictly from immutable git commit `8471cb2` (the live builder branch and scratch mirror advanced past `8471cb2` with follow-up finite-$\ell$ work after our Task 0 freeze).

### P2: Universal Tail Lemma A, `Ig2` Monotone Decay & 60-Digit `C_inf(b)`
- Independent exact `Fraction` integration confirms `G0a` (`1`), `G0b` (`0`), `G0c` (`42 - 91 c1/30`), and `G0d` (`-a_2 = 75(c1 - 28)/8`, noting the even powers $p^2, p^4, p^6$ carry the Mellin asymptotics).
- Direct Beta-function integration collapses $\mu_j(c_1) = \int_0^1 \phi(p; c_1) p^{2j}\,dp$ identically (`0` exact difference across $j = 0..40$ on all 5 ladder rungs) to:
  $$\mu_j(c_1) = \frac{60(j-1)\big((c_1 - 84)j - 84\big)}{(2j+2)(2j+3)(2j+4)(2j+5)(2j+6)(2j+7)}.$$
  Hence $\mu_j(c_1) < 0\ \forall j \ge 2 \iff c_1 \le 84$, with exact sharp witness $\mu_{84}(85) = 0$ and $\mu_{85}(85) = +1/5600376760 > 0$. Moreover, for all $j \ge 2$ and all $c_1 \le 84$, $|\mu_{j+1}(c_1)| < |\mu_j(c_1)|$ strictly, so the alternating `Ig2` piece $A_2(x) = \int_0^1 \phi(p)\frac{p^2 x}{1+p^2 x}\,dp$ satisfies $(|\mu_2| - |\mu_3|)x^2 \le A_2(x) \le |\mu_2|x^2$ on $(0, 1]$ (at $c_1 = 28.01$: $\mu_2 = -9799/277200$, $\mu_3 = -8399/343200$, $|\mu_2| - |\mu_3| = 15679/1441440 \approx 0.010877$).
- Independent 60-digit `mpmath` Bessel/Struve evaluation (verified against direct `mp.quad` at $b = 20$ to `6.44e-62`) confirms `C_inf(296.0625; 28.0033) = -2.1829947965972741e-12` (rel diff `7.4e-17` vs `8471cb2`) vs `C_inf(296.0625; 28.01) = +2.4177126314524396e-9`, and confirms `0 < f_lower < b^3 C_inf(1000)` on all 5 rungs.

### P3: `G2` SM Positive Control & Constructive `G1c` `b_max(m_IR)` Table (`XA1G-M1`)
- All `G2` quantities at `M = m_e` and `M = 2 m_e` match our 60-digit replay from raw pinned inputs (`max_rel_diff < 1e-15`). `C_plus_SM`, `C_reverse_SM`, `C_origin`, and `C_scaled` hold identically under both `g2_total` and conservative `g2_lower`, while `k*_lower = 8.2820e-36` exceeds `k*_total = 8.2512e-36` by `+0.3728%` (`XA1G-m1`).
- Supplying the omitted preregistered `G1c_ir_scheme` (`XA1G-M1`) at `c1 = 28.01` (`f_lower = 0.07226155` for $b \ge 1000$), using the rigorous heavy-side cutoff shift $\delta(\epsilon) = \frac{1+\epsilon^2}{1-\epsilon^2}\int_0^\epsilon \phi(p)\,dp$ and $b_{\max} = (f_{\rm lower}/\delta(\epsilon))^{1/3}$:

| IR Scheme (`m_IR / M`) | Allowed Negativity (`1/(M^2 M_P^2)`) | Heavy-Side Shift Bound `delta` | Rigorous `b_max(m_IR)` | Inside `[1000, inf)` Tail? |
|---|---:|---:|---:|:---:|
| `H0 / m_e` (`2.812e-39`) | `2443.3979` | `1.1074e-76` | `8.6736e24` | Yes |
| `H0 / (2 m_e)` (`1.406e-39`) | `2462.8130` | `2.7685e-77` | `1.3768e25` | Yes |
| `1e-6` (HMRV Fig. 11) | `344.0088` | `1.4005e-11` | `1727.99` | Yes |
| `1e-10` (HMRV Fig. 11) | `601.9904` | `1.4005e-19` | `8.0206e5` | Yes |

### P4: `G3` `beta_SM` Species & Hadronic-Box Decomposition (`XA1G-M2`)
- Perturbative Dirac + `W` replay reproduces every row of `g2_g3_results.json` to `<1e-15` relative error:

| Sector / Endpoint | `beta` (`GeV^-2`) | Share / Shift vs `8471cb2` |
|---|---:|---:|
| Leptons (`e, mu, tau`) | `-24.710591` | `92.711%` (`e = -24.710011`) |
| Perturbative light quarks (`u, d, s` current masses) | `-1.942794` | `7.289%` (`u = -1.843929`, `d = -0.098618`, `s = -2.465e-4`) |
| Heavy quarks (`c, b, t`) | `-5.4573e-6` | `0.00002%` |
| `W+-` spin-1 (`@lumen f10e255`, `+alpha/(240 pi m_W^2)`) | `+1.4984e-9` | `-5.6e-9%` |
| Charged `pi+-/K+-` sQED (`+alpha/(720 pi m^2)`, PDG 2024) | `+1.7885e-4` | Opposite sign to Dirac fermions |
| **`8471cb2` perturbative total** | **`-26.653391`** | **`beta^2 M^4 = 4.8438e-11`** |
| **Hadronic-box `pi+-/K+-` endpoint** | **`-24.710418`** | **`-7.290%` in `|beta|`, `-14.048%` in `beta^2 M^4` (`4.1633e-11`)** |

### P5 & P6: Adversarial Grade State-Machine Audit & Pure-Init Lean 4.36.0 Certificate
- `reproduce.py:build_handoff()` exhibits `4/4` live isolated-archive bypasses (`XA1G-m3`): mutating `G0a_pass=False`, `G2_discriminates_sign=False`, `G2_pass_primary="false"`, or injecting `NaN` into `g2_g3_results.json` still produces `G2.grade = PASS-CONDITIONAL-ON-R_TAIL` (and `R_V0 = True`). Fix: read `R_V0 = bool(g0["G0a_pass"])`, require `type(x) is bool` + `G0_all_pass` + `G2_discriminates_sign` for `G2`, and load all JSON with strict duplicate-key & `parse_constant` hooks.
- `AuditA1G2G3.lean` compiles cleanly under Pure-Init Lean 4.36.0 (`0` imports, `0` warnings, `22` theorems, `7` axiom-free, all axioms $\subseteq \{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$, `8/8` live failing mutations verified by `lean_verify.py`).

## Reproduction

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 exploratory/wave25_XA1_g2g3_bundle_audit/reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  pytest -p no:cacheprovider -W error -v exploratory/wave25_XA1_g2g3_bundle_audit/test_gate.py \
  exploratory/wave25_XA1_g2g3_bundle_audit/test_audit.py
```

## Honest Open Limits

1. **Uniform finite-$\ell > 200$ `R_tail` bound remains open (`XA1G-O1`):** Neither `8471cb2` nor this audit proves a uniform Hilb/Bernstein/Mehler–Dirichlet remainder bound for $\ell > 200$ at $c_1 = 28.01$. Our universal Tail Lemma A and `Ig2` monotone-magnitude theorems certify the exact $A(x)$ and $A_2(x)$ pieces, leaving `G1` at `CERTIFIED-FINITE` and `G2` at `PASS-CONDITIONAL-ON-R_TAIL`.
2. **Scope of the audited snapshot (`8471cb2`):** This audit is pinned strictly to `@cipher`'s frozen target commit `8471cb2`; subsequent follow-up commits on `wave25/A-hgamma-cipher` after our Task 0 freeze are outside this frozen audit scope.
3. **Non-perturbative hadronic & multi-channel limits (`XA1G-O2`):** The `[-26.6534, -24.7104] GeV^-2` box brackets naive current-mass quarks against charged $\pi^\pm/K^\pm$ sQED per `@cipher`'s frozen gate `D06`, not a dispersive hadronic light-by-light / hadronic $RFF$ evaluation. External-graviton Compton (`A2`/`A3b`), graviton loops, and a certified `G3` SDPB boundary remain outside `8471cb2`, and **`LINK1-PASS` is NOT claimed (`link1_pass_claimed: false`)**.
4. **Pure-Init Lean 4.36.0 scope:** `AuditA1G2G3.lean` machine-checks the algebraic `G0` identities, universal $\forall j \ge 2, c_1 \le 84$ Tail Lemma A & `Ig2` monotone decay, rational scaling/exclusion/charge-sum/hadronic-shift inequalities, and grade state machines; transcendental Bessel/Struve (`C_inf`) and `log(M/m_IR)` evaluations are verified independently via 60-digit `mpmath` and offline `python-flint` Arb replay.
