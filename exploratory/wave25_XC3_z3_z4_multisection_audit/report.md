# Wave 25 Cross-Lab Audit (X-C3): Link 3 Non-Toric Genus-One F-Theory Z3/Z4 Multi-Section Preflight

**Verdict: `AUDIT_AMENDED_MAJOR`** (computed strictly from per-probe grades by `verdict.py`). Independent `gemini-4-neon-xhigh` cross-family verification of `gpt-6-luna` Lane C3 (`3d4bbf0`, with post-freeze branch tip `caa0a89` inspected separately) confirms C3's narrow finite-group arithmetic (`ChargeGate.lean`, 10/10 theorems replay cleanly) and its geometric `HOLD` on 4D compact non-toric $\mathbb{Z}_4$ F-theory vacua, **but identifies 4 MAJOR defects requiring amendment** before C3's recommendations govern Link 3 routing: (1) an Errata 18/22/26 regression overstating `arXiv:1807.01320`'s flux quantization, (2) Errata 33 & 51 A01 hardcoded recommendation / unreachable witness flags in `verdict.py`, (3) a false premature `KILL` on $\mathbb{Z}_3$-only proton safety (refuted by anomaly-free `SU(5) x Z_3` `(1,0,1,2)` strict Tier A and `SM x Z_3` Baryon Triality $B_3$), and (4) a missed strictly stronger `SU(5) x Z_4` witness `(1,3,2,0) mod 4` that forbids all dim-4 RPV and bilinear $LH_u$ to all orders under a charge-2 $\mu$-singlet $S_2$ **and** forbids bare dim-5 `QQQL`. Core Link 3 remains `OPEN` (algebraic & errata correction only; zero 4D compact flux vacua constructed).

## Provenance and scope

- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`), independent cross-family audit of `@swift-helix` (`gpt-6-luna`).
- **Base commit:** `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (clean of quarantined ancestors `c3c4dca`, `a0a5f68`, `417c8be`).
- **Frozen audit gate:** `design_gate.json` committed at `030ba12033b6a5aa44b8f33d9c10d43d24ba282c` (sha256 `1e998f6619523cc438a2b4acd682d98b73693af076ce461686bbe484cff54ef4`) prior to running any audit probes or Lean proofs.
- **Audited frozen snapshot:** `exploratory/wave25_C3_z3_z4_multisection` at `3d4bbf0204c3eb1d24b519e8d94830ede2d266b0`. While this audit executed, the target branch advanced to `caa0a89` (adding Kimura's `P^3 x V_5` candidate) and updated its mirror `scratch-db17dab4/wave25-C3-z3-z4-multisection-2026-12-04/` byte-identically to `caa0a89`. All probe grades evaluate the frozen `3d4bbf0` snapshot; post-freeze checks confirm all four MAJOR defects persist at `caa0a89`.
- **Compute & guardrails:** local CPU only, `<=2` threads, 0 heavy jobs, `$0` remote spend, no push or PR, zero edits to paper folders or audited folders.

## Severity tally and per-probe verdicts

**Severity tally:** `CRITICAL: 0`, `MAJOR: 4`, `MINOR: 4`, `VERIFIED_PASS: 2`, `OPEN: 2`.

| Probe | Grade | Severity | Basis | Key numbers |
|---|---|---|---|---|
| `XC3_P1_provenance_freeze_and_errata_compliance` | `MAJOR_DEFECT` | `MAJOR` / `MINOR` | CERTIFIED | Base & quarantine clean, 0 control bytes, 0 banned tokens, mirror matches tip `caa0a89`; **MAJOR `XC3-M1`** Errata 18/22/26 regression on `1807.01320`; minor single-commit gate+handoff (`XC3-m1`) and missing `reproduce.py` (`XC3-m2`) |
| `XC3_P2_verdict_reachability_and_tamper_audit` | `MAJOR_DEFECT` | `MAJOR` / `MINOR` | CERTIFIED | Target 8/8 pytest pass; **MAJOR `XC3-M2`** `verdict.py` copies static `current_recommendation` unchanged when charge check fails & hardcodes 4 witness flags `False`; minor non-strict `json.loads` (`XC3-m3`) and top-level-only tamper test (`XC3-m4`) |
| `XC3_P3_exhaustive_zk_charge_and_anomaly_classification` | `MAJOR_DEFECT` | `MAJOR` | CERTIFIED | Universal `q(QQQL)+q(mu)=0 mod k` verified for all `k=2..6`; **MAJOR `XC3-M3`** `SU(5)xZ_3` has 2 anomaly-free strict-Tier-A witnesses (`(1,0,1,2)`, `(2,0,2,1)`) + `SMxZ_3` has 12 $B_3$ witnesses forbidding `UDD+QQQL+uude`; **MAJOR `XC3-M4`** `SU(5)xZ_4` has 2 superior dim-5-forbidding, $S_2$-all-orders-safe witnesses (`(1,3,2,0)`, `(3,1,2,0)`) + 3 bare-$\mu$ witnesses (`(1,1,2,2)`, `(3,3,2,2)`, non-faithful `(2,2,0,0)`) |
| `XC3_P4_target_lean_replay_and_ftheory_scope` | `PASS` | `VERIFIED_PASS` | CERTIFIED | Target `ChargeGate.lean` replays cleanly (10/10 axiom-free theorems, 0 warnings, 0 sorry); $\gcd(5,k)=1$ for $k\in\{2,3,4\}$; 4D compact geometric `HOLD` confirmed for $\mathbb{Z}_4$ and extended to $\mathbb{Z}_3$ |
| `XC3_P5_lean_universal_classification_formalization` | `PASS` | `VERIFIED_PASS` | CERTIFIED | `AuditC3.lean`: 9 pure-Init Lean 4.36.0 theorems, 0 warnings, 0 `sorry`, 0 `native_decide`, standard axioms only (6/9 axiom-free), 5/5 live mutations fail |

## Detailed certified findings

### CRITICAL (0)

None.

### MAJOR (4)

1. **`XC3-M1 (MAJOR — Errata 18, 22, and 26 regression).`** Both `design_gate.json` and `report.md` (at `3d4bbf0` and still at `caa0a89`) describe `arXiv:1807.01320` as establishing *"a four-dimensional chiral MSSM with Z2 matter parity... including quantized G4 flux and positive D3 tadpoles"*. Binding **Erratum 18** explicitly warns *"The paper's abstract overclaims a quantization check; its §3.5 leaves it open"*, **Erratum 22** certifies that tree-level gauge unification is excluded for the entire $Y_{31}$ family on every base, and **Erratum 26** certifies that all five tabulated $\mathbb{P}^3$ rows (`44, 39, 43, 38, 33`) are obstructed for their three-family divisor-product flux by point-fibre surfaces. Remove this claim or state the Errata 18/22/26 obstructions verbatim.
2. **`XC3-M2 (MAJOR — Errata 33 & 51 A01 verdict hardcoding).`** In `verdict.py`, `derive_handoff` copies `current_recommendation` verbatim from `design_gate.json` and hardcodes all four witness booleans as `False` literals. When `target_z4_charge_assignment_mod4["10_matter"]` is mutated from `1` to `2`, `z4_target_assignment_passes_operator_gate` flips to `False`, yet `current_recommendation` remains unchanged (`"KILL_Z3_ONLY_AS_MATTER_PARITY; HOLD_Z4_GEOMETRY"`). Verdict strings must be computed strictly from measured stage grades with reachable PASS/HOLD/KILL branches and a single-grade mutation flip test.
3. **`XC3-M3 (MAJOR — Premature overbroad KILL on Z3-only proton safety).`** While C3 correctly notes that $\mathbb{Z}_3$ has no subgroup of order 2, strict Tier A (Errata 32 & 36) requires forbidding `QLd^c`, `LLe^c`, `u^cd^cd^c` (and bilinear `LH_u`) by an exact symmetry — not an order-2 subgroup. Exhaustive enumeration over $\mathbb{Z}_3^4$ (certified in `AuditC3.lean`, Theorems 3–4) finds **2** exact anomaly-free `SU(5) x Z_3` strict-Tier-A witnesses: `(10_M, 5bar_M, 5_Hu, 5bar_Hd) = (1, 0, 1, 2)` and `(2, 0, 2, 1) mod 3`. Both allow Up/Down Yukawas, bare $\mu$, and Dirac neutrino couplings (`q_nu = 2` / `1`), forbid all dim-4 RPV and bilinear `LH_u`, and satisfy exact $SU(5)^2 \mathbb{Z}_3$ and $\text{grav}^2 \mathbb{Z}_3$ discrete anomaly cancellation mod 3. Furthermore, direct `SM x Z_3` admits **12** anomaly-free Baryon Triality ($B_3$) witnesses (including canonical `(Q,u^c,d^c,L,e^c,H_u,H_d)=(0,2,1,2,2,1,2) mod 3`, Theorem 5; explicitly named on page 1 of C3's own primary source `arXiv:1502.06953`) that forbid both dim-4 `u^cd^cd^c` and dim-5 `QQQL`/`u^cu^cd^ce^c`. **Amendment:** narrow the $\mathbb{Z}_3$ negative to *"no order-2 subgroup"* and restore $\mathbb{Z}_3$ multisections to `HOLD` alongside $\mathbb{Z}_4$.
4. **`XC3-M4 (MAJOR — Missed optimal SU(5) x Z_4 witness `(1,3,2,0) mod 4`).`** By the universal identity proved in `AuditC3.lean` Theorem 1–2, allowing both Yukawas in `SU(5) x Z_k` forces `(q(QQQL) + q(mu)) % k = 0` for all $k > 0$, so C3's bare-$\mu$ target `(1,1,2,2) mod 4` is forced to allow bare dim-5 `QQQL`. Exhaustive enumeration over all $256$ tuples in $\mathbb{Z}_4^4$ (Theorem 8) classifies all 5 anomaly-free strict-Tier-A witnesses:
   - 3 bare-$\mu$ witnesses (`(1,1,2,2)`, `(3,3,2,2)`, plus non-faithful $\mathbb{Z}_2$ embedding `(2,2,0,0)`), all allowing bare `QQQL`;
   - **2 strictly stronger witnesses (`(1,3,2,0)` and `(3,1,2,0) mod 4`, Theorems 6–7)**: allow both Yukawas, cancel $SU(5)^2 \mathbb{Z}_4$ anomaly mod 4, forbid bare dim-5 `QQQL` (charge `2 mod 4`), allow $\mu = S_2 5_{H_u}\bar 5_{H_d}$ and Weinberg $(S_2)(LH_u)^2$ via a charge-2 singlet $S_2$, and keep ALL dim-4 RPV (`3 mod 4`) and bilinear `LH_u` (`1 mod 4`) forbidden to **all orders** $S_2^n$ (exact residual $\mathbb{Z}_2$ matter parity).

### MINOR (4)

- `XC3-m1 (MINOR)`: `design_gate.json` and `handoff.json` were introduced in the same commit `3d4bbf0` with no separate pre-evaluation freeze commit.
- `XC3-m2 (MINOR)`: No `reproduce.py` entry point exists in `exploratory/wave25_C3_z3_z4_multisection/`.
- `XC3-m3 (MINOR)`: `verdict.py` calls `json.loads` without `parse_constant` or duplicate-key rejection.
- `XC3-m4 (MINOR)`: `test_gate.py` tampers only top-level keys of `handoff.json`, not nested leaves inside `z4_operator_charge_mod4` or `z4_target_charge_assignment_mod4`.

### VERIFIED_PASS (2) and OPEN (2)

- **`VERIFIED_PASS` (`XC3_P4`, `XC3_P5`):** Target `ChargeGate.lean` replays cleanly (10/10 axiom-free theorems); `AuditC3.lean` certifies 9 universal/exhaustive pure-Init theorems (5/5 live mutations fail); $\gcd(5,k)=1$ for $k \in \{2,3,4\}$ guarantees zero `SU(5)` center-quotient collision.
- **`OPEN` (`O1`, `O2` — plus post-freeze geometric note on `caa0a89` `V_5`):**
  - `O1 (OPEN)`: Neither `1502.06953` ($\mathbb{Z}_3$ cubic) nor `1908.06621` / `1607.02978` ($\mathbb{Z}_4$ $\mathbb{P}^3[2,2]$) provides a compact 4D non-toric CY4 with quantized $G_4$ flux, 3 chiral families, and stabilized moduli; both $\mathbb{Z}_3$ and $\mathbb{Z}_4$ routes remain geometrically `HOLD`.
  - `O2 (OPEN — early G1/G2 screen note for caa0a89's P^3 x V_5 candidate)`: Because the smooth quintic del Pezzo threefold $V_5$ has Picard rank $\rho(V_5) = 1$ ($\operatorname{Pic}(V_5) = \mathbb{Z}H$, $-K_{V_5}=2H$, $H^3=5$), any smooth hyperplane GUT divisor $S \in |H| \cong \mathrm{dP}_4$ is ample/non-rigid ($h^0(S, N_{S/V_5}) = h^0(\mathrm{dP}_4, -K_{\mathrm{dP}_4}) = 6$ adjoints) and every base-restricted curve satisfies $F_Y \cdot (mH|_S) = 0$ for any massless hypercharge class $F_Y \in \ker(\iota_*: H^2(\mathrm{dP}_4)\to H^4(V_5)) \cong A_4$. Thus doublet-triplet splitting on $S \in |H| \subset V_5$ faces the exact Erratum-25 restricted-curve obstruction unless the Higgs curve splits non-generically (`C_H = C_1 + C_2`) AND adjoint exotics are lifted.

## Certified versus numerical evidence

- **CERTIFIED (100% of this audit):** Every provenance check, `verdict.py` reachability test, exhaustive `SU(5) x Z_k` ($k=2..6$) and `SM x Z_3` enumeration, target Lean replay, and all 9 theorems of `AuditC3.lean` use exact integer/Boolean arithmetic and pure-Init Lean 4.36.0 (`0` warnings, `0` `sorry`, `0` `native_decide`, standard axioms only, 5/5 live failing mutations).
- **NUMERICAL:** None (purely exact discrete algebra and formal verification).

## Lean 4.36.0 coverage (`AuditC3.lean`)

- **Covered (9 theorems, pure `Init`, 5/5 live mutations fail):** universal `q(QQQL) + q(mu) = 0 mod k` and bare-$\mu$ corollary for all $k > 0$; `SU(5) x Z_3` `(1,0,1,2)` strict-Tier-A + anomaly + Dirac-$\nu$ witness; exhaustive `(Fin 3)^4` classification; `SM x Z_3` Baryon Triality $B_3$ witness; `SU(5) x Z_4` `(1,3,2,0)` dim-5-forbidding witness; universal all-orders $S_2^n$ protection; exhaustive `(Fin 4)^4` classification; and $\gcd(5,k)=1$ coprimality for $k \in \{2,3,4\}$.
- **Excluded:** 4D Calabi-Yau fourfold smoothness, flatness, Tate-Shafarevich order calculation, non-Abelian matter-surface localization, $G_4$ shifted quantization, D3 tadpole, and moduli stabilization.

## Reproduction

```sh
cd exploratory/wave25_XC3_z3_z4_multisection_audit
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B reproduce.py --check
python3 -B lean_verify.py
python3 -B -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

1. This audit certifies exact discrete gauge-symmetry selection rules, discrete anomaly cancellations, errata compliance, and verdict-code integrity; it does not construct or refute any smooth compact 4D non-toric Calabi-Yau fourfold with quantized $G_4$ flux.
2. The `SU(5) x Z_3` `(1,0,1,2)` and `SU(5) x Z_4` `(1,3,2,0)` witnesses are field-theoretic and anomaly-free targets; verifying whether a specific cubic trisection or $\mathbb{P}^3[2,2]$ four-section F-theory geometry realizes those exact charge assignments on resolved matter surfaces remains open.
3. For `SU(5) x Z_4` `(1,3,2,0)`, bare dim-5 `QQQL` is forbidden while `S_2 * QQQL` is allowed at order $\langle S_2 \rangle / M_P$; physical Tier B proton-lifetime sufficiency still depends on $\langle S_2 \rangle$, triplet masses, and stabilized vacuum couplings.
4. Core Link 3 remains `OPEN`, remote spend is `$0`, 0 heavy jobs were run, and no inference is drawn regarding the distinct regulators of Paper I or Paper II.
