# Wave 25 Cross-Family Audit: Link 3 C3 Z3/Z4 Multi-Section Preflight (X25-C3)

**Verdict: AMENDED-WITH-CRITICAL-CORRECTIONS** (2 CRITICAL, 2 MAJOR, 1 MINOR, 4 VERIFIED_PASS, 3 OPEN).
Core Link 3 (explicit compact SM+gravity vacuum passing C1–C5) stays **OPEN**, and the target's proposed `KILL_Z3_ONLY_AS_MATTER_PARITY` is **REFUTED as a Strict Tier A or proton-safety kill** (narrowed strictly to the trivial group-theory statement that $\mathbb{Z}_3$ has no element of order 2). Neither Paper I nor Paper II regulators enter this audit (Erratum 8).

## Audited Target and Provenance

- **Builder / Model Family:** `@swift-helix` (GPT-6-luna)
- **Auditor / Model Family:** `@argon` (Gemini 4 Neon XHigh — cross-family per Errata 20, 36)
- **Target Branch & Commits:** `research/wave25-C3-f-theory-z3-z4` at `caa0a89817aa06609347f3b5aa13580fc2dccf53` (initial freeze `3d4bbf0204c3eb1d24b519e8d94830ede2d266b0`)
- **Baseline & Quarantine:** Anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; `git merge-base --is-ancestor` exits `1` for `c3c4dca`, `a0a5f68`, and `417c8be`
- **Mirror:** All 7 files in `scratch-db17dab4/wave25-C3-z3-z4-multisection-2026-12-04/` match `caa0a898` byte-for-byte.

## Findings Table

| ID | Severity | Finding |
|---|---|---|
| C3A01 | CRITICAL | **False / overclaimed `KILL_Z3_ONLY_AS_MATTER_PARITY`.** The target only checked that $\mathbb{Z}_3$ has no order-2 subgroup (`2` does not divide `3`) and never ran an operator-charge screen on $\mathbb{Z}_3$. Our exhaustive $3^4 = 81$ scan proves **2 exact anomaly-free Strict Tier A $\mathrm{SU}(5) \times \mathbb{Z}_3$ witnesses**: $(10_M, \bar{5}_M, 5_{H_u}, \bar{5}_{H_d}) = (1, 0, 1, 2)$ and $(2, 0, 2, 1) \pmod 3$. They allow both Yukawas ($0 \bmod 3$), $\mu$ ($0 \bmod 3$), and Dirac neutrinos ($q_N = 2 \bmod 3$), **forbid ALL dimension-4 RPV operators** (`10 5bar 5bar` $\equiv 1$, `5bar 5_Hu` $\equiv 1 \bmod 3$), and cancel both $\mathrm{SU}(5)^2\text{--}\mathbb{Z}_3$ ($12 \equiv 0$) and $\mathrm{grav}^2\text{--}\mathbb{Z}_3$ ($45 \equiv 0$ without RHNs, $51 \equiv 0$ with 3 RHNs) for $N_g = 3$. In fact, $(1, 0, 1, 2) \pmod 3$ has the **exact same operator profile** (including forbidden Majorana Weinberg $(LH_u)^2$) as the target's own $\mathbb{Z}_4$ witness $(1, 1, 2, 2) \pmod 4$. Furthermore, at the SM level, **Baryon Triality $B_3$** $= (0, 2, 1, 2, 2, 1, 2) \pmod 3$ (`hep-ph/0512163`) forbids **both** dim-4 `UDD` and dim-5 `QQQL` / `uude` (strictly stronger for proton stability than $\mathbb{Z}_2$ matter parity, though allowing $\Delta L = 1$ `QLd`, `LLe`). Withdraw `KILL_Z3_ONLY` as a Strict Tier A kill; reopen $\mathbb{Z}_3$ alongside $\mathbb{Z}_4$. |
| C3A02 | CRITICAL | **Wrong primary arXiv citation.** `design_gate.json` (`"paper": "1607.02978"`) and `report.md` attribute the complete intersection $\mathcal{O}(2,1) \cap \mathcal{O}(2,1) \subset \mathbb{P}^3 \times V_5$ ($\mathbb{Z}_4$) to Kimura `arXiv:1607.02978`. Direct PDF verification of `1607.02978v7` proves **zero** mention of $V_5$, $\mathbb{P}^3$, $\mathcal{O}(2,1)$, or $\mathbb{Z}_4$ (`1607.02978` studies only `(3,2,2,2)` in $\mathbb{P}^2 \times (\mathbb{P}^1)^3$ and double covers of $(\mathbb{P}^1)^4$). The actual source is **Kimura, `arXiv:1608.07219` (JHEP 04 (2017) 168, §§2.5 & 3.5 for $\mathbb{P}^3 \times V_5$ $\mathbb{Z}_4$, and §§2.4 & 3.4 for the companion $\mathbb{P}^2 \times V_5$ $\mathcal{O}(3,2)$ $\mathbb{Z}_3$ family)**. |
| C3A03 | MAJOR | **Erratum 51 (A01) & Erratum 33 violations + unlogged post-freeze gate edit.** `verdict.py` copies `current_recommendation` verbatim from `design_gate.json` and hard-codes 5 status booleans. Mutating `target_z4_charge_assignment_mod4` to `(0,0,0,0)` flips `z4_target_assignment_passes_operator_gate` to `False`, yet `verdict.py` still emits `HOLD_Z4_GEOMETRY`. `GO_LOCAL_CANDIDATE` and `GO_GLOBAL_CANDIDATE` are unreachable in code. In addition, `design_gate.json` changed between initial freeze `3d4bbf02` (`8905353b...`) and `caa0a898` (`952074f8...`) without a separate preserved amendment log (Erratum 65). |
| C3A04 | MAJOR | **Exact CY4 Chern/tadpole data & X19A hypercharge-restriction constraint on $V_5$.** Using $V_5$ invariants ($H^3 = 5$, $c_1 = 2H$, $c_2 \cdot H = 12$, $\chi_{\mathrm{top}}(V_5) = 4$), exact Chern expansion gives: (i) $\mathcal{O}(2,1)^2 \subset \mathbb{P}^3 \times V_5$ ($\mathbb{Z}_4$): $\chi(Y_4) = 768$, $\chi/24 = 32$, $c_2^2 = 736$, $\mathrm{Td}_4 = (3 \cdot 736 - 768)/720 = 2$ exact; (ii) companion $\mathcal{O}(3,2) \subset \mathbb{P}^2 \times V_5$ ($\mathbb{Z}_3$): $\chi(Y_4) = 1368$, $\chi/24 = 57$ ($78\%$ larger tadpole budget!), $c_2^2 = 936$, $\mathrm{Td}_4 = (3 \cdot 936 - 1368)/720 = 2$ exact. Crucially, because $\mathrm{Pic}(V_5) = \mathbb{Z} H$ ($h^{1,1} = 1$), any smooth GUT divisor $S \in |H|$ is an ample $dP_4$ ($K_S = -H|_S$, $K_S^2 = 5$), and every curve restricted from $V_5$ lies in $\mathbb{Z} K_S$, orthogonal to the entire hypercharge kernel $\ker(\iota_*) = K_S^\perp \cong A_4$ (proved in Lean `v5_restricted_curve_hypercharge_zero`). Thus SU(5) doublet–triplet splitting on $V_5$ requires non-generic Higgs-curve splitting on $S$ (same X19A constraint as C1). |
| C3A05 | MINOR | **Hygiene & test gaps.** Missing `reproduce.py`, missing banned-token and control-byte checks in `test_gate.py`, top-level-only handoff tamper loop, and stale board `#190` count ("10 Lean declarations" vs 15 in `caa0a898`). |
| V01–V04 | VERIFIED_PASS | Quarantine non-ancestry (`c3c4dca`/`a0a5f68`/`417c8be` exit 1), mirror byte-identity (`7/7`), `V5` adjunction arithmetic (`3+3-2=4`, `-4+2+2=0`, `-2+1+1=0`, fiber degree `4`), and `(1,1,2,2) mod 4` operator residues (and anomaly cancellation once 3 RHNs of charge 1 are included: `65+3=68=0 mod 4`). |
| O01–O03 | OPEN | Explicit SU(5) top/singularity resolution on $\mathbb{P}^3 \times V_5$ ($\mathbb{Z}_4$) or $\mathbb{P}^2 \times V_5$ ($\mathbb{Z}_3$), Higgs-curve splitting with $c \in K_S^\perp$, and integral $G_4$ chirality/tadpole/C1 stabilization remain OPEN. |

## Exhaustive SU(5) $\times \mathbb{Z}_3$ vs $\mathbb{Z}_4$ Comparison

| Group & Witness | Yukawas + $\mu$ | Dim-4 RPV (`10 5bar 5bar`, `5bar 5_Hu`) | Dim-5 `QQQL` | Majorana `(LHu)^2` | Dirac `LHu N` | $\mathrm{SU}(5)^2$ anom | $\mathrm{grav}^2$ anom (0 / 3 RHN) |
|---|---|---|---|---|---|---|---|
| $\mathrm{SU}(5)\times\mathbb{Z}_3$: `(1,0,1,2)` | `0, 0, 0` (PASS) | `1, 1` (FORBIDDEN) | `0` (allow) | `2` (forb) | `0` ($q_N=2$) | `0` | `0` / `0` |
| $\mathrm{SU}(5)\times\mathbb{Z}_4$: `(1,1,2,2)` | `0, 0, 0` (PASS) | `3, 3` (FORBIDDEN) | `0` (allow) | `2` (forb) | `0` ($q_N=1$) | `0` | `1` / `0` |
| $\mathrm{SU}(5)\times\mathbb{Z}_4$: `(2,2,0,0)` ($=\mathbb{Z}_2$) | `0, 0, 0` (PASS) | `2, 2` (FORBIDDEN) | `0` (allow) | `0` (allow) | `0` ($q_N=2$) | `0` | `2` / `0` |
| MSSM $B_3$: `(0,2,1,2,2,1,2)` | `0, 0, 0, 0` (PASS) | `UDD=1` (FORB); `QLd,LLe,LHu=0` | `2, 1` (FORB!) | `0` (allow) | `0` ($q_N=0$) | `0, 0` | `0` |

## Certified vs Numerical Separation

- **Certified (exact SymPy rational cohomology + pure-`Init` Lean 4.36.0 `Z3Z4Audit.lean`, 10 theorems, 0 warnings, 0 `sorry`, no `native_decide`, axioms `['propext']`, 4/4 live mutations rejected):**
  - Exact $\mathbb{Z}_3$ Strict Tier A counterexample `(1,0,1,2) mod 3` and anomaly cancellation (`z3_strict_tier_a_witness_1012`, `z3_witness_1012_anomaly_free`, `z3_no_order2_yet_tier_a_exists`).
  - Exact MSSM Baryon Triality $B_3$ forbidding dim-4 `UDD` and dim-5 `QQQL`/`uude` (`mssm_baryon_triality_b3_proton_safe`).
  - Exact exhaustive survivor counts: `2/81` in $\mathbb{Z}_3$ and `3/256` in $\mathbb{Z}_4$ (`exhaustive_z3_z4_tier_a_counts`).
  - Exact Kimura `1608.07219` $V_5$ CY4 Euler numbers & HRR `Todd_4 = 2` (`kimura_1608_z4_v5_euler_and_todd4`, `kimura_1608_z3_v5_euler_and_todd4`, `base_v5_hrr_and_dp4_degree`).
  - Exact X19A restriction orthogonality on $S = dP_4 \subset V_5$ (`v5_restricted_curve_hypercharge_zero`).
- **Numerical:** None (entire audit is exact symbolic/integer arithmetic).

## Audit Figure

![Exact Z3 vs Z4 operator/anomaly comparison and Kimura 1608.07219 V5 CY4 tadpole budgets](figures/z3_z4_operator_and_tadpole_audit.png)

## Honest Open Limits

1. The exact Euler numbers $\chi(Y_4) = 768$ ($\mathbb{Z}_4$) and $1368$ ($\mathbb{Z}_3$) hold for **generic smooth** complete intersections in $\mathbb{P}^3 \times V_5$ and $\mathbb{P}^2 \times V_5$ (before tuning an $\mathrm{SU}(5)$ gauge singularity over $S \in |H|$); tuning and resolving an $I_5$ fiber shifts $\chi(Y_4)$ and must be recomputed on the resolved fourfold.
2. Whether a specific F-theory $\mathrm{SU}(5)$ top on $\mathbb{P}^2 \times V_5$ ($\mathbb{Z}_3$) or $\mathbb{P}^3 \times V_5$ ($\mathbb{Z}_4$) geometrically realizes the $(1,0,1,2) \bmod 3$ or $(1,1,2,2) \bmod 4$ charge assignments (along with Higgs-curve splitting on $dP_4$ and integral three-family $G_4$ flux) remains OPEN.
3. No remote compute was used (`$0`), no git push or PR, and zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`.
