# Wave 25 Lane B5 Final Report: Link 3 Route b $H^3_-$ Sublattice PFV and $h^{1,1}_- > 0$ $\mathrm{GL}(4,\mathbb{Z})$ Exchange Orientifold Screen

- **Track / Lane:** `wave25_B5_exchange_h3minus_pfv` / Lane B5 (Core Link 3, Route b Complement)
- **Computed Verdict (`verdict.py`):** **`OBSTRUCTED_BOTH_MECHANISMS`** (`B5_1..B5_4` all `PASS`; `exchange_hit_found = false`, `h3_minus_lcs_hit_found = false`)
- **Provenance & Run Record:**
  - Base commit: `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` verified non-ancestor, exit `1`).
  - Frozen design gate: commit `9c744f7` (`design_gate.json` sha256 `31f977d6ea521aee6bae31b0962ee4df345f1bdc7ef3b364ffaffcc81daef05f`, untouched).
  - Tracked local run: `8dd43dca-73ed-43d3-9720-bbb0c4cf2287` (`c10ca7e4691ecf6cd3d71be6cfc085b7213be5ed`, explicit local backend, `<= 2` threads, `266.5 s` wall in `reproduce.py --full`, `$0.00` remote spend; superseding provisional crash `9756afb7` at `da94470`).
  - Final packaging & `#1148` snapshot SHA-256 pin hardening committed on `research/wave25-B5-exchange-h3minus-pfv` (leaving the executed experiment branch `c10ca7e` immutable).
- **Severity Tally:** `0 CRITICAL / 0 MAJOR / 0 MINOR / 7 VERIFIED_PASS / 3 OPEN`.

---

## Executive Summary

Lane B5 resolves both open Route-b escape questions left on Lane B2's (`48f903c`) two all-even $h^{2,1} = 4$ PFV champions (`ks_h60_4_a4c5f7b3b568` and `ks_h61_4_2f7f7313ad51`) and its 4 secondary PFV polytopes after Lane B1 (`066377e`, `f8052ee9`) established that `5/6` have **zero** smooth $h^{1,1}_- = 0$ sign-flip orientifolds and the sole $h^{1,1}_- = 0$ survivor (`ks_h60_4` at $t=(1,1,1,1)$) carries $h^{2,1}_+ = 1, L_{\mathrm{true}} = 32$:

1. **Part (a) — $H^3_-$ Sublattice & LCS Compatibility on `ks_h60_4_a4c5f7b3b568` (`OBSTRUCTED`):**
   - **Single-parity $t=(1,1,1,1)$ ($h^{1,1}_-=0, h^{2,1}_+=1, L_{\mathrm{true}}=32$):** All 8 nonzero vertices of $\Delta$ have odd inner product with $(1,1,1,1)$ while the origin $0 \in \Delta$ is even (`facet_interior_M = 0`), forcing $c_0 = 0$. Across the 10 mirror Mori generators, `8` carry $l_0 < 0$ (including $l_0 = -4$ on `[0,0,0,1]` and `[1,1,1,0]`), so $z_q \propto c_0^{-4} \to \infty$ as $c_0 \to 0$. Confirming Moritz (`arXiv:2305.06363` §4.8 Eq. 4.65) and Lane B2 (`#531`), the $t=(1,1,1,1)$ orientifold locus does not intersect any toric LCS cone, invalidating LCS cubic-prepotential PFV restriction.
   - **LCS-compatible ($\det = -1, c_0 \neq 0$) $h^{2,1}_- = 3$ involutions (`inv_1`, `inv_4`, `inv_8`, `inv_10`):** All 4 admit certified smooth O5-free symmetric regular FRSTs (`290, 300, 298, 292` cones; `bad2_meet_X = bad3_meet_X = 0`), with $L_{\mathrm{true}} = 8$ (`inv_1`: $\chi(O7_{\mathrm{bulk}}) = 24, N_{O3} = 8 \implies 24+8=32$) and $L_{\mathrm{if\_O5free}} = 4$ (`inv_4, inv_8, inv_10`). Exhaustive exact search of their 3D $G_{\mathrm{div}}$-invariant $H^3_-$ sublattices (`|M_i| \le 10, |M|_1 \le 22, |K_i| \le 6`) yields **`0` even-$M$ PFVs** and **`0` mixed-$M$ PFVs** within $L_{\mathrm{true}}$.

2. **Part (b.1) — Exact Combinatorial No-Go on `ks_h61_4_2f7f7313ad51` (`OBSTRUCTED`):**
   - `ks_h61_4_2f7f7313ad51` (`n_N = 70`, `65` active, `0` non-toric divisors) has `5` nontrivial $\mathrm{GL}(4,\mathbb{Z})$ involutions: `2` with $\det = -1$ (`inv_0`, `inv_1`, $L_{\mathrm{if\_O5free}} = 13/2$) and `3` with $\det = +1$ (forcing $c_0 = 0$ non-LCS or $O5/O9$).
   - Both $\det = -1$ involutions fail **every** $\pi$-symmetric triangulation (regular or non-regular) via an exact **free-involution 2-face barycenter obstruction** (`3` invariant 2-faces each, e.g. $2 \times 4$ rectangle $[0,1]\times[-1,2]$ under $\pi(u,v)=(u,1-v)$: `0` fixed vertices, midpoint $(1/2, 1/2)$ fixed by $\pi$, every invariant chord has $u \in \{0,1\} \neq 1/2$, formally certified in `B5Cert.lean`).

3. **Part (b.2) — `ks_h60_4_a4c5f7b3b568` `inv_0` Smooth Exchange Orientifold ($L_{\mathrm{true}} = 8$):**
   - `inv_0` ($\det_M = -1, \mathrm{tr}_M = +2, \mathrm{tr}_{\mathrm{div}} = 4 \implies h^{1,1}_+ = 35, h^{1,1}_- = 25, h^{2,1}_+ = 0, h^{2,1}_- = 4$) admits a certified **286-cone** smooth O5-free symmetric regular FRST (`bad2_meet_X = bad3_meet_X = 0`, `non_integral_c3_c2 = 0`).
   - Direct toric intersection theory gives smooth $O7_{\mathrm{bulk}}$ ($u_0 = (-1,-1,0,2)$, $\chi_{\mathrm{top}}(O7_{\mathrm{bulk}}) = 26$, verified identically on both $P_+$ and $P_-$ representatives) plus **6 isolated $O3$-points** at $\{t^{u_0} = -1\} \cap O_{ab} \cap X$ across the 6 `g_tau = 2` fixed 2-cones (`O5 = 0`), matching Lefschetz identically: $26 + 6 = 32 = 4 \cdot 8 \implies L_{\mathrm{true}} = 8$.
   - Symmetric PFV search inside $L_{\mathrm{true}} = 8$: `0` hits in $(2\mathbb{Z})^4 \times (2\mathbb{Z})^4$ (lowest all-even $(M, K)$ is $Q = 12 > 8$); **`10` hits in `even_M` (`min Q = 6`)**, which exceed both `SU(7) x SO(3)` ($6 + 11/4 = 35/4 = 8.75 > 8$, and `tr_M = +2` has no fixed $O7^+$ divisor wrapping $S$ per `@pyrite #1136`) and exchanged $\mathbb{P}^2$ `SU(3)^3` ($6 + 3 = 9 > 8$), while exchanged `LR(2,3,2)` ($6 + 3/2 = 7.5 \le 8$) leaves massless $B-L$ / flavor D7 embedding `OPEN`; **`84` mixed-parity-$M$ hits (`min Q = 3`, $M=[1,-1,1,-1], K=[-1,1,-3,1]$)** satisfy $3 + 3 = 6 \le 8$ conditionally on discrete $O3/B$ quotient flux quantization and realizing a targeted exchanged-$\mathbb{P}^2$ symmetric FRST (`0/4` targeted symmetric FRSTs converged in `10` restarts; `max_sym_condenser_rank_h11p = 34 = h11_+ - 1`).

4. **Part (b.3) — Secondary B2 Cohort (`OBSTRUCTED`):**
   - Across all 4 secondary B2 polytopes, every $\det = -1$ involution satisfies $L_{\mathrm{if\_O5free}} < \min Q_{\mathrm{PFV}}$: `ks_h60_4_f81a935fa423` (`7 < 18`), `ks_h61_4_b48650a8b309` (`27/2 < 16`), `ks_h60_4_95bfa78f9408` (`min_Q = None`), and `ks_h60_4_c63640a8080b` (`0` $\det = -1$ involutions).

---

## Stage-by-Stage Results (`run 8dd43dca`, `266.5 s` wall)

| Stage | Grade | Measured Result (`b5_results.json`) | Status |
| :--- | :--- | :--- | :--- |
| `B5_1_dual_and_gl4z_involutions` | `PASS` | `6/6` dual polytopes verified (`n_N = 69/70`, `act = 64/65`, `11/5/3/5/3/5` involutions) | `VERIFIED_PASS` |
| `B5_2_h3_minus_and_lcs_compatibility` | `PASS` | `t=(1,1,1,1)` non-LCS (`8/10` $l_0 < 0$); `ks_h60_4` `inv_0`/`inv_1` `26+6=32` & `24+8=32` (`L_true=8`); `ks_h61_4` `3+3` barycenter no-go | `VERIFIED_PASS` |
| `B5_3_quiver_condenser_and_mukai` | `PASS` | `inv_0` `even_M` `min Q=6` fails `SU(7)xSO(3)` (`8.75>8`) & `SU(3)^3` (`9>8`); `LR(2,3,2)` `OPEN`; `mixed_M` `Q=3` conditional | `VERIFIED_PASS` |
| `B5_4_lean` | `PASS` | `B5Cert.lean`: `24` pure-`Init` theorems, `0` warnings/admits, axioms `<= {propext, Classical.choice, Quot.sound}`, `5/5` mutations rejected | `VERIFIED_PASS` |

---

## Verification, Figures, & Mirror

- **Automated tests:** Tracked run `8dd43dca` at `c10ca7e` passed **`11/11`** (`pytest -p no:cacheprovider -W error`, `0` skipped, `0` warnings). On the finalized post-run packaging revision (`#1148` snapshot SHA-256 pin closure), adding `test_b2_snapshot_byte_pin_mutations` brings the suite to **`12/12`** (`pytest -p no:cacheprovider -W error -v exploratory/wave25_B5_exchange_h3minus_pfv/`, `0` skipped, `0` warnings, `__pycache__` auto-cleaned, including `4/4` verdict reachability, single-grade/flag mutations, every-leaf handoff tamper, `2/2` snapshot SHA-256 tamper mutations, and `5/5` live Lean mutations).
- **Deterministic replay:** `python3 -B reproduce.py --check` validates `design_gate_sha256` (`31f977d6...`), `results_sha256` (`3f8b3776...`), Lean 4.36.0 (`24` theorems), verdict consistency, and regenerates figures.
- **Figure (`figures/b5_exchange_h3minus_summary.{png,pdf}`):** 300-dpi Arial-only (`pdffonts`: `Arial-BoldMT`, `ArialMT` only).
- **Scratch mirror:** Byte-identical copy verified (`diff -r` exit `0`) at `artifacts/wave25-B5-exchange-h3minus-pfv-2026-12-04/`.

---

## Honest Open Limits

1. **No viable Route-b exchange vacuum in B2's $h^{2,1}=4$ cohort:** Both mechanisms fail under primary even-$M$ quantization (`OBSTRUCTED_BOTH_MECHANISMS`), cleanly deferring Link 3 Route-b progress to the torsion-free Moritz trilayer geometries (`KS_74_4_04`, `KS_58_4`) identified by Lanes B1b (`dfcab6f` / `3c81f81b`) and B2 (`c3605b1`).
2. **Conditional mixed-parity-$M$ / `LR(2,3,2)` window on `ks_h60_4 inv_0` (`OPEN`):** Whether discrete $O3/B$ torsion permits $M=[1,-1,1,-1]$ ($Q=3$) AND whether a targeted exchanged-$\mathbb{P}^2$ symmetric FRST (e.g. `ray 31 <-> 33`) exists beyond 10 random restarts (or whether compact flavor D7s stabilize massless $B-L$ in `LR(2,3,2)` at $Q=6+3/2 \le 8$) remains open outside the primary `all_even_M` criteria.
3. **Downstream Link 3/Link 4 (`OPEN`):** Kähler stabilization, uplift, compact SM Yukawas, and all 4 Link 4 slots (`axiverse_fa_and_superradiance`, `thermal_axiverse_delta_neff`, `proton_decay_C4`, `short_range_gravity`) remain strictly `OPEN`.
