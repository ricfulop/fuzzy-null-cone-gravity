# Wave 25 Lane B2: Exact Mirror-Dual KS $Q \le L$ PFV Enumeration and Local Chiral Quiver Anomaly / Tadpole Filter

**Overall Verdict: `B2-PFV-CHIRAL-CANDIDATE` (computed strictly by `verdict.py`; scoped `COVERING_BENCHMARK_CONDITIONAL` pending explicit $X$-side orientifold involution $\sigma$ and $H^3_-$ lattice from B1).**

- **Core Link moved:** Link 3 (C1 + C2 prerequisites, Route b: Kreuzer–Skarke favorable small-$h^{2,1}$ catalog). Mechanism: removes the MMNS `orome`/`aule` flux-margin & `dP2`/`dP3` Mukai-FI deadlock by certifying **409 exact rational $Q \le L$ PFVs across 6/9 novel favorable small-$h^{2,1}$ $\mathbb{P}^2$-rich KS polytopes** (down to $Q_{\text{PFV}} = 4$, margin $29.5$, and integer-$L$ $Q_{\text{PFV}} = 6$, margin $27$), paired with exact local Mukai-FI, anomaly, Stückelberg massless-hypercharge, ADS-runaway, and $Q_{\text{PFV}} + \Delta Q_{\text{local}} \le L$ certification across **6 representative lowest-$Q$ witnesses × 10 quiver models = 60 rows** (plus **78/80** unique stored Stage-1 witnesses clearing the `SU(7)×SO(3)` `11/4` margin and **2/6** polytopes passing the all-even $(M,K) \in (2\mathbb{Z})^4 \times (2\mathbb{Z})^4$ safe sublattice) + **16 pure-Init Lean 4.36.0 theorems** (including Moritz `2305.06363` Eq. 4.65 LCS obstruction).
- **Branch & Provenance:** `research/wave25-lane-b-ks-route-b-pipeline-2026-12-04`, anchored at clean `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (`git merge-base --is-ancestor c3c4dca HEAD` exit 1). Pre-sweep freeze v1 at `06631cc1751f002da6091f162932e1877262529f`; amended pre-sweep freeze v2 (addressing all 4 independent Codex review blockers from `@swift-pulsar` before any sweep ran) at `583f235c0bb0c97c4f00c9bd61a298e576f0bb6e`.
- **Compute & Guardrails:** Local CPU only (`49.3 s` Stage 1 + `< 1 s` Stage 2 + `10 s` Lean 4.36.0), `<= 2` threads/job, `$0` remote spend, zero push/PR, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`, strictly disjoint from active Wave 24 tracks (`24I/X24I`, `X24K`, `X24M`, `24N`).

## Per-Task Verdicts and Key Numbers

| Task | Verdict | Key Numbers & Evidence |
|---|---|---|
| 0 · Pre-sweep Freeze (v2) | **VERIFIED_PASS** | Committed at `583f235` before any sweep; 6/6 overall verdict classes reachable; 23 single-item grade-flip mutations verified; strict RFC-8259 JSON; 0 control bytes; 0 banned tokens. |
| 1a · Published & Negative Controls | **VERIFIED_PASS** | 7/7 PASS: DKMMR §6.1 (`det N = 107,648`, `Q = 56/60`, `K·p = 0`, 5/5 `Sp(12, Z)`), MMNS `orome` regression (`det N_bulk = 179,200`, `Q = 51`: FAIL at `L = 50`, PASS at `L = 51`), and 4/4 negative controls (non-orthogonal `K`, reversed cone, tightened `L = 55`, non-integral period shift). |
| 1b · Live KS Mirror-Dual PFV Scan | **`B2-PFV-FOUND`** | 9 novel favorable small-$h^{2,1} \in \{3, 4\}$ $\mathbb{P}^2$-rich KS polytopes certified (`20–28` exact 2-face $\mathbb{P}^2$ rays, smooth unimodular mirror FRST, exact $\mathrm{Sp}(2d+2, \mathbb{Z})$ LCS monodromy); **6/9 yield 409 certified exact rational PFVs** (`80` unique ranked witnesses stored and independently replayed by Codex verifier `@swift-pulsar` with 0 mismatches; exact Lorentzian Hodge-index signature `(1, d-1, 0)` and $\tilde{\mathcal{V}}(p) > 0$ on all 6; brute-force small-box cross-check 0 missed roots). |
| 2 · Local Chiral Quiver, Mukai-FI, Stückelberg & Margin Filter | **`B2-CHIRAL-PASS`** | Exact Riemann–Roch Mukai engine for `dP0` and `dP1`: evaluates **6 representative lowest-$Q$ PFV witnesses × 10 quiver models = 60 rows** (`6` PASS, `18` OPEN, `36` FAIL) plus explicit `SU(7)×SO(3)` margin check on all **80** unique stored Stage-1 witnesses (**78/80 PASS**). Proves `dP0`/`dP1` uniqueness under `h11_minus = 0` sign-flip; reproduces `1706.06128` `SU(7) x SO(3)` (`11/2` cover = `11/4` quotient, **6/6** representative PASS, best net margin `26.75` / integer-$L$ `24.25`; **2/6** all-even $(M,K)$ champions `ks_h60_4_a4c5f7b3b568` at $+18.25$ and `ks_h61_4_2f7f7313ad51` at $+22.75$); flags `SU(5)` ADS runaway (`FAIL`), pure-quiver `USp(2) x U(3)` & `(3,2,1)` massive hypercharge (`FAIL`), `dP2`/`dP3` Mukai-FI obstruction (`FAIL`), and derives exact `dP1` 2-pair `tau = (0 3)(1 2)` quiver (`r_FI = 2`, `7/3 + 2/3 = 3`, `OPEN`). |
| 3 · Pure-Init Lean 4.36.0 Proofs | **VERIFIED_PASS** | `B2Certify.lean`: **16 theorems** (including both all-even $(M,K)$ champions and Moritz `2305.06363` Eq. 4.65 LCS obstruction), 0 warnings, 0 `sorry`, 0 `native_decide`, axioms subset of `{propext, Classical.choice, Quot.sound}`, **7/7 live mutations rejected**. |

## Findings Ledger (Severity-Tagged)

**Severity tally:** 0 CRITICAL / 0 MAJOR / 2 MINOR / 9 VERIFIED_PASS / 6 OPEN.

| ID | Severity | Classification | Summary |
|---|---|---|---|
| B2-01 | VERIFIED_PASS | Certified (exact rational) | Pre-sweep freeze v2 (`583f235`) incorporates all 4 Codex audit blocker fixes before any sweep execution; all 6 verdicts reachable, 23 single-item mutations verified. |
| B2-02 | VERIFIED_PASS | Certified (exact rational) | All 7 published and negative PFV controls replay verbatim (DKMMR §6.1 `det N = 107,648`, `Q = 56/60`; MMNS `orome` `Q = 51` reject at `L = 50` / accept at `L = 51`; 4 negative mutations fail). |
| B2-03 | VERIFIED_PASS | Certified (exact rational + independent Codex replay) | 9 novel favorable KS polytopes (`h21 in {3, 4}`, `20–28` exact 2-face $\mathbb{P}^2$ rays each) pass reflexivity, double-polar equality, smooth unimodular mirror FRST, and $\mathrm{Sp}(2d+2, \mathbb{Z})$ monodromy; **6/9 yield 409 exact PFVs** (`80` stored ranked witnesses independently replayed by `@swift-pulsar` with 0 mismatches; 0 missed roots vs brute force). |
| B2-04 | VERIFIED_PASS | Certified (exact congruence) | Every PFV polytope's lowest-$Q$ witness has strictly positive mirror CY3 volume $\tilde{\mathcal{V}}(p) > 0$, exact Lorentzian Hodge-index signature `(1, d-1, 0)` of $G_{ab} = \tilde\kappa_{abc} p^c$, and exact identity $Q_{\text{PFV}} = -\tfrac12 \tilde\kappa(M, M, p)$. |
| B2-05 | VERIFIED_PASS | Certified (Lean 4.36.0 + exact rational) | **Mukai-FI Admissibility Theorem:** under $h^{1,1}_- = 0$ coordinate sign-flip orientifolds (`parity = (+, -^r, +)`), $\operatorname{Tr}(\sigma) = 1 - n \ge 0 \land \lfloor(n+3)/2\rfloor \ge n + 1 \iff n \le 1$. Only `dP0 = P^2` ($r=1$) and `dP1` ($r=2$) are admissible; `dP2`/`dP3` (as on MMNS `orome`) are structurally obstructed. |
| B2-06 | VERIFIED_PASS | Certified (Lean 4.36.0 + Riemann–Roch) | Exact `dP0` Mukai system reproduces `1304.0022` Eqs. (2.5)–(2.7) & (3.13) (`(3,3,3)` $Q_{\text{quot}}=3$, `(2,3,2)` $Q_{\text{quot}}=3/2$) and `1706.06128` Eq. (3.40) (`SU(7) x SO(3)` $Q_{\text{cover}}=11/2 \leftrightarrow 11/4$ quotient, `SU(5)` $7/2$ cover / ADS runaway). |
| B2-07 | VERIFIED_PASS | Certified (exact rational) | Pure-quiver direct-SM models `USp(2) x U(3)` (orientifolded `dP0`, D5 coupling `3 != 0`) and `(3,2,1)` (exchanged `dP0`, $Y$ D5 coupling `1/2 != 0`) are **certified FAIL** on `massless_hypercharge_compatible` without external flavor-D7 $U(1)$ mixing. |
| B2-08 | VERIFIED_PASS | Certified (Lean 4.36.0 + Riemann–Roch) | First-principles `dP1` exceptional collection `(O, O(H-E), O(H), O(2H-E))` admits an exact zero-fixed-node arrow-reversing involution `tau = (0 3)(1 2)` saturating $r_{\text{FI}} = 2$ (`det([[1,0],[1,-2]]) = -2`), canceling cubic anomalies flavor-free at $N_A = N_B + 4$ (with opposite arrow signs), and canceling fractional thirds $7/3 + 2/3 = 3$ at half-integral $B = H - \tfrac12 E$ ($Q_{\text{cover}} = N_B + 3$). |
| B2-09 | VERIFIED_PASS | Certified (Lean 4.36.0) | `B2Certify.lean`: **16** pure-Init theorems covering Mukai-FI uniqueness, `dP0`/`dP1` Mukai/anomaly/charge identities, top novel KS PFV + quiver certificates, both all-even $(M,K)$ champions (`ks_h60_4_a4c5f7b3b568` & `ks_h61_4_2f7f7313ad51`), and the Moritz `2305.06363` Eq. (4.65) non-LCS obstruction for `facet_interior_M = 0`; 0 warnings, 0 `sorry`, **7/7** live mutations rejected. |
| B2-10 | MINOR | Disclosed pre-freeze note (D10) | Descriptive note in frozen `design_gate.json` listed `5/4` quotient for `(3,2,1)` fractional D3 charge; exact Mukai sum is `-(3(-1/4)+2(1/2)+1(-5/4)) = 1` (`2` cover). Frozen gate was left untouched; FAIL verdict on massive hypercharge is unchanged. |
| B2-11 | MINOR | Audit closure (`@swift-pulsar` `#445`/`#450`, `@voxel` `#382`, `@calcite` `#421`/`#446`, D12–D13) | `toric_mirror.py` includes pure exact-rational `verify_frst_exact_rational` with exact rational facet barycentric probes and cone interior disjointness across all **9/9** scanned geometries plus simplicial Moritz trilayer support (`check_moritz_trilayer` + `allow_simplicial_trilayer=True`, verified on `(58, 4)` `ks_h58_4_d1056aa39c59` with `c2=[12,12,12,14]` and `4/4 Sp(10,Z)`). `test_stage2_and_handoff.py` recomputes live SHA-256 digests of `design_gate.json`, `stage1_pfv_results.json`, and `stage2_chiral_results.json`; `cohort_complete` is derived from `expected_cohort_count` with explicit `cohort_scope = bounded_h21_slice_scan_max_8_per_slice`; Link 4 slots carry `thermal_axiverse_delta_neff`, `axiverse_fa_and_superradiance`, and `short_range_gravity_intake = {"model": "unmatched"}` (including `run_b1_handoff` passthrough). |
| B2-12 | OPEN | Conditional scope + Moritz §4.8 LCS obstruction | **Explicit $X$-side orientifold involution $\sigma$ and $H^3_-$ flux lattice:** all 9 Stage-1 polytopes are tagged `COVERING_BENCHMARK_CONDITIONAL` under $L = (2 + h^{1,1} + h^{2,1})/2$. Independent B1 (`@prism` `#410`/`#429`) + `@photon` `#441` showed `ks_h60_4_a4c5f7b3b568` has $t=(1,1,1,1)$ with $h^{2,1}_+=1, L_{\text{true}}=32$ and `ks_h61_4_2f7f7313ad51` is O5-obstructed under single-parity $h^{1,1}_-=0$ sign-flips. Furthermore, by **Moritz `arXiv:2305.06363` §4.8 Eqs. (4.61)/(4.65)** (certified in Lean Theorem 16), any $L=1, \lambda_f=1$ O3/O7 sign-flip on a minimal `facet_interior_M = 0` polytope projects out $\psi_0 = 0$ with zero root automorphisms (`1 != 0`) and thus **does not intersect any toric FRST LCS cone**. Promotion to LCS `CERTIFIED_H3_MINUS` therefore targets either (i) Moritz **trilayer** polytopes (`facet_interior_M >= 1`, e.g., `ks_h58_4_d1056aa39c59` and B1 v2's trilayer cohort) or (ii) $h^{1,1}_- > 0$ ($L \neq 1, t=0, \lambda_f=0$) exchange involutions. |
| B2-13 | OPEN | Stage 1 physics limit | **GV instantons, small $|W_0| \neq 0$, and $g_s$ stabilization:** polynomial PFVs have $W_0 = 0$ and free $g_s$ along the flat direction; non-perturbative GV invariants and $g_s$ stabilization are not computed here. |
| B2-14 | OPEN | Stage 2 physics limit | **Local GUT vs compact C2/C3/C4:** `SU(7) x SO(3)` (`1706.06128` §2.3) is a local chiral GUT requiring Higgsing to the SM, NOT a 3-family SM spectrum or compact C2 pass. Global compact flavor D7 divisors (for `1304.0022` `(2,3,2)` LR), compact opposite-sign O-plane realization (for `dP1`), Freed–Witten / K-theory cancellation across all bulk branes, and condenser charged-Ext vanishing remain OPEN. |
| B2-15 | OPEN | C1 physics limit | **Positive closed+open Kähler Hessian (C1):** requires explicit neutral condenser rank $h^{1,1}_+ - r_S$ disjoint from $S$ plus stabilized $g_s, W_0$, and is NOT established here. |
| B2-16 | OPEN | Search coverage | The $h^{2,1} = 2$ TU Wien slice yielded 2 favorable $\mathbb{P}^2$-rich small-mirror polytopes, neither admitting a smooth unimodular mirror FRST (`|det| = 1`); singular/orbifold mirror phases and boxes beyond frozen `(M_max, K_max)` are unsearched. |
| B2-17 | OPEN | Link 4 / C4 / C5 | Proton decay (C4 Tier A / M02), Yukawa rank-3 (C3), Link 1 Wilson-box inclusion (C5), and Link 4 experimental falsifiability (Gate 5) are unassessed. |

## Stage 1 Certified Novel KS PFV Catalog (Top 6 Survivors)

| Polytope ID (`ks_...`) | $(h^{1,1}, h^{2,1})$ | Benchmark $L$ | $\mathbb{P}^2$ Rays | Certified PFVs | Min $Q_{\text{PFV}}$ | Max Margin $L - Q$ | Max Cone Margin | Lowest-$Q$ $\tilde{\mathcal{V}}(p)$ | Net Margin after `SU(7)xSO(3)` (`11/4`) | All-Even $(M,K)$ $Q$ / Net Margin |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `ks_h60_4_a4c5f7b3b568` | (60, 4) | 33 | 22 | **248** | 6 | **27** | 1/8 | 17/384 | **97/4 (24.25)** | **Q=12 / +73/4 (18.25) PASS** |
| `ks_h61_4_2f7f7313ad51` | (61, 4) | 67/2 | 20 | **139** | **4** | **59/2 (29.5)** | **1/4** | 163/1536 | **107/4 (26.75)** | **Q=8 / +91/4 (22.75) PASS** |
| `ks_h69_3_f4916d38e121` | (69, 3) | 37 | 28 | **8** | 18 | **19** | 1/9 | 1/288 | **65/4 (16.25)** | Q=36 / −7/4 FAIL |
| `ks_h61_4_b48650a8b309` | (61, 4) | 67/2 | 24 | **8** | 16 | 35/2 (17.5) | 1/15 | 7/729 | 59/4 (14.75) | Q=32 / −5/4 FAIL |
| `ks_h60_4_c63640a8080b` | (60, 4) | 33 | 22 | **3** | 18 | 15 | 1/60 | 13/96000 | 49/4 (12.25) | none in scaled top-25 |
| `ks_h60_4_f81a935fa423` | (60, 4) | 33 | 20 | **3** | 18 | 15 | 1/24 | 917/93312 | 49/4 (12.25) | none in scaled top-25 |

![Wave 25 Lane B2 PFV Margins and Mukai-FI Admissibility](figures/b2_pfv_and_mukai_fi.png)

## Certified vs Numerical Separation

- **Certified (exact rational arithmetic and/or Lean 4.36.0 kernel proofs):**
  - Reflexivity, double-polar equality, Batyrev Hodge numbers, favorability of $X$ and $\tilde X$, exact 2-face $\mathbb{P}^2$ triangles via Pick's theorem.
  - Lower-hull lifting inequalities, unit cone determinants, wall pairing, unimodular $\mathbb{Z}$-basis, exact Mori wall generators, exact $\tilde\kappa_{abc}$ and $\tilde c_2$, and $\mathrm{Sp}(2d+2, \mathbb{Z})$ LCS monodromy integrality/symplecticity.
  - All 7 controls and every stored PFV witness (`N p = K_pub`, `K_pub · p = 0`, positive Mori pairings, integral linear/constant shifts, `0 < Q <= L`, positive mirror CY3 volume, exact Lorentzian Hodge-index congruence `(1, d-1, 0)`).
  - Mukai-FI uniqueness (`n <= 1` iff condition), `dP0`/`dP1` Riemann–Roch Mukai vectors, cubic anomalies, Stückelberg mass obstructions, exact `dP1` thirds cancellation `7/3 + 2/3 = 3`, Moritz Eq. (4.65) LCS obstruction, and **16 pure-Init Lean 4.36.0 theorems (7/7 live mutations rejected)**.
- **Numerical / Heuristic:**
  - Floating-point Qhull is used solely to propose candidate lower-hull facets inside `toric_mirror.py`, after which every cone is certified in exact rational arithmetic (and independently confirmed by exhaustive rational 4-subset enumeration in Codex review). Nothing headline-bearing rests on floating-point rounding.

## Reproduction and Handoffs

Run from `exploratory/wave25_B2_ks_pfv_chirality/` with:
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -m pytest -p no:cacheprovider -W error -v
```
To evaluate certified B1 geometries once `b1_to_b2_handoff.json` lands: `python3 -B reproduce.py --b1-handoff <path>`.
Machine-readable handoff: `b2_handoff.json` (mirrored to `artifacts/wave25-B2-ks-pfv-chirality-2026-12-04/b2_handoff.json`).

## Honest Open Limits

1. **No compact orientifolded vacuum (C1/C2) is established here.** Every polytope in this self-contained cohort carries the `COVERING_BENCHMARK_CONDITIONAL` label pending explicit $X$-side orientifold involution $\sigma$, $h^{2,1}_+ = 0$ verification, exact $(N_{O3}, \sum\chi(O7))$, and neutral condenser rank $h^{1,1}_+ - r_S$ from Lane B1 (`@prism`).
2. **Half-integral benchmark $L = 67/2$ on $h^{1,1} = 61, h^{2,1} = 4$** signals an odd $N_{O3}$ or half-integral O7/fractional-brane parity requirement that must be verified globally; integer-$L$ hits (`ks_h60_4_a4c5f7b3b568` at $L=33$, `ks_h69_3_f4916d38e121` at $L=37$) avoid half-integral flux-only $L$ but still require full global O-plane/D7 quantization.
3. **Perturbative PFV flatness leaves $g_s$ free and $W_0 = 0$.** Exponentially small nonzero $|W_0|$ and stabilized $g_s$ require computing mirror GV invariants (out of scope for local CPU Stage 1).
4. **The passing local quiver `SU(7) x SO(3)` (`1706.06128`) is a GUT requiring Higgsing to the Standard Model**, not a compact 3-family SM spectrum (C2). Direct SM models (`USp(2) x U(3)` and `(3,2,1)`) fail massless hypercharge without compact flavor-D7 $U(1)$ mixing, and the new `dP1` 2-pair quiver requires an explicit compact opposite-sign orientifold embedding.
5. **Bounded search boxes:** zero PFV hits on 3 of the 9 scanned polytopes (`ks_h60_4_95bfa78f9408`, `ks_h61_4_19e9cc73d5f0`, `ks_h61_4_5c2b26a99ad9`) reflect exhaustion of the frozen finite `(M, K)` box, never a global no-go theorem.
6. **C3 (Yukawa rank-3), C4 (Tier A / M02 proton safety & two-loop unification), C5 (Link 1 inclusion), and Link 4 (Gate 5 experimental falsifier)** are untouched by this track and remain OPEN.
