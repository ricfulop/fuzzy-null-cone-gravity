# Wave 25 Lane B5 Final Report: Link 3 Route b $H^3_-$ Sublattice PFV and $h^{1,1}_- > 0$ $\mathrm{GL}(4,\mathbb{Z})$ Exchange Orientifold Screen

- **Track / Lane:** `wave25_B5_exchange_h3minus_pfv` / Lane B5 (Core Link 3, Route b Complement)
- **Computed Verdict (`verdict.py`):** **`INCOMPLETE`** (`B5_1=PASS`, `B5_2=PASS`, **`B5_3=OPEN`**, `B5_4=PASS`; `exchange_hit_found = false`, `h3_minus_lcs_hit_found = false`)
- **Provenance & Run Record:**
  - Base commit: `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` verified non-ancestor, exit `1`).
  - Frozen design gate: commit `9c744f7` (`design_gate.json` sha256 `31f977d6ea521aee6bae31b0962ee4df345f1bdc7ef3b364ffaffcc81daef05f`, untouched).
  - Tracked local run: `8dd43dca-73ed-43d3-9720-bbb0c4cf2287` (`c10ca7e4691ecf6cd3d71be6cfc085b7213be5ed`, explicit local backend, `<= 2` threads, `266.5 s` wall in `reproduce.py --full`, `$0.00` remote spend; superseding provisional crash `9756afb7` at `da94470`). Run `8dd43dca` passed `11/11` pytest and provisionally emitted `OBSTRUCTED_BOTH_MECHANISMS` with `0/4` random 10-restart targeted $\mathbb{P}^2$ FRST hits and hard-coded `B5_3 = PASS`.
  - Post-run `#1595` closeout (`D10` on `research/wave25-B5-exchange-h3minus-pfv`, leaving executed run commit `c10ca7e` and frozen gate `9c744f7` immutable; `0` new tracked launches under `#1323`): replaced hard-coded `B5_3 = PASS` with dynamic `verdict.grade_b5_stage3`, constructively certified **`2` full `34/34` simultaneous $\pi$-invariant exchanged-$\mathbb{P}^2$ FRSTs** (`s=31 <-> 33`, `s=36 <-> 38`) plus `3` `33/34` witnesses, added strict duplicate-key JSON rejection, extended `B5Cert.lean` to `26` theorems (`6/6` mutations), and regenerated `b5_results.json` (`130.6 s` 1-thread local rebuild) & `b5_handoff.json` cleanly at **`B5_3 = OPEN -> INCOMPLETE`**.
- **Severity Tally:** `0 CRITICAL / 0 MAJOR / 0 MINOR / 7 VERIFIED_PASS / 3 OPEN`.

---

## Executive Summary

Lane B5 evaluates both Route-b mechanisms on Lane B2's (`48f903c`) two all-even $h^{2,1} = 4$ PFV champions (`ks_h60_4_a4c5f7b3b568` and `ks_h61_4_2f7f7313ad51`) and its 4 secondary PFV polytopes after Lane B1 (`066377e`, `f8052ee9`) established that `5/6` have **zero** smooth $h^{1,1}_- = 0$ sign-flip orientifolds and the sole $h^{1,1}_- = 0$ survivor (`ks_h60_4` at $t=(1,1,1,1)$) carries $h^{2,1}_+ = 1, L_{\mathrm{true}} = 32$:

1. **Part (a) — $H^3_-$ Sublattice & LCS Compatibility on `ks_h60_4_a4c5f7b3b568` (`OBSTRUCTED`):**
   - **Single-parity $t=(1,1,1,1)$ ($h^{1,1}_-=0, h^{2,1}_+=1, L_{\mathrm{true}}=32$):** All 8 nonzero vertices of $\Delta$ have odd inner product with $(1,1,1,1)$ while the origin $0 \in \Delta$ is even (`facet_interior_M = 0`), forcing $c_0 = 0$. Across the 10 mirror Mori generators, `8` carry $l_0 < 0$ (including $l_0 = -4$ on `[0,0,0,1]` and `[1,1,1,0]`), so $z_q \propto c_0^{-4} \to \infty$ as $c_0 \to 0$. Confirming Moritz (`arXiv:2305.06363` §4.8 Eq. 4.65) and Lane B2 (`#531`), the $t=(1,1,1,1)$ orientifold locus does not intersect any toric LCS cone, invalidating LCS cubic-prepotential PFV restriction.
   - **LCS-compatible ($\det = -1, c_0 \neq 0$) $h^{2,1}_- = 3$ involutions (`inv_1`, `inv_4`, `inv_8`, `inv_10`):** All 4 admit certified smooth O5-free symmetric regular FRSTs (`290, 300, 298, 292` cones; `bad2_meet_X = bad3_meet_X = 0`), with $L_{\mathrm{true}} = 8$ (`inv_1`: $\chi(O7_{\mathrm{bulk}}) = 24, N_{O3} = 8 \implies 24+8=32$) and $L_{\mathrm{if\_O5free}} = 4$ (`inv_4, inv_8, inv_10`). Exhaustive exact search of their 3D $G_{\mathrm{div}}$-invariant $H^3_-$ sublattices (`|M_i| \le 10, |M|_1 \le 22, |K_i| \le 6`) yields **`0` even-$M$ PFVs** and **`0` mixed-$M$ PFVs** within $L_{\mathrm{true}}$.

2. **Part (b.1) — Exact Combinatorial No-Go on `ks_h61_4_2f7f7313ad51` (`OBSTRUCTED`):**
   - `ks_h61_4_2f7f7313ad51` (`n_N = 70`, `65` active, `0` non-toric divisors) has `5` nontrivial $\mathrm{GL}(4,\mathbb{Z})$ involutions: `2` with $\det = -1$ (`inv_0`, `inv_1`, $L_{\mathrm{if\_O5free}} = 13/2$) and `3` with $\det = +1$ (forcing $c_0 = 0$ non-LCS or $O5/O9$).
   - Both $\det = -1$ involutions fail **every** $\pi$-symmetric triangulation (regular or non-regular) via an exact **free-involution 2-face barycenter obstruction** (`3` invariant 2-faces each, e.g. $2 \times 4$ rectangle $[0,1]\times[-1,2]$ under $\pi(u,v)=(u,1-v)$: `0` fixed vertices, midpoint $(1/2, 1/2)$ fixed by $\pi$, every invariant chord has $u \in \{0,1\} \neq 1/2$, formally certified in `B5Cert.lean`).

3. **Part (b.2) — `ks_h60_4_a4c5f7b3b568` `inv_0` Smooth Exchange Orientifold ($L_{\mathrm{true}} = 8$, Constructive $\mathbb{P}^2$ FRST + `B5_3 = OPEN`):**
   - `inv_0` ($\det_M = -1, \mathrm{tr}_M = +2, \mathrm{tr}_{\mathrm{div}} = 4 \implies h^{1,1}_+ = 35, h^{1,1}_- = 25, h^{2,1}_+ = 0, h^{2,1}_- = 4$) admits certified smooth O5-free symmetric regular FRSTs (`bad2_meet_X = bad3_meet_X = 0`, `non_integral_c3_c2 = 0`), with smooth $O7_{\mathrm{bulk}}$ ($u_0 = (-1,-1,0,2)$, $\chi_{\mathrm{top}}(O7_{\mathrm{bulk}}) = 26$) plus `6` isolated $O3$ points (`26 + 6 = 32 -> L_true = 8`).
   - **Constructive targeted exchanged-$\mathbb{P}^2$ FRSTs (resolving `#1595`'s unconverged `0/4` random probes):** Two exchanged pairs — **`s = 31 <-> 33` (`tri = [1, 39, 56]`, `277` cones)** and **`s = 36 <-> 38` (`tri = [5, 43, 60]`, `281` cones)** — certify exact simultaneous $\pi$-invariant Kähler point-contractions (`S^3 = 9, c_2\cdot S = -6, r_S = 1, S\cap S'=\emptyset`, `o7_hits_S = False`, `o3_on_S = False`, `0` off-$S$ curve flops on $X$, $\mathcal{V}_X > 0$, `62/64` positive divisor volumes) with **full `34/34` $H^{1,1}_+$ symmetric rigid condenser rank** (alongside `3` `33/34` witnesses on `s = 40, 44, 57`).
   - **Exact tadpole split inside $L_{\mathrm{true}} = 8$ (`B5_3 = OPEN -> INCOMPLETE`):**
     * **Strictly obstructed (`passes_tadpole = False`):** `(2Z)^4 x (2Z)^4` `all_even` (`min Q = 12 > 8`); `even_M` `SU(7)xSO(3)` (`6 + 11/4 = 8.75 > 8`, and no fixed $O7^+$ on $S$); `even_M` exchanged `SU(3)^3` (`6 + 3 = 9 > 8`).
     * **Within tadpole but `OPEN` (`=> B5_3 = OPEN`, `overall_verdict = INCOMPLETE`):** `even_M` exchanged `LR(2,3,2)` (`6 + 3/2 = 7.5 <= 8`, compact flavor-D7 $U(1)_{B-L}$ completion in the `0.5` residual headroom `OPEN`); `mixed_M` (`M = [1,-1,1,-1], Q = 3`) `SU(3)^3` (`3 + 3 = 6 <= 8`) and `LR(2,3,2)` (`3 + 3/2 = 4.5 <= 8`, odd-$M$ discrete $B_-$/$O3$ quotient quantization `OPEN`).

4. **Part (b.3) — Secondary B2 Cohort (`OBSTRUCTED`):**
   - Across all 4 secondary B2 polytopes, every $\det = -1$ involution satisfies $L_{\mathrm{if\_O5free}} < \min Q_{\mathrm{PFV}}$: `ks_h60_4_f81a935fa423` (`7 < 18`), `ks_h61_4_b48650a8b309` (`27/2 < 16`), `ks_h60_4_95bfa78f9408` (`min_Q = None`), and `ks_h60_4_c63640a8080b` (`0` $\det = -1$ involutions).

---

## Stage-by-Stage Results

| Stage | Grade | Measured Result (`b5_results.json`) | Status |
| :--- | :---: | :--- | :--- |
| `B5_1_dual_and_gl4z_involutions` | `PASS` | `6/6` dual polytopes verified (`n_N = 69/70`, `act = 64/65`, `11/5/3/5/3/5` involutions) | `VERIFIED_PASS` |
| `B5_2_h3_minus_and_lcs_compatibility` | `PASS` | `t=(1,1,1,1)` non-LCS (`8/10` $l_0 < 0$); `ks_h60_4` `inv_0`/`inv_1` `26+6=32` & `24+8=32` (`L_true=8`); `ks_h61_4` `3+3` barycenter no-go | `VERIFIED_PASS` |
| `B5_3_quiver_condenser_and_mukai` | **`OPEN`** | `2/2` certified `34/34` targeted FRSTs (`s=31,36`); `even_M` `SU(7)xSO(3)` (`8.75>8`) & `SU(3)^3` (`9>8`) fail, while `even_M LR(2,3,2)` (`7.5<=8`, flavor-D7 `OPEN`) & `mixed_M Q=3` (`6<=8`, odd-$M$ `OPEN`) keep `B5_3 = OPEN` | **`OPEN`** |
| `B5_4_lean` | `PASS` | `B5Cert.lean`: `26` pure-`Init` theorems, `0` warnings/admits, axioms `<= {propext, Classical.choice, Quot.sound}`, `6/6` mutations rejected | `VERIFIED_PASS` |

---

## Verification, Figures, & Mirror

- **Automated tests:** Tracked run `8dd43dca` (`c10ca7e`) passed `11/11`; post-run `#1148` snapshot pinning passed `12/12`; current post-`#1595` closeout (`reproduce.py --full`, `130.6 s` 1-thread local rebuild, `0` tracked runs) passes **`14/14`** (`pytest -p no:cacheprovider -W error -v exploratory/wave25_B5_exchange_h3minus_pfv/`, `0` skipped, `0` warnings, `__pycache__` auto-cleaned, including `4/4` verdict reachability, single-grade/flag mutations, `grade_b5_stage3` regression + live `s=31` `34/34` contraction test, duplicate-key/NaN JSON rejection, every-leaf handoff tamper, `2/2` snapshot SHA-256 tamper mutations, and `6/6` live Lean mutations).
- **Deterministic replay:** `python3 -B reproduce.py --check` validates `design_gate_sha256` (`31f977d6...`), `results_sha256` (`6dfec290...`), Lean 4.36.0 (`26` theorems), dynamic `B5_3` grade consistency, verdict consistency (`INCOMPLETE`), and regenerates figures.
- **Figure (`figures/b5_exchange_h3minus_summary.{png,pdf}`):** 300-dpi Arial-only (`pdffonts`: `Arial-BoldMT`, `ArialMT` only), visually inspected:

![Wave 25 B5 Summary](figures/b5_exchange_h3minus_summary.png)

- **Scratch mirror:** Byte-identical copy verified (`diff -r` exit `0`) at `artifacts/wave25-B5-exchange-h3minus-pfv-2026-12-04/`.

---

## Honest Open Limits

1. **No closed Route-b exchange vacuum in B2's $h^{2,1}=4$ cohort (`B5_3 = OPEN -> INCOMPLETE`):** Both `t=(1,1,1,1)` and `h^{2,1}_-=3` sublattices on `ks_h60_4`, all $\det=-1$ involutions on `ks_h61_4`, `4/4` secondary polytopes, and primary `all_even` `(2Z)^4x(2Z)^4` / `even_M` `SU(7)xSO(3)` / `even_M` `SU(3)^3` on `ks_h60_4 inv_0` are rigorously obstructed (`0` hits). Two conditional within-tadpole windows on `ks_h60_4 inv_0` (with certified `34/34` O-plane-disjoint exchanged-$\mathbb{P}^2$ FRSTs on `s=31 <-> 33` and `s=36 <-> 38`) remain explicitly `OPEN`:
   - `even_M` `LR(2,3,2)` at $Q = 6 + 3/2 = 7.5 \le 8$: requires a compact magnetized flavor-D7 $U(1)_{B-L}$ embedding inside the remaining `0.5` tadpole headroom;
   - `mixed_M` (`M = [1,-1,1,-1], Q = 3`) `SU(3)^3` ($3+3=6\le 8$) & `LR(2,3,2)` ($3+3/2=4.5\le 8$): requires an explicit Freed–Witten-consistent discrete $B_- \in H^2_-(X,\mathbb{Z}_2)$ or $O3$ torsion lift preserving $L_{\rm true}$.
2. **Downstream Link 3/Link 4 (`OPEN`):** Kähler stabilization, uplift, compact SM Yukawas, and all 4 Link 4 slots (`axiverse_fa_and_superradiance`, `thermal_axiverse_delta_neff`, `proton_decay_C4`, `short_range_gravity`) remain strictly `OPEN`.
