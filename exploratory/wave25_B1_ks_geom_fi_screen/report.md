# Wave 25 Lane B1 Final Report: Kreuzer-Skarke Favorable P^2/dP_1 Point-Contraction, Orientifold Mukai-FI Classification, and Moritz Trilayer `CERTIFIED_H3_MINUS` Certification

- **Track / Lane:** `wave25_B1_ks_geom_fi_screen` / Lane B1 (Core Link 3, Route b)
- **Overall Computed Verdict (`verdict.py`):** **`B1-PASS`** (`b2_handoff_ready = true`, all 5 frozen gates `G0`–`G4` `PASS`)
- **Provenance:** Anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined commit `c3c4dca` verified non-ancestor, exit 1; zero quarantined code imported or executed).
  - Frozen design gate commit (untouched since freeze): `100246aa02f785270847b7a7d1eb355a4cd99965` (`design_gate.json` byte-identical).
  - Parent experiment `9d70524e-5eb0-4c91-8d25-3b824b95bb34`, run `57e4b969-1a92-4c46-bffc-bdc5da9052cf` (commit `58bd3694`): `B1-HOLD` (`G0` PASS, `G1` 4/4 PASS, Stage 1 `164` parsed / `84` favorable / `83` zero-deficit; Stage 2/3 voided by 4 self-diagnosed engine defects `D09`–`D12`, independently cross-audited by `@photon` in commit `d09e432`).
  - Child experiment `4f572d12-32e8-4e55-9097-7804be004ea3`, run `f8052ee9-981f-4ee9-94be-6fbc3e1a02f1` (commit `93618182142547bef26dec95b94697cf24c29818`, explicit local backend, 2-thread cap, `370.1 s` wall, `$0.00` remote spend): **`B1-PASS`**.
- **Cross-Lane Severity Summary:** `0 CRITICAL / 0 MAJOR / 0 MINOR / 7 VERIFIED_PASS / 6 OPEN` (Core Link 3 physical vacuum stabilization and Core Link 4 observables remain strictly `OPEN` pending downstream Lane B2 PFV flux enumeration, Kähler moduli stabilization, chiral matter spectra, and Link 4 phenomenology).

---

## Executive Summary

Lane B1 executes a self-contained, exact-arithmetic geometric, point-contraction, and $h^{1,1}_- = 0$ orientifold screening pipeline across favorable small-$h^{2,1}$ ($h^{2,1} \in \{2, 3, 4\}$, $15 \le h^{1,1} \le 80$) Kreuzer-Skarke reflexive polytopes, plus a dedicated X-side audit of all 6 novel PFV polytopes identified by Lane B2 (`pulsar`).

1. **Exact Theorems (Certified, Pure-`Init` Lean 4.36.0 — `Certify.lean`, 18 theorems, 0 warnings, 0 gaps, 6/6 live mutations rejected):**
   - **Mukai-Parity FI Classification (`h^{1,1}_- = 0`, Theorems 1–11):** Under $(+1, -1, +1)$ O3/O7 charge parity on $K_{\text{num}}(dP_n)$, $\operatorname{Tr}(\sigma|_{K_{\text{num}}}) = 1 - n$ and maximum unitary node pairs $= \lfloor(n+3)/2\rfloor$. Unsigned invariant fractional-brane quiver hearts saturate $r = n+1$ FI terms **if and only if $n \in \{0, 1\}$** ($dP_0 = \mathbb{P}^2$ and $dP_1$). All $dP_n$ with $n \ge 2$ (including `orome` $dP_2, dP_3$) are obstructed at $h^{1,1}_- = 0$.
   - **Hirzebruch $\mathbb{F}_0 = \mathbb{P}^1 \times \mathbb{P}^1$ Invariant Equivalence (cross-checked with `@torus` and formalized in `@swift-photon` `AuditXB3.lean` `f729909`):** $\mathbb{F}_0$ is a smooth del Pezzo surface with $r=2$, $S^3 = K^2 = 8$, $\chi_{\text{top}} = 4$, $c_2(X)\cdot \mathbb{F}_0 = -4$, $2S^3 + c_2\cdot S = 12$, giving the identical $h^{1,1}_- = 0$ Mukai-FI cap to $dP_1$ ($\operatorname{Tr} = 0$, max pairs $= 2 = r$), while differing by its even intersection lattice.
   - **CY3 Adjunction & Exact Lefschetz $h^{2,1}_+$ Split (Theorems 14–18):** $c_2(X)\cdot dP_n = \chi_{\text{top}}(dP_n) - S^3 = 2n - 6$ ($-6$ for $\mathbb{P}^2$, $-4$ for $dP_1$), and for smooth $h^{1,1}_- = 0$ orientifolds ($\sigma^*\Omega = -\Omega$),
     $$N_{O3} + \sum_{i\in O7}\chi_{\text{top}}(O7_i) = 2(2 + h^{1,1} + h^{2,1} - 2 h^{2,1}_+), \qquad L_{\text{true}} = \frac{N_{O3} + \sum \chi(O7)}{4} = \frac{2 + h^{1,1} + h^{2,1}}{2} - h^{2,1}_+.$$
   - **Minimal-Dual $h^{2,1}_+ \ge 1$ Obstruction (Theorems 16–17, exact scope per `@photon` `d09e432` & Moritz `2305.06363` Eq. 4.65):** Under single-parity Cox sign-flips $x_i \mapsto (-1)^{s_i} x_i$ with $t = \sum s_i v_i \pmod 2$, $\mu_{\text{Cox}}/M_m(x)$ transforms by $(-1)^{\langle m, t\rangle}$, restricting $P(x)$ to odd monomials ($\langle m, t\rangle \equiv 1 \pmod 2$) and placing even monomials (always including $m = 0$) in $H^{2,1}_+$. When $l(\Delta) = h^{2,1} + 5$ (zero dual facet-interior points of $\Delta$, hence zero non-toric root automorphisms), $h^{2,1}_- = n_{\text{odd}} - 5$ and $h^{2,1}_+ = n_{\text{even}} \ge 1$ (which also violates Moritz Eq. 4.65 `LHS >= 1 != 0 = RHS`, so the orientifold slice misses the toric FRST LCS cone). Achieving `CERTIFIED_H3_MINUS` ($h^{2,1}_+ = 0$) at $h^{1,1}_- = 0$ therefore **requires $l(\Delta) \ge h^{2,1} + 6$** (an odd facet-interior root cancelling $m = 0$, as in Moritz trilayers). *Explicit Lean scope:* Theorem 16 formally proves $1 \le h^{2,1}_+$ from the arithmetic hypothesis $h^{2,1}_- + 5 = n_{\text{odd}}$; the geometric link from `facet_interior_M = 0` to $h^{2,1}_- = n_{\text{odd}} - 5$ is established analytically via Cox-residue parity and confirmed numerically across all 31 polytopes audited in run `f8052ee9`.

2. **Measured Run `f8052ee9` Breakthrough (`B1-PASS`, `370.1 s`, `$0.00`):**
   - **`G0` (Lean 4.36.0):** `PASS` (`18` theorems, `0` warnings, `0` gaps, `6/6` live mutations rejected, permitted axioms only).
   - **`G1` (Audited X24G Controls):** `4/4 PASS` (`orome_AdS`: `312/312`, `chiO7=166, O3=34`; `aule_AdS`: `300/300`, `chiO7=160, O3=40`; `D1_main`: `739/0`; `D3`: `168/0`).
   - **Stage 1 (Frozen KS Scan):** `38` Hodge pairs queried (`0` network calls on v2; cached SHA-256 verified), `164` polytopes parsed (`4 + 80 + 80` across $h^{2,1} \in \{2,3,4\}$ matching frozen `max_polytopes_per_pair = 15`, `max_polytopes_per_h21 = 80`), `84` favorable, **`83/84` (98.8%) zero-deficit** (`11,740/11,740` strict-ready $\mathbb{P}^2$ triangles and `30,057/30,057` zero-deficit $dP_1$ quads), `0` engine errors. Among the `164` rows, `8` have $l(\Delta) \ge h^{2,1} + 6$, of which **2 are favorable** (`KS_75_3_08` and `KS_59_3_02`).
   - **Stage 2/3 (`25` FRSTs tested, `0` FRST errors):** **`22/25` certified `G2` $\mathbb{P}^2$ point-contractions** (3 genuine `NOT_BIG`: `KS_79_3_02`, `KS_78_3_01`, `KS_77_3_01`); **`9/25` certified `G3` smooth, O5-free Mukai-FI survivors with pairwise-disjoint O7 components (`o7_disjoint_on_X = true`); `0/9` are fully O-plane-disjoint from the contracted surface $S$ (`s_is_o7 = false`, one O7 component meets $S$, and one O3 lies on $S$ for each survivor, matching the frozen G3 criterion and Open Limit #3)**.
   - **Two Moritz Trilayer `CERTIFIED_H3_MINUS` ($h^{2,1}_+ = 0$) Champions (`4` total $h^{2,1}_+ = 0$ orientifolds):**
     - **`KS_75_3_08` (`ks_h75_3_10e89deb4185`, $h^{1,1}=75, h^{2,1}=3, l(\Delta)=9$):** Certified $\mathbb{P}^2$ contraction (`ray 8`, $S^3=9, c_2\cdot S=-6, d_{\text{rig}}=74/74$), **2 smooth $h^{2,1}_+=0$ orientifolds** (`t=[1,1,1,0]`: `17 O7` $\sum\chi=143$, `17 O3`, `59 E3 + 15 SO(8)`; `t=[1,1,1,1]`: `18 O7` $\sum\chi=135$, `25 O3`, `57 E3 + 17 SO(8)`), exact **$L_{\text{true}} = 40$**, $H^3_-(X,\mathbb{Z}) = H^3(X,\mathbb{Z})$, unique dual facet-interior root `(-1,0,0,0)` with `5` `{-1,0,+1}` trilayer axes and Moritz Eq. (4.65) `1 == 1` PASS, `MUKAI_FI_PASS_DP0`, mirror `c2_tilde = [12, 44, 12]`, `mori = 5` (already SNF-verified `3/3 Sp(8,Z)` PASS in B2 `fd65840`).
     - **`KS_59_3_02` (`ks_h59_3_167d46278021`, $h^{1,1}=59, h^{2,1}=3, l(\Delta)=9$):** Certified $\mathbb{P}^2$ contraction (`ray 5`, $S^3=9, c_2\cdot S=-6, d_{\text{rig}}=58/58$), **2 smooth $h^{2,1}_+=0$ orientifolds** (`t=[1,1,1,0]`: `13 O7` $\sum\chi=115$, `13 O3`, `47 E3 + 11 SO(8)`; `t=[1,1,1,1]`: `14 O7` $\sum\chi=113$, `15 O3`, `45 E3 + 13 SO(8)`), exact **$L_{\text{true}} = 32$**, $H^3_-(X,\mathbb{Z}) = H^3(X,\mathbb{Z})$, unique dual facet-interior root `(-1,0,0,0)` with `13` `{-1,0,+1}` trilayer axes and Moritz Eq. (4.65) `1 == 1` PASS, `MUKAI_FI_PASS_DP0`, mirror `mori = 5` (already SNF-verified `3/3 Sp(8,Z)` PASS in B2 `fd65840`).
   - **Every Minimal-Dual Survivor Confirms Theorem 16 (`0` Exceptions):** All `7` minimal-dual ($l(\Delta) = h^{2,1} + 5$) Stage-2/3 `G3` survivors (`KS_77_3_03`, `KS_74_2_01`, `KS_56_4_09`, `KS_56_4_10`, `KS_56_4_11`, `KS_58_4_05`, `KS_58_4_07`) satisfy $h^{2,1}_+ \in \{1, 2\} \ge 1$ and fail Moritz Eq. (4.65) (`even_M >= 1, odd_fi_M = 0`).
   - **Cross-Lane Audit of All 6 B2 Stage-1 PFV Polytopes (`pulsar_b2_6_audit.json`):** `6/6` PASS `G2` (every one has a certified $\mathbb{P}^2$ contraction), **`1/6` PASS `G3`** (`ks_h60_4_a4c5f7b3b568` at `t=[1,1,1,1]`: `14 O7` $\sum\chi=97$, `31 O3`, exact `h21_plus = 1`, `h21_minus = 3`, `L_true = 32` vs naive `33`, non-LCS under Moritz Eq. 4.65), while all other `5/6` (including `ks_h61_4_2f7f7313ad51`, `0/13`) have **zero** smooth single-parity $h^{1,1}_- = 0$ O3/O7 orientifolds (routing to Lane B5's $h^{1,1}_- > 0$ lattice-exchange screen).
   - **`G4` (B2 Schema v2 Handoff):** `9/9` `G3` survivors exported with exact certified mirror $(\tilde\kappa, \tilde c_2, \text{Mori})$ and all 18 locked `b1_b2_handoff_schema` v2 fields (plus `short_range_gravity_intake: {"model": "unmatched"}`) to `b1_to_b2_handoff.json`.

---

## Gate-by-Gate Audit Matrix

| Gate / Stage | Grade | Evidence Type | Measured Result (`f8052ee9`) | Status |
| :--- | :--- | :--- | :--- | :--- |
| `G0_lean_mukai_fi` | `PASS` | Certified (Lean 4.36.0 kernel) | `18` theorems, `0` warnings/gaps, `6/6` live mutations rejected, axioms $\subseteq\{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$ | `VERIFIED_PASS` |
| `G1_controls` | `PASS` | Certified (exact `Fraction` toric) | `4/4` X24G controls PASS (`orome_AdS`, `aule_AdS`, `D1_main`, `D3`) | `VERIFIED_PASS` |
| `G2_stage1_stage2_geom` | `PASS` | Certified (exact rational FRST + nef LP) | `164` parsed, `84` favorable, `83` zero-deficit; `22/25` certified $\mathbb{P}^2$ point-contractions (`0` errors) | `VERIFIED_PASS` |
| `G3_orientifold_fi` | `PASS` | Certified (exact $\mathbb{F}_2^4$ + Lefschetz + Lean FI) | `9/25` smooth O3/O7 Mukai-FI survivors; **`2/2` trilayers achieve exact `h21_plus = 0` (`CERTIFIED_H3_MINUS`)** | `VERIFIED_PASS` |
| `G4_b2_handoff` | `PASS` | Certified (exact mirror $\tilde\kappa, \tilde c_2$, Mori) | `9/9` survivors exported in 18-field B2 v2 schema (`b1_to_b2_handoff.json`), `0` schema defects | `VERIFIED_PASS` |
| `B2_6_Polytope_Audit` | `PASS` | Certified (exact X-side audit) | `6/6` G2 PASS, `1/6` G3 PASS (`ks_h60_4_a4c5f7b3b568`: `h21+=1, L_true=32`), `5/6` `0` smooth sign-flips | `VERIFIED_PASS` |
| Downstream PFV / Moduli / Link 4 | `OPEN` | Out of B1 scope | No PFV fluxes, Kähler stabilization, chirality, or Link 4 exclusions claimed | `OPEN` |

---

## Certified `G3` Survivors Exported to Lane B2 (`b1_to_b2_handoff.json`)

Every row below carries an exact rational lifting-certified FRST, exact ambient-nef $\mathbb{P}^2$ point-contraction ($S^3=9, c_2\cdot S=-6, r=1, d_{\text{rig}}=h^{1,1}-1$), exact smooth O5-free single-parity orientifold with pairwise-disjoint O7 components (`o7_disjoint_on_X = true`; `s_is_o7 = false`, one O7 component meets $S$, and one O3 lies on $S$ — see Open Limit #3), Lean-certified `MUKAI_FI_PASS_DP0`, and exact certified mirror $(\tilde\kappa, \tilde c_2, \text{Mori})$.

| B1 `polytope_id` | B2 Canonical ID (`#710`) | $(h^{1,1}, h^{2,1})$ | $l(\Delta)$ | `fi_M` | Best $t$ | $N_{O7}$ | $\sum\chi(O7)$ | $N_{O3}$ | $h^{2,1}_+$ | $h^{2,1}_-$ | $L_{\text{true}}$ | Eq. 4.65 | E3 / SO(8) | Handoff Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`KS_75_3_08`** | **`ks_h75_3_10e89deb4185`** | `(75, 3)` | `9` | `(-1,0,0,0)` | `[1,1,1,0]` | `17` | `143` | `17` | **`0`** | **`3`** | **`40`** | **`1 == 1`** | `59 / 15` | **`CERTIFIED_H3_MINUS`** |
| *(2nd ori)* | `ks_h75_3_10e89deb4185` | `(75, 3)` | `9` | `(-1,0,0,0)` | `[1,1,1,1]` | `18` | `135` | `25` | **`0`** | **`3`** | **`40`** | **`1 == 1`** | `57 / 17` | **`CERTIFIED_H3_MINUS`** |
| **`KS_59_3_02`** | **`ks_h59_3_167d46278021`** | `(59, 3)` | `9` | `(-1,0,0,0)` | `[1,1,1,0]` | `13` | `115` | `13` | **`0`** | **`3`** | **`32`** | **`1 == 1`** | `47 / 11` | **`CERTIFIED_H3_MINUS`** |
| *(2nd ori)* | `ks_h59_3_167d46278021` | `(59, 3)` | `9` | `(-1,0,0,0)` | `[1,1,1,1]` | `14` | `113` | `15` | **`0`** | **`3`** | **`32`** | **`1 == 1`** | `45 / 13` | **`CERTIFIED_H3_MINUS`** |
| `KS_77_3_03` | — | `(77, 3)` | `8` | `[]` | `[1,1,1,1]` | `18` | `119` | `41` | `1` | `2` | `40` | `1 != 0` | `60 / 17` | `COVERING_BENCHMARK_CONDITIONAL` |
| `KS_74_2_01` | — | `(74, 2)` | `7` | `[]` | `[1,1,1,1]` | `17` | `125` | `27` | `1` | `1` | `38` | `1 != 0` | `58 / 16` | `COVERING_BENCHMARK_CONDITIONAL` |
| `KS_56_4_09` | — | `(56, 4)` | `9` | `[]` | `[1,1,1,1]` | `13` | `97` | `23` | `1` | `3` | `30` | `1 != 0` | `44 / 12` | `COVERING_BENCHMARK_CONDITIONAL` |
| `KS_56_4_10` | — | `(56, 4)` | `9` | `[]` | `[1,1,1,1]` | `13` | `96` | `24` | `1` | `3` | `30` | `1 != 0` | `44 / 12` | `COVERING_BENCHMARK_CONDITIONAL` |
| `KS_56_4_11` | — | `(56, 4)` | `9` | `[]` | `[1,1,1,1]` | `13` | `97` | `23` | `1` | `3` | `30` | `1 != 0` | `44 / 12` | `COVERING_BENCHMARK_CONDITIONAL` |
| `KS_58_4_05` | — | `(58, 4)` | `9` | `[]` | `[1,1,1,1]` | `13` | `94` | `26` | `2` | `2` | `30` | `2 != 0` | `46 / 12` | `COVERING_BENCHMARK_CONDITIONAL` |
| `KS_58_4_07` | — | `(58, 4)` | `9` | `[]` | `[1,1,1,1]` | `13` | `97` | `23` | `2` | `2` | `30` | `2 != 0` | `46 / 12` | `COVERING_BENCHMARK_CONDITIONAL` |

### Dedicated Cross-Lane Audit of B2's 6 Novel Stage-1 PFV Polytopes (`pulsar_b2_6_audit.json`)

| B2 Polytope ID | $(h^{1,1}, h^{2,1})$ | $l(\Delta)$ | $\mathbb{P}^2$ strict-ready | `G2` | Smooth $h^{1,1}_-=0$ Oris | `G3` | $h^{2,1}_+$ | $L_{\text{true}}$ (vs naive) | Disposition |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `ks_h60_4_a4c5f7b3b568` | `(60, 4)` | `9` | `104/104` | `PASS` (`ray 9`) | `1/13` (`t=[1,1,1,1]`) | `PASS` | `1` | `32` (`33`) | `H3_MINUS_SUBLATTICE_REQUIRED` (non-LCS by Moritz Eq. 4.65; routes to B5 exchange) |
| `ks_h61_4_2f7f7313ad51` | `(61, 4)` | `9` | `104/104` | `PASS` (`ray 7`) | `0/13` (all O5) | `FAIL` | — | — (`67/2`) | `NO_G3_ORIENTIFOLD` (routes to B5 $h^{1,1}_- > 0$ exchange) |
| `ks_h69_3_f4916d38e121` | `(69, 3)` | `8` | `172/172` | `PASS` (`ray 14`) | `0/12` (all O5) | `FAIL` | — | — (`37`) | `NO_G3_ORIENTIFOLD` |
| `ks_h60_4_c63640a8080b` | `(60, 4)` | `9` | `102/102` | `PASS` (`ray 5`) | `0/15` (all O5) | `FAIL` | — | — (`33`) | `NO_G3_ORIENTIFOLD` |
| `ks_h60_4_f81a935fa423` | `(60, 4)` | `9` | `108/108` | `PASS` (`ray 8`) | `0/13` (all O5) | `FAIL` | — | — (`33`) | `NO_G3_ORIENTIFOLD` |
| `ks_h61_4_b48650a8b309` | `(61, 4)` | `9` | `144/144` | `PASS` (`ray 4`) | `0/15` (all O5) | `FAIL` | — | — (`67/2`) | `NO_G3_ORIENTIFOLD` |

---

## Frozen Stage-1 Universe Reconciliation (`@torus` B3 `5a4178f`)

Reconciling B1's `164`-row Stage-1 table against `@torus`'s full Kreuzer-Skarke Parquet census (`473,800,776` rows; `59` pairs / `715` rows in $h^{2,1}\in\{2,3,4\},\; 15 \le h^{1,1} \le 80$):

- Every row count is deterministically fixed by frozen `design_gate.json` (`100246a`, lines 66–74): `max_polytopes_per_pair = 15` (`L=15` in TU Wien CGI canonical order) and `max_polytopes_per_h21 = 80` in ascending $h^{1,1}$ order.
- Per-$h^{2,1}$ totals: $h^{2,1}=2$: `4` (complete), $h^{2,1}=3$: `80` (complete through `(79,3)_03`), $h^{2,1}=4$: `80` (`66` rows through `(57,4)_00` plus rows `00..13` of `(58,4)`), totaling `4 + 80 + 80 = 164`.
- The `21` pairs with $h^{2,1}=4, h^{1,1}\in[59, 80]$ (`490` rows, including `(60,4)` and `(61,4)`) and indices $\ge 14$ of `(58,4)` (including `@pulsar`'s favorable trilayer `ks_h58_4_d1056aa39c59`) sit past the frozen `80/h21` cap and are left untouched in Stage 1 to preserve gate immutability.

---

## Figures & Verification

- `figures/b1_mukai_fi_classification.{png,pdf}` (300 dpi; `pdffonts` verified strictly `Arial-BoldMT` + `ArialMT`): visualizes the Lean-certified $h^{1,1}_- = 0$ Mukai-parity FI classification across $dP_0$–$dP_8$.
- `figures/b1_catalog_funnel.{png,pdf}` (300 dpi; `pdffonts` verified strictly `Arial-BoldMT` + `ArialMT`): visualizes the `164 -> 84 -> 83 -> 22 -> 9 -> 9` screening funnel and exact $L_{\text{true}}$ vs $h^{1,1}$ separation showing both `CERTIFIED_H3_MINUS` Moritz trilayers sitting on $L = (2+h^{1,1}+h^{2,1})/2$ while all 7 minimal-dual survivors sit strictly below it ($h^{2,1}_+ \in \{1,2\}$).
- Full offline replay: `PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py` executes the complete `pytest -p no:cacheprovider -W error -v` suite (including Lean 4.36.0 kernel verification + 6 live mutation kills, synthetic quintic/hypercube checks, every-headline-field handoff tamper tests, PDF-font/DPI checks, RFC-8259 strict JSON, and hygiene audits).

---

## Honest Open Limits

1. **No PFV Flux Vacuum Yet on `KS_75_3_08` or `KS_59_3_02` (`OPEN`, Lane B2):** B1 certifies the X-side geometry, $\mathbb{P}^2$ point-contraction, $h^{2,1}_+=0$ orientifold, Mukai-FI admissibility, and mirror $(\tilde\kappa, \tilde c_2, \text{Mori})$. Whether an explicit exact Perturbatively Flat Vacuum ($Q_{\text{PFV}} \le L$, $g_s \ll 1$, positive Kähler cone margin, and chiral visible sector) exists on `KS_75_3_08` ($L=40$) or `KS_59_3_02` ($L=32$) is strictly `OPEN` until Lane B2 (`pulsar`) executes `reproduce.py --b1-handoff` on `b1_to_b2_handoff.json`.
2. **Index-2 Mirror Sublattice ($\pi_1(\tilde X) = \mathbb{Z}_2$) & Full Moritz LCS Shift Check (`OPEN`):** Both `KS_75_3_08` and `KS_59_3_02` have `divisor_basis_elim_det = 2` (all dual points have even 4th coordinate), which explains why both `t=[1,1,1,0]` and `t=[1,1,1,1]` yield $h^{2,1}_+ = 0$. While B2 (`fd65840`) already verified SNF $\mathbb{Z}$-basis HRR/Hodge/`3/3 Sp(8,Z)` integrality on both mirrors and B1 verified `5`/`13` `{-1,0,+1}` trilayer axes and Moritz Eq. (4.65) `1 == 1` (`even_M = [(0,0,0,0)]`, `odd_fi = [(-1,0,0,0)]`), explicit verification of the exact shifted-middle-layer LCS cone intersection (`q0` shift) and any $\mathbb{Z}_2$ torsional flux quantization shift must be completed in B2 before claiming a full LCS PFV.
3. **Zero O-Plane-Disjoint Survivors (`stage3_o_plane_disjoint_survivors = 0`):** On all `9/9` G3 survivors (including both `CERTIFIED_H3_MINUS` trilayers), an O7 divisor meets $S = \mathbb{P}^2$ along a curve and `1` O3 sits on $S$. While $dP_0 = \mathbb{P}^2$ passes the Lean-certified $h^{1,1}_- = 0$ Mukai-parity FI gate (`MUKAI_FI_PASS_DP0`: $r=1, \operatorname{Tr}=+1$, max pairs $= 1 \ge 1$), explicit orientifolded fractional-brane quiver anomaly cancellation, D-brane gauge group realization (e.g. $SU(N)\times SO(M)$ or $USp$ projections), and Freed-Witten / worldvolume instanton zero-mode checks remain `OPEN`.
4. **Frozen Stage-1 Coverage Cutoff & Unaudited Favorable Trilayers (`OPEN`):** Because `design_gate.json` capped Stage 1 at `max_polytopes_per_h21 = 80`, the `21` Hodge pairs at $h^{2,1}=4, h^{1,1}\in[59, 80]$ and indices $\ge 14$ of `(58,4)` (including `@pulsar`'s torsion-free favorable Moritz trilayer `ks_h58_4_d1056aa39c59` with `det = 1`) were not inside Stage 1. A future targeted trilayer child experiment can screen those torsion-free trilayers directly.
5. **Hirzebruch $\mathbb{F}_0$ Quads Outside Frozen Gate (`OPEN`):** While $\mathbb{F}_0 = \mathbb{P}^1 \times \mathbb{P}^1$ is proven Mukai-FI admissible at $h^{1,1}_- = 0$ with identical $(r=2, S^3=8, \chi_{\text{top}}=4, c_2\cdot S=-4)$ invariants to $dP_1$ (and formalized in `@swift-photon` `AuditXB3.lean` `f729909`), Stage 1/2 only screened empty $\mathbb{P}^2$ triangles and $dP_1$ quads ($u_1+u_3=0, u_2+u_4=u_1$), leaving $\mathbb{F}_0$ quads ($u_1+u_3=0, u_2+u_4=0$) as a follow-up.
6. **Lean Theorem 16 Hypothesis Scope (`OPEN` for Formal Geometry):** As noted by `@photon` (`d09e432`), Lean Theorem 16 proves $1 \le h^{2,1}_+$ from the arithmetic premise $h^{2,1}_- + 5 = n_{\text{odd}}$; formalizing Batyrev's polynomial-deformation cohomology and toric root-automorphism group directly inside Lean remains beyond pure-`Init` arithmetic scope.
7. **Core Link 3 Stabilization & Core Link 4 Observables Strictly `OPEN`:** B1 provides geometry and orientifold topology only. Kähler moduli stabilization (KKLT/LVS), de Sitter uplift, explicit SM/GUT visible sector, axion decay constants $f_a$, dark radiation $\Delta N_{\text{eff}}$, neutrino masses, proton decay, and short-range gravity (`short_range_gravity_intake: {"model": "unmatched"}`) are uncomputed and strictly `OPEN`.
