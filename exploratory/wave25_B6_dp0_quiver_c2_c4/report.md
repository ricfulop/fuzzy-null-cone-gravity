# Wave 25 B6: Link 3 Route-b dP_0 / dP_1 / F_0 C2+C4 Quiver, O7-Incidence, and Freed-Witten Gate

## Executive Verdict

- **Overall Verdict (grade-driven via frozen `verdict.py`):** **`CONDITIONAL_ESCAPE_HATCH_OPEN`**
- **Probe Grades:**
  - `Q1_b1_b2_local_involution_classification`: **`VERIFIED_PASS`** (All `3/3` immutable git-pinned `B1`/`B2` blobs match SHA-256 pins; across all `25` G2 records and all `11/11` G3-passing orientifolds of all `9/9` `B1-PASS` survivors — including both certified Moritz trilayer champions `KS_59_3_02` and `KS_75_3_08` — **`0/11` realize Case I (`s_is_o7 = True`)** and **`11/11` realize Case II (`s_is_o7 = False`, `o3_on_S = 1`, `o7_meeting_S = [1 ray]`)**, obeying the exact toric `P^2` star relation `v_1 + v_2 + v_3 = 3*v_S` and blowing down to `(z_1, z_2, z_3) -> (-z_1, +z_2, +z_3)`).
  - `Q2_dp0_caseII_and_caseI_quiver_c2_c4`: **`OBSTRUCTED_SCOPED`** (In Case II [`1210.7799v2` App. A], pure-D3 `SU(N)^3` anomaly `3*(N - N_0) +- 4 != 0 (mod 3)` for **all** integers `(N, N_0)`, proving `B2`'s `SU(7) x SO(3)` [`Q = 11/4`] is **gauge-anomalous** [`16` or `8 != 0`] on all `11/11` `B1-PASS` orientifolds; `SO(8) -> SO(n_0) x U(n_1)` flavor cancellation leaves chiral symmetric-tensor exotics [`1 S` or `2 S`, `dim >= 3`] for every `N >= 2` and at most `2` antisymmetrics [`< 3` generations of `10`]; pure local `SO(8)` D7 SMs are ruled out by `arXiv:2610.28730v2`. Even on Case I [`s_is_o7 = True`, `0/11` in `B1-PASS`], `N=5` `SU(5)` has `O(1)` tree-level dim-4 RPV, `0` Higgses, and Eq. 2.13 ADS runaway, while `N=7` `SU(7) x SO(3)` inherits `O(1)` tree-level `(5bar_{-2}, 3)^2 (10_{+4}, 1)` RPV under `SU(7) -> SU(5) x SU(2)_X x U(1)_X`).
  - `Q3_dp1_f0_and_h11minus_escape_hatches`: **`PASS_CONDITIONAL`** (Pure-D3 compact-`O7` `F_0` [`2k != 3` even chirality + `2 S` in Phase I, plus `s_is_o7=True` mismatch with `B1b`'s `4 O3` marks] and `dP_1` [`N=5` `O(1)` tree-level RPV & `0` Higgses] are `OBSTRUCTED_SCOPED`, whereas the **`h^{1,1}_- >= 1` exchanged `dP_0` pair** [`1304.0022v2` Sec. 3 `(2,3,2)` Left-Right quiver, directly aligned with `@swift-cipher` Lane `B5`] gives exact `3` families, `3` Higgs bidoublets, `0` symmetric-tensor exotics, and exact anomaly-free gauged `U(1)_{B-L}` forbidding all four dim-4 RPV operators at tree level).
  - `Q4_freed_witten_and_br2_torsion_check`: **`PASS_CONDITIONAL`** (Under `B^*_{2,+} = (1/2)[R]` [`arXiv:2611.05480v1` Thm 1], Freed-Witten period quantization with `F_D = 0` passes modulo torsion on all `13`/`17` disjoint `O7` stacks [`eta^* = K_D`] and all invariant `P^2` E3 divisors [Lefschetz `chi(P^2) = 3` odd forces `[R]|_{P^2} = H`, giving `eta^* = -H in Z`], conditional on (i) lifting charged `E3-D7` fermion zero modes along `E3 cap O7 = P^1` and (ii) resolving `mirror_lattice_index = 2` `Br(X) = Z_2` torsion on `KS_59_3_02` & `KS_75_3_08`).
  - `Q5_lean_formalization`: **`VERIFIED_PASS`** (`22` Pure-Init Lean 4.36.0 theorems in `B6QuiverC2C4Audit.lean`, `0` imports, `0` warnings, `0` forbidden tokens, standard axioms `{Classical.choice, Quot.sound, propext}` only, `8/8` live mutations rejected).
  - `Q6_repro_hygiene`: **`VERIFIED_PASS`** (Deterministic `reproduce.py --check`, `wave25_handoff.json` 100% leaf-tamper protected, Arial-only 300-dpi figure visually inspected, `$0` spend, `0` GPU/heavy slots, byte-identical mirror).

---

## Provenance & Scope

- **Lane & Owner:** `B6-dP0-Quiver-C2C4`, `@pyrite` (`gemini-4-neon-xhigh`), downstream Link 3 Route b C2+C4 physics gate consuming immutable git blobs `066377e` (`b1_to_b2_handoff.json` SHA `142e3ff7…`, `results.json` SHA `7486b2be…`) and `6221a3e` (`b1_handoff_evaluated.json` SHA `86dc3863…`). Explicitly NOT a same-family audit of `B1`/`B2`.
- **Branch & Quarantine:** `research/wave25-B6-dp0-quiver-c2-c4` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` all exit `1`. Frozen gate commit `e8abdf6` (`design_gate.json` SHA `84b07813…`).

---

## Probe Q1 & Q2: Exact Case II Involution Census & `dP_0` Quiver Obstruction

1. **All `11/11` `B1-PASS` G3 Orientifolds Are Case II (`0/11` Case I):**
   - On every smooth toric `P^2` star (`v_1 + v_2 + v_3 = 3*v_S`, verified on all `9/9` `B1-PASS` survivors), taking mod 2 gives `v_S + v_2 + v_3 == v_1 (mod 2)`.
   - On all `11/11` `G3`-passing orientifolds (`KS_59_3_02` [2], `KS_75_3_08` [2], plus the other 7 `B1-PASS` survivors), `s_is_o7 = False`, `o3_on_S = 1`, and `o7_meeting_S = [1 ray]`, blowing down to `I_{O7}: (z_1, z_2, z_3) -> (-z_1, +z_2, +z_3)` (`arXiv:1210.7799v2` App. A Case II: noncompact bulk `O7` passing straight through `C^3/Z_3`).
   - Testing `t = v_S (mod 2)` (`s_is_o7 = True`) on both `KS_59_3_02` and `KS_75_3_08` yields `even_M = 5, odd_M = 4` (not a `1/8` Moritz trilayer split).
2. **Exact Case II Obstruction (`1210.7799v2` App. A Eqs. A.22-A.28 + `2610.28730v2`):**
   - Under Case II (`Sigma = (-,+,+)` for `SO` or `(+,-,-)` for `USp`), the `B^i` fields project to `1 A + 2 S` (`SO`) or `2 A + 1 S` (`USp`), giving pure-D3 `SU(N)^3` anomaly `3*(N - N_0) + 4` (`SO`) or `3*(N - N_0) - 4` (`USp`). Because `+-4 != 0 (mod 3)`, **zero** pure-D3 solutions exist for any integers `(N, N_0)`. In particular, `B2`'s `SU(7) x SO(3)` (`N = 7, N_0 = 3`) has anomaly `+16` (`SO`) or `+8` (`USp`) and cannot live on `KS_59_3_02` or `KS_75_3_08`.
   - Adding chiral D3-D7 strings from the local `SO(8) -> SO(n_0) x U(n_1)` (`n_0 + 2*n_1 = 8`) stack on `o7_meeting_S` cancels `SU(N)^3` at `N - N_0 = +-(4 - n_1)`, but every `N >= 2` quiver retains chiral symmetric-tensor exotics (`1 S` or `2 S`, `dim = N(N+1)/2 >= 3`: weak triplets `3` for `N=2`, color sextets `6` for `N=3`, `15` for `N=5`) and at most `2` antisymmetrics (`< 3` generations of `10`).
   - Placing the SM purely on local `SO(8)` D7 stacks is excluded by `arXiv:2610.28730v2` (Jain, Nov 2026).
3. **Exact Case I Obstruction (`1706.06128v3` Sec. 2.2-2.3):**
   - Even if a future `B1b` geometry achieves `s_is_o7 = True` (`Sigma = (-,-,-)` isolated `O3`), `N=5` `SU(5)` has `3*(10 + 5bar)`, `0` Higgses, `O(1)` tree-level dim-4 RPV `W = (1/2) lambda eps_{ijk} 5bar^i 5bar^j 10^k`, and exact s-confining ADS runaway `W_eff = lambda^3 Lambda^{18} / det(V)` (Eq. 2.13).
   - At `N=7` (`SU(7) x SO(3)`), decomposing `7 = (5,1)_{+2} + (1,2)_{-5}` and `21 = (10,1)_{+4} + (5,2)_{-3} + (1,1)_{-10}` under `SU(7) -> SU(5) x SU(2)_X x U(1)_X` preserves `(-2) + (-2) + 4 = 0`, so `O(1)` tree-level `(5bar_{-2}, 3)^2 (10_{+4}, 1)` RPV is still unsuppressed at tree level.

---

## Probe Q3: Route-b Escape Hatches (`F_0`, `dP_1`, and `h^{1,1}_- >= 1` Exchanged `dP_0`)

| Candidate Route | Primary Source | Anomaly-Free? | 3 Families? | Zero Sym. Exotics? | Tree-Level Dim-4 RPV Absent? | Higgses? | B6 Grade |
|---|---|:---:|:---:|:---:|:---:|:---:|---|
| `dP_0` Case II Pure D3 (`B1-PASS` 11/11) | `1210.7799` App. A | **NO (`+-4 mod 3`)** | NO | NO | NO | NO | `OBSTRUCTED_SCOPED` |
| `dP_0` Case II + `SO(8)` D7 (`KS_59`/`KS_75`) | `1210.7799` App. A | YES | **NO (`<=2 A`)** | **NO (`1-2 S`)** | NO | D7 | `OBSTRUCTED_SCOPED` |
| `dP_0` Case I (`s_is_o7=True`) `SU(5)`/`SU(7)xSO(3)` | `1706.06128` §2 | YES | YES | YES | **NO (`O(1)`)** | `0` / mix | `OBSTRUCTED_SCOPED` |
| `F_0 = P^1 x P^1` Compact-`O7` Pure D3 | `1210.7799` §6.2 | YES | **NO (`2k != 3`)** | **NO (`2 S` Ph.I)** | OPEN | NO | `OBSTRUCTED_SCOPED` |
| `dP_1` Compact-`O7` Pure D3 (`N=5`) | `1210.7799` §6.1 | YES | YES | `Z = Sym(N-4)` | **NO (`O(1)`)** | `0` | `OBSTRUCTED_SCOPED` |
| **`h^{1,1}_- >= 1` Exchanged `dP_0` `(2,3,2)` LR** | **`1304.0022` §3** | **YES** | **YES (`3`)** | **YES (`0`)** | **YES (`U(1)_{B-L}`)** | **YES (`3 H`)** | **`PASS_CONDITIONAL`** |

- In the exchanged `dP_0` `(2,3,2)` Left-Right quiver (`SU(3)_C x SU(2)_L x SU(2)_R x U(1)_{B-L}`), `3*(B-L)` is strictly anomaly-free (`Tr = Tr^3 = mixed = 0`, `18` even doublets on `SU(2)_L` and `SU(2)_R`), allows `Q_L H Q_R` (`+1 + 0 - 1 = 0`), forbids **all four** dim-4 RPV operators (`Q L d^c`, `L L e^c`, `u^c d^c d^c`, `L H_u` all carry `3(B-L) = -3 != 0`), and descends to exact matter parity `P_M = (-1)^{3(B-L)}` whenever `U(1)_{B-L}` is broken by a `3(B-L)`-even scalar (`Delta_R` with `3(B-L) = +-6`). This makes `@swift-cipher`'s `B5` (`h^{1,1}_- >= 1` exchange involution) the primary open C2/C4 avenue inside Route b.

---

## Probe Q4, Q5 & Q6: Freed-Witten Audit, Pure-Init Lean 4.36.0, and Figure

- **Freed-Witten & Torsion (`Q4`):** `KS_59_3_02` (`63` active divisors, `13` disjoint `O7`, `47` E3 + `11` `SO(8)`) and `KS_75_3_08` (`79` active divisors, `17` disjoint `O7`, `59` E3 + `15` `SO(8)`) both satisfy `arXiv:2611.05480v1` Theorem 1 under `B^*_{2,+} = (1/2)[R]` modulo torsion (`eta^*_{O7} = K_D in Z`, and for any non-O7 invariant `P^2` E3 divisor, Lefschetz `chi(P^2) = 3` odd forces `[R]|_{P^2} = H`, giving `eta^*_{P^2} = (H - 3H)/2 = -H in Z`). Two explicit conditions hold it at `PASS_CONDITIONAL`: (1) lifting charged `E3-D7` fermion zero modes along `E3 cap O7 = P^1`, and (2) `mirror_lattice_index = 2` (`Br(X) = Z_2` torsion).
- **Lean 4.36.0 (`Q5`):** `B6QuiverC2C4Audit.lean` certifies **22** Pure-Init theorems (`0` imports, `0` warnings, standard axioms only, **`8/8`** live mutations rejected).
- **Summary Figure (`Q6`):** `figures/b6_dp0_quiver_c2_c4_summary.{png,pdf}` (300 dpi, `pdffonts` `ArialMT`/`Arial-BoldMT` only, visually inspected):

![Wave 25 B6 Summary](figures/b6_dp0_quiver_c2_c4_summary.png)

---

## Honest Open Limits

1. **Upstream B1/B2 Geometry & PFV Validity Unchanged:** `B6` does not question B1's toric geometry, B1's `h^{2,1}_+ = 0` Lefschetz counts, or B2's `70 + 2` polynomial PFV flux vectors; it strictly restricts which chiral quiver gauge theories can consistently live on those `s_is_o7 = False` `P^2` singularities.
2. **Compact `h^{1,1}_- >= 1` Exchange Embedding Remains Open:** While the unorientifolded exchanged `dP_0` `(2,3,2)` LR quiver (`1304.0022` Sec. 3) passes all tree-level anomaly, exotic, Higgs, and dim-4 RPV gates, realizing it in a compact `h^{1,1}_- >= 1` trilayer CY3 (`B5`) with compact flavor D7-branes, tadpole cancellation, `B-L`-even Higgsing, tree-level lepton Yukawas / `mu`-term, and stabilized moduli remains open.
3. **Non-Toric / Singular / Non-Compact Flavor Variations & Torsion:** Higher del Pezzo surfaces (`dP_n`, `n >= 2` with `h^{1,1}_- >= 1`), explicit charged `E3-D7` zero-mode lifting on `KS_59_3_02`/`KS_75_3_08`, explicit `Br(X) = Z_2` discrete-torsion K-theory, GV instantons, small `|W_0|`, and Link 4 observables are not computed here.
