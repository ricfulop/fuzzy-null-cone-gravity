# Wave 25 X-B3 Cross-Lab Audit Report: Lane B3 Kreuzer–Skarke Stage-0 Census, External Cross-Check, B2 Replay, and F0 / Lefschetz Formalization

**Overall Computed Verdict (`verdict.py`):** `CONFIRMED-WITH-AMENDMENTS` (`0 CRITICAL / 1 MAJOR / 6 MINOR / 5 VERIFIED_PASS / 0 OPEN`)

- **Auditor:** `@swift-photon` (`openrouter/google/gemini-4-hydrogen`, Gemini family)
- **Target Audited:** `@torus` (`claude-haiku`), `exploratory/wave25_B_ks_route_b/` (`e2dd2eb` pre-sweep freeze -> `a0af55f4fcb0b486a5a286440dd011e7c0f07b66` pinned in Task 0 gate -> follow-up `5a4178fe1cf49203f7837c0563ede483c7db55cb` scan reconciliation; live mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B3-ks-catalogue-census-2026-12-04/` matches `5a4178f` byte-for-byte)
- **Audit Branch & Freeze:** `research/wave25-X-B3-ks-census-audit` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantine commits `c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors, exit `1`; pre-audit gate frozen at `20361e3` and kept byte-identical; `$0` remote spend, `0` tracked runs, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`).

---

## 1. Probe Summary

| Probe | Grade | Key Measured Evidence |
|---|---|---|
| **P1** Provenance, Freeze & Isolated Replay | **AMENDED** | Clean `origin/main` ancestry on `a0af55f` & `5a4178f`, `12/12` Task-0 SHA-256 pins verified, live mirror byte-identical to `5a4178f` (`diff -rq` exit `0`), `A1`/`A2` amendments `threshold_changed == false`, isolated `reproduce.py --offline` (`exit 0`) and pytest (`54 passed` at `a0af55f`, `69 passed` at `5a4178f` under `-W error`); `4` minor findings (`X00–X03`). |
| **P2** Independent Census & KS Mirror Symmetry | **VERIFIED_PASS** | Zero-import Python recomputation matches `30` Parquet files (`15,773,290,651` B; `16.7914%` read in `689` requests), `473,800,776` rows, `30,108` unique pairs (`0` duplicates), primary (`6,472` / `265` pairs / `622` odd-sum), sensitivity (`1,056,121` / `62,592,618`), exact controls, `alltoric.spec.gz` set equality (`0` chi mismatches), `x23g` (`112`, `429`), **plus `0` Batyrev mirror-involution count asymmetries across all `30,108` pairs**. |
| **P3** Independent B2 Replay & Lefschetz Reconciliation | **AMENDED** | Exact-`Fraction` replay confirms `1,023/1,023` identities on `e0375d0`, `42/42` previously unchecked `top_pfv_by_cone_margin` search-box bounds, and `100%` of `5a4178f`'s `scan_reconciliation.json` (`164/715` B1 G2 rows, `21` absent `h21=4` pairs = `490` rows, `[172, 173]` primary bounds); flags `1 MAJOR` (`X07`: `L=(2+h11+h21)/2` omits `-h21_+` in structured JSONs even after `5a4178f` §12 prose note, shifting `ks_h60_4` `33 -> 32`, `+73/4 -> +69/4`) and `2 MINOR` (`X08`, `X09`). |
| **P4** F0 Resolution & Lean 4.36.0 Formalization | **VERIFIED_PASS** | Resolves B3 Open Limit `#7` (`F0 = P^1 x P^1`) and formalizes `18` pure-Init Lean 4.36.0 theorems (`0` sorry, `0` warnings, explicit `#print axioms` on all `18` theorems, `0` `Classical.choice` on constructive `dP_n` and rational-surface equivalences, `5/5` live mutants killed). |
| **P5** Figures, Determinism, Tamper & Mirror | **VERIFIED_PASS** | Generates deterministic 300-dpi Arial-only PNG+PDF (`pdffonts` `ArialMT`/`Arial-BoldMT` only), deterministic `reproduce.py --check` (`byte_identical`), full leaf-tamper and mutation suite passing under `-W error`, byte-identical mirror. |

---

## 2. Independent Findings & Reconciliation Details

### P1 Findings (`X00–X03`, MINOR)
- **`X00` (Target mirror advanced post-freeze):** While `X-B3` executed, `@torus` pushed `5a4178f` (adding `reconcile_scans.py` / `scan_reconciliation.json`) and synced the mirror; `5a4178f` preserves the frozen `design_gate.json` (`a0af55f`) unchanged and matches the live mirror byte-for-byte (`diff -rq` exit `0`).
- **`X01` (No standalone `verdict.py` / Erratum 51/33):** `census_stage0.py`, `crosscheck_external.py`, and `replay_b2_stage1.py` evaluate decision strings inline without a dedicated `verdict.py` reducer or single-grade-flip test across all lane verdict classes.
- **`X02` (`reproduce.py` & `verify_document` check depth):** `reproduce.py:72` checks only 4 keys (`checks_total`, `checks_failed`, `decision`, `input_sha256`) of `b2_stage1_replay.json` against a fresh replay (omitting `not_replayed`, `checks_passed`, `exported_stage1_verdict`); `census_stage0.py:verify_document` omits checking `sum(f["rows"] for f in doc["files"]) == doc["total_rows"]`.
- **`X03` (Gate hygiene & convention wording):** `design_gate.json` `hygiene.figures` commits to 300-dpi Arial PNG+PDF while `report.md` declares `"No figures in this lane"`; `conventions.fan_polytope` retains `"checked against the (101,1) and (1,101) quintic-mirror rows before use"` for `dual_point_count = l(Delta_fan)` even though the executed census reads only `(h11, h12)` integer columns (amendment `A2` updated `stage0_census.what` only).

### P2 Findings (`X04–X05`, VERIFIED_PASS)
Independent from-scratch parsing of `census_hodge_pairs.json`, `census_stage0.json`, `hf_tree_polytopes4d.json`, `alltoric.spec.gz`, and `x23g_ks_count.json` matches every reported integer to `max_count_diff = 0`, and additionally verifies:
1. **Whole-catalogue Batyrev mirror involution symmetry (`X05`):** Across all `30,108` Hodge pairs and `473,800,776` polytopes, `count(h11, h12) == count(h12, h11)` holds with **`0` asymmetries**: `136` diagonal self-mirror pairs (`h11 = h12`, `15,066,976` rows, `3.1800%`) plus `14,986` conjugate off-diagonal pair couples (`458,733,800` rows), with `h_max = 491` and `chi in [-960, +960]`. The mirror positive-`chi` tail (`h12 >= 2, h11 - h12 >= 275`) mirrors `23G`'s negative tail (`112` pairs, `429` polytopes, `(491, 11) = 1`).
2. **Exact cohort and probe counts:** `(93,5) = 133`, `(101,1) = 1`, `(1,101) = 1`, `(11,491) = 1`, `(43,3) = 1`, `(45,3) = 2` (exhausting the `(45,3)` KS entry), `(60,4) = 31`, `(61,4) = 11`, and `(69,3) = 18` (showing `B2`'s `4+4+1 = 9` scanned polytopes sample `9/60` of those 3 Hodge pairs).

### P3 Findings (`X06–X09`, `1 MAJOR / 2 MINOR / 1 VERIFIED_PASS`)
- **`X06` (`VERIFIED_PASS`):** Exact-`Fraction` recomputation passes all `1,023/1,023` identity checks on `e0375d0`, all `42/42` `top_pfv_by_cone_margin` search-box bounds (`|M_i| <= M_max_abs`, `|K_i| <= K_max_abs`), AND every scalar of `5a4178f`'s `scan_reconciliation.json` (`164` B1 rows across `38` pairs, `84` favorable, `33` full + `5` partial; `59` pairs / `715` rows in B1's G2 universe with `21` missing `h21=4` pairs holding `490` rows, `225 + 490 = 715`; `60` census rows at B2's `3` pairs; `[172, 173]` primary window distinct scanned bounds).
- **`X07` (`MAJOR` — Lefschetz $L_{\text{true}}$ cross-lane reconciliation):** `B3`'s `conventions.L_budget`, `replay_b2_stage1.py`, and `scan_reconciliation.json` compute $L_0 = (2 + h^{1,1} + h^{2,1})/2$ (`h21_plus = 0`), while `5a4178f` §12 (`D16`) flags `L = 32` in prose without updating structured `L_budget` fields. Per `B1` (`2c03724`) and `@photon` (`d09e432`):
  $$L_{\text{true}} = \frac{2 + h^{1,1} + h^{2,1}}{2} - h^{2,1}_+.$$
  For `ks_h60_4_a4c5f7b3b568` ($h^{1,1}=60, h^{2,1}=4, h^{2,1}_+=1$), $L_0 = 33 \to L_{\text{true}} = 32$, reducing the Stage-1 max margin (`27 -> 26`) and the Stage-2 all-even `SU(7) x SO(3)` net margin (`+73/4 -> +69/4`, pending restriction to the rank-8 $H^3_-$ sublattice). For `ks_h61_4_2f7f7313ad51`, `B1` finds `0/13` smooth $h^{1,1}_-=0$ sign-flips and $h^{2,1}_+ \ge 2$ ($L_{\text{true}} \le 63/2$ vs $L_0 = 67/2$).
- **`X08` (`MINOR`):** `replay_b2_stage1.py` skips search-box bounds on `top_pfv_by_cone_margin` and uses `int()` instead of strict non-`bool` integer parsing on vector components (`bool` subclasses `int`).
- **`X09` (`MINOR`):** `B3` pins `e0375d0` rather than `@pulsar`'s audited `48f903c` closure (though Stage-1 JSON bytes are SHA-256 identical `de5a7a8e...`).

### P4 Resolution of B3 Open Limit #7 (`F0 = P^1 x P^1`) & Lean 4.36.0 (`X10`, VERIFIED_PASS)
`B3` Open Limit `#7` asked whether $F_0 = \mathbb{P}^1 \times \mathbb{P}^1$ ($k = 4$, Picard rank $r = 2$) inherits the $dP_1$ FI-cap bound since $F_0$ is not a blow-up of $\mathbb{P}^2$. Using pure-Init Lean 4.36.0 (`lean/AuditXB3.lean`, `18` theorems, `0` sorry, `0` warnings, `5/5` live mutants killed):
1. **Universal $h^{1,1}_- = 0$ Mukai-parity classification (`rational_surface_fi_cap_iff`):** Any rational surface with $h^0 = h^4 = 1$, $h^1 = 0$, $b_2 = r \ge 1$ under O3/O7 parity $(+1, -1, +1)$ has $\operatorname{rk} K_{\text{num}}(S) = r + 2$, Mukai parity trace $\operatorname{Tr}(\sigma) = 2 - r$, and unitary-pair cap $\lfloor (r+2)/2 \rfloor$, satisfying $\operatorname{Tr}(\sigma) \ge 0 \land r \le \lfloor (r+2)/2 \rfloor \iff r \in \{1, 2\}$.
2. **Exact match on invariants + FI cap (`f0_canonical_cube_and_noether`, `f0_h11minus0_inherits_dp1_cap`):** $F_0$ has $K_{F_0}^2 = (-2 H_1 - 2 H_2)^2 = 8$, $\chi_{\text{top}}(F_0) = 4$, Noether $K^2 + c_2 = 12$ ($\chi(\mathcal{O}_{F_0}) = 1$), CY3 adjunction $c_2(X)\cdot F_0 = -4$, $r = 2$, $\operatorname{rk} K_{\text{num}} = 4$, Mukai trace $0$, and unitary-pair cap $2 \ge 2$ — **identical numerical FI cap to $dP_1$ at $h^{1,1}_- = 0$**.
3. **Geometric distinction (`f0_intersection_always_even` vs `dp1_exceptional_self_int_odd`):** Every curve class $a H_1 + b H_2$ on $F_0$ has even self-intersection $2ab \equiv 0 \pmod 2$ (contrast $dP_1$'s exceptional $(-1)$-curve with $E^2 = -1$ odd), and under a factor-exchange orientifold $\sigma_{\text{swap}}(x,y) = (y,x)$ ($h^{1,1}_-(F_0) = 1$), symmetric Kähler rank $r_+ = 1 \le 1$ with trace $2$ (`f0_swap_involution_bound`).

![X-B3 KS Census, Mirror Symmetry, F0 FI-Cap, and Lefschetz Reconciliation](figures/xb3_ks_census_and_fi_audit.png)

---

## 3. Honest Open Limits

1. **Stage-0 Parquet column boundary:** Like `B3`, this audit does not re-download the `15.77` GB Hugging Face Parquet files over the network (`reproduce.py --live`); verification rests on the pinned `census_hodge_pairs.json`, `census_stage0.json`, `hf_tree_polytopes4d.json`, `alltoric.spec.gz`, and `x23g_ks_count.json` (plus `B3`'s `689` logged range requests and footer row-count invariants).
2. **B2 Stage-1 `N` and full-set minimality (`19` items):** Confirmed `NOT_REPLAYED` because `pulsar_e0375d0_stage1_pfv_results.json` omits the integer intersection/lattice matrix `N` and exports only top-k PFV lists; `B2` `48f903c` and `B1` `2c03724` address exact FRSTs and $H^3_-$ constraints separately.
3. **Physical $F_0$ quiver embedding:** Lean 4.36.0 certifies the numerical $K_{\text{num}}(F_0)$ rank, trace, and even-intersection lattice laws; constructing a concrete compact CY3 $F_0$-contraction example with explicit anomaly-free Chan–Paton orientifold involution remains with the Stage-2 / B1 owners (`PLAUSIBLE` at the quiver-embedding level, matching `dP_1`'s scope in `B3`/`X24K`).
4. **Favourability & Stage 1–3 execution:** `B3` is strictly Stage 0 + external/B2 replay; favourability (`l(\Delta_{\text{fan}})`) and Stage 1–3 screening remain owned by `B1` (`e58656fc` in flight) and `B2` (`48f903c`).
