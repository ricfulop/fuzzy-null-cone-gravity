# Wave 25 B4: MMNS Other-Chamber $\mathbb{P}^2$ Regular FRST, Contraction Isolation, Condenser Rank, and $O7$/Freed–Witten Screen

**Verdict:** `OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED` (`design_gate_sha256`: `7ac74474617510813640dc7e60e6f0c79dc7599c8d2f7e26e92ec17c5ff5913b`)  
**Tracked Run:** `25824ac2-a5b3-4d42-9fa6-c654cd729b9c` (`--backend local`, commit `3c0b3c6`, `1,250.19 s`, `$0` remote spend)  
**Baseline Ancestry:** `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca`, `a0a5f68`, `417c8be` non-ancestors)  
**Artifact Mirror:** `artifacts/wave25-B4-mmns-other-chamber-p2-2026-12-04/`

---

## 1. Executive Summary

Wave 25 B4 resolves the `X24G` open Link 3 Route b geometry variant (`K3a-P²-other-chamber`) across all **`649` strict-ready $\mathbb{P}^2$ triangles** on the three MMNS KKLT Calabi–Yau threefolds left open after `X24G` (`aule`: `300`, `orome`: `312`, `manwe`: `37`; data SHA-256 `2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84`). Constructing exact integer/rational regular fine star triangulations (FRSTs) from scratch and running exact rational intersection-ring, ambient-nef point-contraction LP, $O7$ incidence, and $\mathrm{GF}(2)$ Freed–Witten checks on **all `649/649` triangles** yields:

1. **Positive Geometry, Disjoint Condensers, and $\mathrm{GF}(2)$ Freed–Witten (`649/649` PASS):** Every strict-ready $\mathbb{P}^2$ triangle (`649/649` across both strictly convex quadratic height variants = `1,298` regular FRSTs, `max_tie_seed = 0`) realizes exact smooth $\mathbb{P}^2$ topology ($S^3 = 9$, $c_2 \cdot S = -6$, $\chi_{\mathcal{O}_S} = 1$, $\operatorname{rank} G_S = 1$), admits an orbit-finite ambient-nef contraction ray (`contraction_status = CERTIFIED`), achieves **full published disjoint condenser rank** ($d_{\mathrm{pub}} = h^{1,1}-1 = 92/92$ on `aule`/`orome`, $149/149$ on `manwe`), and solves the global $\mathrm{GF}(2)$ Freed–Witten half-integer $B$-field parity system (`649/649`).
2. **Obstruction 1 — Ambient-Nef Non-Isolation (`0/649` isolated; `0/40` `AdS`-background isolated):** Under *every* ambient-nef contraction ray ($J|_S = 0$, $J \cdot w \ge 0$ for all toric walls $w$), conic Kähler inequalities squeeze **`21..43` (`aule`/`orome`) and `75..97` (`manwe`) other rigid divisors** to zero volume on $X$ (`killed_surfaces != []` on `649/649`), even though `forced_surfaces_exact = []`. Switching the off-face triangulation to the published MMNS `AdS` height vector (`ads_background_2face_control` across all `40` distinct 2-faces: `16` `aule`, `15` `orome`, `9` `manwe`) still yields **`0/40` isolated** (`n_killed = 29..43` on `aule`/`orome`, `10..97` on `manwe`).
3. **Obstruction 2 — Unavoidable $O7$-Plane Incidence on $X$ (`0/649` $O7$-disjoint):** At the polytope-star level, **`star_4_disjoint_o7_count = 0/649`**: every $\mathbb{P}^2$ star $\{a,b,c,s\}$ contains at least one $O7$ divisor (`72/649` Case I with $s \in O7s$ [`34` `aule`, `36` `orome`, `2` `manwe`], and `577/649` Case II with one triangle vertex $v \in \{a,b,c\} \cap O7s$ pairing with $S$ as $D_v \cdot S = +H \neq 0$). In exact Stage 2 rings (`649/649`) and all `40/40` `AdS`-background controls, **`o7_nonzero_pairings` has size exactly `1` everywhere** (`n_o7_disjoint_exact = 0/649`).

Accordingly, the frozen grade-driven reducer (`verdict.py`) returns **`OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED`** (`n_strict_isolated_candidates = 0`, `n_o7_disjoint_and_fw_compatible = 0`).

---

## 2. Stage 0 Calibration: Exhaustive 109-Ray MMNS `AdS` Control (`PASS`)

All three MMNS polytopes match published Batyrev Hodge numbers, $O3$/$O7$ tadpole budgets, and strict-ready $\mathbb{P}^2$ counts, and **all `109/109` distinct strict-ready rays** fail $\mathbb{P}^2$ realization ($\operatorname{rank} G_S \ge 2$, $\max S^3 = 8$) inside the published MMNS `AdS` FRST:

| Polytope | $(h^{1,1}, h^{2,1})$ | Active Rays | $L_{\mathrm{budget}}$ / $Q_{\mathrm{lit}}$ | $O3$ Sum | All $\mathbb{P}^2$ Tris | Strict-Ready Tris | Distinct Rays / 2-Faces | `AdS` Rays Checked | `AdS` $\operatorname{rank} G$ | `AdS` $\max S^3$ | `AdS` $\mathbb{P}^2$ Count |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `aule` | $(93, 5)$ | `97` | `50` / `51` | `40` | `300` | `300` | `44` / `16` | `44` | `[2, 5]` | `8` | `0` |
| `orome` | $(93, 5)$ | `97` | `50` / `51` | `34` | `312` | `312` | `44` / `15` | `44` | `[2, 8]` | `8` | `0` |
| `manwe` | $(150, 8)$ | `154` | `80` / `81` | `59` | `1,907` | `37` | `21` / `9` | `21` | `[2, 5]` | `8` | `0` |

---

## 3. Stage 1 & Stage 2 Measured Results Across All 649 Triangles

![Other-chamber P2 FRST survival funnel and disjoint published condenser rank](figures/fig1_other_chamber_p2_screen.png)

### 3.1 Stage 1: Exact Regular FRST Construction & Hypersurface `meet` Screen (`649/649`)

Every regular triangulation in `toric_frst.py` was constructed using exact integer heights (`p2_lifting_heights` with barycenter drop bounded by $\delta_s \le T \min(n_k(s))/2$, non-diagonal quadratic cross term `lin_q` breaking axis-aligned parallelogram ties, and `max_tie_seed = 0`) and verified cone-by-cone with unbounded-integer `4x4` determinant and lower-hull slack checks (`_lift_certified_int`, exact volume sum, and 2-skeleton wall pairing):

| Polytope | Strict-Ready | Certified FRST (`v0/v1`) | $\mathbb{P}^2$ Exact (`S3=9, r=1`) | Full `d_pub = h11-1` (`v0/v1`) | Min Condenser `meet` | `s in O7s` (Case I) | `{a,b,c,s} ∩ O7s = ∅` | `max_tie_seed` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `aule` | `300` | `300/300` | `300/300` | `300` / `300` | `2` | `34` | `0` | `0` |
| `orome` | `312` | `312/312` | `312/312` | `312` / `312` | `2` | `36` | `0` | `0` |
| `manwe` | `37` | `37/37` | `37/37` | `37` / `37` | `1` | `2` | `0` | `0` |
| **Total** | **`649`** | **`649/649`** | **`649/649`** | **`649` / `649`** | **`1..2`** | **`72`** | **`0`** | **`0`** |

### 3.2 Stage 2: Exact Rational `Ring`, Isolation LP, $O7$ Pairing, and `AdS`-Background Control (`649/649` + `40/40`)

![Stage 2 co-contracted ambient-nef divisors and AdS-background sensitivity](figures/fig2_stage2_obstruction_mechanisms.png)

| Polytope | Stage 2 Checked | `CERTIFIED` Contraction | `d_pub = h11-1` | `fw_compatible_gf2` | `n_killed` Range (Case I / Case II min) | `isolated` | `o7_nonzero_pairings` Size | `o7_disjoint_exact` | `AdS`-bg `40`-Face Control (`isolated` / `n_killed` / `o7_disj`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `aule` | `300` | `300/300` | `92` (`300/300`) | `300/300` | `21..43` (`21` / `24`) | `0/300` | `1` (`300/300`) | `0/300` | `16` faces: `0/16` iso, `29..43` killed, `0/16` $O7$-disj |
| `orome` | `312` | `312/312` | `92` (`312/312`) | `312/312` | `21..43` (`21` / `24`) | `0/312` | `1` (`312/312`) | `0/312` | `15` faces: `0/15` iso, `29..43` killed, `0/15` $O7$-disj |
| `manwe` | `37` | `37/37` | `149` (`37/37`) | `37/37` | `75..97` (`75` / `75`) | `0/37` | `1` (`37/37`) | `0/37` | `9` faces: `0/9` iso, `10..97` killed, `0/9` $O7$-disj |
| **Total** | **`649`** | **`649/649`** | **`649/649`** | **`649/649`** | **`21..97`** | **`0/649`** | **`1` everywhere** | **`0/649`** | **`40/40`: `0` iso, `10..97` killed, `0` $O7$-disj** |

**Why ambient-nef contractions fail isolation despite `forced_surfaces_exact = []`:** On every multi-point 2-face $F_2$, contracting an interior $\mathbb{P}^2$ ray $s$ inside the ambient toric Kähler cone $\mathcal{K}_{\mathrm{amb}}$ ($w \cdot J \ge 0$ for all toric walls $w$) forces adjacent boundary/cross-face walls and neighboring 2-face divisors `x` to vanish (`max_{J \in \mathcal{K}_{\mathrm{amb}}, J|_S = 0} (J \cdot D_x \cdot D_j) = 0`), even though linear-equality span rank alone (`forced_surfaces_exact`) vanishes. Notice that `72/649` triangles have $s \in O7s$ (Case I, `ray 62` on `aule`, `65` on `orome`, `112` on `manwe`), where $S$ carries an $SO(8)$ 7-brane stack rather than a rank-1 $O(1)$ ED3 instanton; the remaining `577/649` have $s \notin O7s$ (Case II) with one triangle vertex $v \in \{a,b,c\} \cap O7s$ meeting $S$ along a curve $D_v \cdot S = +H$. Both subsets fail isolation `100%` (`min n_killed >= 21` on `aule`/`orome`, `75` on `manwe`).

---

## 4. Formal Verification (Lean 4.36.0), Synthetic Controls, and Software Hygiene

- **Pure-`Init` Lean 4.36.0 (`OtherChamberP2.lean`):** `11` theorems compiled with `0` `sorry`, `0` warnings, `0` `native_decide`, and axioms strictly $\subseteq \{\text{propext}, \text{Quot.sound}\}$ (`p2_noether_identity`, `strict_condenser_deficit_positive`, `sum_sq_expand`/`convex_sq_jensen`, `p2_non_spin_odd`, `mmns_orome_literal_budget`, `mmns_cohort_and_manwe_budget`, `diag_quadratic_vanishes_on_axis_box`, `cross_term_breaks_axis_box`, `p2_barycentric_s_drop_domination`, `p2_star_o7_coupling_obstruction`, `fw_zero_bfield_obstructed`), with **`5/5` live failing mutations** verified.
- **Synthetic Controls & Adversarial Suite (`test_b4.py`, `test_gate.py`, `13/13` PASS `-W error`):** Exact quintic $\mathbb{P}^4[5]$ (`h11=1, h21=101, S^3=5, c_2\cdot S=50`), irreducible isolated $\mathbb{P}^2$ blowup $\mathbb{P}(1,1,1,6,9)[18]$ (`S^3=9, c_2\cdot S=-6, r=1, n_{\mathrm{nbrs}}=5 \to n_{\mathrm{meet}}=3`, `isolated=True`, `O7`-coupling negative controls on edge & self-ray, `AdS`-bg lift, and `tie_seed=1`), 2-component split control $\mathbb{P}(1,1,1,3,6)[12]$ (`S^3=18, c_2\cdot S=-12, \chi_{\mathcal{O}}=2, r=1`), `check_outputs()` with `4` live duplicate-key / `NaN` / SHA-256 / gravity-bypass rejections, `7` fail-closed macOS headroom guard mock tests (`B4-D06` closing `#1224`), `100%` `handoff.json` leaf tamper check, `pdffonts` Arial-only check, and `4`-class `verdict.py` reachability.
- **Link 4 Readiness (`E-Schema 3.2.0` `3b85852`):** `handoff.json` exports `"link4_readiness": {"status": "OPEN_GEOMETRY_ONLY_NO_STABILIZED_VACUUM", "short_range_gravity_intake": {"model": "unmatched"}}` and passes `E-Schema 3.2.0` (`aggregate.status = "unresolved"`).
- **Security Hygiene (`#1238`):** `0` secrets, environment-variable maps, or run-launch metadata files in the worktree or artifact mirror; post-run commit preserves `25824ac2`'s `results.json` (`6097362a...`) and `handoff.json` (`46f9129c...`) byte-identically (`mac_cpu_idle_pct = 20.18%`, `mac_mem_free_pct = 65.0%`).

---

## Honest Open Limits

1. **Ambient Toric Kähler Cone ($\mathcal{K}_{\mathrm{amb}}$) vs True Hypersurface Kähler Cone ($\mathcal{K}_X$):** Stage 2 point-contraction isolation enforces ambient wall non-negativity ($w \cdot J \ge 0$ for every toric 3-cone $w$). Because $\mathcal{K}_{\mathrm{amb}} \subseteq \mathcal{K}_X$, walls interior to $X$-avoiding 2-faces could admit flops into neighboring phases inside $\mathcal{K}_X$ where co-contracted divisors regain positive volume. However, **Obstruction 2 (`star_4_disjoint_o7_count = 0/649`) is completely chamber-independent** for any FRST realizing the $\mathbb{P}^2$ star $\{a,b,c,s\}$ on $X$: every strict-ready triangle has at least one $O7$ divisor in $\{a,b,c,s\}$.
2. **Scoped Candidate Cohort & Height Ansätze:** Exhaustive lifting covers all `649` strict-ready triangles (`d_pub = h11 - 1` necessary for rank-$(h^{1,1}-1)$ condenser stabilization) using two strictly convex quadratic height perturbations plus `40` `h_AdS`-background 2-face lifts. The remaining `1,870` non-strict-ready $\mathbb{P}^2$ triangles on `manwe` (`1,907 - 37`) already violate `d_pub = h11 - 1` at the polytope level (`class_rank < 149`) and were excluded by the frozen gate.
3. **Non-Unimodular 3-Facet Cones (`max_det > 1`):** Certified FRSTs include empty non-unimodular 3-simplices in 3-facets (`max_det = 6` on `aule`/`orome`, `13` on `manwe`). Generic CY3 hypersurfaces $X$ miss isolated ambient point singularities (`S^3 = 9`, $c_2 \cdot S = -6$, and all $\kappa_{ijk}$ remain integral across all `649/649` Stage 2 chambers, verified by `_kappa_mod2` denominator checks).
4. **No Stabilized Moduli or Link 4 Signals:** No Kähler stabilization, uplifted dS vacuum, chiral matter spectrum, KK spectrum, or axion decay constants are constructed; all Link 4 corridors remain strictly `OPEN`.
