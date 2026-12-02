# Standalone Parallel Chat Brief 1 — Track 1: Paper II Common-Regulator Master Action

**Recommended Model:** `claude-opus-5.5` (effort `max`/`ultracode`) or `gpt-6.2-sol` (effort `xhigh`/`ultra`)
**Remote Compute Budget:** `$0` (strictly local CPU + offline Lean 4.36.0).
**Goal:** Resolve the core dynamical & algebraic blockers of Paper II (`paper2/GOAL.md` and `paper2/reports/common-regulator-bridge.md`), going strictly beyond `exploratory/wave9_causal_diamond_bootstrap_bridge/` and `exploratory/wave10_pillar2_unified_master_action/`.

---

## Copy-Paste Prompt

You are executing **Track 1** of the Quantum Gravity ToE roadmap: constructing the genuine **common-regulator master action** connecting Paper II's constrained Euclidean–Lorentzian spin-foam/Ponzano–Regge/EPRL-FK dynamics (`paper2/`) directly to fixed-kinematics 1-loop 4-graviton scattering, pulled-back dynamical corner states, and a single Hamiltonian transfer operator—without duplicating or repeating the prior partial steps in Waves 9–10.

### 1. Repository, Isolation Rules & Prior Work to Read First
- Repository root: `/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_5269026d-ff28-4b2b-8632-eaeb84be80ff`
- Read carefully before designing anything:
  - `AGENTS.md`, `paper2/README.md`, `paper2/GOAL.md`
  - `paper2/reports/common-regulator-bridge.md` and `paper2/reports/common-regulator-identities.json`
  - `exploratory/wave9_causal_diamond_bootstrap_bridge/report.md`, `prong1_regulator_to_bootstrap_map.py`, `prong2_finite_rank_4pt_loop_prototype.py`
  - `exploratory/wave10_pillar2_unified_master_action/report.md`, `module2a_qdeformed_corner_stiffness.py`
  - `exploratory/wave13_gate0_farkas_and_datasets/wave13_farkas_soundness.lean` (available if you certify any convex consistency region in Lean 4)
- Branch discipline:
  - `origin/main` is at `9bc6a7f`; synced Wave 12 is `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`.
  - Branch from the latest synced Wave 12 / Gate 0 branch (`research/wave13-gate0-farkas-and-datasets-2026-12-02`) into `research/wave13-track1-common-regulator-2026-12-02`.
  - Keep ALL new exploratory code and outputs inside `exploratory/wave13_track1_paper2_common_regulator/` (only edit `paper2/` files if separately requested, never touch `paper1/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`, or Waves 1–12).
  - Never `git push`, never open a PR, and spend `$0` remote GPU.

### 2. Concrete Physics & Mathematical Deliverables
Address ALL four open structural problems identified in `paper2/GOAL.md` and `paper2/reports/common-regulator-bridge.md`:
1. **Unprojected Full-Algebra / Common Galerkin Gaunt Action vs Repeated-Projection Defect:**
   - `paper2/reports/common-regulator-identities.json` proves exact polynomial/conformal defect between unprojected pointwise products `<fg, hk> = <P(fg), P(hk)> + <Q(fg), Q(hk)>` and repeated Galerkin projection (`-216/1225` at quartic conformal order 4; `-36/245` inverse-series order 3).
   - Construct the explicit **common finite-rank regulator action** (both exact rational sympy/fractions arithmetic AND numerical Clarabel/NumPy checks) extending beyond axisymmetric scalars into **spin-2 helicity tensor harmonics** (`s = +-2` spin-weighted spherical / tensor modes on `S^2`), verifying whether exact Gaunt-product tensor contractions eliminate the `O(12/35)` quartic defect, preserve diffeomorphism / linearized constraint closure up to known finite-`L` boundary flux `Q(fg)`, and converge monotonically as truncation `L` increases.
2. **Fixed-Kinematics 1-Loop 4-Graviton Amplitude from the Regulated Master Action:**
   - Go beyond `wave9`'s scalar/finite-rank prototype (`prong2_finite_rank_4pt_loop_prototype.py`): compute the **fixed-kinematics 1-loop 4-graviton helicity amplitude** (`M(s, t)` across `++--` and `++++` sectors) under the common regulator cutoff `L` (and finite-`k` `U_q(sl_2)_k` deformation), check optical-theorem dispersion positivity (`Im M >= 0`, `a_3^2 <= a_{3,sq}` via Clarabel `R = 8` SDP), and measure where `L`-truncation breaks vs restores crossing symmetry `M(s,t) = M(s,u)`.
3. **Pulled-Back Dynamical Corner States:**
   - Derive and test the **pullback of bulk Gauss / spatial diffeo / constraint states onto codimension-2 corners**, verifying non-commutative Poisson / `U_q(sl_2)_k` corner algebra closure and comparing dynamically pulled-back area/chirality fluctuations against Wave 10's imposed corner stiffness (`module2a_qdeformed_corner_stiffness.py`).
4. **Single Hamiltonian Euclidean–Lorentzian Transfer Operator:**
   - Construct an explicit finite-rank **single Hamiltonian transfer operator** `T = exp(-Delta_tau H_E - i Delta_t H_L)` unifying Paper II's Euclidean–Lorentzian saddle gluing: verify Krein / reflection positivity in the Euclidean sector, unitary/isometric evolution on physical constraint slices in the Lorentzian sector, exact Baker–Campbell–Hausdorff commutator error scaling vs step size, and negative controls where constraint-violating terms break unitarity or positivity.

### 3. Standards, Controls & Deliverables
- Mandatory thread/env discipline:
  `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`
- Include explicit **positive controls** (known analytical continuum limits `L -> inf` / free graviton / exact rational Gaunt checks) and **negative controls** (repeated projection defect, wrong-sign regulator breaking optical positivity, constraint-violating transfer operator).
- Formalize exact algebraic identities (Gaunt orthogonality, `P/Q` Parseval decomposition, transfer-matrix unitarity/Krein blocks) in pure-`Init` Lean 4.36.0 (`ELAN_OFFLINE=1`, `0` warnings, `0` `sorry`, clean `#print axioms`).
- Produce 300-dpi Arial-only PNG/PDF/SVG figures under `exploratory/wave13_track1_paper2_common_regulator/figures/`, check with `/opt/homebrew/bin/pdffonts` (strictly `ArialMT`/`Arial-BoldMT`, zero `$...$` mathtext), and visually inspect every PNG via `read_file`.
- Produce RFC-8259 JSONs (`allow_nan=False`), zero banned 3-letter tokens (`chr(111)+chr(114)+chr(120)`), `decisions.tsv`, `report.md` (with Honest Open Limits section), and `test_wave13_track1.py` passing `pytest -p no:cacheprovider -v` with `0` skipped.
- Commit cleanly on `research/wave13-track1-common-regulator-2026-12-02` and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track1-paper2-common-regulator-2026-12-02/`.
