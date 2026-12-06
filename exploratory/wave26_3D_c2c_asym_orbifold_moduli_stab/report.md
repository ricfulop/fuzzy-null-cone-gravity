# Wave 26 Track W26-3D: Moduli Stabilization for Asymmetric Non-Class-3 Z2 x Z2 Orbifolds (C2c follow-on)

- **Branch:** `research/wave26-3D-c2c-asym-orbifold-moduli-stab-2026-12-06` (from `origin/main` `37e2de51`)
- **Task 0 gate commit:** `cb8c0560` (`design_gate.json`, `verdict.py`, `test_gate.py`, byte-frozen since; `custody.json`)
- **Input (read-only, not merged):** Wave 25 C2c `91183672` (`report.md`, `P1` and `P4` result JSONs, sha256 pinned in the gate). The quarantined commits `c3c4dca`, `a0a5f68` and `417c8be` are not ancestors of this branch (`git merge-base --is-ancestor` rc = 1 for each).
- **Certified verdict:** **`SCOPED_OBSTRUCTION`** (`results/verdict.json`). No physical, in-model branch passes the gate.
- **Link 4:** `OPEN` (hard-frozen; E-Matrix, E-Schema, E-BAO and E-cosmo untouched).
- **Scope ceiling:** This does not close Link 3 and does not prove full gravitational consistency. The verdict covers the effective theory and the eight pre-registered branches below.

## 1. Field basis: 14 real DOF, not 26

The brief assumed 12 untwisted *complex* moduli plus S, i.e. 26 real DOF. The input does not support that count. The `91183672` P1 record gives `class0_real_moduli = 12`, and those are **real** moduli. arXiv:2604.07950v2 confirms this in Table 3 and Eq. 8.2: M = (4,4,4). Each plane carries four real moduli, which make up one Kähler modulus T_i and one complex-structure modulus U_i.

The gate therefore uses the exact surviving subspace, which the brief allows:

| class | real moduli per plane | complex moduli | real DOF with S | hidden group |
|---|---|---|---:|---|
| DFP Class 0 (primary) | (4,4,4) | T1 U1 T2 U2 T3 U3 | **14** | SO(4)^4, level 1 |
| DFP Class 1b | (2,2,4) | H1 H2 T3 U3 | 10 | SO(4)^4, level 1 |
| DFP Class 2a | (0,0,4) | T3 U3 | 6 | SO(2)^4 x SO(4)^2, level 1 |

Lean `thm_dof_counts` checks these counts. Gate mutation M05 checks that a 26-DOF Class 0 record is rejected.

## 2. Effective theory

The effective theory is K = -ln(S+Sbar) - sum_m ln(-i(tau_m - taubar_m)) with W = Omega(S) prod_m H(tau_m)/eta(tau_m)^2. Here H = (E4/eta^8)^n (E6/eta^12)^p. W has weight -1 under each SL(2,Z)_m, so G = K + ln|W|^2 is invariant under all six dualities. This is the per-modulus form of the potential used in arXiv:2212.03876 (Leedom–Righi–Westphal, Eqs. 2.18–2.19).

The potential V is evaluated in mpmath at 50 digits (`sugra_model.py`). The mass matrix is M^2 = G^{-1/2} Hess(V) G^{-1/2}, with G = 2 K_{i jbar} on each real component, computed over all real DOF. The AdS BF bound is m^2 >= (3/4) V0.

## 3. Results by branch (`results/branches.json`, 38 records)

### B1: in-model gaugino condensation (decisive branch)
- **Hidden sector fixes a single exponent.** The Class 0 hidden sector is SO(4)^4 = SU(2)^8 at level 1. Every condensing factor therefore has exponent 8 pi^2 k/h = 4 pi^2 (Lean `thm_exponents_half`). No two condensates differ (`thm_no_racetrack`), so Omega(S) = D exp(-4 pi^2 S) and no racetrack is possible within the model.
- **Single-exponent lemma (Lean, exact).** Set x = 2 alpha Re S and c = A_T - 3 >= -3, where A_T is the moduli F-term ratio. Then dV/dx is proportional to -(x+1)(x^2+1+c) (`thm_dV_numerator`, `thm_N_factor`).
  - If c >= -1, V decreases strictly in Re S: a Dine–Seiberg runaway (`thm_runaway`).
  - If c < -1, there is exactly one stationary point, at x = sqrt(-1-c) <= sqrt(2) (`thm_stationary_root`). It is a strict maximum (`thm_max_second`) with V > 0 (`thm_ds_value`).
  - The S axion drops out of |W|, so it is exactly flat.
  - The lemma holds for any H and any number of moduli.
- **Full 14 x 14 Hessian at the stationary point.** For Class 0 with H = 1, the stationary point is S = sqrt(2)/(8 pi^2) = 0.0179112240078361, with all tau_m = i.
  - V0 = +167.995 |d|^2 M_P^4. The relative gradient residual is 4.6e-25.
  - Mass-squared eigenvalues in M_P^2 |d|^2 units:
    - -1147.142 (Re S)
    - -79.068 (x6, moduli)
    - 1.3e-29 (Im S axion, zero)
    - +836.594 (x6, moduli)
  - lambda_min/V0 = -6.83. Coupling g_s = 7.47, and min Im tau = 1.0 (not > 1).
- **Other classes and H choices.**
  - Class 1b: 5 negative eigenvalues and 1 zero.
  - Class 2a: 3 negative and 1 zero.
  - H = E4/eta^8: 1 negative (Re S) and 1 zero (axion).
  - H = E6/eta^12: tau = i gives W = 0, so V = 0 for every S (flat).

### B0 and B7: tree level and discrete Wilson lines
W = 0, so V = 0 identically. All 14 eigenvalues are zero (`FLAT_DIRECTIONS`). Discrete Wilson lines add no continuous potential.

### B2 and B3: racetrack sensitivity (not available in-model)
- **B2.** I ran 12 racetracks: SU(5)xSU(6), SU(6)xSU(8), SU(7)xSU(8) and SU(8)xSU(9), with rho = 10, 100 and 1000.
  - Every one gives a Class A (F_S = 0) minimum with all 14 eigenvalues positive.
  - All sit at Im tau = 1.18339 with A_T = 0.2948, so V0 = (A_T - 3) m32^2 < 0: **AdS in every case**, and BF is satisfied.
  - The coupling ranges over g_s = 0.395–1.130.
  - Benchmark SU(7)xSU(8), rho = 100: Re S = 3.35960, g_s = 0.546, V0 = -9.4867e-31. Eigenvalues are 1.982e-31 (x5), 5.762e-31 (x6), 7.576e-31, 9.365e-24 and 9.368e-24.
  - Two records, SU(7)xSU(8) and SU(8)xSU(9) at rho = 1000, have |V0| = 6.4e-45 and 3.9e-51. These fall below the frozen gate's absolute Minkowski tolerance (1e-40 M_P^4), so they carry the gate label MINKOWSKI. Their true sign (`V0_sign = -1`) and the `ADS_ONLY_NO_CONTROLLED_UPLIFT` code are recorded.
- **B3.** I added H with (n,p) in {(0,0),(1,0),(0,1),(1,1),(2,0)} for SU(7)xSU(8), rho = 100.
  - All points with V ≠ 0 are AdS: minima or BF-allowed saddles. The minima for n = 1 and n = 2 sit at tau = i, where Im tau = 1 fails control.
  - For p >= 1, tau = i gives W = 0, which leaves S flat.
  - No dS minimum was found. This agrees with Theorem 1 of arXiv:2212.03876, which forbids Class A dS for one modulus.

### B4: flux constant (not in-model)
- Omega = h + exp(-4 pi^2 S) with h = -1e-2, -1e-4 and -1e-8 gives AdS minima at g_s = 2.316, 1.780 and 1.332 respectively.
- Reaching g_s <= 1 needs |h| <= exp(-4 pi^2)(1 + 8 pi^2) = 5.72e-16 (`thm_flux_threshold`).
- A constant H-flux or Chern–Simons term of this size does not exist at the free fermionic point.

### B5: FI D-term and positive runaway terms
Adding any potential that is non-increasing in s still forces every stationary point to x <= sqrt(2). That means Re S <= 0.0179 and g_s >= 7.47 (`thm_strong_coupling`, `thm_gs_bound`).

A c_D/s^3 scan over seven decades of c_D found 5 stationary points. The largest has Re S = 0.0179112, at the bound.

### B6: N = 0 Scherk–Schwarz
The Class 0 example has Lambda_ST = -2.47e-4 M^4 (arXiv:2604.07950v2 Eq. 8.30). In Einstein frame V = Lambda/s^2, so there is no stationary point at finite s when Lambda ≠ 0 (`thm_tadpole`). This is a dilaton tadpole runaway.

## 4. Verification
- **Lean 4.36.0, pure Init:** `lean/W26D_Cert.lean` has 15 theorems, 0 imports, 0 warnings, 0 sorry and 0 custom axioms.
  - `#print axioms` lists only propext, Classical.choice and Quot.sound, which `grind` introduces. Three `decide` theorems use no axioms.
  - 12/12 live mutations are killed (`results/lean_certificate.json`).
- **Gate tests:** 24 frozen tests in `test_gate.py`, including 17 verdict mutations.
- **Result tests:** `test_results.py`. Run everything with `pytest -p no:cacheprovider -W error`.
- **`reproduce.py --check`** runs these checks:
  - custody against the gate commit blobs;
  - a live recompute of B0, B1 and B5–B7 plus the SU(7)xSU(8) benchmark;
  - the verdict;
  - the Lean compile, axioms and mutations;
  - hygiene: strict JSON, banned token, host paths, Arial-only PDF and 300-dpi PNG;
  - the manifest.
- **Full recompute:** `--check --full` recomputes all 38 records (about 10 minutes, single thread).
- **Figure:** `figures/w26_3d_moduli_stabilization_summary.{pdf,png}`. `pdffonts` shows ArialMT only, and the PNG is 300 dpi.

## Honest Open Limits
1. **Dilaton Kähler potential.** The lemma assumes the tree-level K_S = -ln(S+Sbar). Non-perturbative Shenker-like corrections to K are the known loophole (arXiv:2212.03876 Sec. 4). Their form has not been computed in string theory, so no controlled uplift can be certified from them.
2. **Green–Schwarz mixing.** Mixing of S with the moduli (delta_GS ≠ 0 in every Z2 x Z2 plane) is absorbed into a modular-invariant dilaton and not modelled explicitly. arXiv:2212.03876 Theorem 3 covers only the fixed points.
3. **Hidden matter.** I assumed vector-like hidden matter is massive and decouples, leaving pure SU(2)_1 condensates. Massless flavours give ADS runaways in the meson directions. Bifundamental product-group dynamics, e.g. SO(4) = SU(2) x SU(2) with (2,2) matter, could in principle produce other rational exponents. That spectrum-level analysis needs the full massless spectrum of the 38 exophobic N = 1 models and is not done here.
4. **H-type moduli in Class 1b.** These are treated with the same SL(2,Z) structure as T and U.
5. **Sensitivity branches.** B2–B4 are illustrations only (mechanism_in_model = false), and their grids are finite. "No dS minimum found" in B3 is numerical evidence for six moduli, not a theorem.
6. **N = 0 branch.** Lambda_ST is known only at the free fermionic point. Its dependence on the 12 geometric moduli is not computed.
7. **Precision.** The Hessians are 50-digit central finite differences. They are high-precision numerics, not interval certificates. The Lean lemmas carry the exact structural statements.
8. **Absolute normalization.** Overall scales use |d| = 1 in M_P units. The frozen gate's absolute Minkowski tolerance of 1e-40 therefore labels two deep-racetrack AdS points as MINKOWSKI; both are flagged in their records.
9. **SM preservation flags.** These rest on gauge neutrality of S and the geometric moduli and on the topological chiral index. No vacuum passed, so they are not decisive.

## Reproduction
```bash
cd exploratory/wave26_3D_c2c_asym_orbifold_moduli_stab
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
nice -n 19 python3 -B reproduce.py --check
nice -n 19 python3 -B -m pytest -p no:cacheprovider -W error -v
nice -n 19 python3 -B reproduce.py --check --full     # full recompute
```
Requirements: python3 with mpmath, matplotlib, pytest; Lean 4.36.0 under the standard elan toolchain path (or `W26D_LEAN`); `pdffonts`.
