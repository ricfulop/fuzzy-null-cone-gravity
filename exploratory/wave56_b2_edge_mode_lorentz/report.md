# Wave 56 Track 1 (`W56-B2-EDGE-MODE-LORENTZ`) -- Non-Factorized Edge-Mode, Matter-Covariant, and Observer-Clock Escape Tests Past Paper VI / Boundary 2

**Frozen Task-0 Verdict: `PARTIAL_ESCAPE_WITH_BOUNDARY_COST`.**

This track stress-tests and quantifies every exact mathematical escape hatch past Paper VI / Boundary 2's finite-shell partial-trace Lorentz obstruction on truncated real-$q$ `SL(2,C)_q` shells coupled to the 480-dimensional width-two INV-1 matter slab (`||T||_2 = 8.788626737872`), using local single-machine CPU computation (`$0` paid spend, `0` Spark launches, `0` GigaLean VBM writes), a Task-0 immutable Schema v5 v4 fail-closed gate (`7a33ae911a9fd41ccfe59584b59e2a107be907d7`), and `30/30` substantive parametric zero-axiom Pure-`Init` Lean `4.36.0` proofs (`30/30` live semantic mutations killed).

**Summary of exact mathematical findings.** Selective escape succeeds cleanly in three distinct regimes, while three rigid boundary or algebraic obstructions remain quantified:
1. **Pillar E1 (Non-factorized Gauss-coupled edge modes):** Breaking tensor factorization via $\mathcal H_{\text{phys}} = \ker(Q_G + Q_{\text{edge}} + Q_M)$ leaves charge-diagonal bulk stress $T_{\text{even}}$ rigidly obstructed at `1.000000` $\times \max_c \lambda_{\text{eff}} \|T_{\text{even}}^{(c)}\|_2$ across all tested shells (`f_N3..f_N8`, `g_N3..g_N8`, plus `U(1)` control), even when deformations violate $Q_{\text{edge}}$. Flux-changing boundary hopping $T_{\text{odd}}$ (`||T_odd||_2 = 2.000000`) has zero global trace across corner sectors, yet STILL remains obstructed at `1.000000` under identical-sector generators ($L_i^{(0)} = L_i^{(1)}$); dressing $T_{\text{odd}}$ by a covariant spin-$0 \oplus 1$ corner intertwiner cancels all 9 `[L_i, K_j]` relations to `7.67e-16` (`2.78e-16` on `U(1)`), while the finite Hermitian edge mode retains exact boost-boost obstruction `1.632993` (`= 2 sqrt(2/3)`).
2. **Pillar E2 (Matter-side covariant generators and entangling deformations):** Activating $L_i^M$ on spin-$j_M$ multiplets and allowing arbitrary non-factorized deformations in $\operatorname{End}(\mathcal H_G \otimes \mathcal H_M)$ never lowers Paper VI's `1.000000` full-shell floor for scalar insertions (`[L_i^M, T] = 0`), and interior cancellation via $J_G^2$-breaking entangling deformations still forces complement-edge blowup `||Q R_xy Q||_2 = 2.0000 >= D_G / D_edge = 1.5000`. Promoting the insertion to a covariant spin-1 matter vector $(T_x, T_y, T_z)$ closes all 9 `[L_i, K_j]` relations to `4.61e-16`, while non-coboundary vectors retain boost-boost obstruction `1.041008`--`1.570406` on finite Hermitian truncated `SL(2,C)_q` matter and `2.000000` (`1.500000` after optimal `dL`) even on exact non-Hermitian finite-dimensional `SL(2,C)` controls. Exact 15-relation finite-dimensional closure occurs only for Whitehead coboundaries `T_j = [Phi_M, K_j^M]` (exact `9.25e-16` on the 4-dim non-Hermitian `(1/2, 1/2)` control at non-Hermiticity cost `||K_M - K_M^dag||_2 = 2.0`, and `O(lam)` cancellation on classical Hermitian `f_N3` where the undeformed top-shell boost-boost defect `5.4082` persists).
3. **Pillar E3 (Smooth-Gamma Type `II_1` crossed-product observer clock):**
   - **E3a (1D scalar clock `(q, p)`):** Verifies exact finite-rank commutator localization (`[p_cl, q_cl] = -i I` on interior pixels to `5.08e-14`, compensating `+i(K_cl - 1)` spike on the ceiling pixel, `trace = 0`, full operator norm `K_cl = 128.0` at `K_cl = 128`). On smooth-Gamma headroom states, the single `[L_x, K_y]` relation decays exponentially to `1.44e-07`, but ONLY by breaking `SO(3)` at `O(1)` (`||q_cl psi||_2 >= 1.1938`, full norm `15.2918`) while leaving `[L_y, K_x]` at `1.000000`. Keeping `SO(3)` exact restores the `1.000000` floor identically.
   - **E3b (Covariant 3-clock orbital observer `(q_vec, p_vec, L_obs = q_vec x p_vec)` + unitary dressing `U`):** Coupling INV-1 stress covariantly into the relativistic 3-clock dispersion $H_{\text{obs}}(T) = \sqrt{P^2 + m^2 + 2 m \lambda_{\text{eff}} T}$ together with `unified_cavity_ii1`'s unitary dressing $U = \exp(-i Q_{\text{grav}} \otimes p_r)$ (`beta = 1.25`) simultaneously closes **all 15 Lorentz relations** on smooth-Gamma headroom states (`<L_z> = +1.0`, zero symmetry tautology) down to **`2.97e-07 < 1e-6`** at `(A = 2^23, N = 16, K_cl = 128, k_cl = 28)` (`5.10e-14` exponential decay ratio from `K_cl = 16 -> 128`), while preserving exact Hermiticity (`6.26e-14`) and exact `SO(3)` closure (`3.71e-14`). Two honest costs remain quantified: (i) the full truncated-grid operator norm diverges quadratically as $O(K_{\text{cl}}^2)$ (`2.032e+09` relative to `lambda_eff * ||T||_2` at `K_cl = 128, A = 2^23`), and (ii) Paper VI's raw fixed-axis scalar insertion $I_G \otimes I_{\text{obs}} \otimes T$ remains obstructed at `1.000000` under exact `SO(3)`.

---

## 1. Pillar E1 -- Non-Factorized Gauss-Coupled Edge-Mode / Corner Hilbert Space

Rebuilding the width-two INV-1 slab independently via sorted two-fermion tuples (`120` pairs x `4` vertical gauge link states) reproduces exact dimension `480`, `gauss_violations = 0`, `hermiticity_max = 0.0`, neutral gap `1.166277859729`, and `||T||_2 = 8.788626737872` (`T = F + 2E + 3B` in `1/100` units).

**Exact transverse $Z_2$ flux combinatorics correction.** For two fermions distributed across 8 left orbitals (`0..7`) and 8 right orbitals (`8..15`), `left_count = 1` gives $8 \times 8 = 64$ pairs (`flux = 0`, $G_{\text{trans}} = +1$, dimension $64 \times 4 = 256$), while `left_count in {0, 2}` gives $28 + 28 = 56$ pairs (`flux = 1`, $G_{\text{trans}} = -1$, dimension $56 \times 4 = 224$), summing to $256 + 224 = 480$. (An equal `240 + 240` split corresponds to vertical link parity `(g & 1) ^ ((g >> 1) & 1)`, not transverse flux.) Splitting $T = T_{\text{even}} + T_{\text{odd}}$ cleanly with $G_{\text{trans}}$ yields exact `split_reconstruction_err = 0.0`, `||[G_trans, T_even]|| = 0.0`, `||{G_trans, T_odd}|| = 0.0`, `||T_even^(0)||_2 = 6.618429`, `||T_even^(1)||_2 = ||T_even||_2 = 7.921788`, and exact integer `||T_odd||_2 = 2.000000`.

| Shell / Control | Geom Dim `D_G` | `T_even` Sector Floor (Herm.) | `T_even` `Q_edge`-Mixing Floor | `T_even` All-15 Herm. | `T_odd` Same-Sector Floor | `T_odd` Cov. Edge `[L_i, K_j]` (9 rels) | `T_odd` Cov. Edge `[K_i, K_j]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `f_N3` | 12 | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `3.07e-16` | `1.632993` |
| `f_N4` | 20 | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `3.07e-16` | `1.632993` |
| `g_N3` | 21 | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `3.07e-16` | `1.632993` |
| `g_N4` | 32 | `1.000000` | `1.000000` | -- | `1.000000` | `3.43e-16` | `1.632993` |
| `f_N6` | 42 | `1.000000` | `1.000000` | -- | `1.000000` | `3.07e-16` | `1.632993` |
| `f_N8` | 72 | `1.000000` | `1.000000` | -- | `1.000000` | `7.67e-16` | `1.632993` |
| `g_N6` | 60 | `1.000000` | `1.000000` | -- | `1.000000` | `3.43e-16` | `1.632993` |
| `g_N8` | 96 | `1.000000` | `1.000000` | -- | `1.000000` | `3.43e-16` | `1.632993` |
| `U(1)` (`q_M in {-1,0,+1}`) | 6 / 12 | `1.000000` | `1.000000` | -- | `1.000000` | `2.78e-16` | `1.632993` |

Breaking $Q_{\text{corner}}$ directly in the undeformed generator $L_x^{(0)} \mapsto L_x^{(0)} + 0.25\,(\sigma_x^{\text{edge}} \otimes I_G)$ immediately violates Gauss invariance (`||[L_x, Q_edge]||_2 = 0.500`) and `SO(3)` closure (`||[L_y, L_z] - i L_x||_2 = 0.250`).

---

## 2. Pillar E2 -- Matter-Side Covariant Lorentz Generators and Entangling Deformations

| Sub-Regime / Model | Matter / Total Dim | `K_M` Herm. Err | `[L_i, K_j]` (9 rels) / `R_xy` | `[K_i, K_j]` Direct / Opt `dL` | Undeformed Matter `[K,K]` / Edge Blowup |
|---|---:|---:|---:|---:|---|
| E2-1 Scalar (`[L_M, T]=0`, `f_N2 x j=1/2`) | 2 / 12 | `0.0` | `1.000000` | `1.000000` (all 15) | `Tr_{G,M} / (D_G D_M) = 1.000000` |
| E2-1 Scalar (`[L_M, T]=0`, `f_N2 x j=1`) | 3 / 18 | `0.0` | `1.000000` | `1.000000` (all 15) | `Tr_{G,M} / (D_G D_M) = 1.000000` |
| E2-1 Traceless 2-multiplet scalar (`j=0 (+) 1/2`) | 3 / 18 | `0.0` | `1.000000` | -- | `Tr_G(j=0) / ||T|| = 1.000000` |
| E2-2 Spin-1 `T_j = L_j^M` (Herm. `f_N3`) | 12 / 144 | `0.0` | `3.55e-16` | `1.334843` / `1.041008` | Undef. top-shell `[K,K] = 5.4082` |
| E2-2 Spin-1 `T_j = {J^2, L_j^M}/2` (Herm. `f_N3`) | 12 / 144 | `0.0` | `3.38e-16` | `1.570406` / `1.312320` | Undef. top-shell `[K,K] = 5.4082` |
| E2-2 Spin-1 coboundary `i[J^2, K_j^M]` (Herm. `f_N3`) | 12 / 144 | `0.0` | `4.61e-16` | `3.83e-16` / `3.27e-16` | Pure similarity; undef. `[K,K] = 5.4082` |
| E2-2 Spin-1 coboundary `SL(2,C)_q` (`A=2^14, f_N3`) | 12 / 144 | `3.3e-16` | `3.05e-07` | `2.58e-07` / `2.38e-07` | `O(h^2)` q-deformation + undef. `5.4082` |
| E2-2 Non-Herm. 4-dim `(1/2,1/2)` coboundary | 4 / 48 | `2.0` | `2.22e-16` | `0.00e+00` / `0.00e+00` | Exact Whitehead control (`rot3 = 9.25e-16`) |
| E2-2 Non-Herm. 4-dim `(1/2,1/2)` `T_j = L_j^M` | 4 / 48 | `2.0` | `2.22e-16` | `2.000000` / `1.500000` | Non-coboundary obstructed even non-Herm. |
| E2-3 Arbitrary `End(H_G x H_M)` full (`active/inactive`) | 12--24 | `0.0` | `1.000000` | `1.000000` (int. `dL=0`) | Entangling never beats Paper VI `1.000000` |
| E2-3 Arbitrary `End(H_G x H_M)` int. cancelled (`f_N2`) | 12--18 | `0.0` | `2.22e-15` (int.) | `1.28e-15`--`8.52e-15` | Forced edge `||Q R_xy Q|| = 2.0000 >= 1.5` |

![Pillar E1 edge-mode and Pillar E2 matter-covariant obstruction dichotomies](figures/fig1_edge_modes_and_matter_covariance.png)

---

## 3. Pillar E3 -- Smooth-Gamma Type `II_1` Crossed-Product Observer-Clock Completion

### E3a: 1D Scalar Smooth-Gamma Clock `(q, p)` (`beta = 1.25`)

| `K_cl` | Interior `|[p,q]+iI|` | Boundary `[p,q]_{K-1,K-1}` | Full Op Norm / `lam_eff ||T||` | `SO(3)` Break `||q_cl||_2` | Headroom `[L_x, K_y]` (`A=2^23, k_cl=28`) | `SO(3)` State Break (`k_cl=28`) | `[L_y, K_x]` Rel. |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | `5.11e-15` | `+15.0 i` | `16.0` | `4.6887` | `1.18e+01` | `4.0386` | `1.000000` |
| 32 | `1.08e-14` | `+31.0 i` | `32.0` | `7.1258` | `4.37e+00` | `6.7150` | `1.000000` |
| 64 | `2.24e-14` | `+63.0 i` | `64.0` | `10.5261` | `3.63e-04` | `6.8385` | `1.000000` |
| 128 | `5.08e-14` | `+127.0 i` | `128.0` | `15.2918` | `1.44e-07` | `6.8385` | `1.000000` |

A 1D scalar clock cancels at most the single `[L_x, K_y]` relation on smooth-Gamma headroom states (`1.44e-07`, dominated by the `N=16, A=2^23` shell's `O(h^2)` floor) while breaking `SO(3)` at `O(1)` (`>= 1.1938` across all `k_cl`), leaving `[L_y, K_x]` at `1.000000`, and carrying a linearly growing `K_cl` full-operator-norm spike. Keeping `SO(3)` exact (`L_i^cl = 0`) restores the `1.000000` fixed-axis floor.

![Pillar E3a 1D clock localization and unitary dressing clock-floor suppression](figures/fig2_clock_1d_boundary_vs_headroom.png)

### E3b: Covariant 3-Clock Orbital Observer `(q_vec, p_vec, L_obs)` + Unitary Dressing `U` (`beta = 1.25`)

On the non-tautological `l = 1, m = +1` smooth-Gamma radial state (`<L_z> = +1.0000`), exact Hermiticity (`6.26e-14`) and exact `SO(3)` closure (`3.71e-14`) hold everywhere on the truncated 3D space (`l_max = 3`), while all 9 rotation-boost relations close to `<= 4.84e-10` relative to `lambda_eff * ||T||_2`:

| Area `A` | `K_cl` (`beta E_max`) | `k_cl` | `[L_i, K_j]` (9 rels) | 3-Clock `[K_i, K_j]` | Dressed `SL(2,C)_q` Floor (`N=16`) | Combined All-15 State Rel. | Full Grid Op Norm / `lam_eff ||T||` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2^23` | `16` (`18.75`) | `28` | `3.83e-10` | `5.82e+06` | `2.86e-07` | `5.82e+06` | `3.881e+07` |
| `2^23` | `32` (`38.75`) | `28` | `5.02e-10` | `2.55e+06` | `2.84e-07` | `2.55e+06` | `1.348e+08` |
| `2^23` | `64` (`78.75`) | `28` | `5.65e-10` | `3.83e+02` | `2.84e-07` | `3.83e+02` | `5.132e+08` |
| `2^23` | `128` (`158.75`) | `0` | `9.31e-11` | `1.32e-08` | `1.62e+05` | `1.62e+05` | `2.032e+09` |
| `2^23` | `128` (`158.75`) | `16` | `4.17e-10` | `4.74e-08` | `1.32e-01` | `1.32e-01` | `2.032e+09` |
| `2^14` | `128` (`158.75`) | `28` | `8.69e-13` | `1.76e-10` | `1.45e-04` | `1.45e-04` | `3.970e+06` |
| `2^18` | `128` (`158.75`) | `28` | `1.36e-11` | `2.83e-09` | `9.09e-06` | `9.09e-06` | `6.351e+07` |
| `2^21` | `128` (`158.75`) | `28` | `1.22e-10` | `2.04e-08` | `1.14e-06` | `1.14e-06` | `5.081e+08` |
| **`2^23`** | **`128` (`158.75`)** | **`28`** | **`4.84e-10`** | **`8.55e-08`** | **`2.84e-07`** | **`2.97e-07`** | **`2.032e+09`** |

Simultaneously, testing Paper VI's raw fixed-axis scalar insertion $I_G \otimes I_{\text{obs}} \otimes T$ on the exact same `SO(3)`-exact orbital observer (`f_N2 x V_{l=1}`, dim 18) yields `fixed_axis_scalar_so3_exact_floor_ratio = 1.000000`, proving that covariant observer-frame coupling (mass-shell / 3-vector dressing) rather than raw fixed-axis scalar shifting is strictly necessary.

![Pillar E3b covariant 3-clock Goldilocks closure versus full operator-norm boundary cost](figures/fig3_covariant_3clock_goldilocks_and_boundary_cost.png)

---

## 4. Pillar E4 -- Pure-`Init` Lean `4.36.0` Proofs, Read-Only GigaLean Pins, and Figures

- **Pure-`Init` Lean `4.36.0` certificate (`lean/Wave56B2EdgeModeLorentz.lean`, `results/lean_audit.json`):**
  - **`30/30` substantive universally-quantified parametric theorems** (`0` `import`, `0` `sorry`, `0` warnings under `lean -j1 -DwarningAsError=true`, `0` ground `by decide` filler, **`#print axioms` strictly empty `[]`** on all 30 theorems using a Grothendieck signed-integer `ZPair` core).
  - **`30/30` (`100%`) live semantic mutations killed** with zero syntax/identifier errors and zero stray errors.
  - Modules certified: (A) superselection-block partial-trace obstruction on `T_even` even under sector-mixing deformations (Theorems 1--7), (B) off-diagonal `T_odd` global trace annihilation, identical-sector off-diagonal obstruction, and asymmetric corner shift tracelessness breaking (Theorems 8--12), (C) general `so(3)` bracket `[L(u), L(v)] = L(u x v)`, covariant spin-1 cancellation of all 9 `[L_i, K_j]` relations, `V_0 -> V_1` corner intertwiner, exact `2 * lam` non-coboundary boost-boost residual, Whitehead coboundary Jacobi identity, and fixed-axis `SO(3)` obstruction (Theorems 13--19), (D) finite-rank telescoping sum `sum_{n=0}^{K-1} [D, Q]_{nn} = 0`, interior unit commutator, ceiling boundary spike `-(K - 1)`, and residual spike `K` (Theorems 20--25), (E) smooth-Gamma weight decay, iterated exponential headroom suppression `c(m) b^m <= c(0) a^m`, and headroom-weighted residual bound (Theorems 26--30).
- **Read-only GigaLean pins (`results/gigalean_pins.json`, HTTP GET `https://api.gigalean.org/api/v1/decls`, `0` VBM writes):**
  - `leanprover-community/physlib` (`75b21373e4186e9ba004fcd09d7dc6b23001565c`): `Physlib/Relativity/LorentzGroup/Basic.lean` (`50` decls), `Physlib/Relativity/LorentzGroup/Rotations.lean` (`8` decls), `Physlib/QuantumMechanics/Operators/EssentiallySelfAdjoint.lean` (`12` decls).
  - `TauCetiProject/TauCeti` (`fd6b18ab4dabd8983d8c8e1adfd7fe974cef65e1`): `TauCeti/Analysis/Matrix/SpectralMeasure/Basic.lean` (`41` decls).
  - Total: `4` pins, `111` declarations, `0` sorries, `0` axioms, `0` VBM writes.
- **Publication figures (`figures/`, `results/figure_audit.json`):** `3` Arial-only vector PDFs (`Arial-BoldMT`, `ArialMT`, `0` embedded raster images via `pdfimages -list`) paired with `300`-dpi PNGs (`2220 x 915`, `2220 x 900`, `2220 x 900` px) and SVGs, visually inspected at 300 dpi with zero clipping or overlapping labels.

---

## 5. Honest Scope Limits and Regulator Non-Equivalence

- Paper I's distinct lattice regulators (`S_FSG`, `S_redTT_HMC`, `S_redTT_fuzzyN`), Paper II's Dirichlet Brown-York cavity and braided `U_q(sl_2)_k` corner algebra, and Paper VI's real-$q$ `SL(2,C)_q` finite-shell decoupling analysis are distinct mathematical models and are never equated.
- Closing all 15 Lorentz relations to `2.97e-07` on smooth-Gamma headroom states in E3b proves state-weighted perturbative covariance in an observer-dressed crossed-product regime where matter stress couples covariantly into the observer's relativistic dispersion; it does NOT eliminate the $O(K_{\text{cl}}^2)$ full-operator-norm boundary spike on any finite truncation, does NOT close raw fixed-axis scalar insertions under exact `SO(3)`, and does NOT constitute a proof of full nonperturbative 4D quantum gravity.

---

## 6. Custody, Task-0 Immutability, and Portable Verification

- **Baseline commit:** `7cadd47d194db240cd3fbf5269311d3fa31ad5a0` (`origin/main`, PR #133).
- **Task-0 freeze commit:** `7a33ae911a9fd41ccfe59584b59e2a107be907d7` (parent `7cadd47d...`, touching strictly the 6 frozen paths in lane and mirror; byte-unchanged through final `HEAD`).
- **Frozen Task-0 SHA-256 digests:**
  - `design_gate.json`: `77f8d771f5b7a567f006ec4acc2f3b756254cf0d473503026183865f352590f2`
  - `verdict.py`: `409c530e5be442d5a19b44287cd78a39ad3c9bf409e48906157d65ec092a87ab`
  - `tests/test_gate.py`: `92b27f508dea21d19171df21490314e154118dff2a176a4fd82c930f5927335d`
- **Forbidden ancestors:** all four (`c3c4dca4...`, `a0a5f688...`, `417c8bef...`, `1f63a926...`) verified absent via portable `git cat-file -e` + `git rev-list`.
- **Archived evidence index:** [design_gate.json](design_gate.json) | [verdict.py](verdict.py) | [e1_edge_modes.json](results/e1_edge_modes.json) | [e2_matter_covariant.json](results/e2_matter_covariant.json) | [e3_observer_clock.json](results/e3_observer_clock.json) | [Wave56B2EdgeModeLorentz.lean](lean/Wave56B2EdgeModeLorentz.lean) | [lean_audit.json](results/lean_audit.json) | [gigalean_pins.json](results/gigalean_pins.json) | [figure_audit.json](results/figure_audit.json) | [evidence.json](results/evidence.json) | [verdict.json](results/verdict.json)
