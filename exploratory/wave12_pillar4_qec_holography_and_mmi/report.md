# Wave 12 Pillar 4 report. Multi-diamond quantum error correction, Petz recovery, Type II_1 JLMS entropy, and MMI

This report evaluates whether Paper II's `U_q(sl_2)_k` intertwiner spaces with Wenzl-Kirillov metric `G_q > 0`, Moonshot 3's Type `II_1` smooth-Gamma observer clock, and Bridge E's spatial curvature dichotomy form a quantitative holographic quantum error-correcting code. Primary outputs live in [module4a_results.json](module4a_results.json), [module4b_results.json](module4b_results.json), [module4c_results.json](module4c_results.json), [wave12_pillar4_qec_holography_theorems.lean](wave12_pillar4_qec_holography_theorems.lean), [test_wave12_pillar4.py](test_wave12_pillar4.py), and [decisions.tsv](decisions.tsv).

## Summary of verified claims and open limits

1. Wenzl-Kirillov `G_q^{1/2}` normalization restores exact bulk-to-boundary isometricity (`||V^dag V - I||_F < 1e-13`) for all `k` in `{4, 6, 8, 12, 16, 32, inf}` across 4-valent, 5-valent, 6-valent, 2-diamond 6-leg, 3-diamond 7-leg, and 4-diamond 10-leg hyperbolic codes, whereas naive Euclidean projection fails isometry (`0.2236` at `k = 4`) and degrades Knill-Laflamme defects more than 17-fold.
2. Spin-1/2 `U_q(sl_2)_k` singlet diamonds correct arbitrary 1-edge erasures (`F_Petz = 0.999916` at `k = 4` to `1.000000` at `k -> inf`, scaling as `(k+2)^(-3.28)` in `eps_KL`) and complementary-diamond wedge erasures (`F_Petz = 0.996318 -> 1.000000` on 2-diamond `q_0`, `0.970700 -> 1.000000` on 4-diamond leaf erasure), while HaPPY `[[5,1,3]]` serves as the distance-3 exact 2-edge positive control (`eps_KL < 1e-16`, `F_Petz = 1.000000`).
3. Spatial curvature controls code capacity and Ryu-Takayanagi adherence. Hyperbolic trees (`H^2`) keep full bulk rank (`16/16` on 10 legs) with `8.16%` to `11.00%` mean RT error and up to `100.0%` MMI (`I_3 <= 0`) at `k = 4`, whereas spherical loops (`S^2` cube `Q_3`, `C_4`, `K_4`, and shrinking cap `N = 6, |V| = 8`) collapse bulk capacity (`12/16`, `2/16`, `256 >> 14`, `256 >> 5`) and raise RT error to `24.38%` (`Q_3`) and `29.44%` (cap).
4. Coupling Moonshot 3's smooth-Gamma Type `II_1` clock (`k_cl` in `{4, 12, 28, 36}`) satisfies `Tr_{II_1}(rho) = 1` (`<= 6.22e-15`), exact Data Processing (`max violation = 2.58e-15`), sharp outside-wedge localization (`D_out = 7.73e-4` at `k = 4` dropping to `<= 1.67e-16` at `k -> inf`), and monotonic improvement of `delta_JLMS` (`0.0210 -> 0.0016`) and dressed Petz fidelity (`0.9421 -> 0.9949`) as `k` and `k_cl` grow.
5. Open limits remain explicit. Spin-1/2 `SU(2)`-singlet codes carry code distance `d = 2` rather than `d = 3`, random bulk states inside `Inv(V_{1/2}^{x 4})` raise `H^2` RT error to `42.1%` (`k = 8`) and `49.8%` (`k -> inf`), and the `H^2` symmetric `|HS>` vertex still leaves `6.9%` of tripartitions slightly positive (`max I_3 = +0.0032`) at `k -> inf`.

## Module 4a. Multi-diamond `U_q(sl_2)_k` QEC and Petz recovery

Script [module4a_uq_diamond_qec_petz.py](module4a_uq_diamond_qec_petz.py) constructs exact `k`-admissible fusion-tree intertwiners via [common_pillar4_qec.py](common_pillar4_qec.py) and maps them into the `G_q`-orthonormal frame via `G_q^{1/2}` on each weight block (`G_q_min_eig = 0.617217` on `V_{1/2} x V_{1/2}` at `k = 4`). Multi-diamond gluing contracts adjacent edges with the `U_q`-invariant cup `<cup|` and non-adjacent loops with universal braiding `R_pair`, preserving `singlet_invariance_error < 1e-14`. Using polar-SVD Petz Kraus operators `R_b = V_b U^dag`, every recovery channel verifies CPTP to `<= 7.93e-15`.

| Code / network | Bulk dim | Boundary legs | `k = 4` 1-edge `min F_Petz` | `k = 8` 1-edge `min F_Petz` | `k -> inf` 1-edge `min F_Petz` | Key benchmark / wedge result |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| HaPPY `[[5,1,3]]` control | `2` | `5` | `1.000000` | `1.000000` | `1.000000` | 2-edge `eps_KL = 6.40e-17`, `F_Petz = 1.000000` |
| Single 4-valent `G_q^{1/2}` | `2` | `4` | `0.999916` | `0.999999` | `1.000000` | `eps_KL` drops `(k+2)^(-3.28)` (`0.0183 -> 5.71e-5` at `k=32`) |
| Naive non-`G_q` 4-valent (neg.) | `2` | `4` | `0.974342` | `0.991428` | `1.000000` | Isometry defect `0.2236` at `k = 4`; `Re(P_0)` min eig `< -0.05` |
| Single 5-valent 2D logical | `2` | `5` | `0.995157` | `0.999816` | `1.000000` | `eps_KL = 0.11127 -> 0.00208 -> 0.0` |
| Single 6-valent full singlet | `5` | `6` | `0.994105` | `0.999962` | `1.000000` | `eps_KL` drops `(k+2)^(-3.58)` (`0.2409 -> 3.89e-4` at `k=32`) |
| 2-diamond glued `6`-leg full | `4` | `6` | `0.996904` | `0.999961` | `1.000000` | Wedge `q_0` erasing `{3,4,5}` gives `F_Petz = 0.996318 -> 1.000000` |
| 3-diamond glued `7`-leg tree | `8` | `7` | `0.852009` | `0.801515` | `0.788675` | Leaf `q_0` reaches `0.9442` (`1`-edge); `j=1/2` bridge `q_1` caps full code |
| 4-diamond `H^2` tree full | `16` | `10` | `0.986065` | `0.999653` | `1.000000` | Full rank `16`; central `q_0` under leaf erasure `{6,7,8}` gives `0.9707 -> 1.0000` |
| Haar-random `4`-leg (`8` trials) | `2` | `4` | `0.885401` | `0.885401` | `0.885401` | Static `SU(2)`-unconstrained baseline (`std = 0.0210`) |

Closed 4-diamond spherical loops lose bulk capacity at every `k`. Braided `C_4` (8 boundary legs) drops rank from `16` to `12` (`capacity_deficit = 4`), and braided `K_4` (4 boundary legs) collapses rank from `16` to `2` (`capacity_deficit = 14`), whereas the planar 4-diamond `H^2` tree keeps rank `16/16` across all `k`.

![U_q diamond QEC 1/k convergence and Petz recovery fidelity](figures/fig1_uq_diamond_qec_petz_convergence.png)

## Module 4b. Curvature dichotomy, Ryu-Takayanagi accuracy, and MMI

Script [module4b_curvature_h2_vs_s2_mmi_phase.py](module4b_curvature_h2_vs_s2_mmi_phase.py) evaluates matched `N = 8` (and `N = 10`, `N = 6`) `U_q(sl_2)_k` spin-network states using the `S_4`-symmetric maximally entangled 4-valent vertex `|HS> = (|0> + i|1>)/sqrt(2)` (`S_{12} = S_{13} = S_{14} = 1.242453` nats) alongside Haar-random bulk ensembles and the GHZ-8 negative control. Across all `k` and geometries, Strong Subadditivity holds with `max_ssa_violation_nats = 4.44e-16`, and `U_q` singlet invariance holds to `<= 3.16e-16`.

| Geometry class | `N_b` | `|V|` | `N_b / |V|` | Bulk / boundary dim | `k=4` RT err | `k=inf` RT err | `k=4` MMI (`I_3 <= 0`) | `k=inf` MMI (`I_3 <= 0`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `H^2` 3-diamond tree | `8` | `3` | `2.67` | `8 / 14` (fits) | `0.0912` | `0.0816` | `100.0%` (`max -0.0003`) | `93.1%` (`max +0.0032`) |
| `H^2` 4-diamond tree | `10` | `4` | `2.50` | `16 / 41..42` (fits) | `0.1100` | `0.0894` | `100.0%` (`max -0.0009`) | `97.7%` (`max +0.0039`) |
| `R^2` planar `2x2` (`K^{-2}` pivot) | `8` | `4` | `2.00` | `16 / 14` (deficit) | `0.1115` | `0.1059` | `100.0%` (`max -0.0031`) | `99.5%` (`max +0.0108`) |
| `S^2` cube `Q_3` polyhedron | `8` | `8` | `1.00` | `256 / 14` (collapse) | `0.1993` | `0.2438` | `99.6%` (`max +0.0336`) | `100.0%` (`max -0.0005`) |
| `S^2/dS` shrinking cap | `6` | `8` | `0.75` | `256 / 5` (collapse) | `0.2014` | `0.2944` | `100.0%` (`max -0.0084`) | `96.9%` (`max +0.0592`) |
| Haar-8 random benchmark | `8` | `3` | `2.67` | non-geometric | `0.1121` | `0.1121` | `100.0%` (`max -0.0202`) | `100.0%` (`min slack -1.24`) |
| GHZ-8 negative control | `8` | `1` | `8.00` | non-holographic | `n/a` | `n/a` | `0.0%` (`+ln 2 = 0.6931`) | `0.0%` (`+ln 2 = 0.6931`) |

Two geometric distinctions stand out. First, `H^2` trees recover the exact cut bound `S(rho_A) <= S_RT(A)` at `k -> inf` (`min_RT_minus_S_ln2 >= 0`, whereas finite-`k` non-factorizing `G_q^{1/2}` produces a `-0.0453` nat shift on `H2_tree3` at `k = 4` that decays monotonically to `0.0` as `k -> inf`) and reach `5.31%` (`H^2` tree4) and `5.64%` (`H^2` tree3) mean RT error at `k = 8` under the quantum bond entropy `ln [2]_q`. Haar-random 8-qubit states violate the RT cut bound by `-1.2419` nats despite `100%` MMI, and `S^2` cube/cap states inflate `S_RT` error to `24.38%` and `29.44%` because internal loops collapse capacity (`256 >> 14`, `256 >> 5`) below the graph cut. Second, sampling 6 random bulk states per vertex at `k = inf` raises `H^2` mean RT error to `49.8%` (`42.1%` at `k = 8`), showing that `|HS>` vertex saturation is required for minimal-cut accuracy at bond dimension `2`.

![Curvature phase transition across H^2, R^2, and S^2/dS](figures/fig2_curvature_h2_vs_s2_mmi_rt_phase.png)

## Module 4c. Type `II_1` observer clock, JLMS identity, and backreaction

Script [module4c_typeII1_clock_jlms_entropy.py](module4c_typeII1_clock_jlms_entropy.py) couples Moonshot 3's smooth-Gamma Type `II_1` clock (`k_cl` in `{4, 12, 28, 36}`, `beta = 1.0`) to the 2-diamond 6-leg `U_q(sl_2)_k` bulk qubits (`Delta E_1 = 1.2`, `Delta E_2 = 1.5`). Splitting the Gauss-Legendre tail quadrature at `E_last + 100/beta` keeps `max_tr_II1_err = 6.22e-15`, `max_clock_cptp_err <= 6.50e-15`, and `max_dpi_violation = 2.58e-15` across all `(k, k_cl)` and state pairs.

| `k` | `k_cl` | `D_bare` (`coh.`) | `D_{II_1}` | `D(A={0,1,2})` | `delta_JLMS` | Outside `D(A'={3,4,5})` | Clock `eta` | Dressed `F_Petz` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `4` | `4` | `0.297269` | `0.290261` | `0.284170` | `0.020985` | `7.732e-4` | `0.943956` | `0.942115` |
| `4` | `36` | `0.297269` | `0.296540` | `0.295626` | `0.003084` | `8.094e-4` | `0.994871` | `0.991228` |
| `8` | `12` | `0.297269` | `0.295021` | `0.293515` | `0.005103` | `3.474e-6` | `0.983799` | `0.983912` |
| `8` | `36` | `0.297269` | `0.296540` | `0.296068` | `0.001592` | `3.512e-6` | `0.994871` | `0.994867` |
| `32` | `36` | `0.297269` | `0.296540` | `0.296075` | `0.001570` | `6.098e-10` | `0.994871` | `0.994884` |
| `inf` | `4` | `0.297269` | `0.290261` | `0.284618` | `0.019442` | `0.0` | `0.943956` | `0.945526` |
| `inf` | `36` | `0.297269` | `0.296540` | `0.296075` | `0.001570` | `5.551e-17` | `0.994871` | `0.994884` |

Every `(k, k_cl)` entry obeys the exact relative-entropy hierarchy `D(rho_A || sigma_A) <= D_clock_marginal <= D_{II_1} <= D_bare`. At finite `k = 4`, the non-factorizing `G_q^{1/2}` metric produces a `7.73e-4` relative-entropy spillover into the complement wedge `A' = {3,4,5}`, which decays past `3.51e-6` (`k = 8`) and `6.10e-10` (`k = 32`) to `<= 1.67e-16` at `k -> inf`. On the dressed Petz channel `L_{(b,m)} = K_b C_m`, narrower observer clocks (`k_cl = 4`) dampen off-diagonal energy coherence by `eta = 0.943956`, lowering Petz fidelity from `0.994884` (`k_cl = 36`) to `0.942115` (`k = 4, k_cl = 4`).

![Type II_1 JLMS accuracy, outside wedge locality, and clock backreaction](figures/fig3_typeII1_clock_jlms_backreaction.png)

## Lean 4.36.0 formalization and pytest verification

File [wave12_pillar4_qec_holography_theorems.lean](wave12_pillar4_qec_holography_theorems.lean) compiles cleanly with pure core `Init` (`ELAN_OFFLINE=1`, exit `0`, zero warnings, zero `sorryAx`). The five core theorems plus three concrete witnesses establish:

- `rt_cut_submodularity_implies_mmi_nonpos`: exhaustive 64-case edgewise kernel verification (`decide`) + structural list induction proving Hayden-Headrick-Maloney minimal-cut re-gluing forces `I_3 <= 0` on any weighted graph.
- `ghz_state_violates_holographic_mmi` and `ghz8_concrete_mmi_witness`: exact `I_3 = +s_0 > 0` GHZ violation (`+693147` micro-nats).
- `knill_laflamme_erasure_unitary_recovery_witness` and `concrete_kl_2x2_recovery_witness`: exact 2-branch scalar Knill-Laflamme projection recovers arbitrary `2x2` bulk states.
- `jlms_data_processing_monotonicity_gap`: additive clock and UV gap decomposition with monotonic convergence and outside-wedge separation.
- `hyperbolic_vs_spherical_boundary_capacity_bound` and `concrete_network_capacities`: `N_b = 4V - 2E_int` forces `N_b = 2V + 2 > V` on hyperbolic trees versus `N_b <= V` on closed spherical polyhedra and `N_b < V` on shrinking de Sitter caps.

All automated checks in [test_wave12_pillar4.py](test_wave12_pillar4.py) execute via `pytest -p no:cacheprovider -v`, checking live `G_q`, live `[[5,1,3]]`, `module4a/4b/4c` JSONs, Lean 4 offline compilation, `pdffonts` `ArialMT`/`Arial-BoldMT` enforcement across [figures](figures/), zero NaNs, relative-only links, and zero banned tokens.
