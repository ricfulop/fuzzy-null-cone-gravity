# Wave 12 Pillar 4 report. Multi-diamond quantum error correction, Petz recovery, Type II_1 JLMS entropy, and MMI

This report evaluates whether Paper II's `U_q(sl_2)_k` intertwiner spaces with Wenzl-Kirillov metric `G_q > 0`, Moonshot 3's Type `II_1` smooth-Gamma observer clock, and Bridge E's spatial curvature dichotomy form a quantitative holographic quantum error-correcting code. Primary outputs live in [module4a_results.json](module4a_results.json), [module4b_results.json](module4b_results.json), [module4c_results.json](module4c_results.json), [module4d_results.json](module4d_results.json), [wave12_pillar4_qec_holography_theorems.lean](wave12_pillar4_qec_holography_theorems.lean), [test_wave12_pillar4.py](test_wave12_pillar4.py), and [decisions.tsv](decisions.tsv).

## Summary of verified claims and open limits

1. Wenzl-Kirillov `G_q^{1/2}` normalization restores exact bulk-to-boundary isometricity (`||V^dag V - I||_F < 1e-13`) for all `k` in `{4, 6, 8, 12, 16, 32, inf}` across spin-1/2 (`chi = 2`) and spin-1 (`chi = 3`) 4-valent, 5-valent, 6-valent, 2-diamond 6-leg, 3-diamond 7-leg, and 4-diamond 10-leg hyperbolic codes, whereas naive Euclidean projection fails isometry (`0.2236` on `j = 1/2`, `1.1325` on `j = 1` at `k = 4`) and degrades Knill-Laflamme defects more than 13-fold (`k = 32` spin-1) to 17-fold (`k = 4` spin-1/2).
2. Spin-1/2 `U_q(sl_2)_k` singlet diamonds correct arbitrary 1-edge erasures (`F_Petz = 0.999916` at `k = 4` to `1.000000` at `k -> inf`, scaling as `(k+2)^(-3.28)` in `eps_KL`) and complementary-diamond wedge erasures (`F_Petz = 0.996318 -> 1.000000` on 2-diamond `q_0`, `0.970700 -> 1.000000` on 4-diamond leaf erasure), while HaPPY `[[5,1,3]]` serves as the distance-3 exact 2-edge positive control (`eps_KL < 1e-16`, `F_Petz = 1.000000`).
3. Spatial curvature controls code capacity and Ryu-Takayanagi adherence. Hyperbolic trees (`H^2`) keep full bulk rank (`16/16` on 10 legs) with `8.16%` to `11.00%` mean RT error and up to `100.0%` MMI (`I_3 <= 0`) at `k = 4`, whereas spherical loops (`S^2` cube `Q_3`, `C_4`, `K_4`, and shrinking cap `N = 6, |V| = 8`) collapse bulk capacity (`12/16`, `2/16`, `256 >> 14`, `256 >> 5`) and raise RT error to `24.38%` (`Q_3`) and `29.44%` (cap).
4. Coupling Moonshot 3's smooth-Gamma Type `II_1` clock (`k_cl` in `{4, 12, 28, 36}`) satisfies `Tr_{II_1}(rho) = 1` (`<= 6.22e-15`), exact Data Processing (`max violation = 2.58e-15`), sharp outside-wedge localization (`D_out = 7.73e-4` at `k = 4` dropping to `<= 1.67e-16` at `k -> inf`), and monotonic improvement of `delta_JLMS` (`0.0210 -> 0.0016`) and dressed Petz fidelity (`0.9421 -> 0.9949`) as `k` and `k_cl` grow.
5. Stage 2 higher-bond and 2D `(beta, k_cl)` phase results confirm both the `j = 1` (`chi = 3`) advantage and the finite-`k` / `2D` observer boundaries. On matched 2-diamond 6-leg `H^2`, `j = 1` reduces generic-bulk RT error by `40%` (`0.2989 -> 0.1803` at `k -> inf`), raises generic-bulk MMI (`88.5% -> 95.9%`), and encodes a full qutrit (`dim Inv(V_1^{x 4}) = 3`) with `F_Petz = 1.000000` at `k -> inf`, while across `beta in {0.2..5.0} x k_cl in {1..64}` the Type `II_1` infidelity follows `1 - F_Petz ~ 0.1228 (beta * Delta_E)^2 / (k_cl - 1)`, picking a `12/35`-point Goldilocks window (`10/35` at `k = 4`) where `delta_JLMS < 1%` and `F_Petz >= 0.99`.
6. Open limits remain explicit. Spin-1/2 and spin-1 `4`-valent singlet codes remain distance `d = 2` on 1-edge erasure (even 5-valent `j = 1` optimal 2D reaches `F_Petz = 0.8613` on 2-edge erasure vs `[[5,1,3]] = 1.0`), spin-1 sits at `2 j_max = k` when `k = 4` (enlarging finite-`k` RT slack to `-0.0783` nats before overtaking `j = 1/2` at `k >= 8`), symmetric `|HS>` / `|opt>` vertices still leave slight positive `I_3` tails at `k -> inf` (`6.9%` on `H2_tree3`, `13.8%` on 6-leg), and low temperature `beta * Delta_E > 2` exits the `k_cl <= 64` Goldilocks window.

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

## Module 4d. Stage 2 spin-1 higher-bond QEC/MMI and 2D `(beta, k_cl)` Type `II_1` phase diagram

Script [module4d_spin1_higher_bond_and_jlms_phase.py](module4d_spin1_higher_bond_and_jlms_phase.py) addresses both boundaries identified in Stage 1, logging full results to [module4d_results.json](module4d_results.json).

### Spin-1 (`j = 1, chi = 3`) vs Spin-1/2 (`j = 1/2, chi = 2`) QEC and `H^2` RT/MMI

Constructing exact `k`-admissible fusion-tree intertwiners on `V_1^{x 4}` (`dim Inv = 3`, boundary `dim = 81`) and `V_1^{x 6}` (`dim Inv = 11` at `k = 4`, `15` for `k >= 6`, boundary `dim = 729`) with Wenzl-Kirillov `G_q > 0` (`G_q_min_eig = 0.240537`, `G_q_max_eig = 9.145762` on `V_1 x V_1` at `k = 4`) preserves `U_q` singlet invariance (`<= 1.58e-15`), bulk isometry (`< 1e-14`), and CPTP Petz recovery (`<= 1.22e-14`). Without `G_q^{1/2}`, `Re(P_0)` drops to `-0.2500` on `V_1 x V_1` at `k = 4`, raw `t_4` fails isometry by `1.1325`, and even Euclidean-whitened `t_4` inflates 1-edge `eps_KL` more than 13-fold (`0.10574` vs `0.00813`) at `k = 32`.

| Code / comparison (`j = 1` vs `j = 1/2`) | Bulk dim | Boundary dim | `k = 4` metric | `k = 8` metric | `k -> inf` metric | Benchmark / physical limit |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Spin-1 4-valent full qutrit (1-edge `min F_Petz`) | `3` | `81` | `0.950427` | `0.996427` | `1.000000` | Encodes full qutrit (`eps_KL ~ (k+2)^(-2.32)`) |
| Spin-1 4-valent naive non-`G_q` Euc. (`1-edge eps_KL`) | `3` | `81` | `0.48445` | `0.33026` | `0.0` | Raw isometry defect `1.1325` (`k = 4`), `13x` `eps_KL` loss at `k = 32` |
| Spin-1 4-valent optimal 2D subcode (`1-edge min F_Petz`) | `2` | `81` | `0.998231` | `0.999979` | `1.000000` | Cuts finite-`k` error vs 3D (`eps_KL ~ (k+2)^(-2.58)`) |
| Spin-1 4-valent optimal 2D subcode (`2-edge min F_Petz`) | `2` | `81` | `0.496879` | `0.499097` | `0.500000` | `(2, 2)` symmetry enforces `d = 2` on 4 legs |
| Spin-1 5-valent optimal 2D / 3D (`2-edge min F_Petz`) | `2 / 3` | `243` | `n/a` | `n/a` | `0.8613 / 0.7778` | Below HaPPY `[[5,1,3]]` (`1.0000`) due to `SU(2)` singlet constraint |
| Spin-1 2-diamond 6-leg full (`1-edge min F_Petz`) | `9` | `729` | `0.928538` | `0.994603` | `1.000000` | Fits `9 <= 11 = dim Inv(V_1^6)` even at `k = 4` |
| Spin-1 2-diamond `q_0` qutrit (`erase {3,4,5} F_Petz`) | `3` | `729` | `0.965632` | `0.998977` | `1.000000` | `eps_KL` scales `(k+2)^(-3.53)` (`0.1923 -> 4.42e-4` at `k = 32`) |
| Haar `chi = 3` 4-leg (`12` trials, `d = 2 / 3` `1-edge`) | `2 / 3` | `81` | `0.9485 / 0.9214` | `0.9485 / 0.9214` | `0.9485 / 0.9214` | Unconstrained `chi = 3` baseline (`2-edge` `0.5501 / 0.3689`) |
| `H^2` 2-diam `6-leg` rand12 RT err (`j=1/2 -> j=1`) | `4 -> 9` | `64 -> 729` | `0.2929 -> 0.2239` | `0.2988 -> 0.1874` | `0.2989 -> 0.1803` | `-40%` generic-bulk RT error; `MMI` lifts `88.5% -> 95.9%` (`k=inf`) |
| `H^2` 2-diam `6-leg` opt. vertex RT err (`j=1/2 -> j=1`) | `4 -> 9` | `64 -> 729` | `0.0759 -> 0.1941` | `0.0699 -> 0.0614` | `0.0697 -> 0.0492` | `k = 4` sits at `2 j_max = k` (`slack = -0.0783`), overtakes at `k >= 8` |

Single-vertex bipartition saturation rises from `89.62%` on `j = 1/2` (`1.242453 / 2 ln 2`) to `92.53%` on `j = 1` (`2.033000 / 2 ln 3`). On the matched 2-diamond `H^2` tree, upgrading `j = 1/2 -> j = 1` lowers symmetric-vertex RT error at `k -> inf` (`6.97% -> 4.92%`), cuts generic 12-trial bulk RT error by `40%` (`29.89% -> 18.03%`), and lifts generic-bulk MMI (`88.5% -> 95.9%` at `k -> inf`, `99.9%` at `k = 4`), whereas `GHZ-6` (`chi = 3`) keeps `I_3 = +ln 3` (`0.0%` MMI) and Haar-`729` violates the RT cut bound by `-1.6919` nats. At `k = 4`, finite-`k` truncation and `G_q` distortion enlarge spin-1 symmetric RT slack to `-0.0783` nats before settling cleanly to `0.0000` at `k -> inf`, where `13.8%` of 6-leg tripartitions still exhibit small positive `I_3` (`max +0.0091`).

### Full 2D `(beta, k_cl)` Type `II_1` JLMS Phase Diagram and Goldilocks Window

Resolving square-root energy thresholds via `u = sqrt(E - E_m)` and splitting Gauss-Legendre panels out to `E_last + 300/beta` keeps `max_tr_II1_err = 2.93e-14`, `max_clock_cptp_err = 3.88e-14`, `max_dpi_violation = 8.88e-16`, and `max_petz_cptp_err = 3.94e-14` across all `35` points of `beta in {0.2, 0.5, 1.0, 2.0, 5.0} x k_cl in {1, 2, 4, 8, 16, 36, 64}` at `k in {4, 8, inf}`, matching Module 4c at `beta = 1.0` to `1.42e-9` in `delta_JLMS` and `3.22e-15` in `F_Petz`.

| Regime (`beta, k_cl`) at `k -> inf` | `beta * Delta_E` | Clock `1 - eta` | `delta_JLMS_vs_II1` | `delta_JLMS_vs_bare` | Dressed `F_Petz` | Goldilocks (`<1% & >=0.99`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `(0.2, 1.0)` threshold `sqrt` edge | `0.24` | `0.01975` | `0.83%` | `1.53%` | `0.9804` | No (`F < 0.99`) |
| `(0.2, 2.0)` high-`T` Goldilocks entry | `0.24` | `0.00668` | `0.24%` | `0.52%` | `0.9934` | Yes |
| `(0.5, 8.0)` moderate-`T` Goldilocks | `0.60` | `0.00643` | `0.20%` | `0.50%` | `0.9936` | Yes |
| `(1.0, 36.0)` Module 4c benchmark | `1.20` | `0.00513` | `0.16%` | `0.40%` | `0.9949` | Yes |
| `(2.0, 64.0)` near-threshold miss | `2.40` | `0.01143` | `0.35%` | `0.89%` | `0.9887` | No (`F = 0.9887`) |
| `(5.0, 64.0)` cold strong backreaction | `6.00` | `0.06886` | `2.05%` | `5.19%` | `0.9335` | No (decohered) |

Across the 19 asymptotic points (`k_cl >= 4`, `(beta * Delta_E)^2 / (k_cl - 1) <= 0.65`), `1 - eta`, `1 - F_Petz`, and `delta_JLMS_vs_II1` collapse onto `(beta * Delta_E)^2 / (k_cl - 1)` with quadratic exponent `1.991` (`R^2 = 0.9989`), `1 - eta` prefactor `0.1236 +/- 0.0020` matching the analytical Gamma Fisher bound `1/8 = 0.125`, `1 - F_Petz` prefactor `0.1228 +/- 0.0032`, and `delta_JLMS` prefactor `0.0385 +/- 0.0011`. Requiring `1 - F_Petz <= 0.01` predicts the Goldilocks threshold `k_cl >= 1 + 12.5 * (beta * Delta_E)^2`, picking exactly `12/35` grid points at `k = 8, inf` (`10/35` at `k = 4`, where finite-`k` UV infidelity trims `(0.2, 2.0)` and `(0.5, 8.0)`).

![Stage 2 spin-1 higher-bond scaling and 2D Type II_1 Goldilocks phase diagram](figures/fig4_spin1_bond_scaling_and_jlms_phase.png)

## Lean 4.36.0 formalization and pytest verification

File [wave12_pillar4_qec_holography_theorems.lean](wave12_pillar4_qec_holography_theorems.lean) compiles cleanly with pure core `Init` (`ELAN_OFFLINE=1`, exit `0`, zero warnings, zero `sorryAx`). The six core theorems plus four concrete witnesses establish:

- `rt_cut_submodularity_implies_mmi_nonpos`: exhaustive 64-case edgewise kernel verification (`decide`) + structural list induction proving Hayden-Headrick-Maloney minimal-cut re-gluing forces `I_3 <= 0` on any weighted graph.
- `ghz_state_violates_holographic_mmi` and `ghz8_concrete_mmi_witness`: exact `I_3 = +s_0 > 0` GHZ violation (`+693147` micro-nats).
- `knill_laflamme_erasure_unitary_recovery_witness` and `concrete_kl_2x2_recovery_witness`: exact 2-branch scalar Knill-Laflamme projection recovers arbitrary `2x2` bulk states.
- `jlms_data_processing_monotonicity_gap`: additive clock and UV gap decomposition with monotonic convergence and outside-wedge separation.
- `hyperbolic_vs_spherical_boundary_capacity_bound` and `concrete_network_capacities`: `N_b = 4V - 2E_int` forces `N_b = 2V + 2 > V` on hyperbolic trees versus `N_b <= V` on closed spherical polyhedra and `N_b < V` on shrinking de Sitter caps.
- `spin1_higher_bond_capacity_and_mmi_gain` and `spin1_concrete_capacity_and_goldilocks_witness`: induction proof of `2^n < 3^n`, higher-bond RT reduction, and additive Goldilocks `delta_JLMS <= eps_goal` preservation (`3^4 = 81`, `3^6 = 729`, `10 <= 12 <= 35`).

Scope note: `knill_laflamme_erasure_unitary_recovery_witness` restricts recovery weights `w0, w1` to `{0, +-1}` over `Int`, and `jlms_data_processing_monotonicity_gap` / `spin1_higher_bond_capacity_and_mmi_gain` formalize additive integer budget/capacity inequalities; full continuous operator recovery and relative-entropy DPI are verified numerically in Modules 4a–4d.

All automated checks in [test_wave12_pillar4.py](test_wave12_pillar4.py) execute via `pytest -p no:cacheprovider -v`, checking live `G_q` (`j=1/2` and `j=1`), live `[[5,1,3]]`, `module4a/4b/4c/4d` JSONs, `module4c` parity, Lean 4 offline compilation, `pdffonts` `ArialMT`/`Arial-BoldMT` enforcement across [figures](figures/), zero NaNs, relative-only links, and zero banned tokens.
