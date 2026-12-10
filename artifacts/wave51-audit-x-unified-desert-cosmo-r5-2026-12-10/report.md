# Wave 51 Track 12 · Cross-family audit of Desert Cosmology R5

The frozen audit verdict is **AMENDED**, with an empty pending list. F0, F1, F2, F3 and F123 all retained R5 closure through the unchanged reducer. Eight Level-3 alterations also retained closure. The coupled model with the SM charm Yukawa generates operators outside the 32-quartic symmetry-limit basis. The regenerated operators and flavour effects are small at the tested central point. [Audit verdict](results/verdict.json) · [Counterfactual ledger](results/phase2_repair_sets.json)

## Custody and reducer coverage

The target was PR #100 at `b2ac9714176dbbc3a8415a0509b8a2edc3650be9`. All four forbidden ancestry probes returned exit 1. The audit froze its three gate files at `9785d32a4a8264ba712d58047893fa0f2f59635d`. The isolated target replay verified R5's own Task-0 bytes at `e4e403000f8878b0ef53674be83e5eabec42e2ce`, pytest 50/50, reproduce exit 0, Lean 46/46, mutations 46/46 and a byte-identical R5 mirror. Every legacy T/E mutation was rejected in a separate invocation of R5's unchanged reducer. In particular, E17 recomputed the embedded hash correctly and was caught by the disk ledger.

| Level-3 vector | Changed input | Closure retained |
|---|---|---|
| F01 | Doubled both Q singular values with widths and lifetimes fixed | Yes |
| F02 | Replaced the declared spread and raised the no-scattering control temperature | Yes |
| F03 | Cleared the G22 kinematic-closure flag | No |
| F04 | Claimed exact zero error for both quadratures | Yes |
| F05 | Replaced both archived horizon commit references with zero strings | Yes |
| F06 | Changed one interior on-disk Spark row with summaries fixed | No |
| F07 | Raised the fragmented wall formation temperature by a factor of ten | Yes |
| F08 | Changed the exported charm Yukawa independently of embedded evidence | Yes |
| F09 | Inserted NaN into a reported reheating trajectory point | Yes |
| F10 | Replaced the reported four-history spread with 0.95 | Yes |

F05 and F08 concern the reducer's coverage of the exported parameter card. The full replay separately checks that card's artifact digest. The test intentionally leaves the custody manifest fixed and exercises the reducer directly. See [replay](results/probe_a.json) and [individual reducer outcomes](results/tampers.json).

## Probe B · Running, vectorlike decays and flavour

The dense calculation constructs gauge generators, Weyl Yukawa tensors and quartic derivatives of the polynomial scalar potential from the field representations. Its comparison covers the eight threshold masks at one and two loops, including the full UV basis of 3 gauge, 19 real Yukawa, 32 quartic and 15 relevant coordinates. Relevant operators use external dummy-scalar legs with no propagating dummy index. The maximum absolute difference from the archived unscaled beta vectors was $8.88\times10^{-15}$. Explicit colour and colour-reduced contractions differed by at most $7.11\times10^{-15}$. The largest out-of-basis residual was $6.75\times10^{-14}$. The colour reduction exploits singlet-scalar Yukawa colour diagonality and the Casimir identity for virtual gluons. [Phase comparison](results/dense_69_state.json) · [Luo, Wang and Xiao](https://arxiv.org/pdf/hep-ph/0211440)

Above $m_t$, the independent flow uses two-loop equations for every active coordinate, a finite singlet matching correction and activation at the ordered mass thresholds. A two-variable shoot in $\ln M_D$ and $\ln M_U$ matches the three inverse gauge couplings. Below $m_t$, the same SM tensor engine fixes the electroweak matching values at $M_Z$. The independent local central shot gives $M_U=1.67887394\times10^{16}$ GeV, $\alpha_U=0.02892527$, $M_D=2.30237448\times10^8$ GeV and $M_Q=2.76284938\times10^9$ GeV, with $\min\lambda_H=0.0144361$ and a conservative quartic lower bound of $1.24999\times10^{-7}$. [Central flow](results/coupled_central.json)

The coupled Spark runs partitioned the 370 distinct offsets into five groups of 74, with three workers per run. The 125-point grid is extracted from the 343-point grid. The published masses seed the shoot. Each returned offset must have a fresh inverse-coupling residual below $10^{-10}$. The positivity calculation evaluates 96 knots in each active phase through $M_P$. It bounds quartic contractions with the complex-doublet Gram inequality and reduces them to a symmetric radial envelope. Positive definiteness of the envelope certifies five-field copositivity and a lower bound on the angular potential at each sampled scale. The bound includes all scalar orientations at each knot. It samples the scale dependence at finite spacing. [Compute plan](results/spark_shard_plan.json) · [Positivity calculation](coupled_flow.py)

| Coupled grid | Passed | $M_U$ range (GeV) | $\min\lambda_H$ | $\max y^2$ | Lowest angular bound |
|---|---:|---:|---:|---:|---:|
| $2\sigma$ | 125/125 | $1.38501\text{–}2.02656\times10^{16}$ | 0.00774541 | 0.878276 | $1.249989\times10^{-7}$ |
| $3\sigma$ | 343/343 | $1.25595\text{–}2.22313\times10^{16}$ | 0.00431066 | 0.882315 | $1.249988\times10^{-7}$ |
| Degenerate $r_{QD}=1$ | 0/27 | $5.36236\text{–}9.45753\times10^{15}$ | 0.00431066 | 0.882315 | $1.249988\times10^{-7}$ |

The complete sweep evaluated 246,048 distinct trajectory knots. The minimum five-field copositivity margin was $5.0\times10^{-7}$, and the maximum inverse-coupling residual was $3.30\times10^{-11}$. The degenerate central crossing was $7.15535\times10^{15}$ GeV, or 0.426199 of the mass-split crossing. All degenerate failures came from the $1.11\times10^{16}$ GeV unification floor. Across all 343 mass-split offsets the maximum relative deviations from the R5 archive were $2.35\times10^{-9}$ in $M_U$ and $6.75\times10^{-8}$ in $M_D$ and $M_Q$. A local solve at the $(+3,-3,-3)$ corner doubled the grid to 1,344 knots and halved the integration tolerance. Relative to the Spark value, $M_U$ changed by $6.8\times10^{-11}$, $\min\lambda_H$ by $4.9\times10^{-13}$ and the angular lower bound agreed at the stored precision. [Coupled grids and payload digests](results/spark_coupled.json) · [Coupled-grid figure](figures/spark_coupled_grid.pdf)

The five snapshots descend directly from the separate slim base `1f63a926e7cb3d70c21635b74ee96f8847aefbf9` and occupy 34,739–34,763 gzip bytes each. All five runs reported `spark-0808` and zero paid spend. The largest conservative tree peak RSS was 475,652 KiB. The 370-row pilot `3ce8ecbd-bb1e-4362-8bd0-6a8b78e52513` was stopped after timing, and the five disjoint jobs supplied the reported sweep. [Snapshot commits, experiment IDs and run IDs](results/spark_shard_plan.json)

The earlier gauge-only screen gives the following comparison at the same offsets. That projection omits Yukawa feedback and Higgs-mass response.

| Grid | Gauge-window passes | Gauge-crossing range (GeV) |
|---|---:|---:|
| $2\sigma$ | 125/125 | $1.39837\text{–}2.04540\times10^{16}$ |
| $3\sigma$ | 343/343 | $1.26817\text{–}2.24361\times10^{16}$ |
| Degenerate $r_{QD}=1$ | 0/27 | $6.56787\text{–}7.93342\times10^{15}$ |

The archived worst-knot five-field envelopes independently pass the positive-definiteness and angular positivity checks, with lower bound at least $1.27217\times10^{-7}$. [Gauge and archived envelope data](results/probe_b.json) · [Gauge-screening payload](results/spark_gauge_screening.json)

Spark experiment `f8cf1fc8-012b-456e-a7e0-6affaf6d71e9` ran as `2f4b200f-e1cf-4ecf-a023-262ae8c45f0a` from snapshot `ceed43fbfe0c8d711f4ca059606ada19bc7201a9` on the slim base `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`. Snapshot size was 16,392 gzip bytes and paid spend was zero. The decoded log payload passed SHA-256 verification.

Right-handed up alignment gives $n_{\rm stable,Q}=n_{\rm stable,D}=0$, $\tau_Q=2.39502\times10^{-18}$ s and $\tau_D=1.43701\times10^{-17}$ s. CKM-column orientation and 24 seeded complex unitary orientations preserve rank and lifetimes to heavy-limit accuracy. CKM determines a relative left-handed rotation. The R5 CKM-column prescription on $u_R$ therefore represents an extra alignment assumption. The mass-aligned point gives exactly zero tree $Z\bar u_R c_R$ in the mass matrix. The CKM-column case gives a tiny nonzero $C_1^Z=6.43\times10^{-64}\,\mathrm{GeV}^{-2}$. The tested $K^0$, $B_d$, $B_s$, $D^0$, and $R_b$ ratios remain far below unity. With R5's charged-current flavour prescription, the LL charm sum gives $x_{12}^{\rm NP}/x_{12}^{95}=1.18077\times10^{-11}$ and the comparison of $C_1$ to the numerical $C_4$ bound gives $2.02765\times10^{-9}$. The latter comparison uses distinct operators. The generation-2 doublet's left alignment determines whether the quoted CKM factors apply. [Flavour and decay data](results/decay.json)

The charm term with the SM Higgs has $U(1)_{\rm flav}$ charge $-10$ and dimension four. Its small coefficient acts as a dimensionless breaking spurion. The common $q_{L2}c_R$ loop has an off-diagonal scalar anomalous dimension proportional to $3y_c^*y_{u\Phi_2}$. The fermion determinant also generates a beta term for $(H^\dagger H)(H^\dagger\Phi_2)$ proportional to $y_c^*y_{u\Phi_2}|y_c|^2$. CKM enters as a left-handed relative rotation in the down Yukawa. The extended basis has 366 real coordinates in the full UV phase. Its evolution includes the gauge-invariant same-charge doublet interactions, complex scalar mass mixings and SM quark flavour matrices. [Spurion implementation](mv_state.py) · [Extended running and flavour](results/spurion_flow.json)

Using $y_c(m_t)\simeq 0.00423$ from one-loop QCD running, the $H$–$\Phi_2$ wavefunction coefficient has magnitude $2.24\times10^{-5}$ at matching. At $M_P$ the odd quartic magnitude is $2.91\times10^{-5}$ and the mass-mixing magnitude is $3.98\times10^{14}\,{\rm GeV}^2$. The run sets the mixed mass and odd quartic to zero when the new doublet enters. The quoted mass mixing is an evolved parameter in this prescription. It corresponds to about $6.2\times10^{-4}$ of the nominal $\Phi_2$ mass squared. The relative shifts in $M_U$, $\min\lambda_H$ and the angular lower bound are $-1.89\times10^{-7}$, $+2.96\times10^{-6}$ and $+5.16\times10^{-12}$, respectively. The enlarged angular envelope uses absolute coefficients and Young inequalities for the mixed monomials. Its lower bound stays positive at the sampled central scales.

At the heavy-doublet matching scales, diagonalization of the light Yukawas gives a maximum normalized new tree scalar FCNC contribution of $1.93\times10^{-23}$ in $D^0$. The full $5\times5$ vectorlike $Z$ diagnostic on the evolved profile gives a maximum ratio of $4.99\times10^{-24}$. These comparisons hold for the specified CKM orientation, matching prescription and central mass point. The spurions break exact closure of the symmetry-limit potential. The tested shifts do not destabilize the central trajectory or violate the evaluated FCNC bounds. [Spurion measurements](results/spurion_flow.json) · [Running mixings figure](figures/spurion_generation.pdf)

## Probe C · Reheating and off-shell kinetics

The independent log-density solve gives $T_{\rm coh}=1.62258\times10^{12}$ GeV and $T_{\rm frag}=6.12825\times10^8$ GeV using the archived equality-point bath and thermal-width inputs. Coherent Landau damping supplies approximately 99.87% of equality dissipation in the coherent regime. Broken-phase Landau damping supplies all of the immediate-fragmentation equality rate. Both on-shell channels close in all nine histories in the benchmark's single-frequency prescription. A fragmented momentum distribution and a common spectral calculation of damping, preheating and scattering would be needed to establish absolute channel normalization and absence of overlaps. The kinematic step in R5 tests a pair at the specified energy. The stress grid includes a no-threshold control.

Independent quadrature gives maximum relative errors $4.52\times10^{-10}$ against adaptive Bose integration and $2.73\times10^{-11}$ against adaptive oscillation averaging. The 24 variants and no-pair-scattering control remain above $3.06M_{\Phi_1}$ with the bath held at the benchmarked fragmented equality inputs. The broken-phase switch occurs at $3.8614\times10^8$ GeV in the fragmented history and the thermal transition at $9.7285\times10^9$ GeV in the coherent history. The computed physical-bath wall ratio is $T_{\rm ann}/T_{\rm dom}=491.90$. The corresponding fixed-bath ratio is 510.53. Both histories form before annihilation under their respective transition assumptions. These results use the phenomenological two-fluid and wall models. [Reheating and wall data](results/reheating.json)

The independent massive-threshold Boltzmann solver reproduces the R5 contact fit at $\sin\delta=0.635518$. For vacuum propagators and massless external states, a fixed-colour and fixed-weak-state scalar $s$-channel process has
$$
\sigma(s)=\frac{|y_u y_\nu|^2}{16\pi}\frac{s}{(s-M^2)^2+M^2\Gamma^2}.
$$
Integrating the massless Maxwell–Boltzmann kernel $\gamma=T/(32\pi^4)\int ds\,s^{3/2}\sigma(s)K_1(\sqrt{s}/T)$, then summing three colours, two weak components and both CP-conjugate forward reactions, gives the contact limit $18|y_u y_\nu|^2 T^8/(\pi^5M^4)$. Each crossed channel contributes one third of this in the contact limit. The explicit calculation integrates both nonresonant crossed propagators and subtracts the real intermediate state from the timelike propagator. This subtraction prevents inverse decays from counting the on-shell pole twice. The calculation retains the equilibrium $\Phi_2$ inverse-decay term and the archived single CP source. [On-shell subtraction discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC12078409/)

With fixed quark chemical potentials and $L_L=-L_R$, the massless MB susceptibilities are $4n_{\rm MB}$ for the left-handed doublet and $2n_{\rm MB}$ for the right-handed singlet in units of $\mu/T$. The coefficient multiplying the CP-summed forward reaction density is therefore $1/4+1/2=3/4$. For $\nu_R$ relaxation the CP-summed source is divided by the total two-helicity particle-plus-antiparticle equilibrium density. The R5 contact control retains R5's conventions for both quantities.

| Collision treatment | Shared phase sine | Three-generation FD contribution |
|---|---:|---:|
| R5 contact replay | 0.63552 | 0.13853 |
| Subtracted $s$-channel only, legacy multiplier | 0.76439 | 0.13858 |
| All channels, CP-normalized MB susceptibility | 0.64693 | 0.13854 |
| All channels, FD susceptibility sensitivity | 0.74577 | 0.13854 |
| All channels, legacy multiplier applied to the CP-summed rate | 1.19391 | 0.13867 |

For the CP-normalized calculation $T_{\rm dec}^{(3)}=2.02194\times10^7$ GeV. The one-generation and three-generation FD estimates are approximately 0.04618 and 0.13854, both below 0.17. Three thermal generations are an entropy-dilution envelope because the explicit interaction selects one flavour. The normalization control retains the extra factor of two and fails the baryon gate in all four histories. This loss of closure is attributable to double counting. The estimates use vacuum rates and fixed spectator chemical potentials. The FD variant changes susceptibilities only and does not implement a full finite-density scattering integral. [Kinetics and both independent integrators](results/kinetics.json)

The pendulum-action misalignment calculation gives $\Omega_a h^2=0.119994$ and $m_a=30.0555\,\mu\mathrm{eV}$. The covariant calculation solves the Einstein-frame two-field background using the running quartic and relevant parameters at $\mu=\sqrt{h^2+S^2}/\sqrt{\Omega^2}$. It differentiates the smooth running potential, parallel-transports an orthonormal frame and evolves both independent scalar modes and the tensor mode from an adiabatic subhorizon state. The mass matrix includes the covariant Hessian, field-space curvature and gravitational velocity term. At $N_*=55$ the values are $n_s=0.964896$, $r=0.0035670$, $A_s=2.07767\times10^{-9}$ and $H_*=1.47287\times10^{13}$ GeV. The vacuum scale $M_P/\xi_S$ is $7.10017\times10^{16}$ GeV and the formal field-dependent estimate is $1.26971\times10^{20}$ GeV. The latter uses the benchmark's large-field cutoff prescription. Moving the initial frequency from $k/(aH)=200$ to 300 changes the adiabatic observables by less than $10^{-5}$ relative. The computed isocurvature fractions are of order $10^{-25}$ off the symmetric valley and $10^{-72}$ in the exact valley control. At such levels the projection determines a numerical suppression bound, while an exact value would require further convergence. [Covariant mode results](results/covariant_inflation.json) · [Axion and tree-level control](results/early_cosmology.json)

## Probe D · Threshold matching and repair sets

The seven shifts use the Schwinger proper-time quartics for $g_2,f_2$, the low-energy curvature–photon coefficient for $\beta$, the vacuum-polarization moment for $c_{4\psi}$, and the image of the $Q[i]$ graviton–photon and graviton–fermion moments in the gate basis for $c_{R2F2}$ and $c_{h\psi}$. For $g_3$, the all-plus scalar-normalized amplitude has $g_3(2m)^2/G_N^2=2n_{\rm signed}/315$. The gate's physical coefficient applies a factor $M_P^2$ to that amplitude basis. The $D$ and $Q$ Dirac degrees of freedom have signed weights $-24$ and $-48$, and $S$ and the PQ radial have weight +1 each. The weak doublets each have weight +4. The electromagnetic coupling is evaluated directly from the running gauge couplings as $\alpha_{\rm EM}=g_Y^2g_2^2/[4\pi(g_Y^2+g_2^2)]$ with $g_Y^2=3g_1^2/5$. [Independent matching and payloads](results/eft_running_independent.json) · [Curvature–photon coefficients](https://arxiv.org/pdf/0812.4849) · [All-plus amplitude normalization](https://arxiv.org/pdf/2201.06602) · [$R^3$ amplitude convention](https://arxiv.org/pdf/2103.12728)

The angular integrals give $1/6400$ for the D left kernel, $7/38400$ for the Q right kernel and $1/9600+1/4800=1/3200$ for the singlet. The flavour-aligned $\Phi_{1,2}$ top vertices vanish. On charm the $\Phi_2$ contribution is $5.09\times10^{-96}\,{\rm GeV}^{-8}$ in the gate convention. The calculation keeps the pinned CINF and W47 boundary coefficients. The pinned AMD-01 bounds digest `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1` was verified. The independent central and original-mass-anchor runs each give 72/72 admissible payloads in the two normalizations and 8/8 expected negative outcomes. [Independent shots at the original threshold masses](results/eft_running_target_anchors.json)

| Channel | Independent central $1\times$ sum | Unit |
|---|---:|---|
| $g_2$ | $2.42309\times10^{-39}$ | $\mathrm{GeV}^{-4}$ |
| $f_2$ | $1.35128\times10^{-39}$ | $\mathrm{GeV}^{-4}$ |
| $\beta$ | $-1.91304\times10^{-24}$ | $\mathrm{GeV}^{-2}$ |
| $g_3$ | $-1.07105\times10^{-58}$ | $\mathrm{GeV}^{-4}$ |
| $c_{R2F2}$ | $3.60118\times10^{-94}$ | $\mathrm{GeV}^{-8}$ |
| $c_{4\psi}$ | $5.19519\times10^{-40}$ | $\mathrm{GeV}^{-4}$ |
| $c_{h\psi}$ | $5.62726\times10^{-103}$ | $\mathrm{GeV}^{-8}$ |

| Set | Substitution in an isolated target checkout | R5 reducer outcome |
|---|---|---|
| F0 | Pinned evidence | Closure |
| F1 | Coupled Spark RGE, VL mass basis, widths and FCNCs | Closure |
| F2 | Reheated and wall histories, off-shell washout and decoupling, inflation and axion | Closure |
| F3 | Independent running and all seven one-loop shifts at the original mass anchors | Closure |
| F123 | Joint replacement with freshly matched Spark threshold inputs | Closure |
| F2 normalization control | CP sum with the legacy factor of two | Obstructed, R3 false in all histories |

The reducer was byte-identical for every child invocation, with SHA-256 `d1461851a960232d5fc61a582c7dfadbd360597f530308074d5c433c6f353df6`. Every physical repair returned `UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE` with all four pillars true. F1 reanchors the original EFT kernels to the shifted heavy masses. F3 integrates the independent running at the original masses so the EFT-only replacement holds the RGE benchmark fixed. F123 evaluates the independent EFT and collision calculation at the coupled Spark thresholds. It gives $\sin\delta=0.64693273$ across the four kinetic histories, $T_{\rm dec}^{(3)}=2.02193515\times10^7$ GeV and $\Delta N_{\rm eff}^{(3)}=0.13853800$. The fresh Spark matching scores give 72/72 admissible payloads and 8/8 expected controls.

F2 and F123 replace the nine equality records, wall temperatures and 24-variant temperature sweep under the fixed equality-bath prescription. They then reintegrate the kinetic histories at the substituted temperatures. In F2 the 24 variants and the no-scattering control change the fragmented baryon prediction by at most $6.05\times10^{-12}$ relative in this calculation. The spurion-extended central profile quantifies the symmetry-limit qualification, using a field content beyond the 69-coordinate schema. The control ledger includes the legacy-rate normalization test. [Repair and control outcomes](results/repair_sets.json) · [Phase 2 matching and kinetic diagnostics](results/phase2_repair_sets.json)

## Reproduction and figure notes

Run `python3 -B -m pytest -W error -p no:cacheprovider` and `python3 -B reproduce.py --check` from the audit lane or its mirror. A detached mirror can use `--repo` to identify the Git history holding the pins. Verification reruns the isolated target checks, every tamper and repair subprocess, the dense comparisons, the gauge projection, the threshold matching and the Lean certificate. It also reconstructs the original Spark payloads for digest verification and checks the central inflation and spurion diagnostics. A separate `python3 -B rebuild_central.py` integrates the central, enlarged-flavour and inflation trajectories again. The certificate covers discrete arithmetic, coefficient normalization and phase inequalities. Lean 4.36.0 reports 22 theorems, 22/22 live mutations rejected, zero imports, zero sorry, zero warnings and the axioms `Quot.sound` and `propext`. [Lean verification](results/lean.json)

The publication figures use embedded Arial in PDF and 300 dpi PNG. The figures show deterministic calculations. The gauge figure overlays threshold grids whose Higgs offsets are degenerate in the projection. The coupled-grid figure shows medians and full ranges over the top- and Higgs-mass offsets at each strong-coupling input. A small horizontal displacement distinguishes the mass-split and degenerate results. [Figure data](figures/figure_data.json)
