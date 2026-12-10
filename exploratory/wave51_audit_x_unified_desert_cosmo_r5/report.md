# Wave 51 Track 12 · Cross-family audit of Desert Cosmology R5

All five tested counterfactual payloads retained R5 closure. Eight Level-3 alterations also retained closure. The latter are evidence-integrity findings. The frozen audit returns an incomplete status because the full 69-state independent rebuild, coupled Spark sweep, and several full-physics rederivations remain open. The audit established no physical refutation.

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

The independent Weyl/complex-scalar Casimir calculation reproduced the three gauge betas at one and two loops, including the Yukawa traces, across all eight archived phases. The maximum absolute difference was $2.22\times10^{-16}$ in the unscaled beta coefficients. The independent CPU calculation on `spark-0808` integrated the two-loop gauge–gauge projection and shot for a simultaneous crossing. The central $M_U$ was $1.69477\times10^{16}$ GeV.

| Grid | Gauge-window passes | Gauge-crossing range (GeV) |
|---|---:|---:|
| $2\sigma$ | 125/125 | $1.39837\text{–}2.04540\times10^{16}$ |
| $3\sigma$ | 343/343 | $1.26817\text{–}2.24361\times10^{16}$ |
| Degenerate $r_{QD}=1$ | 0/27 | $6.56787\text{–}7.93342\times10^{15}$ |

The smaller grid is a subset of the larger grid. The sweep drops gauge–Yukawa terms from evolution and has no Higgs-mass response. The archived worst-knot five-field envelopes independently pass the positive-definiteness and angular positivity checks, with lower bound at least $1.27217\times10^{-7}$. For the original trajectories themselves the archived extrema are $\min\lambda_H=0.00431066$ and $\max y^2=0.882315$. These replay and screening calculations leave the independent full 69-state trajectories and angular certification at every knot pending. [Gauge and envelope data](results/probe_b.json) · [Spark payload and custody](results/spark_gauge_screening.json) · [Luo, Wang and Xiao](https://arxiv.org/pdf/hep-ph/0211440)

Spark experiment `f8cf1fc8-012b-456e-a7e0-6affaf6d71e9` ran as `2f4b200f-e1cf-4ecf-a023-262ae8c45f0a` from snapshot `ceed43fbfe0c8d711f4ca059606ada19bc7201a9` on the slim base `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`. Snapshot size was 16,392 gzip bytes and paid spend was zero. The decoded log payload passed SHA-256 verification.

Right-handed up alignment gives $n_{\rm stable,Q}=n_{\rm stable,D}=0$, $\tau_Q=2.39502\times10^{-18}$ s and $\tau_D=1.43701\times10^{-17}$ s. CKM-column orientation and 24 seeded complex unitary orientations preserve rank and lifetimes to heavy-limit accuracy. CKM determines a relative left-handed rotation. The R5 CKM-column prescription on $u_R$ therefore represents an extra alignment assumption. The mass-aligned point gives exactly zero tree $Z\bar u_R c_R$ in the mass matrix. The CKM-column case gives a tiny nonzero $C_1^Z=6.43\times10^{-64}\,\mathrm{GeV}^{-2}$. The tested $K^0$, $B_d$, $B_s$, $D^0$, and $R_b$ ratios remain far below unity. With R5's charged-current flavour prescription, the LL charm sum gives $x_{12}^{\rm NP}/x_{12}^{95}=1.18077\times10^{-11}$ and the comparison of $C_1$ to the numerical $C_4$ bound gives $2.02765\times10^{-9}$. The latter comparison uses distinct operators. The generation-2 doublet's left alignment determines whether the quoted CKM factors apply. [Flavour and decay data](results/decay.json)

The charm term with the SM Higgs has $U(1)_{\rm flav}$ charge $-10$. It is dimension four. For nonzero charm Yukawa, the common $q_{L2}c_R$ loop has a nonzero off-diagonal scalar wavefunction coefficient proportional to $3y_c^*y_{u\Phi_2}$. The fermion determinant also contains an odd quartic proportional to $y_c^*y_{u\Phi_2}|y_c|^2$, with nonzero beta for $(H^\dagger H)(H^\dagger\Phi_2)$ in that field basis. These effects generate mixing and additional operators, or equivalent rotated Yukawa and scalar couplings. CKM misalignment in the SM down Yukawa supplies additional flavour spurions. This qualifies exact 32-quartic closure as a symmetry-limit statement. The rank test verifies robustness to unitary orientation. It leaves a complete spurion-extended RGE and FCNC propagation open.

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

The pendulum-action misalignment calculation gives $\Omega_a h^2=0.119994$ and $m_a=30.0555\,\mu\mathrm{eV}$. The tree-level singlet-valley inflation check gives $n_s=0.96498$, $r=0.003515$ and $A_s=1.9901\times10^{-9}$. A full running covariant two-field Mukhanov–Sasaki rebuild remains pending. [Inflation and axion data](results/early_cosmology.json)

## Probe D · Threshold matching and repair sets

The angular integrals give $1/6400$ for the D left kernel, $7/38400$ for the Q right kernel and $1/9600+1/4800=1/3200$ for the singlet. The flavour-aligned $\Phi_{1,2}$ vertices vanish on the top probe. The charm diagnostic gives a nonzero $\Phi_2$ shift. All seven inter-channel reconstructed threshold shifts agree to $9.70\times10^{-12}$ relative or better, using archived chiral threshold Yukawas and inferring the charged thresholds' $\alpha_{\rm EM}$ from $\beta$. This checks the moment and matching relations within the target convention. It leaves running threshold couplings and the curved-space matching coefficients independently underived. The pinned AMD-01 bounds digest `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1` was verified. All 72 payloads were admissible in the live scorer and all eight controls reproduced their native exclusion status. [Threshold terms and AMD-01 scores](results/eft.json)

| Set | Substitution in an isolated target checkout | R5 reducer outcome |
|---|---|---|
| F0 | Pinned evidence | Closure |
| F1 | VL mass basis, physical widths and charm matching | Closure |
| F2 | CP-normalized off-shell washout | Closure |
| F3 | Independent moments with the archived threshold inputs | Closure |
| F123 | All substitutions above | Closure |
| F2 + transfer | Also updated decoupling temperature and FD ceiling | Closure |
| F123 + transfer | Combined set with the same transfer | Closure |
| F2 normalization control | CP sum with the legacy factor of two | Obstructed, R3 false in all histories |

The reducer was byte-identical for every child invocation. F1 and the combined set retain the archived coupled RGE. F3 and the combined set retain threshold input dependencies. These scopes are encoded in the [repair ledger](results/repair_sets.json) and the [frozen audit outcome](results/verdict.json).

## Reproduction and figure notes

Run `python3 -B -m pytest -W error -p no:cacheprovider` and `python3 -B reproduce.py --check` from the audit lane or its mirror. A detached mirror can use `--repo` to identify the Git history holding the pins. Reproduction reruns the isolated target checks, all tamper and repair subprocesses, the local scientific calculations and the Lean certificate. It validates the tracked Spark payload and reruns the same gauge projection locally. The audit Lean certificate covers the discrete arithmetic and phase inequalities, with 16/16 live mutations rejected, zero imports, zero sorry and zero warnings. [Lean verification](results/lean.json)

The three publication figures use embedded Arial in PDF and 300 dpi PNG. Figure data are available in [figure_data.json](figures/figure_data.json). The gauge figure overlays threshold grids whose Higgs offsets are degenerate in the projection. The remaining figures show deterministic calculations at a single benchmark with no statistical interval.
