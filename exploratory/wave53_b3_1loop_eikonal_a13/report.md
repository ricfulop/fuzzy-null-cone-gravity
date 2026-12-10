# Wave 53 Boundary 3 | One-loop cut scope, regulator sensitivity, and crossover

**`BOUNDARY3_PARTIALLY_SCOPED`**. The available Born amplitudes fix a projected forward elastic cut. The symmetric scalar-box ansatz still has contractivity failures, and phase advances persist after replacing its absorptive contribution with the projected Gram control. A physical crossed discontinuity, complete inelastic state sum, and dispersive matching remain undetermined. The conclusions apply to the specified smeared model, regulators, and numerical grids. [Frozen design](design_gate.json) · [Verdict](results/verdict.json)

## B3a. Available cut and limits of one-loop reconstruction

The archived Wave 49 implementation builds four-point diagonal amplitudes and a three-state transition block from a $C^\infty$ Friedrichs bump on $[1,2.5]$. The tree phase carries the prescribed boundary value of the spectral cut. At $(α,M/M_P,b/R_s)=(1000,\sqrt{0.4},1)$, its largest absolute imaginary component is 1.715176096378129. This is a boundary value of the specified model. A closed real Born approximation requires a further choice of the asymptotic state space and the coupling order of the spectral channels. [Phase source](phase_source/cinf_kernel.py) · [Anchor diagnostics](results/summary.json)

For the Hermitian projection $H=\operatorname{Re}δ_0$ in the registered real channel basis, the leading transverse two-body cut yields $2\operatorname{Im} T_1=T_0T_0^\dagger$, with $T_0=2H$. Hence the phase-normalized absorptive iteration is $iH^2$. In the three-state block, transitions out of a single retained basis state enter its diagonal inclusive cut as the off-diagonal square sum. When retaining the whole block, those transitions are already inside $H^2$. The smallest sampled Gram eigenvalue was $4.925070892347788\times10^{-18}$. The largest single-state transition contribution was $9.722619552338571\times10^{-8}$. Full phase space and the crossed channel also require the physical on-shell couplings and projectors of the intermediate states, including those represented by the smeared spectral cut. The archived bump specifies a spectral weight and sampled four-point residues. It leaves those data and the dispersive subtraction conditions incomplete. [Born Gram and anchor implementation](cuts.py)

Di Vecchia et al. distinguish classical $δ_1$ from the one-loop quantum prefactor $1+2iΔ_1$. Their Eq. (2.39) includes inelastic **two-particle** channels at one loop. In the power counting of that calculation the extra radiative $2\to3$ contribution first enters at two loops. The massless GR classical 2PM limit used here is zero. Taking that limit fixes no finite loop matching datum for the smeared model. If a nonzero order-one imaginary coefficient persists in a closed asymptotic block whose first production probability is order two, the optical identity fails at order one. The pure-Init certificate checks the coefficient mismatch conditional on those premises. The physical spectral channels can change the premises. [Eikonal paper, Eqs. (2.23), (2.30), (2.39)–(2.41)](https://arxiv.org/pdf/2104.03256) · [Lean certificate](lean/Wave53B3Eikonal.lean)

A separate full-angle projection performed the right-hand two-body sewing in the archived partial-wave normalization. With $S_J=I+2i(xA_J+x^2B_J)$ and $x=(M/M_P)^2$, the available states contribute $A_J^\dagger A_J$ to $\operatorname{Im}B_J$. This calculation keeps the registered tree phases and covers $2J\le12$ at all 11 anchor energies. The Gram minimum is $9.909519086662927\times10^{-8}$. The toy loop's $\operatorname{Im}B_J-A_J^\dagger A_J$ has a negative eigenvalue beyond the two-mesh difference in **188 of 517** blocks. The worst is $-238667.0814186125$ at $α=1000,2J=2$ in the equal-helicity graviton–photon channel, with difference estimate $9.549694368615746\times10^{-10}$. This mismatch survives full-angle numerical projection of the available channels. It constrains the toy-loop interpretation with the registered normalization. [Angular sewing code](angular_cut.py) · [Angular cut payload](results/angular_cut.json)

At fixed $t$, a formal crossing-even dispersion is built in $ν=(s-u)/2$ from the discontinuity above the physical right-hand threshold and its crossed image. For one subtraction the kernel is $2ν^2/[πν'(ν'^2-ν^2)]$ integrated against the right-hand imaginary part. Additional subtractions are needed if the integral grows too quickly, and the subtraction functions are real input. The sum of scalar functions used below does not supply the physical discontinuity. In particular, an elastic-only cut fixes a contribution to absorption wherever its intermediate states exist. It leaves triangle matching and the missing channel contributions to the dispersion integral unspecified.

### A3, A4, and A5 at the 220 anchors

The logarithmic composite Gauss–Legendre rules used 1,344 and 5,088 nodes, with respective spectral orders 16 and 32. The two center-phase evaluations agreed to the archived scaled $10^{-6}$ tolerance at **212 of 220** anchors. Delay sign uses the fine centered energy stencil at fixed impact parameter plus the absolute coarse-to-fine difference. The exponent estimates use the real phase derivative for each scalar channel and the lowest real derivative eigenvalue in the coupled block. The prefactor estimates use the Hermitian part of $-iS^{-1}∂_ES/2$ for the coupled block and the half-argument derivative for the scalars. This generator defines a finite diagnostic on a nonunitary $S$. The log squared norm is $\ln\lVert S\rVert_2^2$, which keeps values finite on strongly amplified toy rows.

| Calculation | Negative delays | Of the 52 archived advances | Squared-norm excess > $10^{-9}$ | Excess at $α=1000$ | Reference delay in $M_P^{-1}$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Planar $s,t$ term, iteration-subtracted exponent | 108 | 52 | 80 | 16/16 | −2149600.4235735163 |
| Symmetric toy box, iteration-subtracted exponent | 52 | 52 | 60 | 16/16 | −517.5132220079994 |
| Symmetric toy box, quantum prefactor | 16 | 12 | 72 | 16/16 | +19.726150830632207 |
| Projected Born Gram with toy real remainder | 52 | 52 | 0 | 0/16 | −517.5132220079994 |
| Inherited Wave 50 exponent with 3PM control | 52 | 52 | 60 | 16/16 | −516.8752319574359 |

**A3.** The minimum delay upper estimate at the reference anchor changes sign in the prefactor form, but 12 of the 52 inherited advances remain and four other resolved anchors become negative. Its worst delay upper estimate is −2.0533018668733236 at $α=0.5,M/M_P=\sqrt{0.4},b/R_s=10$. The Gram control uses a Hermitian phase that exponentiates its available elastic iteration and keeps the toy real remainder. It retains all 52 advances.

**A4.** The relative difference $\lvert\operatorname{Re}R-δ_{1,\mathrm{W49}}\rvert/\lvertδ_{1,\mathrm{W49}}\rvert$ spans **1.2142396719228177 to 6317845.7047792** across the resolved diagonal entries. The complete symmetric toy algebra already appears in Wave 50 as $B_sB_t+B_sB_u+B_tB_u$. In the planar control we retain only $B_sB_t$ with the original normalization, and in the symmetric control we retain all three terms. These products specify a crossed scalar **ansatz** and the calculation assigns no loop-integral triangle coefficient to them. In particular, the quantum prefactor does not turn the scalar Stieltjes products into the physical dispersive amplitude.

**A5.** At the reference anchor, the minimum scaled $\operatorname{Im}R$ is **−0.9689695036594012**, with minimum −0.9745836624873571 across the resolved sample. The symmetric prefactor gives $\ln\lVert S\rVert_2^2=15.642499072580229$ at the reference point, or $\lVert S\rVert_2=2493.018579816261$. The log squared norm is 152346.11391528728 in the symmetric exponent. At the reference anchor the finite resummation is a strong extrapolation of the toy scalar kernel. Exactly nonamplifying exponentiation in the Gram control follows from Hermiticity of its input phase. It establishes the retained-block cut normalization and sign and leaves the dressed spectral absorption and the full optical balance open. [Anchor payload](results/cuts.json) · [Numerical summary](results/summary.json) · [Wave 50 audit](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/5687dc29cd4e69748a14efe7f4fa9e0e227b1315/exploratory/wave50_audit_x_cinf_eikonal_3pm/report.md)

![Negative-delay and norm-excess counts on the 212 resolved anchors](figures/cut_conventions.png)

The bars count deterministic finite-grid witnesses. The delay criterion uses the centered-stencil difference and the norm criterion uses a fixed $10^{-9}$ bound. [Vector PDF](figures/cut_conventions.pdf)

## B3b. A7 with and without the universal Shapiro term

The regulated inherited Wave 49 phase was evaluated on 325 collision abscissas, 5 masses, 64 impact ratios and 17 log-spaced regulators, with additional spacing 0.01 inside the spectral bump. One five-mass cell was excluded because the stencil crosses the regulated $s$-channel pole. The same phase was evaluated after removing $G_N E^2 K_0(\mu b)$. At fixed $b$ this subtracts the exact $2G_N E K_0(\mu b)$ contribution from the energy derivative. Retaining the inherited finite-size and analytic terms lets the comparison trace the effect of the universal term. The subtracted delay here uses that specific four-dimensional IR convention.

Across **27,620 mass cells**, the full phase has **200** resolved negative cells and the subtracted phase has **25,920**. At $\mu^2/M^2=10^{-12}$, the corresponding counts are **0/1,625** and **1,525/1,625**. The full phase first has resolved negatives at sampled $\mu^2/M^2=3.162277660168379\times10^{-6}$, where 14 cells in $α\in[2.01,2.13]$ have negative upper estimates. At $10^{-4}$, 82 cells have negative upper estimates, in $α\in[1.82,2.23]$. The worst full value is −0.1420141428893087 at $(α,M/M_P,b/R_s)=(2.08,\sqrt{0.4},10)$. The worst subtracted value is −2.310727178537089 at $(1000,0.45,1)$. This answers where the inherited positive delays rely on the universal term on the sampled grid. [Cell data](results/shapiro.json) · [Sign and phase summaries](results/summary.json)

The Spark follow-up refined **606** robust sign-change brackets. There are 14 full-phase energy crossings, 82 full-phase regulator crossings and 510 Shapiro-subtracted energy crossings, with no subtracted regulator crossings bracketed on this grid. The lowest sampled full-phase regulator crossing in the bump is $\mu^2/M^2=1.991875949753368\times10^{-6}$ at $α=2.07,M/M_P=\sqrt{0.4},b/R_s=10$. The two finite-difference envelope crossings bound it by $[1.991830247690707,1.9919216528462873]\times10^{-6}$. At $\mu^2/M^2=10^{-4}$ on the same mass rung, the full-phase energy zeros bracket the negative window between $α=1.8178225189261852$ and $2.2315548638972604$. These roots use the discrete minimum over the retained channels and impact samples. Their envelopes estimate finite-difference sensitivity. [Refined contour roots](results/contour.json)

![The Shapiro term moves the minimum delay through zero in the bump region](figures/shapiro_sign_map.png)

The panels show the heaviest rung. The color scale encodes upper delay estimates over channels and impact samples. The line marks the sampled sign boundary. [Vector PDF](figures/shapiro_sign_map.pdf)

## B3c. A13 species root and resummed threshold

The extended Wave 50 optical root falls from $5.3000631154022765\times10^{17}$ GeV at $α=10.5$ to $2.876039837024489\times10^{15}$ GeV at $α=10^4$. Its mass curve crosses $\Lambda_{\rm sp}(411)=3.9890272957338536\times10^{16}$ GeV at $α=124.83060149686438$, $M_U=1.6789\times10^{16}$ GeV at $α=453.4550865580281$, and the pinned unresummed mass at $α=1000.4999999929881$. The two-level rerun reproduces the pinned mass $1.049222423721927\times10^{16}$ GeV to relative error $5.81\times10^{-12}$, corresponding to collision energy $0.13627398046210254\,M_P$. That mass is 0.6249463480385532 of $M_U$ and 0.2630271356739121 of $\Lambda_{\rm sp}(411)$. The lower and upper level cutoffs follow the archived values where available and use $\lceil α\rceil$ and $2\lceil α\rceil$ elsewhere. Their largest relative root shift is 3.938519862546871% at $α=21.895133042182355$. The numerical roots and their crossing precision are conditional on this truncation rule.

The inherited Wave 51 diagnostic uses $2\max_h|δ_h|$ at $b=5/\sqrt{s}$ with the earlier phase model. It carries the calibrated W49 quantum term and 3PM term into the A13 comparison. The 128- and 256-node threshold energies differ by at most $1.81\times10^{-14}$ relative.

| $2\max_h|δ_h|$ | W292 crossing $α$ | W292 crossing $E/M_P$ | W411 crossing $α$ | W411 crossing $E/M_P$ |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | 26.132395978416216 | 0.09933972189473611 | 36.86956511905654 | 0.09945757066018417 |
| 0.1 | 265.63100496848193 | 0.3167179716028598 | 374.6954529426747 | 0.31706116486360375 |
| 0.5 | 1340.7730913374141 | 0.7115590839104052 | 1890.5560859905893 | 0.712194511335691 |
| 1 | 2691.07918843153 | 1.008083632486541 | 3794.048459960423 | 1.0089166200315423 |
| 2 | 5399.880388790611 | 1.4279907513761807 | 7612.196883838637 | 1.4290875827657892 |

At the pinned optical collision energy the eikonal threshold that flips the order is **0.01873338566618471** for W292 and **0.018686033550867415** for W411. The threshold 0.01 puts the eikonal boundary below that collision energy. All four higher tested thresholds put it above. The optical collision-energy curve crosses the threshold-0.1 boundary at $α=54.0017002817097$ for W292 and $α=53.97981762846631$ for W411. No other crossing was bracketed in the sampled horizon interval. The mass-equivalent eikonal curve is $E_*/\sqrt{α}$ for a fixed calibration energy $E_*$. For the threshold 1 boundary its crossing with $\Lambda_{\rm sp}(411)$ is $α=3787.786117963557$ for W292 and $3794.048459960423$ for W411. Its crossings with $M_U$ and the pinned unresummed mass lie beyond $10^4$ for both calibrations. The result tables give the reference crossings at all five thresholds. [A13 result packet](results/species.json)

![Species mass root and resummed eikonal threshold in their respective variables](figures/species_and_eikonal.png)

The left panel shows the mass root versus the horizon. The right panel shows the phase diagnostic versus the collision variable at each fixed calibration mass. The differences between 128 and 256 nodes are smaller than the plot resolution. [Vector PDF](figures/species_and_eikonal.pdf)

### Width-one real-contour disk quadrature

The direct central-gauge KLT disk amplitude was evaluated at 112-digit precision for the five Wave 51 sectors at $(t_1,t_2)=(-0.4,-0.3)$. We compared Gauss–Legendre panels of order 16 with two order-16 half panels, refining where their differences contributed most to the error. The relative drift below sums magnitudes of the individual panel differences before normalizing by the final integrated amplitude, so cancellation between panel errors cannot make this particular estimate artificially small. The smooth displaced path peaks at imaginary tension $-0.15$. The two fixed samples $T=2$ and $T=2-0.15i$ are separate evaluations.

| $S$ | Real mesh | Max real drift | Displaced mesh | Max displaced drift | Max relative complex contour difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 384 → 768 | $1.58930435552048\times10^{-11}$ | 160 → 320 | $3.4700997994909404\times10^{-12}$ | $8.773222394074746\times10^{-17}$ |
| 100 | 544 → 1088 | $3.4916893928562114\times10^{-11}$ | 128 → 256 | $3.04167106353551\times10^{-11}$ | $2.2707673738013416\times10^{-14}$ |
| 250 | 1360 → 2720 | $6.547020193353552\times10^{-11}$ | 144 → 288 | $3.0400993436869297\times10^{-12}$ | $3.71743538666243\times10^{-15}$ |
| 625 | 3504 → 7008 | $5.636771287963493\times10^{-11}$ | 128 → 256 | $7.334586375832963\times10^{-11}$ | $2.0968340263858359\times10^{-13}$ |

Both contours pass strict $10^{-10}$ mesh convergence at all four energies. In this setup the 12-to-24 node real-contour jump was an underresolution effect. The real and displaced complex integrals agree within the measured drift. The numerical agreement has finite-energy, finite-transfer scope.

| Prescription | $[64,100]$ secants above 2 | $[100,250]$ | $[250,625]$ | Largest secant |
| --- | ---: | ---: | ---: | ---: |
| Integrated real | 5/5 | 5/5 | 2/5 | 6.5702561972721805 |
| Integrated displaced | 5/5 | 5/5 | 2/5 | 6.570256197272163 |
| Fixed $T=2$ | 0/5 | 5/5 | 5/5 | 2.8509946515644353 |
| Fixed $T=2-0.15i$ | 5/5 | 5/5 | 2/5 | 4.1255359800664335 |

On the last interval all four prescriptions exceed 2 in the graviton–photon and graviton–fermion pair sectors. The fixed real sample also overshoots in the five-graviton, central-photon, and central-fermion sectors. On the first interval the five fixed-real secants stay below 2 while all five displaced fixed secants exceed 2. The middle interval overshoots for all sampled sectors in all prescriptions. The integrated overshoots are contour-independent at this precision, including the large first-interval values. These are finite-interval secants and do not identify the asymptotic Regge power. The packet retains every complex amplitude and the summary classifies all overshoots by sector, interval and prescription. [Disk payload](results/disk.json) · [Secants and classification](results/summary.json)

![Fixed-tension secants differ while integrated real and displaced secants agree](figures/disk_contours.png)

Solid circles denote real tension and dashed squares denote displaced tension. On the integrated panel their curves overlap within the numerical resolution. The dotted line marks secant 2. [Vector PDF](figures/disk_contours.pdf)

## Custody and formal replay

Task 0 froze the design, verdict reducer, and gate tests at commit `caa00e1c5ccc16c8ef2bcecbbe4c229f6e1486a6`. The research branch starts directly from the fetched `5687dc29cd4e69748a14efe7f4fa9e0e227b1315`. Separate compute snapshots have the slim base as their parent. The initial A13 attempt spent 14m39s in the inherited negative-argument polygamma recurrence and was cancelled without a numerical payload. The retry uses algebraically equivalent digamma and Hurwitz-zeta differences and batches the Taylor coefficients. Eight local probes through $x=9999.123$ agreed at scaled final-kernel error $6.46\times10^{-27}$. The small ordinal differences in coefficient arithmetic are included in the branch's replay test. The delivery commit and its tracked mirror contain the scoped files.

Lean 4.36.0 completed the strict check with 0 imports, 0 sorry, 0 warnings and an empty axiom dependency list on each of **36** theorems. Each mutated statement elaborated and had an independently checked counterexample. All 36 original proofs failed on their altered statement. The proofs check finite algebra and normalization conditions. The physical amplitudes and quadrature are numerical and analytic claims with their own assumptions. [Proof source](lean/Wave53B3Eikonal.lean) · [Live replay record](results/lean.json)

Read-only declaration cross-references include Mathlib's [ordered-ring multiplication conditions](https://github.com/leanprover-community/mathlib4/blob/4ff82958b7858075a295783dd7afde928a214438/Mathlib/Algebra/Order/Ring/Defs.lean#L91), Wave 49's [PM scaling arithmetic](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/b2ac9714176dbbc3a8415a0509b8a2edc3650be9/exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean#L36), and Wave 25's [optical flux phase-space factor](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/b2ac9714176dbbc3a8415a0509b8a2edc3650be9/exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean#L221). The certificate uses pure Init and used zero hosted verified-block writes.

### Spark receipts

| Workload | Experiment ID | Run ID | Snapshot | Archive bytes | Peak summed RSS bytes |
| --- | --- | --- | --- | ---: | ---: |
| Cuts and IR | `5360d599-a8b5-4ae4-9865-9a6b8492d93d` | `da51553f-19b8-4067-97fb-c22371ce2361` | `5e62527421fa3ac380bd26e20ee836fb37c1b4b0` | 40254 | 460087296 |
| A13 and disk | `b39c3f9b-cea6-429a-ae39-04417713c262` | `ca9eb71e-0afd-4920-8478-8603336cd035` | `700ded83b2402b79379a1508ac47726e3f95ceff` | 47850 | 224190464 |
| Angular cut and sign roots | `7d091f85-7024-41cb-8865-4e1cc8f91afa` | `4735b3b5-cea0-4410-b0fb-e81221752476` | `2414ecfce31f84c5d32059ce297c348c6aadac62` | 44214 | 535523328 |

Each completed run used the authorized Spark host, at most three CPU workers, two BLAS and OpenMP threads, and zero paid spend. Per-chunk, compressed, uncompressed and raw-log SHA-256 evidence is recorded in the [cuts and IR receipt](results/run_cuts_and_ir.json), [A13 and disk receipt](results/run_species_and_disk.json), and [angular cut and sign-root receipt](results/run_contour.json).
