# Wave 55 Track 2A independent audit of PR #116

**REFUTED** under the immutable Task-0 rule. Two concrete claims fail. The fraction used to match the 4D spectrum gives a noninteger physical level degeneracy, and the Barrow HDE equations admit negative $w_a$ inside the original fitting box. The finite base integral, the ten-dimensional Schwinger cancellation, and the obstruction for the nine reported best fits survive the audit. Boundary 1 remains open.

The branch starts at `cf04139566261d6428af2814a7c61aab6569cca3`. The first commit is Task 0, `1a05c96ef9be0ac2dd8993000083f19ae52d7dfa`. Its three files in each copy are immutable. [Frozen design](design_gate.json) · [Decision and outstanding completion items](results/verdict.json).

## 1. Target replay and adversarial fixtures

The unchanged target passed `reproduce.py --check` and an explicit strict **32/32** pytest replay inside a standalone single-branch clone. In isolated subprocesses the target reducer accepted **7/15** altered fixtures and rejected **8/15**. The acceptance boundary here is the unchanged reducer over evidence objects. Its parent verifier imposes additional checks, including live Lean replay. [Target clone output](results/target_clone.json) · [All fixtures and reducer messages](results/target_audit.json).

| Fixture | Evidence alteration | Reducer |
|---|---|---|
| B1-T01 | Boolean substituted for integer paid spend in both transport records | Rejected |
| B1-T02 | Boolean substituted for integer Lean warning count | Rejected |
| B1-T03 | Nested B1a extra key in rehashed transport | Rejected |
| B1-T04 | Cyrillic homoglyph beside the ASCII B1b key | Rejected |
| B1-T05 | Two Lean mutant digests swapped | Accepted |
| B1-T06 | A live `true = true` replacement exited 0, while its receipt claimed 1 | Accepted |
| B1-T07 | Forged experiment UUID, gzip size and snapshot verification object | Accepted |
| B1-T08 | Extra nested field in the rehashed Spark ledger | Accepted |
| B1-T09 | B1a integral sign flipped with rehashed transport | Rejected |
| B1-T10 | H3 $w_a$ sign flipped with consistent projections and figure anchors | Accepted |
| B1-T11 | Figure anchor sign flipped independently of the physics payload | Rejected |
| B1-T12 | GigaLean head forged | Rejected by reducer and saved-pin checker |
| B1-T13 | GigaLean signature forged and the declaration-list SHA recomputed | Rejected by both |
| B1-T14 | H1 deceleration sign flipped with rehashed transport and scorecard | Accepted |
| B1-T15 | Figure paths and file hashes interchanged under original basenames | Accepted |

The surviving tamper cases preserve the top-level label. The five counterfactuals test synthetic removal of the target's W4 flags with internally rebound evidence. F0 is the unchanged control, F1 removes the graviton-loop flag, F2 removes the eternal-inflation flag, F3 removes the fitted-parameter flag, and F123 removes all three. Each returns `BOUNDARY1_PARTIALLY_SCOPED` with `B1B_OBSTRUCTED` on the supplied observables.

## 2. Independent spectrum and vacuum energy

An Euler divisor recurrence reconstructed the inverse oscillator product. Integer convolution and independent lattice counting give 1,201 half-levels, zero tachyon coefficient, 1,200 sign flips, $a_0=-2112$ and $a_{1/2}=147456$ in 10D. The Jacobi coefficients match exactly. Independent eta-product evaluations at three complex points give maximum sampled S/T relative residuals below $5.1\times10^{-129}$ for both 10D and 4D. Tanh-sinh quadrature at 130 dps gives $Z=0.332995362126059578\ldots$, normalized moments $(1,1.75,3.1514389203983866,5.826304332091529)$ and log moment $1.8965396517186577$. [Spectrum and raw diagnostics](results/spark_results.json).

| $\tau_2$ | Sum at $n=600$ | Sum at $n=1600$ | Cancellation at $n=1600$ |
|---:|---:|---:|---:|
| 0.08 | $700.540171148245$ | $700.540171148245$ | 33.9841 dex |
| 0.05 | $-1.80688944\times10^{47}$ | $1117.394776209572$ | 61.3496 dex |

At $\tau_2=0.05$ the cutoff at 1,000 still gives the wrong sign. Levels 1,400 and 1,600 agree at the reported 45-digit precision. These are fixed proper-time sums with a finite-cutoff convergence diagnostic. Squaring the exact single-copy degeneracy gives zero sign flips and minimum 64. Applying $10^{-3}$ detuning to the positive half-integer levels gives $\log_{10}|\mathrm{Str}|=36.4037$ and $64.2899$ at 0.08 and 0.05, respectively, out of the 600-level sums. The target's numerical $\mathrm{Str}_{\rm RS}(M^0)$ proxy multiplies the finite Eisenstein residue by a small parameter. That check establishes smallness of that product. [Tail and interacting scan](results/spark_results_supplement.json) · [Cutoff figure](figures/schwinger_cutoff.pdf).

**Exact integrality obstruction.** At the enhanced radius, the base diagonal gives $a_0=-2016$ and $a_{1/2}=-294912$. Multiplying by $43/672$ produces $a_0=-129$ and $a_{1/2}=-132096/7$. Multiplication by this scalar preserves modular covariance of the analytic function. The half-level coefficient precludes its interpretation as an integer state count. Both right-moving sectors give coefficients in $8\mathbb Z$ after combination with their paired left-moving characters. In the O sector the left V–S product carries the factor of eight, and in the V sector it follows from the Jacobi identity. An integer circle-lattice convolution preserves this divisibility, as do integer linear combinations of these blocks. This rules out the exact $-129$ target in that block family. A different physical modular orbit with exact integer degeneracies and $a_0=-129$ remains unconstructed.

**Fundamental domain and radius.** Independent integration gives $-2228.753920011371$ with an adaptive curved region and exact oscillator-lattice cusp sum, and $-2228.753920011543$ with reversed integration order and a direct numerical strip through $y=2.25$. Both share the analytical spectral treatment beyond their respective cusp cutoffs. This is double-precision agreement on the base integral. The fixed-species-scale circle scan varies one radius with five radii at the enhanced point. Across the sampled radii $[0.5,4]$, $|C_4|$ is smallest at $R=1$ and the unscaled vacuum excess is 113.36–113.87 dex under $M_s=\Lambda_{\rm sp}$. For $R>1$ the direct KK scale falls below the species scale. For $R<1$ its T-dual winding scale falls below it. These checks leave other compactification moduli open. [Radius figure](figures/circle_moduli.pdf).

**IR thresholds.** The table separates the W49 ladder totals reproduced from the provenance from R5 tree-level computations. The R5 card lacks sufficient parameters to reconstruct the complete four-rung threshold calculation.

| Rung | W49 ladder total in GeV$^4$ | R5 or shared input check |
|---|---:|---|
| PQ and $\Phi_1$ | $-2.18627488\times10^{46}$ | $-\lambda_{PQ}f_a^4/4=-3.26901327\times10^{43}$ for $f_a=1.9016\times10^{11}$ GeV and $\lambda_{PQ}=0.1$. W49 includes a different scale and loop pieces. Total magnitude ratio 668.79. |
| Singlet $S$ | $-1.25000002\times10^{33}$ | R5 $M_S,\lambda_S,\mu_3$ give $v_S\simeq-10^{11}$ GeV and a fixed-input tree potential difference $-1.25000000\times10^{37}$ under the R5 matching convention and zero tadpole. The W49 benchmark uses $10^{10}$ GeV. |
| Electroweak | $-9.24984399\times10^7$ | R5 source Higgs mass and W49 VEV give the common tree term $-m_h^2v^2/8=-1.18786018\times10^8$. The displayed W49 total includes its loop terms. |
| QCD | $-1.76259310\times10^{-3}$ | W49 confinement estimate. The R5 parameter card supplies no independent chiral vacuum matching. |

[IR calculation and inputs](results/scope.json). The PQ R5 tree result alone is 90.11 dex above the observed density.

## 3. Background expansion and limits of the obstruction

Independent Cholesky-whitened least-squares fits reproduce the target's 13-point DESI DR2 BAO statistic with Gaussian priors on $r_d$ and $\Omega_m h^2$. The target source contains no $\theta_*$ term. A Planck $\theta_*$ likelihood for all nine models therefore remains unverified. The calibrated two-dimensional projections use the published marginalized central values and reproduce the $\Lambda$CDM effective $\Delta\chi^2$ anchors of 10.70, 17.40 and 21.00. They are Gaussian projections of published constraints, with background $w_0,w_a$ summaries used as inputs. [DESI DR2 Tables V and VI](https://arxiv.org/abs/2503.14738) · [Fit vectors and projection values](results/spark_results_supplement.json).

| Model | $\chi^2_{\rm BAO+priors}$ | $w_0$ | $w_a$ | Pantheon+ | Union3 | DESY5 |
|---|---:|---:|---:|---:|---:|---:|
| H1 | 10.551 | -1 | 0 | 10.70 | 17.40 | 21.00 |
| H2 | 1421.864 | 0.00010 | 0.00015 | 545.31 | 180.58 | 480.88 |
| H2b | 10.055 | -1 | -0.02656 | 10.24 | 17.00 | 20.55 |
| H3 | 55.537 | -0.88047 | +0.23589 | 24.72 | 21.28 | 28.58 |
| H3b | 19.480 | -1.23056 | +0.46268 | 51.43 | 43.79 | 70.91 |
| H4 | 10.503 | -0.99204 | 0 | 10.25 | 16.99 | 20.19 |
| H5 | 1261.507 | -0.02 | +0.02 | 527.37 | 174.99 | 464.81 |
| H5b | 1261.507 | -0.02 | +0.02 | 527.37 | 174.99 | 464.81 |
| H6 | 16.950 | -1.17933 | +0.55921 | 43.20 | 40.53 | 60.55 |
| Interacting HDE | 10.072 | -0.99435 | +0.10694 | 12.99 | 19.06 | 22.94 |
| Free GO | 9.035 | -0.92933 | -0.11605 | 6.04 | 12.49 | 13.07 |

The optimized CPL control has $\chi^2=6.76460$. H2 retains radiation in its extracted equation of state, leading to its small positive $w_0$ and $w_a$. H5 and H5b independently use the CKN background closure with the pinned projection coordinates. The 9 best fits still miss the frozen DESY5 gate. [Projection figure](figures/desy5_projection.pdf).

- **Li HDE sign.** For the uncoupled Li equations and $0<\Omega_{\rm DE}<1$, the factor $\sqrt\Omega(1-\Omega)(1+2\sqrt\Omega/c+f_r)/(3c)$ is positive throughout $c\in[0.4,2.0]$.
- **Barrow sign counterexample.** Let $X=1+\Delta+B+f_r$ and $B=(2-\Delta)q_b\Omega^{1/(2-\Delta)}E^{\Delta/(2-\Delta)}$. Then $w_a$ at $a=1$ is $B[(1-\Omega)X+\Delta(-3-f_r+\Omega X)/2]/[3(2-\Delta)]$. At $q_b=0.4,\Delta=0.4,\Omega_0=0.94,\Omega_{r0}=9.2\times10^{-5}$ it is $-0.0128310$. Direct integration gives $3[w(0.5)-w(0)]=-0.00797126$, so the sign also fails for the target's H6 secant convention. Here $\Omega_{m0}=0.059908$ lies inside the original optimization bounds. The best-fitting H6 model still has positive $w_a$ and fails the future-horizon locality rule. The expanded $\Delta\in[0,1]$ scan also finds a negative derivative at $\Omega_0=0.7$.
- **Interacting HDE.** Positive $Q=3\beta H\rho_{\rm DE}$ transfers energy into matter. The background fit clears the target's T5 BAO and acceleration cuts and misses the projected DESY5 threshold. The W2 laboratory sector remains standard by construction for T1–T3, and the future horizon fails the target's T4 rule. Of 3,731 fixed-background grid points, 544 have positive components and a local effective CPL tangent inside the preferred quadrant. All 544 pass the 2% physical DE fraction screen at $z=1090$ and $10^9$. Each fails a separate 2% bound on the deviation from the conserved-matter background at one of those redshifts. The latter is a background stress test. Exact CMB and BBN constraints require treatment of the interacting matter species and perturbations. The W4 loop, inflation and fitted-parameter witnesses persist under the target's inherited assumptions.
- **Free Granda–Oliveros.** The BAO optimum enters the preferred quadrant, passes its T5 cuts and misses DESY5. Its signed DE fractions relative to conserved matter and radiation are $-0.1178$ at $z=1090$ and $-0.4277$ at $10^9$. Of the sampled points in the two-parameter GO coefficient grid, 12 have absolute early fractions below 2% at both redshifts. All have $w_0<-1$. Locality clears the target's background T4 criterion, with the inherited spectral check and unmodified laboratory sector assumed. W4 remains active with an inherited loop excess of 110.50 dex, plateau $\log_{10}\mathcal P_\zeta(100M_P)=58.45$, and parameters fitted to the data. The 2% screens are explicit audit choices. Neither extension supplies a model that clears all gates.

The target reducer's field `observable_desi_quadrant` checks $w_a<0$ and an observability threshold. Its predicate omits $w_0>-1$. The audit uses the stated strict quadrant when reporting a quadrant crossing.

## 4. Formal verification, compute and custody

Lean 4.36.0 compiled the target and killed **28/28** live mutants. Of its 28 public theorems, **8** are universally quantified and **20** are ground witnesses. The audit certificate adds **22** theorems, each with empty axiom dependencies, and kills **22/22** falsified conclusions with their original proofs. It has zero explicit imports, zero sorries and zero warnings under `lean -j1 -DwarningAsError=true`. The six read-only live GigaLean GETs reproduced each frozen head, each declaration digest and **266** declarations, with **zero** writes. [Lean audit](results/lean_audit.json) · [GigaLean audit](results/live_pins.json).

| Spark run | Gzip bytes | Wall seconds | MemAvailable KiB | Peak summed RSS bytes |
|---|---:|---:|---:|---:|
| `ee476bf0-33a4-4c59-b500-641138bcbdae` | 26,473 | 5.84 | 114,953,884 | 346,132,480 |
| `d8006007-b01b-45db-988f-e74f43d16ae9` | 27,475 | 10.84 | 116,049,940 | 390,156,288 |

Both logged one sequential worker, BLAS and OpenMP set to 2 and zero paid spend. The first supplemental attempt, `b313e098-ee9a-4b93-aa1d-7e1212e637ea`, was stopped after the interacting integrator stalled at unphysical trajectories. The retry used scale-factor-rescaled densities and terminated trajectories at nonpositive matter density. The stopped run produced no final resource receipt. Both completed snapshots have a single slim parent `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`. The research branch excludes that commit and the other three forbidden ancestors. Chunk hashes, compressed framing and complete packet hashes are checked independently. [Initial receipt](results/spark_results.json) · [Supplement receipt](results/spark_results_supplement.json).

Three deterministic plots were generated with the Okabe–Ito palette in vector PDF and SVG and 300-dpi PNG. Poppler reports Arial-only font embedding and zero PDF image objects. Each PNG was visually reviewed. The plots are deterministic evaluator outputs with numerical cutoff comparisons and no statistical error bars. [Figure hashes and checks](results/figures.json).

Paper I's nonlinear regulator, Paper II's nonlinear regulator, the RG scale $k$, and cavity/CKN cutoffs refer to different constructions. This audit treats the species-scale identification as an explicit assumption for the moduli scan. The results concern finite oscillator spectra, one-loop modular quantities and FLRW background tests. Full nonperturbative four-dimensional gravitational consistency remains open.

The verifier checks per-commit lane custody, frozen file hashes, the mirror, banned file and PDF text, bytecode hygiene, and saved packet and figure integrity. It supports strict execution from the lane, the repository mirror, and a disposable single-branch clone with independently authored commits before and after a synthetic squash.
