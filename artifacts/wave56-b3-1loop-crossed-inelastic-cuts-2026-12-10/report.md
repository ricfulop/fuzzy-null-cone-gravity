# Wave 56 Track 2: crossed one-loop cuts and inelastic completion

**Frozen verdict: `INVALID_FAIL_CLOSED`.** The complete control census ran locally. All 220 tree anchors meet the frozen dual-mesh target, and a unitary Cayley dilation exists for all 517 retained blocks. Physical `s+u` dispersion and inelastic delays remain unverified. Computing the same observables on a larger machine would leave the missing cut, matching and asymptotic-state inputs undetermined.

## C1. What can be reconstructed from the elastic input

The Friedrichs kernel uses the Wave 53 independent pole-subtracted spectral integral and Clenshaw-Curtis Stieltjes transform. The reflection polynomial explicitly omits its zero coefficient in the Horner loop. All 26 independent 60-digit Gamma-product probes agree within `6.66e-16` relative error. The tree Hankel transform converges at all 220 Wave 50 anchors, with maximum scaled two-mesh drift `5.70e-10`. At `alpha=2.5` both radial meshes use spectral order 64, with 10,176 and 20,352 nodes. At `alpha=0.5,1` the finer spectral order is also 64. The maximum symmetric **toy** box drift is `7.31e-9`.

Each retained block supplies the regulated elastic two-body discontinuity `Disc_s A_J = 2i A_J^dag A_J` in the Wave 53 partial-wave convention. In the equal-helicity graviton forward channel, direct solid-angle integration of the squared smeared tree and the leading transverse pole convolution agree within `1.31e-5` relative over 11 energies at `mu^2/M^2=1e-12`. In the scalar pole test the exact solid-angle integral reduces to a Feynman-parameter denominator `mu^2(1+mu^2/s) + (-t) z(1-z)`; the transverse limit drops `mu^4/s`. In the actual forward graviton calculation the retained `2J<=12` sum accounts for only `3.48e-11` to `1.54e-5` of the directly sewn cut. The forward test establishes neither finite-angle matching nor a converged full-spin discontinuity.

The route table applies `(2 4)` to all-outgoing legs at fixed `t` and flips the helicities upon moving legs between in and out states. Diagonal channels permute in six pairs. The three coupled pair annihilation transitions route to ordered mixed-species exchange amplitudes. Their little-group and exchange phases and off-diagonal channel amplitudes need independent input. A crossing map on the scalar kinematic polynomials alone does not fix these sewn cuts.

Writing `nu=s+t/2` and pairing the two cuts in a crossing-even eigenchannel gives the ordinary twice-subtracted kernel
`nu^2/d^2 [1/(d-nu-i0)+1/(d+nu+i0)]`, whose real part is `2 nu^2/[d(d^2-nu^2)]`. For the separated-cut control, the principal value is stable under numerical tolerance refinement (maximum absolute drift `7.38e-10`). Its real part changes from `2.5090` to `42.5071` when the upper endpoint runs from 2 to 32, as expected for the pole model with cubic cut growth. At the physical massless thresholds `s=0` and `u=0`, fixed negative `t` puts `s0=-t/2` in the overlap of the real-axis cut ranges. Two thresholds at `s=u=4mu^2` would open a subtraction gap only for `-t<8mu^2`. This observation concerns subtraction from a real analytic gap. An off-axis or IR-subtracted construction would require its own analytic continuation and arc analysis.

At an ordinary analytic subtraction point, two subtractions in `nu` leave constant and linear terms before applying crossing. In the even channel the linear term vanishes. An independent `c2(t) nu^2` requires a separate prescription, such as one more subtraction in `nu`, two in `nu^2`, or a specified arc or EFT contribution. The reported `c2=±1` bracket is only an illustration of the cut-free real ambiguity in the regulated control. A real odd term cancels under crossing, and expanding `S=exp(i chi)` gives an imaginary iteration `+i chi_0^2/2` in `(S-I)/i`. Identifying the actual superclassical box contribution with that iteration requires the complete on-shell cut and matching. The gate leaves that identification unset.

## C2. Massive GR calibration control

The Schwarzschild turning-point expansion gives the coefficient `2 I1 + 3 I2`, with `Ik = integral_0^(pi/2) [1+sin(theta)^2/(1+sin(theta))]^k dtheta`. The expansion uses `GM/r0 = GM/b + (GM/b)^2 + ...` to convert the turning radius to impact parameter. With light probe energy `omega`, the phase convention `theta = -(hbar/omega) dchi/db` gives `chi_2PM = (15 pi/4) G^2 M^2 omega/(hbar b)`. Expressing the phase in units of `omega/M` gives the requested `M^3` normalization. The Fourier control inserts the GR triangle pole residue in the `1/|q|` transform. The GR amplitude separates that term from the box iteration and nonanalytic quantum terms. [Gravitational Deflection of Vector Photons via Effective Field Theory, eqs. II.42-43 and III.10](https://www.alphaxiv.org/abs/2502.04332)

| Quantity | Coefficient | Relative error |
| --- | ---: | ---: |
| GR target | 11.780972450961723 | |
| Independent Schwarzschild quadrature | 11.780972450961725 | 2.22e-16 |
| GR-matched Fourier, regulator/b = 1e-6 | 11.780972450955833 | 5.00e-13 |
| NCQG generalized triangle coefficient | unavailable | |

The massless NCQG triangle limit, massless quantum remainder and heavy-threshold correction require the relevant on-shell amplitudes and branch continuation. The tree absorptive spectrum does not fix the triangle numerator or the quantum coefficient. At the Wave 53 minimum mismatch anchor the toy signed ratio to Wave 49's positive `d2` is `-0.2142396719`. The quoted `1.2142396719` is the absolute signed difference in units of `d2`. The CSV records the toy ratios and leaves the physical comparison unresolved.

## C3. Optical census and the phase ambiguity

The minimum eigenvalues are read from the computed `Im A_J` matrices. At the frozen tolerance, 0/517 are negative, 267/517 have nonzero positive absorption and 266/517 are positive definite. The principal Hermitian square root supplies explicit Gram factors. With `H=Re A_J` and `K=[[H,B^dag],[B,0]]`, the Cayley transform is unitary and gives `I-S_el^dag S_el=S_in^dag S_in`. Numerical residuals are `6.22e-15` for `B^dag B-Im A_J`, `2.01e-15` for full unitarity and `1.23e-15` for optical flux. All 517 dilations pass. These are abstract extra channels. The fixed partial waves do not determine their masses, momenta, amplitudes or time-delay conventions. Physical inelastic eikonal matching requires such on-shell channels. [Inelastic Coupled-Channel Eikonal Scattering](https://www.alphaxiv.org/abs/2411.02294)

For the Wave 53 perturbative closed-space comparison, 188/517 toy-minus-elastic cut deficits are negative. The local worst is `-238670.130827` at `alpha=1000,hg_pp,2J=2`, versus archived `-238667.081419` (relative difference `1.28e-5`). Setting `B=0` inside the exact Hermitian Cayley model leaves a unitary elastic Cayley transform by construction. The 188 deficits apply to the perturbative toy box comparison.

The fixed-`b` EWS control uses two energy spacings and a Richardson derivative, and reports the lowest eigenvalue of the Hermitian part of `-i S^dag dS/dE`. A channel-space conjugation by `exp[i beta(E-E0) P_X]` preserves the elastic block and the flux but shifts the EWS matrix at the anchor by `beta(S^dag P_X S-P_X)`. In the toy control `beta=100/E0` changes an anchor's minimum by as much as `20.30` in inverse energy units. Pointwise optical closure alone therefore leaves proper delays undetermined. The CSVs retain each signed toy result and the two blank physical columns.

| 220-anchor model | Negative minima | Elastic norm excesses |
| --- | ---: | ---: |
| Wave 53 planar exponent | 116 | 80 |
| Wave 53 symmetric exponent | 60 | 60 |
| Wave 53 symmetric prefactor | 20 | 80 |
| Hermitian symmetric-toy elastic Cayley | 60 | 0 |
| Symmetric-toy Cayley dilation | 132 | 0 |
| Physical crossed dispersion, without inelastic channels | unavailable | unavailable |
| Physical crossed dispersion, with inelastic channels | unavailable | unavailable |

At each of `b/R_s=1,2,5,10`, the toy negative counts are 29 planar, 15 symmetric exponent, 5 symmetric prefactor, 15 elastic Cayley and 33 Cayley dilation. The [full energy-by-impact census](results/summary.json) and [220-anchor table](results/anchors.csv) give all the cells and signs. See the [517-block table](results/blocks.csv), [complex cut and Gram matrices](results/block_matrices.json), [triangle calibration table](results/triangle.csv) and [cut controls](results/cut_controls.json) for the complete recorded values.

## C4. Proof, verification and custody

The Lean 4.36.0 file contains 26 parametric public theorems and 3 private helper theorems. All 29 have empty axiom dependencies. The 26 public statements have one live, typeable semantic mutation each, all rejected. The certificate covers cleared-denominator dispersion algebra, operator Cayley identities under their stated inverse and adjoint assumptions, optical flux and contraction, and Horner recurrence. It does not prove fixed-`t` analyticity, an NCQG cut or an EWS sign.

The three pinned declaration slices were fetched using HTTPS GET (61 declarations, zero writes). See [the pin receipt](results/gigalean.json) for the observed SHAs and declaration names. Both figures have embedded Arial in their vector PDFs, no PDF image objects, SVG versions and visually inspected 300-dpi PNGs. Figure 1 shows toy negative delays by energy. Figure 2 shows the angular truncation error via the retained cut fraction.

Task-0 is `a36b17d8e3fc978e416f29b7320d4a78bb4c208c`, directly on the pinned baseline. The two copies of each gate file share the same SHA-256, embedded in the offline verifier. Computations used one local CPU worker, two BLAS/OMP threads and zero paid spend. There is no remote snapshot, run ID or chunk receipt. The dossier repairs the Wave 53 custody and verifier gaps and reenacts the Horner/convergence and certificate checks. The A13 cutoff and five-point disk findings concern separate calculations and were not rerun here.
