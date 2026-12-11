# Wave 58 Track 1 | Einstein equivalence and nonminimal dark energy

**Verdict: EINSTEIN_NONMINIMAL_DE_OBSTRUCTED** for joint closure in the tested backgrounds and torus family. Positive-kinetic Jordan histories cross the apparent phantom divide. A freely acting non-Abelian orbifold breaks the previously tested even-parity barrier, with exact massless supertrace +349. The spectrum misses the required value -129 throughout the radius family. The EFT assumes a sequestered offset and leaves its microscopic origin and any local screening completion open.

## Jordan-frame background

Matter and radiation are minimally coupled to the Jordan metric and separately conserved. The Einstein metric is g_E = F g_J in reduced Planck units, the matter coupling is A = F^(-1/2), the potential is V/F^2, and the canonical-field derivative obeys (d chi/d phi)^2 = (F + 3 F_phi^2/2)/F^2. The conformal transformation preserves the healthy kinetic sign where F > 0. The apparent equation of state refers to the effective dark component inferred with a fixed present tensor Planck mass. It need not agree with the Einstein-frame scalar equation of state. [Scalar-tensor reconstruction](https://arxiv.org/abs/gr-qc/0001066)

The solver uses N = ln a, y = d(phi/M_P)/dN, E = H/H100, and v = V/(3 M_P^2 H100^2). Here F and its derivatives are expressed in Planck units, m = omega_m a^(-3), r = omega_r a^(-4), and X = d ln H/dN. The exact homogeneous equations are

    E^2 (F + F_phi y - y^2/6) = m + r + v
    (2 F + 3 F_phi^2) X =
      -(3 m + 4 r)/E^2 -(1 + F_phiphi)y^2 + 4 F_phi y
      + 3 F_phi v_phi/E^2 - 6 F_phi^2
    y' = -(3 + X)y - 3 v_phi/E^2 + 3 F_phi(2 + X).

The apparent density is rho_DE = F(0) E^2 - m - r and w_app = -1 - rho_DE'/(3 rho_DE). Crossings require opposite derivative signs and positive apparent density on both sides. The search locates roots to z=3 and tests stability through z=1100. Tensor and scalar principal speeds both equal one. The reported Q_s = F + 3 F_phi^2/2 is the positivity combination for the scalar kinetic term. The comoving-curvature variable can be singular at a turning point even when the canonical field is healthy.

Both F signs are paired with positive-offset quadratic, cosine hilltop (fixed f=M_P) and negative-offset quadratic potentials. The initial field is at rest at z=1e11. All 144 starts, including rejected nonexpanding or singular branches, are in the archive. Refined examples use tighter tolerances and a shorter maximum integration step. The archived continuous lower bounds are conservative over the numerical dense-output polynomials, using their coefficient bounds on each step. The integration tolerances and refined solves are numerical controls. [Background grid and refined trajectories](results/background.json)

The grid returned 129 stable expanding histories and 61 positive-density crossings before refinement. The first refined crossing in each successful family gives the following checks.

| Example | Crossing z | Apparent w(0) | Lower bound on Q_t | Lower bound on Q_s |
|---|---:|---:|---:|---:|
| plus_quadratic:0.001:0.35:1.2 | 1.991366 | -0.950676 | 1.000000 | 1.000000 |
| minus_pnGB:0.001:0.35:0.6 | 1.433954 | -0.998158 | 0.999609 | 0.999612 |
| plus_ads:0.001:1.15:1.2 | 2.798915 | 0.131228 | 1.000000 | 1.000000 |

The sequestered offset enters as a parameter of the local EFT. A conformal transformation does not derive the global sequestering constraint, a flux prescription or a radiative cancellation. The calculation assumes no dictionary among the separate R1, R2, R3 and R4 regulators.

## Distance likelihood and precision gravity

The 13-point DESI DR2 BAO covariance is combined separately with DESY5 (1829 SNe), Pantheon+ (1590 after zHD > 0.01) and Union3 (22 compressed points). Each SN likelihood profiles its own constant magnitude offset with its full archived covariance. BAO-only with the Planck drag/density calibration is a control. The archived data and source hashes come directly from the pinned Wave 57 snapshot. [DESI DR2 distance likelihood and Appendix A](https://arxiv.org/abs/2503.14738) [Input hashes](inputs/provenance.json)

In rd_om, r_d is a parameter with the archived 147.09 +/- 0.26 Mpc Planck prior, together with omega_m = 0.143 +/- 0.0011. In theta_rd, r_d is computed on every evaluation from the baryon sound speed, the trial expansion history and the fitted omega_b and omega_m. The compressed likelihood uses theta*, omega_b and omega_bc with the archived covariance, Hu-Sugiyama z*, and the PR 146 rescaled Eisenstein-Hu drag fit. The drag integral keeps the audit's neutrino convention, removing 0.06 eV/93.14 eV from its early reference matter term while retaining the original radiation approximation and the model-to-reference expansion ratio. The theta* numerator and distance follow the original audit convention. The radiation-era tail uses the frozen-field extension from z=1e11. This is a compressed geometric calibration with GR drag/recombination fitting formulas. Modified recombination, Boltzmann perturbations and BBN yields are outside its scope.

The optimizer profiles a finite box with two starts per model and regime and a retry when the best branch has not converged. The physical parameters are omega_m, initial V/(3 M_P^2 H100^2), r_d or omega_b, |xi|, initial phi/M_P and the initial positive potential fraction. The quadratic uses (m_scalar/H100)^2 = 6 v_initial fraction / (phi_initial/M_P)^2. The sign of the offset follows from V_base = V_initial (1 - fraction). Feasibility, convergence status, box bounds and tight-integrator shifts are preserved with the archived trial minima. These are multistart profiles within the specified family and box. [Likelihood result and parameter order](results/likelihood.json)

For an unscreened light scalar, gamma_PPN - 1 = -F_phi^2/(F+2 F_phi^2), and 8 pi G_eff = (2 F+4 F_phi^2)/[F(2 F+3 F_phi^2)] in the same Planck units. The LLR diagnostic differentiates log G_eff analytically using the evolved phi and its velocity. The unscreened profile enforces the specified Cassini and LLR thresholds. Both profiles retain the 10 percent BBN ratio cut at z=1e9, requiring both the cosmological light-scalar and tensor-only ratios to pass. The latter also records the ambiguity in identifying the locally measured G_0 with a homogeneous bare coupling if the Solar System is screened.

The screened profile drops the two Solar System constraints as a conditional decoupling hypothesis. No matched Solar System profile, thin-shell solution, or Vainshtein operator follows from this benchmark. The observational predictions use cosmological propagation d_L^GW/d_L^EM = sqrt(F(0)/F(z)) and the subhorizon, light-scalar, high-k limit eta = Phi/Psi = (F + F_phi^2)/(F + 2 F_phi^2), with Psi the time potential. Standard siren ratios at the archived redshifts can be compared with LISA, ET and CE. Combining lensing (Phi+Psi) with a tracer of Psi provides a slip test for Euclid and Roman. The figures and result array give propagation and slip templates, without an instrument forecast or a treatment of screened source and detector environments. [Standard sirens and cosmological propagation](https://arxiv.org/abs/1906.01593) [Predictions](figures/jordan_crossing_predictions.pdf)

### Measured fit comparisons

The table gives Delta chi-squared relative to the matching Lambda CDM fit. The conditional column relaxes the local bounds while retaining the BBN cuts.

| Calibration and sample | CPL | Best unscreened | Best conditional |
|---|---:|---:|---:|
| rd_om_BAO | -3.787 | -0.799 (plus quadratic) | -2.201 (plus quadratic) |
| rd_om_DESY5 | -14.138 | -11.055 (plus quadratic) | -13.265 (plus AdS) |
| rd_om_PantheonPlus | -4.723 | -3.890 (plus quadratic) | -4.939 (plus quadratic) |
| rd_om_Union3 | -9.964 | -6.032 (plus AdS) | -8.679 (plus quadratic) |
| theta_rd_DESY5 | -15.421 | -9.912 (minus PNGB) | -13.566 (plus AdS) |
| theta_rd_PantheonPlus | -5.697 | -2.960 (minus PNGB) | -5.540 (plus AdS) |
| theta_rd_Union3 | -11.118 | -4.650 (minus PNGB) | -8.547 (plus AdS) |

All 84 retained profiles converged after the retry. Tighter integration shifts chi-squared by at most 0.00011. The best unscreened DESY5 fits miss CPL by 3.083 with the Planck drag prior and 5.509 with coupled theta and drag. The corresponding conditional gaps are 0.874 and 1.854. The conditional plus-quadratic fit improves on CPL by 0.217 for Pantheon+ with the Planck drag prior. Its coupled-calibration result falls short. [Likelihood points](figures/desy5_closure.pdf)

For the coupled DESY5 conditional plus-AdS fit, r_d=150.720 Mpc, the crossing is at z=0.801, and the tensor BBN shift is +0.2361%. Its unscreened PPN magnitude is 0.00197 and its |d ln G_eff/dt| is 1.56e-12 per year. At z=1, the propagation ratio is 0.995113 and the high-k slip is 0.997634.

For a uniform-density Sun with surface potential 2.12e-6, linearize the Einstein-frame effective potential V/F^2 + rho_* A about the cosmological boundary field. The density mass gives mu^2 = m_density^2 R^2 = 6 Phi (A_chichi/A). Matching to a light exterior gives charge ratio 3(1 - tanh(mu)/mu)/mu^2 and its analytic continuation for mu^2 < 0. This estimates charge suppression in the weak-field, small-excursion regime. For the same conditional fit, mu^2=-1.24e-07 and the charge ratio is 1.000000050. The linear Sun model gives essentially the unscreened charge. The conformally transformed benchmark also contains no Vainshtein derivative interaction. A nonlinear environmental solution would require separate verification.

## A freely acting S3 counterexample to massless parity

Start with the nonsupersymmetric SO(16) x SO(16) heterotic torus. Use a hexagonal x,y torus with period basis (1, exp(i pi/3)) and four circle coordinates z,u,v,t of period one. In common units alpha'=1 set the squared radius to 64. The generators are

    r: (x+iy,z,u,v,t) -> (exp(2 pi i/3)*(x+iy), z+1/3, u,v,t)
    s: (x+iy,z,u,v,t) -> (x-iy, -z,-u,-v,t+1/2).

They obey r^3=s^2=1 and srs=r^(-1) on the torus. The two nonidentity rotations translate the z circle, and all three reflections translate t. Use the order-three spin lift of r with angle entry -2/3, and the order-two lift of s that rotates the yz and uv planes by pi. Embed the same Spin(6) action in the first gauge Spin(16), leaving the second factor untouched. The action is geometric on the torus and includes a chiral gauge-current embedding. The spin lifts obey the same group relations. The gauge and right twists have equal squared norms for both cyclic types, the integer-order vectors have even coordinate sum, and the original parent GSO shifts are orthogonal to those twists. The translations are null Narain shifts. These give the cyclic level-matching conditions. Every commuting pair lies in a cyclic subgroup, and S and T permute the 18 commuting pairs. Trivial torsion is used. [Non-Abelian heterotic orbifold construction method](https://arxiv.org/abs/2506.08370)

The numeric check computes untwisted temporal twining blocks independently from fermion theta sums, bosonic oscillator products and Poisson-summed lattices. It tests each reduced cyclic sector under both S and T, including the closure around each T cycle. The order-two, order-three and parent relative residuals at tau=0.23+0.87i are below 6e-96 at 110 working digits. This checks more than 50 digits at the chosen point. The exact cyclic level-matching and commuting-pair sum give the genus-one closure argument. [Modular and exact projection evidence](results/orbifolds.json)

A nontrivial twist has at least R^2/(2 N^2) extra total lattice weight for N=2 or 3. Subtracting the parent intercept 3/2 leaves positive bounds 13/2 and 37/18. This rules out twisted level-matched massless states and tachyons. In the untwisted oscillator pairings at least one side starts at nonnegative weight, so lattice shifts cannot produce a physical tachyon. At the tested large radius, the only untwisted massless oscillator states have zero compact momentum and winding. The result persists for the common-radius family R^2 > 27: the twisted gap stays positive and a nonzero winding at zero right weight costs more than the unit left intercept.

| Class | Size | Bosonic trace | Fermionic trace |
|---|---:|---:|---:|
| Identity | 1 | 1984 | 4096 |
| Rotation | 2 | 1015 | -1088 |
| Reflection | 3 | 0 | 0 |
| Projected singlets | | 669 | 320 |

The ordered traces follow from the right vector (8, 5, 0), right spinor (8, -4, 0), first gauge vector (16, 13, 8), first gauge spinor (128, -64, 0), and the adjoint identity 2 tr(antisymmetric square) = tr(g)^2 - tr(g^2). The massless right vector pairs with the eight transverse left oscillators and the two gauge adjoints. The right spinors pair with the sum of the two gauge spinors and the (16,16) bifundamental. This yields a0 = 349 exactly, an odd value. Changing R in the gapped common-radius family or moving the identical embedding to the other gauge factor leaves the class average fixed, so this family cannot give -129. Other embeddings, shifts and gauge data are open.

## Replay

From either committed copy, with Python, the archived scientific stack, Arial, Poppler and Lean 4.36.0 available:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
    python3 -B reproduce.py --check

Task-0 is a six-file freeze. The verifier checks scoped history, the three embedded hashes in both trees, the input hashes against the base blobs, all result digests, and classification of disk evidence. It rebuilds the background grid and orbifold result, refits the 14 reference likelihoods, and reconstructs every nonminimal likelihood at its archived optimum including the tighter integration controls. An optional --refit reruns the 84 bounded nonminimal profiles. Lean checks 24 universally quantified algebraic certificates, their dependencies and 24 live negated-conclusion mutations with explicit counterexamples. The certificates cover the exact arithmetic and identities, with the ODE and worldsheet evaluation checked by numerical replay. The five GigaLean request pins verify declaration digests and counts by HTTPS GET. The repository heads are recorded independently of their pinned module content. Paid spend, remote launches and verified-block writes were zero.
