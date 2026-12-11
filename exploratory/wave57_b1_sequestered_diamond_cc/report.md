# Wave 57 Track 1 — causal-diamond vacuum-energy sequestering

**BOUNDARY1_PARTIALLY_RESOLVED under the frozen gate.** The trace-subtracted equations cancel spacetime-constant matter vacuum shifts in the tested finite-volume sector. Within a local Einstein-Hilbert and minimally coupled matter EFT, the rigid and canonical-scalar examples introduce no new tree-level laboratory force. A finite-history phase transition leaves an epoch-dependent vacuum term. The tested order-three modular family excludes the integer supertrace target by an exact congruence. The supernova fits use the original distance covariances and compressed CMB information. The full Planck spectra and lensing comparison and a microscopic NCQG origin for the flux or dynamical closure remain open. [Frozen evidence](results/evidence.json) · [Task-0 design](design_gate.json)

## S1 — finite volume, boundary data and a phase transition

Write the global matter term as `lambda^4 L_m(lambda^-2 g, psi)` and the global term as `sigma(Lambda/(lambda^4 mu^4))`. The one-variable action with `sigma(Lambda/mu^4)` alone only fixes the spacetime volume through the Lambda equation. With the additional global scale variation, the two constraints give `4 Lambda = <T^mu_mu>` in the protected-matter frame. The metric equation reduces to `M_P^2 G = T - g <T^mu_mu>/4`. Here the average uses a finite four-volume and boundary geometry chosen in the variational problem. A constant shift `T -> T - C g` changes the trace average by `-4 C`, so the effective source is identical. This covers matter vacuum corrections of constant density in that sector. The integration constant, graviton-loop contributions and a derivation of the required boundary prescription from NCQG are open. [Global sequestering](https://arxiv.org/abs/1406.0711)

A local realization adds `sigma(Lambda/mu^4) F + hatsigma(kappa^2/M_P^2) hatF` to the bulk Einstein-Hilbert, cosmological and matter terms. The three-form variations give `d Lambda = d kappa^2 = 0`. Their integrated scalar equations give `V4 = sigma' Phi/mu^4` and `<R> = -2 mu^4 hatsigma' hatPhi/(M_P^2 sigma' Phi)`, where `Phi,hatPhi` are fluxes and orientations are chosen consistently. The residual is `DeltaLambda = kappa^2 <R>/4`; fixing the flux-derived residual is essential for shift invariance. Linear form couplings give one explicit fixed-flux realization with constant slopes and a translation of the bare Lambda. For generic nonlinear sigma at fixed flux, changing Lambda can change the constraint and residual. The linear realization is a choice of boundary sector. A separate mechanism would be needed to predict its observed residual. [Local four-form action](https://arxiv.org/abs/1505.01492)

On a spatially flat FLRW benchmark, use `r(eta) = min(eta-eta_i, eta_f-eta)` and `dV4 = (4 pi/3) a^4 r^3 d eta`. The Kodama-frame round-sphere Brown-York benchmark with flat subtraction is `E_BY = R/G [1-sqrt(1-H^2 R^2)]` for `HR <= 1`; it obeys `E_BY <= R/G` there. The history code measures the four-volume fraction where that frame and bound are applicable. Extending this energy prescription to the whole null-bounded region or imposing a cap by excising trapped tiles would require new boundary data and changes the weights. The scale factor is prescribed, with radiation, matter and a cosmological constant. The large early numbers are a backreaction diagnostic and invalidate treating those epochs as small perturbations of these geometries.

A jump `J` at the transition leaves `-J f_after` before and `+J f_before` after, where `f_before+f_after=1`. This exact averaging relation preserves the jump between the two epochs. The radiation-only integration of `x^4 min(x,1-x)^3` is independently checked against an exact rational integral. The numerical histories use EW and QCD transition redshifts 1e15 and 1e12 and benchmark jump magnitudes 246^4 and 0.2^4 GeV^4. These magnitudes are proxies for changes in vacuum contributions. The Standard Model thermal crossovers need a resolved stress tensor; a first-order latent heat cannot be inferred from these proxies. [Fixed-history calculations](results/s1.json)

The signed rational sweep used 121 magnitudes at both signs across 120 decades. Both subtracted sources returned zero residual on every point. The unsequestered maximum was 1e120 observed vacuum densities.

| Physical benchmark | Unsequestered density / observed |
|---|---:|
| QCD | 6.375e+43 |
| EW | 1.459e+56 |
| SUSY_benchmark | 3.984e+58 |
| unification_benchmark | 6.375e+111 |
| species | 1.009e+113 |

| a initial | a final | Untrapped volume fraction | EW before / after residual | QCD before / after residual |
|---:|---:|---:|---:|---:|
| 0 | 1e-14 | 0.8232 | -1.459e+56 / 6.603e+49 | -0.000e+00 / n/a |
| 0 | 1e-11 | 0.8232 | -1.459e+56 / 6.603e+25 | -6.374e+43 / 2.885e+37 |
| 0 | 0.01 | 0.6644 | -1.459e+56 / 3.178e-44 | -6.375e+43 / 1.389e-32 |
| 0 | 1 | 0.6323 | -1.459e+56 / 7.601e-56 | -6.375e+43 / 3.321e-44 |
| 0 | 2 | 0.6359 | -1.459e+56 / 9.081e-57 | -6.375e+43 / 3.968e-45 |
| 0 | 10 | 0.6568 | -1.459e+56 / 1.028e-57 | -6.375e+43 / 4.491e-46 |
| 0.001 | 1 | 0.6361 | n/a / 0.000e+00 | n/a / 0.000e+00 |

The absent epoch in a diamond is marked n/a.

[Phase residual figure](figures/phase_residual.pdf)

## S2 — modular shifts and the massless obstruction

The starting oscillator system is the tachyon-free heterotic SO(16) x SO(16) W55 block. For a rectangular Narain lattice, take a primitive order-three shift with momentum/winding displacement `delta=(b,a)/3` and integer `a dot b=0`. On each of the three shifted sectors, summing the insertions gives the exact projector `a dot m + b dot w = 0 mod 3`. The kernel has index three. Adjoining its three cosets generated by the null `delta` gives an even self-dual lattice, yielding one-loop S/T closure. A single coordinate shift at parent `R=3` has the enhanced quotient radius one. Mixed momentum and winding shifts include blocks that act differently on left and right. The tracelike charge and the order of the group match the abstract triality selection rule. No map identifies this worldsheet charge with the C1a-N1 lepton-number generator on physical four-dimensional particles.

Every coefficient in the original O pairing is divisible by eight from the left V-S factor. The other pairing has the right-moving factor of eight by the character identity. Integral projected lattice multiplicities preserve this congruence at each level, including fractional levels, and so do integer linear combinations of the tested blocks. For the tachyon condition, one side of each oscillator pairing has a nonnegative lowest exponent. The nonnegative lattice weights preserve this property and level matching removes physical tachyons. Thus `a0=-129` is outside this family because its residue mod eight is seven. A general asymmetric orbifold acting on the oscillator characters is outside the proof. Triplet orbit counting fixes the mod-three remainder only up to fixed-state contributions. No physical spectrum uses the Wave 55 fraction `43/672`.

The high-level sums use the exact enhanced-quotient diagonal and the 10D parent. The other shift choices were screened by the all-level divisibility proof and the low-lying spectrum scan. The convention is the W55 weight `exp(-4 pi tau2 level)` and cancellation depth `log10(max(abs(terms))/abs(sum))`. The signed sum is dimensionless and distinct from the modular vacuum integral. Cutoffs include 600, 1000, 1400, 1800 and 2000 at 120 dps with a 145-dps comparison at 2000. The positive absolute-density and oscillator symmetric-square controls have no sign cancellation. The detuned control shifts only negative terms by a mass-dependent amount. [Exact scan and proper-time sums](results/s2.json) · [Proper-time figure](figures/schwinger_cutoff.pdf) · [Misaligned supersymmetry](https://arxiv.org/abs/hep-th/9402006)

| Shift | Parent radius squared | a0 | a(1/2) | GCD through level 3 | Fractional shells through level 3 |
|---|---|---:|---:|---:|---:|
| geometric | 1/4 | -2032 | -223744 | 16 | 88 |
| geometric | 1 | -2032 | -223744 | 16 | 41 |
| geometric | 2 | -2032 | -145888 | 16 | 64 |
| geometric | 4 | -2032 | -141824 | 16 | 64 |
| geometric | 9 | -2016 | -294912 | 32 | 6 |
| geometric | 18 | -2032 | -149952 | 16 | 18 |
| geometric | 36 | -2032 | -223744 | 16 | 18 |
| mixed | 1, 1 | -2048 | -163328 | 32 | 42 |
| mixed | 4, 1 | -2048 | -89344 | 16 | 87 |
| mixed | 9, 1 | -2048 | -159744 | 16 | 74 |
| mixed | 9, 4 | -2048 | -159744 | 8 | 138 |
| mixed | 9, 9 | -2048 | -159744 | 8 | 237 |
| mixed | 4, 9 | -2048 | -85504 | 8 | 546 |
| opposed_mixed | 1, 1 | -2032 | -25600 | 16 | 40 |
| opposed_mixed | 2, 2 | -2048 | -85248 | 8 | 87 |
| opposed_mixed | 4, 1 | -2032 | -26112 | 16 | 84 |
| opposed_mixed | 9, 9 | -2048 | -159744 | 8 | 289 |

| Tower | tau2 | Cancellation at 600 | At 1400 | At 1800 | Signed sum at 2000 | log10 abs(detuned sum) |
|---|---:|---:|---:|---:|---:|---:|
| Z3_quotient_4D | 0.08 | 34.91 | 34.91 | 34.91 | -4.26751e+07 | 42.13 |
| Z3_quotient_4D | 0.05 | 16.14 | 59.76 | 59.76 | -3.72611e+11 | 71.24 |
| parent_10D_control | 0.08 | 33.98 | 33.98 | 33.98 | 7.00540e+02 | 36.40 |
| parent_10D_control | 0.05 | 17.14 | 61.35 | 61.35 | 1.11739e+03 | 64.29 |

## S3 — background likelihoods, cosmology and local EFT

Two separate calibrations are used. `rd_om` uses the archived Planck independent Gaussian priors on r_d and Omega_m h^2. `theta` uses the DESI Appendix A correlated Gaussian on theta*, omega_b and omega_bc with a background sound-horizon integral and fitting formula for the last-scattering redshift. In the latter, r_d is free with the stated broad prior, so this is an alternate geometric diagnostic. In particular the CMB summary assumes a conventional early-time calibration and the interacting vacuum's matter scaling makes it a sensitivity probe. The same 13-point BAO covariance enters both calibrations. Each SN sample is used separately and its magnitude offset is integrated with a flat prior. DESY5 includes its statistical diagonal and all systematic covariance entries; Pantheon+ uses zHD > 0.01 and its full combined covariance, symmetrized at the 3e-8 absolute rounding level. Union3 supplies its native compressed 22-point covariance. The BAO-only LCDM and CPL chi-square values reproduce Wave 55.

The publicly released DESI+CamSpec/Planck+ACT-lensing CPL chains supply an independent projection. The weighted posterior means and covariances come from all four SHA-256-verified chain segments per dataset. The separate release .covmat slices remain archived. Neither projection nor the Gaussian calibration is a likelihood for the non-CPL perturbations of the dynamical models. AIC/BIC count the common profiled SN magnitude where applicable. BIC uses the number of Gaussian entries and is a descriptive approximation for correlated data. Absolute chi-square p-values are descriptive as well. The non-CPL w0 and wa are local tangents, so distances to CPL contours are diagnostic only. [Input provenance](inputs/provenance.json) · [Public DESI DR2 release](https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/) · [Likelihood conventions](https://arxiv.org/abs/2503.14738) · [Comparison figure](figures/distance_likelihood.pdf)

- **Rigid.** The flux remainder is constant. Its background is identical to flat LCDM and adds zero late-time parameters. With Einstein-Hilbert propagation and unmodified local matter, the new contributions to W2 T1 electron g-2, T2 100-nm Casimir and T3 MICROSCOPE Pt/Ti are zero at tree level. The local four-form bulk has no propagating fifth-force degree of freedom. A microscopic NCQG continuation audit is outside this EFT result.
- **Entropic.** Apparent-horizon entropy gives `d ln S_H/d ln a = -2 Hdot/H^2`. The closure chooses a density response proportional to `Hdot - Hdot0`, conserves conventional matter and radiation, and selects the branch with zero homogeneous relaxation mode. The response coefficient and branch choice are phenomenological. Planck-epoch and BBN expansion shifts are reported. With ordinary matter stipulated, direct T1–T3 shifts vanish at that order. T4 and an induced matter coupling require a covariant completion.
- **Running vacuum.** `rho_v = rho_0 + 3 nu M_P^2 (H^2-H0^2)`, `p_v=-rho_v`, conserved radiation and baryons, and energy exchange with CDM give `E^2=C+A_r a^-4+(1-C-A_r)a^[-3(1-nu)]`, with `A_r=Omega_r/(1+3 nu)`. The physical background pressure remains vacuum-like, while the fitted CPL tangent subtracts a conserved reference matter density. The likelihood does not implement density and perturbation evolution through recombination. The 2 percent early H^2 screen at z=1090 and 1e9 measures expansion drift and does not implement light-element yields. Direct visible-sector shifts can be set to zero at tree level. T4 and model-specific induced forces remain open because the energy transfer specifies a background only.
- **Thawing.** Solve the canonical Klein-Gordon and Friedmann system with `V=V_base+m^2 phi^2/2`, `m/H0=1`, and a frozen initial field, shooting on `V_base`. The departure from w=-1 is nonnegative by the kinetic term and the fitted curve never needs a phantom scalar. The benchmark assumes gravity-only visible coupling, so tree-level T1–T3 shifts vanish and the bulk EFT is local. The potential scale, absence of radiatively generated visible couplings and connection to the causal-diamond flux are assumptions. The DESY5 fit improves on rigid even in the correlated CMB-background check, while the full-CMB CPL direction and the thawing tangent differ.

For comparison with the inherited W2 tests, the stricter electron threshold is 1e-13, the Casimir fractional tolerance is 0.01 and the MICROSCOPE tolerance is 1e-15. The frozen reducer uses 1e-12 for T1. The direct zero shifts in the local benchmark also satisfy the inherited 1e-13 threshold, so this difference changes no verdict. Zero entries in the frozen envelope for the entropic and running closures are conditional placeholders with unset coupling and locality flags. No novel form factor is supplied for testing the historical W2 spectral regulator. [Wave 49 W2 report at the base](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/8c06633efdd9e9850d80b80a9e7e0f14db56069e/exploratory/wave49_moonshot_cc_dynamical_p3d/report.md)

| Dataset | Chain rows | Mean (w0, wa) | Cov(w0,w0) | Cov(w0,wa) | Cov(wa,wa) |
|---|---:|---|---:|---:|---:|
| PantheonPlus | 100918 | (-0.8380, -0.6177) | 0.003013 | -0.010135 | 0.042770 |
| DESY5 | 61168 | (-0.7523, -0.8613) | 0.003281 | -0.011544 | 0.049359 |
| Union3 | 108724 | (-0.6657, -1.0892) | 0.007865 | -0.024367 | 0.086625 |

### rd_om_BAO

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 10.551 | +0.000 | 16.551 | 18.675 | 0.3009 | 68.879 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 10.551 | +0.000 | 16.551 | 18.675 | 0.3009 | 68.879 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 10.283 | -0.268 | 18.283 | 21.115 | 0.3000 | 69.038 | -1.0041 | -0.0124 | -1.03e-02 / -1.27e-02 |
| running | 10.050 | -0.501 | 18.050 | 20.882 | 0.3010 | 68.947 | -1.0000 | -0.0072 | -8.39e-02 / -1.64e-02 |
| thawing | 10.235 | -0.316 | 18.235 | 21.067 | 0.3071 | 68.143 | -0.9501 | -0.0627 | +1.03e-10 / +0.00e+00 |
| cpl | 6.765 | -3.787 | 16.765 | 20.305 | 0.3454 | 64.391 | -0.5175 | -1.4084 | -1.11e-09 / +0.00e+00 |

### rd_om_PantheonPlus

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 1416.203 | +0.000 | 1424.203 | 1445.726 | 0.3030 | 68.715 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 1416.203 | +0.000 | 1424.203 | 1445.726 | 0.3030 | 68.715 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 1416.182 | -0.021 | 1426.182 | 1453.086 | 0.3032 | 68.679 | -0.9989 | 0.0032 | +2.69e-03 / +3.32e-03 |
| running | 1415.846 | -0.356 | 1425.846 | 1452.751 | 0.3031 | 68.767 | -1.0000 | -0.0061 | -7.10e-02 / -1.38e-02 |
| thawing | 1412.817 | -3.386 | 1422.817 | 1449.721 | 0.3096 | 67.853 | -0.9299 | -0.0941 | +1.43e-10 / +0.00e+00 |
| cpl | 1411.480 | -4.723 | 1423.480 | 1455.765 | 0.3110 | 67.784 | -0.8794 | -0.3710 | -1.27e-09 / +0.00e+00 |

### rd_om_DESY5

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 1659.623 | +0.000 | 1667.623 | 1689.702 | 0.3051 | 68.549 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 1659.623 | +0.000 | 1667.623 | 1689.702 | 0.3051 | 68.549 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 1659.033 | -0.590 | 1669.033 | 1696.631 | 0.3060 | 68.363 | -0.9942 | 0.0173 | +1.42e-02 / +1.76e-02 |
| running | 1659.428 | -0.194 | 1669.428 | 1697.027 | 0.3052 | 68.586 | -1.0000 | -0.0045 | -5.30e-02 / -1.02e-02 |
| thawing | 1649.163 | -10.459 | 1659.163 | 1686.762 | 0.3154 | 67.194 | -0.8826 | -0.1812 | +2.31e-10 / +0.00e+00 |
| cpl | 1645.485 | -14.138 | 1657.485 | 1690.603 | 0.3188 | 66.989 | -0.7887 | -0.6553 | -1.25e-09 / +0.00e+00 |

### rd_om_Union3

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 38.861 | +0.000 | 46.861 | 53.305 | 0.3028 | 68.730 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 38.861 | +0.000 | 46.861 | 53.305 | 0.3028 | 68.730 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 38.853 | -0.008 | 48.853 | 56.908 | 0.3029 | 68.705 | -0.9993 | 0.0021 | +1.72e-03 / +2.13e-03 |
| running | 38.512 | -0.349 | 48.512 | 56.567 | 0.3029 | 68.783 | -1.0000 | -0.0060 | -7.03e-02 / -1.37e-02 |
| thawing | 33.453 | -5.409 | 43.453 | 51.507 | 0.3155 | 67.190 | -0.8826 | -0.1813 | +2.31e-10 / +0.00e+00 |
| cpl | 28.897 | -9.964 | 40.897 | 50.562 | 0.3259 | 66.263 | -0.7148 | -0.8598 | -1.21e-09 / +0.00e+00 |

### theta_PantheonPlus

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 1416.410 | +0.000 | 1426.410 | 1453.318 | 0.3066 | 68.127 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 1416.410 | +0.000 | 1426.410 | 1453.318 | 0.3066 | 68.127 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 1416.182 | -0.228 | 1428.182 | 1460.471 | 0.2979 | 69.220 | -0.9914 | 0.0257 | +2.20e-02 / +2.73e-02 |
| running | 1416.260 | -0.150 | 1428.260 | 1460.549 | 0.3042 | 68.484 | -1.0000 | 0.0005 | +5.90e-03 / +1.11e-03 |
| thawing | 1414.266 | -2.144 | 1426.266 | 1458.555 | 0.3112 | 67.450 | -0.9440 | -0.0723 | +1.13e-10 / +0.00e+00 |
| cpl | 1411.580 | -4.830 | 1425.580 | 1463.250 | 0.3122 | 67.577 | -0.8750 | -0.4149 | -1.28e-09 / +0.00e+00 |

### theta_DESY5

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 1659.037 | +0.000 | 1669.037 | 1696.638 | 0.3096 | 67.907 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 1659.037 | +0.000 | 1669.037 | 1696.638 | 0.3096 | 67.907 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 1659.032 | -0.004 | 1671.032 | 1704.154 | 0.3109 | 67.757 | -1.0013 | -0.0038 | -3.03e-03 / -3.74e-03 |
| running | 1658.995 | -0.041 | 1670.995 | 1704.117 | 0.3109 | 67.725 | -1.0000 | -0.0003 | -3.04e-03 / -5.76e-04 |
| thawing | 1651.146 | -7.891 | 1663.146 | 1696.268 | 0.3177 | 66.694 | -0.8920 | -0.1635 | +2.09e-10 / +0.00e+00 |
| cpl | 1645.468 | -13.569 | 1659.468 | 1698.110 | 0.3194 | 66.859 | -0.7877 | -0.6699 | -1.24e-09 / +0.00e+00 |

### theta_Union3

| Model | chi2 | Delta chi2 | AIC | BIC | Omega_m | H0 | w0 | wa | Fractional H^2 shift at z=1090 / 1e9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| lcdm | 39.112 | +0.000 | 49.112 | 57.300 | 0.3066 | 68.134 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| rigid | 39.112 | +0.000 | 49.112 | 57.300 | 0.3066 | 68.134 | -1.0000 | 0.0000 | +0.00e+00 / +0.00e+00 |
| entropic | 38.854 | -0.258 | 50.854 | 60.679 | 0.2968 | 69.344 | -0.9906 | 0.0280 | +2.41e-02 / +2.99e-02 |
| running | 38.933 | -0.179 | 50.933 | 60.759 | 0.3036 | 68.548 | -1.0000 | 0.0005 | +6.66e-03 / +1.26e-03 |
| thawing | 35.422 | -3.690 | 47.422 | 57.247 | 0.3175 | 66.709 | -0.8935 | -0.1608 | +2.07e-10 / +0.00e+00 |
| cpl | 28.884 | -10.229 | 42.884 | 54.347 | 0.3261 | 66.177 | -0.7157 | -0.8597 | -1.21e-09 / +0.00e+00 |

### 68 percent posterior intervals with nominal Planck priors

Endpoints are 16th and 84th percentile estimates using bounded flat raw-parameter priors and 512 Sobol importance draws per fit. The thinning due to bounds and the effective sample size are recorded. A bound-active fit remains prior-sensitive.

| Dataset | Model | Omega_m | H0 | w0 | wa | Effective samples |
|---|---|---|---|---|---|---:|
| rd_om_PantheonPlus | lcdm | [0.2985, 0.3077] | [68.3156, 69.1104] | [-1.0000, -1.0000] | [0.0000, 0.0000] | 369.9 |
| rd_om_PantheonPlus | rigid | [0.2985, 0.3077] | [68.3156, 69.1104] | [-1.0000, -1.0000] | [0.0000, 0.0000] | 369.9 |
| rd_om_PantheonPlus | entropic | [0.2985, 0.3079] | [68.2144, 69.1602] | [-1.0067, -0.9915] | [-0.0202, 0.0254] | 330.1 |
| rd_om_PantheonPlus | running | [0.2986, 0.3077] | [68.3518, 69.1462] | [-1.0000, -1.0000] | [-0.0130, 0.0050] | 285.7 |
| rd_om_PantheonPlus | thawing | [0.3039, 0.3147] | [67.3946, 68.4284] | [-0.9662, -0.9039] | [-0.1381, -0.0402] | 258.6 |
| rd_om_PantheonPlus | cpl | [0.3052, 0.3174] | [67.1745, 68.3939] | [-0.9302, -0.8175] | [-0.6318, -0.1539] | 291.7 |
| rd_om_DESY5 | lcdm | [0.3006, 0.3098] | [68.1523, 68.9404] | [-1.0000, -1.0000] | [0.0000, 0.0000] | 370.1 |
| rd_om_DESY5 | rigid | [0.3006, 0.3098] | [68.1523, 68.9404] | [-1.0000, -1.0000] | [0.0000, 0.0000] | 370.1 |
| rd_om_DESY5 | entropic | [0.3013, 0.3107] | [67.9083, 68.8361] | [-1.0021, -0.9867] | [-0.0063, 0.0394] | 331.0 |
| rd_om_DESY5 | running | [0.3007, 0.3098] | [68.1809, 68.9756] | [-1.0000, -1.0000] | [-0.0128, 0.0065] | 295.3 |
| rd_om_DESY5 | thawing | [0.3078, 0.3172] | [67.0926, 67.9519] | [-0.9326, -0.8873] | [-0.1707, -0.0904] | 154.1 |
| rd_om_DESY5 | cpl | [0.3130, 0.3252] | [66.4055, 67.5630] | [-0.8426, -0.7215] | [-0.9381, -0.4129] | 295.6 |

## S4 — formal and artifact checks

Lean 4.36.0 checks 26 parametric public theorems with no imports, sorries, warnings or theorem dependencies on axioms, and rejects all 26 targeted live statement mutations. The formal arithmetic handles signed differences of nonnegative integer representatives. The covariance theorem verifies the polynomial inequality behind the two-row Gram-factor sign after clearing rational denominators and ordering each pair, with row-symmetry and null checks. It does not formalize general real matrix inversion or positive definiteness of an observational file. Cholesky factorization is checked numerically when loading each covariance. The five live HTTPS declaration responses have zero sorries and axioms and match Wave 54 signature digests and declaration counts. All five live repo SHAs are recorded, with the four project declarations returned at a newer head. There were no hosted proof writes. Three figures have Arial-only embedded fonts, vector-only PDF/SVG and 300-dpi PNG. [Lean source](lean/Wave57B1SequesteredCC.lean) · [Lean audit](results/lean.json) · [HTTPS responses](results/pins.json)

All calculations used local CPU. Replay uses the archived inputs and requires Python with NumPy, SciPy, mpmath and Pillow, Poppler's pdffonts and pdfimages, and Lean 4.36.0 via PATH, LEAN_BIN or a standard elan toolchain location. The figure rendering command also needs Matplotlib and Arial. Full likelihood statistics and posterior intervals are in [S3 machine-readable results](results/s3.json).
