# Wave 30-D methods

## Reproduction

From the repository root, set the environment and run the audit. The commands use Lean 4.36.0, Python 3.12.11, Arial TrueType and Poppler's `pdffonts`. Set `LEAN_BIN` if Lean 4.36.0 is outside PATH and `ARIAL_TTF` if Arial is outside the macOS supplemental font directory and the font manager.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
cd exploratory/wave30_D_dark_dimension_radion_proton_casimir
nice -n 19 uv run --no-project --python 3.12.11 --with scipy==1.18.1 --with matplotlib==3.11.2 --with pytest==9.2.0 --with numpy==2.5.5 python -m pytest -p no:cacheprovider -W error
nice -n 19 uv run --no-project --python 3.12.11 --with scipy==1.18.1 --with matplotlib==3.11.2 --with pytest==9.2.0 --with numpy==2.5.5 python reproduce.py --check
```

Omit `--check` to regenerate the JSON, PNG and PDF. Replay compares bytes, checks the three frozen SHA-256 digests against the initial freeze commit, verifies the four Wave 25 tree objects against the baseline, compiles the certificate, runs the eight mutated sources independently and checks embedded fonts. The Lean source uses the implicit prelude and proves nine arithmetic statements. Kernel rejection of a mutation tests the specified statement and proof at that site. The certificate covers the one-term radion signs, finite charge arithmetic, benchmark interval comparisons and a likelihood counterexample. Observational kernels, localization and string dynamics rely on their stated physical premises.

## Conventions and radion calculation

Use the physical interval `0 ≤ y ≤ πR`, with $R=R_0 b$, $g_J=b^{-1}g_E$, $M_P^2=\pi R_0M_5^3$, a canonically normalized $\phi=\sqrt{3/2}M_P\ln b$ and $D=b\partial_b$. The $M_5$ conversion uses the interval Einstein–Hilbert action over the fundamental domain. A covering-circle action gives $M_5$ smaller by $2^{1/3}$. The baseline gap is $1/R_0$ and the Einstein-frame gap off that radius is $b^{-3/2}/R_0$. The simplified species convention is $\Lambda_{\rm sp}^3=M_P^2/R_0$ before polarization, tower and lattice-count coefficients.

After removing the uncompactified term and local orbifold terms, the nonlocal Jordan energy per physical free polarization is
$$
V_J(M,\theta)=\frac{(-1)^{F+1}3}{128\pi^6 R^4}
\sum_{k\ge1}\frac{\cos(2\pi k\theta)}{k^5}
(1+x+x^2/3)e^{-x},\qquad x=2\pi k MR.
$$
This follows by Poisson summation of the Gaussian heat kernel and the closed form for $K_{5/2}$. The interval has half the covering-circle winding term for the indicated projected integer or half-integer tower. Local zero-mode subtraction terms are assigned to the renormalized local action. The bound on a 512-winding truncation is $3/(128\pi^6R^4)\,(4\cdot512^4)^{-1}$ per polarization. The graviton contributes five periodic polarizations. An assumed diagonal gravitino block needs the physical determinant, orbit parities, mass, goldstino realization and any partner determinants. Its action is not fixed by the radius.

For three massless 5D Dirac singlets with only one brane Yukawa matrix and no other boundary operators, diagonalize the Yukawa matrix into three singular directions. Each mass matrix has active row $(m_D,\sqrt{2}m_D,\sqrt{2}m_D,\ldots)$ and sterile entries $n/R$. At Euclidean momentum $p$, its $p^2+MM^\dagger$ Schur complement is $p^2+a p \coth(\pi Rp)$ with $a=\pi Rm_D^2$ from the partial-fraction expansion of $\coth$. The excited free determinant is proportional in its nonlocal part to $1-e^{-2\pi Rp}$. After the semi-infinite boundary subtraction the combined determinant is
$$
D_\nu(p)=1+\frac{a-p}{a+p}e^{-2\pi Rp},\qquad
V_{J,\nu}=-\frac{1}{4\pi^2}\int_0^\infty p^3\log D_\nu(p)\,dp.
$$
With fixed brane Yukawa and Higgs value in Jordan units, $m_D\propto R^{-1/2}$ and $a$ is held fixed. The $a=0$ identity recovers four free periodic fermionic polarizations. Analytic continuation or direct diagonalization gives $y\tan(\pi y)=\pi (Rm_D)^2$ and the active overlap $2/[1+\pi^2(Rm_D)^2+y^2/(Rm_D)^2]$. More general bulk masses and brane operators change both the winding determinant and the overlap.

A constant brane tension gives $A b^{-2}$ and a constant Jordan bulk density gives $B b^{-1}$. The classical flat Dirichlet Goldberger–Wise contribution for a real scalar is $b^{-2}E_{\rm GW}(\pi R)$, where
$$
E_{\rm GW}(L)=\frac{\mu}{2}\left[(v_0^2+v_L^2)\coth(\mu L)-2v_0v_L\,\mathrm{csch}(\mu L)\right].
$$
Vary the classical bulk scalar at fixed endpoint values and integrate its on-shell energy to a boundary term to obtain this expression. It tends to $(v_L-v_0)^2/(2L)$ at $\mu=0$. Include a separate scalar determinant if its quantum fluctuations are part of the model. The Goldberger–Wise formula assumes stiff walls and negligible metric backreaction. Writing the combined potential as $b^{-2}J(b)$, at the observed positive stationary point the curvature is $2(D^2J-4\Lambda_{\rm obs})/(3M_P^2)$. Fixing the tension to match the value does not establish a microscopic symmetry that protects that value.

For tension and a winding potential $C(b)$, $V_{,\phi\phi}=2(D^2+2D)C/(3M_P^2)$ at a stationary point. When all windings are massless, $A b^{-2}+C_0 b^{-6}$ has negative stationary curvature whenever its stationary energy is positive. Massive diagonal terms and the mixed-boundary potential admit a mass-independent ceiling. For a diagonal winding, the operator applies to $b^{-6}(1+x+x^2/3)e^{-x}$ with $x\propto b$. The resulting polynomial times $e^{-x}$ has coefficients $(24,24,32/3,8/3,1/3)$ and derivative $-e^{-x}(8x+8x^2+4x^3+x^4)/3\le0$. For the boundary determinant use the absolute bound $|(a-p)/(a+p)|\le1$ term by term in the log expansion. Acting on $b^{-2}e^{-t}$ with $t=2\pi kRp$ gives $b^{-2}(t^2+t)e^{-t}$. Its momentum integral is 24 times the corresponding massless winding integral. The one-loop mass ceiling follows by summing absolute weights for at most $5+12+8$ polarizations. This derivation assumes free diagonal gravitino terms and the stated neutrino boundary action.

For a coupled flat brane, the scalar force strength is $1/3$. The solar-limb diagnostic uses $|\gamma(r)-1|=2s/(1+s)$ and $s=e^{-m_r r}/3$ at $r=R_\odot$. It is a point-source Yukawa length comparison. Cassini actually constrains the fitted time-delay/frequency trajectory under its PPN model. Here the Casimir ceiling gives $m_r r\ll1$ even on AU scales, so the unscreened long-range result $|\gamma-1|=1/2$ is insensitive to a detailed massive refit. [Bertotti, Iess and Tortora](https://doi.org/10.1038/nature01997)

## Torque and stellar integrals

The coincident flat-endpoint spin-2 strength is $2\times4/3=8/3$ per mode relative to the massless tensor. The factor 2 comes from the normalized wavefunction at the endpoint and $4/3$ is the nonrelativistic massive spin-2 projector ratio. The requested geometric normalization $2$ per mode is also tabulated. For a scalar with induced-metric charge, add $(1/3)e^{-m_rs}$, where $s$ is the distance between mass elements. For a given azimuthal torque harmonic let $t(\lambda;\eta)$ denote the corresponding derivative and Fourier coefficient of the two-body Yukawa volume integral for the apparatus and nuisance values $\eta$. The template is $\alpha_0\sum_n t(R/n;\eta)+\alpha_s t(m_r^{-1};\eta)$. The Newtonian trajectory and nuisance priors have to be fit jointly with this template. The pointwise force tail uses $q=e^{-s/R}$ and the sum of $(1+ns/R)q^n$ starting at $n=N+1$. Multiply the fractional point-force bound by the integral of unsigned Newtonian torque weights for an absolute torque-error bound. The direct force ratio cannot bound a relative harmonic in the presence of cancellations. [Lee et al., pp. 4–5](https://www.alphaxiv.org/pdf/2002.11761?page=4)

For an aligned flat-foil control, use Lee Tables 4.1 and 4.3 for foils 1 and 2, with uniform density contrast in rectangular wedges. For a single harmonic the common angular and density factors cancel in the unit-strength torque ratio. With $H_m(k)=\int_{r_i}^{r_o}dr\,r J_m(kr)$ for each foil and $\alpha=(k^2+\lambda^{-2})^{1/2}$, integrate
$$
\int_0^\infty dk\, k H_{m,a}H_{m,p}
\frac{e^{-s\alpha}}{\alpha^3}
(1-e^{-t_a\alpha})(1-e^{-t_p\alpha})
$$
for each pole and divide by the same integral at $\lambda^{-1}=0$. The sum uses eight poles. Bound the integration tail with $|J_m|\le1$, the monotonic slope of $\alpha(k)$ and the finite annular areas. Bound the rest of the tower using $\alpha\ge(k+\lambda^{-1})/\sqrt2$ and $\alpha\ge\lambda^{-1}$. Two different quadrature grids test stability. These analytic bounds apply to omitted domains of the centered integral. Grid agreement is a numerical check on the retained domain. The centered-foil geometry omits the actual run-by-run tilt, lateral offsets, adjusted gap and calibrated nuisance effects. Add the radion as one more pole with its specified mass and strength when available. [Lee dissertation, Chapters 2, 4 and 11](https://hdl.handle.net/1773/45542)

For the Hannestad–Raffelt calculation use $n=1$, $\Omega_1=2$, $G_p(u)=u^p\sqrt{1-u^2}(19/18+11u^2/9+2u^4/9)$. The soft, nondegenerate, $s(x)=1$ SN loss is $Q_1=Q_0 (RT)\,25\pi^3/432$. At fixed $\omega$, the massive KK sum samples $G_0(m/\omega)$ at $m=n/R$. The Riemann-sum error over $u\in[0,1]$ is at most the step size times the total variation after extending the kernel by zero above 1. The kernel increases to one peak and then falls to zero, so its variation on that integration domain is at most $2(19/18+11/9+2/9)=5$. Integration against the thermal kernel gives the reported relative ceiling $10\ln2/[RT(g_1f_1)]$. For the stellar halo integrate $3r^2G_p(u)$ over $0\le r\le1$ and $1-0.1139(3-r^2)/2\le u\le1$. The angular average for trapping uses $p=0$ and the decay-weighted halo and heat use $p=4$. Multiply the latter by the independent Fermi integral in Eqs. (54) and (56). These calculations assume a Newtonian uniform core with the published temperature, density, timescale and orbit approximation. Use the corrected Tables III–VI and erratum rather than v1 decay rates. The Hardy combined limits add inverse radii channel by channel because the specified $n=1$ cooling luminosities are proportional to $R$ and have the same cap. Those progenitor models and the published approximate radius entries limit the precision. [Hannestad and Raffelt, v3](https://www.alphaxiv.org/pdf/hep-ph/0304029?page=8) [Hardy et al., Table 5](https://www.alphaxiv.org/pdf/2510.18975?page=15)

## Dark matter, flavor and neutrinos

Integrate the sourced continuum freeze-in source in Eq. (3.14) of Gonzalo et al. as a number emissivity, multiply by mass after redshifting to nonrelativistic matter, and divide by $sHT$ before integrating in temperature. The mass integral is $\int_0^\infty x^6K_1(x)dx=384$. The mode density is $1/m_{\rm KK}$, $g_*=g_{*s}=75.75$, and the paper's production factor 56 includes its overlap convention. Keep radiation domination, constant degrees of freedom, and negligible early decays for this calculation. The output is an injected matter-equivalent abundance before subsequent decay. For the near-threshold check use Eq. (22) of Langhoff for equal daughters with energy release of 100 gaps, the legacy benchmark's KK-number allowance. The comparator is a single exact kinematic channel in that limit, with the model-dependent overlap canceling. It is insufficient to define a cascade source term, which requires every $m_n$ and physical $\chi_{nml}$. [Gonzalo et al., Eqs. (3.14)–(3.19)](https://www.alphaxiv.org/pdf/2209.09249?page=12) [Langhoff, Eq. (22)](https://www.alphaxiv.org/pdf/2610.01825?page=3)

A candidate photon signal uses a mass- and redshift-dependent abundance $\rho_n(z)$ and $\Gamma_{\gamma\gamma,n}=c_n^2m_n^3/(80\pi M_P^2)$. The rest-frame number spectrum is $2\delta(E-m_n/2)$. For the Galaxy integrate $\rho_n/m_n$ times this rate and spectrum along the line of sight and fold into the instrument response. For extragalactic data integrate the comoving emissivity at energy $E(1+z)$ with weight $1/H(z)$ and transmission. For CMB and reionization the energy-weighted emissivity must be convolved with deposition kernels in redshift and energy for both photons and electrons, with the observed reionization history and nuisance parameters. The 2024 benchmark's fitted bounds specify its adopted evolving distribution. [Law-Smith et al., §§2–3](https://www.alphaxiv.org/pdf/2307.11048?page=7)

All fermion charges are left-handed. For the pure four-dimensional $\mathrm{Spin}\times\mathbb Z_N$ character admit the linear and cubic conditions of Hsieh, $2s_1=0\pmod N$ and $(N+1)(N+2)s_3=0\pmod{6N}$. In addition compute mixed nonabelian residues using doubled fundamental Dynkin index and baseline multiplicities, and integer-hypercharge mixed charge sums with $6Y$. This is a field-content test on the indicated product-group representations. Global quotients, both orbifold fixed points, possible local inflow, Green–Schwarz axion transformations, the actual gravitino and heavy chiral states all depend on the candidate. [Hsieh, §2.2](https://www.alphaxiv.org/pdf/1808.02881) [García-Etxebarria and Montero](https://www.alphaxiv.org/pdf/1808.00009)

For baryon selection, integer hypercharge neutrality and $3q_{B_3}\equiv6Y-3B\pmod9$ imply $\Delta B\in3\mathbb Z$. The order-three subgroup of proton hexality uses the opposite generator and the same selection rule. A local Lorentz scalar through canonical dimension nine contains at most six quark factors, so $|\Delta B|\le2$. The enumeration overcounts available monomials by allowing any hypercharge-neutral even-Weyl multisets and any required net Higgs charge, regardless of Lorentz or color contractions. It includes singlet neutrinos and conjugates. The selection argument also covers derivatives, field strengths and any uncharged insertions. New light baryonic exotics or fields breaking the remnant require a new analysis.

Use the predecessor's reference proton width $0.1m_p^5|C_p|^2$ to turn the lifetime into a coefficient target. Use operator-specific imaginary high-scale $K$-mixing coefficients from UTfit, with RG and matrix elements implicit in those limits. For the LFV dipole use $\Gamma=m_\mu^3 v^2 (|C_{e\gamma}^{e\mu}|^2+|C_{e\gamma}^{\mu e}|^2)/(8\pi)$ at low scales. The thermal sterile calculation uses entropy conservation for specified relativistic populations, $\Delta N_{\rm eff}=\tfrac12 g_F(10.75/g_{*s})^{4/3}$ with an added $\tfrac47 g_B(10.75/g_{*s})^{4/3}$ for bosons. Neither thermalization nor a population model is inferred from just the vacuum mixing angle.

## Inputs and custody

| Input | SHA-256 or Git tree |
|---|---|
| Wave 29 Route I report | `efbad37ad0d8e51794eac38f410b0cfdc2931f2cd12bbc949270d10e84933502` |
| Wave 29 Route I numerical record | `753c978494d3bbf6fd3a6c2e6de093eac467120fada25da6bc9bd9f28d045c3f` |
| Wave 29 Route II report containing N4 | `527cf1313305f73e270371773ce224b68bd07a5d4b4b52fd2236afc86b7d5244` |
| Wave 25 A5 | `0388e1994cc34af65f7060294073b69a85e2b156` |
| Wave 25 A1c | `68698e37451cb24d7fd30e22730ec65e674e1096` |
| Wave 25 A2d | `8e8206003e5d0b7a40a552f292c8302e5637956d` |
| Wave 25 A3g | `229c1366ac2c1efabe2710c11912034aed5775cb` |

Pinned origin baseline `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. The quarantine ancestry checks for `c3c4dca`, `a0a5f68`, and `417c8be` each returned 1. The Task-0 freeze is `981b63fcbef2565e27658d5c554683a6ecb7f7d7`. No remote runs or compute spend.
