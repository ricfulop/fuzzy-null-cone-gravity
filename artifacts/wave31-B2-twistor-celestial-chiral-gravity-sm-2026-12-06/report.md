# Wave 31 B2 · 4D twistor and celestial gravity audit

**`SCOPED_OBSTRUCTION_4D_TWISTOR_CELESTIAL`**

The tested Witten–Berkovits spectrum has a spin-2 dipole. The stipulated SM spectrum with a common 6D chirality has an irreducible hypercharge–color anomaly. The literal pure BF product theory fails a separate single-axion factorization test, and the published fourth-order scalar has no positive spectral representation under standard local Lorentzian continuation. The Einstein sector separately requires curvature-cubed renormalization. A different twistor matter complex or physical spectrum remains an open construction.

Link 1 stays `PARTIAL`. Link 3 full pass and Link 4 day-0 pass are false. Gate 5 stays `OPEN`. The calculations use the specified SM multiplets and documented comparison theories. `fabricated_proxy_spectrum_used = false`. Remote cost was `$0` with zero tracked cloud runs.

[Exact results](results.json) · [Sources and hashes](source_provenance.json) · [Verification](verification.json) · [Artifact SHA-256 manifest](SHA256SUMS)

## 1. Twistor strings and the helicity-two pole

**Witten and Berkovits–Witten.** The $\mathbb{CP}^{3|4}$ B-model and open twistor string have $\mathcal N=4$ conformal supergravity. Berkovits–Witten derive the helicity-$\pm2$ plane-wave and dipole partners, with nondiagonalizable translations. Write $x=-k_\mu k^\mu$ in mostly-plus signature. The curvature identity $C^2=E_4+2R_{\mu\nu}^2-\tfrac23R^2$ and $R^{(1)}_{\mu\nu}=-\tfrac12\Box h^{\rm TT}_{\mu\nu}$ give kernel $\alpha x^2$ per transverse-traceless polarization from $\alpha\int C^2$. The actual flat conformal theory therefore has a double pole in each helicity. For comparison a positive Einstein term gives $K=Ax+\alpha x^2$ with $A>0$. If $m^2=-A/\alpha>0$, the propagator is $iA^{-1}[1/x-1/(x-m^2)]$ and the massive pole has negative residue. In Witten's model the conformal and YM interactions share the coupling. In the open model the kinetic action scales as $g_s^{-2}(k\operatorname{tr}F^2+C^2)$ up to field conventions. Keeping $k/g_s^2$ fixed while sending $k\to 0$ falls outside positive integer unitary current-algebra levels. Neither construction gives an independent Einstein Planck scale for a healthy interacting spin-2 sector. [Witten](https://www.alphaxiv.org/pdf/hep-th/0312171v2), [Berkovits–Witten §§4.2, 7](https://www.alphaxiv.org/pdf/hep-th/0406051v2?page=38)

**Skinner and criticality.** Skinner's genus-zero theory gives 4D $\mathcal N=8$ Einstein supergravity. Its helicity counts are $1,8,28,56,70,56,28,8,1$ from $+2$ to $-2$ in half-unit steps. The massless multiplet has no independent chiral SM gauge/matter sector. Higher genus is discussed in §5.2. Mason–Skinner's original bosonic and type-II models have worldsheet central charges $2(D-26)$ and $3(D-10)$. Criticality of these formulations by itself establishes neither a tensionful string tower nor a conventional moduli space. Geyer–Lipstein–Mason obtain Einstein tree amplitudes in a different 4D ambitwistor model with arbitrary supersymmetry, including zero. Their bare Einstein worldsheet gauge anomaly condition selects $\mathcal N=8$. The tree-level counterexample rules out the proposed dichotomy at that level. None of these examples constructs a quantum Lorentzian completion with three chiral SM generations. [Skinner §§4.4, 5.2](https://www.alphaxiv.org/pdf/1301.0868v1?page=41), [Mason–Skinner Eqs. (3.7), (4.23)](https://www.alphaxiv.org/pdf/1311.2564v1), [Geyer–Lipstein–Mason p. 4](https://www.alphaxiv.org/pdf/1404.6219v2?page=4)

## 2. Six-dimensional anomalies and Green–Schwarz exchange

### Conditional Weyl spin index

Use normalized curvature roots $iF/(2\pi)$, $A=\operatorname{tr}_{\mathbf3} F_3^2$, $B=\operatorname{tr}_{\mathbf2} F_2^2$, $C=\operatorname{tr}_{\mathbf3}F_3^3$, and $y=F_Y$ with the stated hypercharges. For a Weyl multiplet of chirality $\sigma=\pm1$ the local spin index is
$$ I_8=\sigma\left[\frac{\operatorname{tr}_R F^4}{24}
 -\frac{p_1\operatorname{tr}_R F^2}{48}
 +\frac{\dim R}{5760}(7p_1^2-4p_2)\right]. $$
For real tangent vector traces of these normalized roots, $p_1=Q/2,\ p_2=Q^2/8-U/4$ with $Q=\operatorname{tr}R^2,\ U=\operatorname{tr}R^4$. The sign of the mixed term follows from using the Chern character roots, including the factor $i$. [Ohmori–Shimizu–Tachikawa–Yonekura, Appendix A](https://www.alphaxiv.org/pdf/1408.5572v2?page=26)

The exact tensor-product weight sum for $3[(3,2)_{1/6}+(\bar3,1)_{-2/3}+(\bar3,1)_{1/3}+(1,2)_{-1/2}+(1,1)_1]$ with common positive 6D chirality gives
$$\begin{aligned}
 \sum \operatorname{tr} F^2 &=12A+12B+10y^2,\\
 \sum \operatorname{tr} F^4 &=6A^2+6B^2+18AB+8yC+11Ay^2+6By^2+\tfrac{95}{18}y^4.
\end{aligned}$$
Thus the $I_8$ coefficients of $yC,Ay^2,By^2,y^4,Qy^2$ are $1/3,11/24,1/4,95/432,-5/48$. The pure tangent terms are $U/128+5Q^2/512$. The quadratic invariant generators are $A,B,y^2,Q$. Any product of their linear combinations is even under reversing color Cartan roots. The $yC$ term is odd, so no sum of such products can cancel it. $U$ is also independent on a general spin tangent background. Three positive-chirality sterile Weyl neutrinos only change the signed dimension from 45 to 48. The ordinary Higgs scalar contributes no Weyl spin index. A chiral Higgs partner changes the problem.

The same representations in 4D give $\sum\operatorname{tr} F=\sum\operatorname{tr} F^3=0$ and 12 weak doublets, an even count for the usual $SU(2)$ global anomaly. The 6D control $Q_+,u^c_-,d^c_-,L_+,e^c_-,\nu^c_-$ has zero signed dimension, zero $yC$, quadratic trace $12B-6y^2$ and quartic $6B^2+18AB-9Ay^2+6By^2-\tfrac92 y^4$. Using left-handed 4D labels for conjugate reps leaves even-degree traces unchanged when the entire gauge representation is conjugated. Its 12 same-sign weak doublets meet the paper's mod-six constraint on net doublets. The remaining reducible anomaly is the sort addressed by the tensor Green–Schwarz mechanism in that 6D spacetime model. Constructing and quantizing a chiral SM complex on twistor space is a separate step. [Dobrescu–Poppitz pp. 3–6](https://www.alphaxiv.org/pdf/hep-ph/0102010v2?page=4)

![Exact spin-index coefficients](sm_spin_index.png)

The common-chirality color-cubic coefficient survives sterile neutrinos and Higgs scalars. The opposite-chirality control removes it. The dots and diamonds use exact coefficients displayed at decimal positions, without sampling uncertainty. [Vector PDF](sm_spin_index.pdf)

### Adjoint trace identities and the actual holomorphic determinant

For $P_j=\operatorname{tr}_{\rm def} F^j$, use defining dimension $2n$ for $Sp(n)$ and $N$ for $SO(N)$. Expansion of the root sums gives these identities for general rank.

| Algebra | $\operatorname{Tr}_{ad} F^2$ | $\operatorname{Tr}_{ad}F^4$ | Single-square cases in defining normalization |
|---|---:|---:|---|
| $SU(N)$ | $2NP_2$ | $2NP_4+6P_2^2$ | $SU(2):8P_2^2$, $SU(3):9P_2^2$ |
| $SO(N)$ | $(N-2)P_2$ | $(N-8)P_4+3P_2^2$ | $SO(8):3P_2^2$, and $SO(3):P_2^2/2$ locally aliases $SU(2)$ |
| $Sp(n)$ | $(2n+2)P_2$ | $(2n+8)P_4+3P_2^2$ | $Sp(1):8P_2^2$ |

For $SU(N)$ the roots are $z_i-z_j$, with $\sum z_i=0$. For $SO$ and $Sp$ the common roots are $\pm z_i\pm z_j$ with distinct indices, augmented by $\pm z_i$ for odd $SO$ and $\pm 2z_i$ for $Sp$. Expanding fourth powers and summing signs leaves only even products of the coordinates in the latter families. The nonfactorizing ranks follow by evaluating $P_4/P_2^2$ on one and two axes, or on $(1,-1,0,\ldots)$ and $(1,1,-1,-1,0,\ldots)$ for $SU(N\ge4)$. The $SO(2)$ adjoint is neutral. The $SO(4)$ quartic is a sum of two simple-factor squares of rank two. The Pfaffian coefficient in the $SO(8)$ adjoint quartic is zero. For $(E_6,E_7,E_8,F_4,G_2)$, the ratios $\operatorname{Tr}_{ad}F^4/(\operatorname{Tr}_{ad}F^2)^2$ are $(1/32,1/54,1/100,5/108,5/32)$. These use the **adjoint** quadratic trace. The code evaluates every independent component of the fourth root-moment tensor and compares it with the symmetrized square of the second moment. Costello's pure gauge condition allows these simple algebras. His $SO(N)$ matter example subtracts $(N-8)P_4$ for $N\ge8$ under the stated defining-matter anomaly rule. [Costello Eqs. (1.2.2)–(1.2.4)](https://www.alphaxiv.org/pdf/2111.08879v1?page=4), [Costello–Paquette](https://www.alphaxiv.org/pdf/2204.05301v1)

The actual coupled holomorphic BF and Poisson-BF determinant has bare invariant
$$I_8^{\rm hol}=\operatorname{ch}_4(ad)-\tfrac1{12}\operatorname{ch}_2(ad)\operatorname{ch}_2(T\mathbb{PT})+\tfrac{1+\dim G}{20}\operatorname{ch}_4(T\mathbb{PT}).$$
On the Hamiltonian fibration of the derivation the active tangent curvature has two opposite roots. Thus $\operatorname{tr}R_{\rm vert}^4=q^2/2$ for $q=\operatorname{tr}R_{\rm vert}^2$. With $T_j=\operatorname{Tr}_{ad}F^j$ this gives $T_4/24-T_2q/48+(1+\dim G)q^2/960$. The additional $\eta$ loop in Eq. (5.23) changes $1+\dim G$ to $2+\dim G$. Equations (5.22)–(5.26) require $(2+\dim G)\lambda_{ad}=5/2$ with $\lambda_{ad}=T_4/T_2^2$ for a single $\eta$ to cancel the three terms for a simple group. All the factorizing simple algebras above satisfy it. [Bittleston–Skinner–Sharma Eqs. (3.24), (5.26)](https://www.alphaxiv.org/pdf/2208.12701v3?page=39)

Replacing the gauge group in the **literal BF system** by the SM product gives $T_2=6A+4B$ and $T_4=9A^2+8B^2$ with neutral adjoint hypercharge. The gauge quartic already has rank two, which excludes one Green–Schwarz square. Including the $\eta$ loop gives $T_4/24-T_2q/48+14q^2/960$ of rank three and determinant $-1/7680$. The literal BF system has no SM chiral matter complex. A proposed new complex requires its own bundle signs, tangent twists and determinant calculation. The ordinary 6D spin index computed above gives a conditional obstruction, and its pure tangent traces cannot be substituted for the Hamiltonian holomorphic curvature traces.

Costello–Paquette–Sharma's Burns example is $SO(8)$ WZW$_4$ coupled to scalar-flat Kähler gravity, with a separate $Sp(N)$ gauging in the two-dimensional algebra. Bittleston–Costello–Zeng is arXiv `2412.02680` and describes a self-dual gauge construction including symplectic gauge groups and matter. `2302.00770` is Costello's *Bootstrapping two-loop QCD amplitudes*. These sectors do not supply the chiral SM–Einstein construction. [Costello–Paquette–Sharma](https://www.alphaxiv.org/pdf/2208.14233v1), [Bittleston–Costello–Zeng](https://www.alphaxiv.org/pdf/2412.02680v2), [Costello](https://www.alphaxiv.org/pdf/2302.00770v5)

### Local Lorentzian scalar poles

The published axion has a fourth-order flat kernel proportional to $x^2$. For the comparison deformation $x(x-m^2)$, using the conventional Feynman prescription,
$$\frac{1}{x(x-m^2)}=\frac{1}{m^2}\left(\frac{1}{x-m^2}-\frac{1}{x}\right).$$
The auxiliary matrix $\left(\begin{smallmatrix}-m^2 x&x\\x&-1\end{smallmatrix}\right)$ has determinant $-x(x-m^2)$ and its two-derivative kinetic matrix has determinant $-1$. Its two kinetic directions therefore have opposite signs for every real mass parameter. The nonzero Hessian in the highest time derivative also gives the Ostrogradsky instability for the ordinary real local scalar. At the exact $m^2=0$ dipole the spectral distribution would be proportional to a derivative of a delta function. A nonnegative spectral measure gives at most a simple isolated pole. These conclusions apply to physical channels with nonzero overlap and the usual positive-metric quantization. A change in physical state space, contour or dynamics requires a positive scattering construction. [Costello Eq. (1.2.4)](https://www.alphaxiv.org/pdf/2111.08879v1?page=4), [Bittleston–Skinner–Sharma §§5–7](https://www.alphaxiv.org/pdf/2208.12701v3)

![Lorentzian pole residues](lorentzian_residues.png)

For $m^2>0$ the residues multiplied by $m^2$ are exactly $-1$ and $+1$. Flipping the overall sign interchanges them. The exact fourth-order pole is their coalescing limit. [Vector PDF](lorentzian_residues.pdf)

At fixed sources the $M_{\rm GS}\to\infty$ comparison deformation removes the exchange at fixed $x\ne0$ as $-1/(M_{\rm GS}^2 x)$. Turning off the source couplings has the same effect. The one-loop twistor anomaly is still present and the originally canceled all-plus/form-factor contribution reappears in the relevant chiral sector. Rescaling each fixed-shape coupling by $M_{\rm GS}$ retains $1/x$ dependence, so it cannot reproduce the required $1/x^2$ exchange at generic momenta and leaves the stated fixed-coupling expansion. The original kinetic operator carries no adjustable heavy pole. Any exact resummation that preserves a physical double pole also preserves its incompatibility with spectral positivity.

## 3. Celestial algebra and loop constraints

Strominger's $w_{1+\infty}$ organizes positive-helicity tree soft symmetries of asymptotically flat gravity. Bittleston finds a one-loop associativity failure in the holomorphic collinear OPE of the self-dual sector, related to the all-plus amplitude. The fourth-order axion and certain matter choices restore specific chiral associativity relations. This constrains the undeformed OPE and the stated constructions. It leaves open other quantum asymptotic algebras and does not imply that every chiral algebra has $c=0$. The chiral correlator, form-factor and selected higher-loop amplitude results give no full non-self-dual, positive Lorentzian SM–Einstein quantum completion. [Strominger](https://www.alphaxiv.org/pdf/2105.14346v2?page=1), [Bittleston p. 5](https://www.alphaxiv.org/pdf/2211.06417v3?page=5), [Costello–Paquette](https://www.alphaxiv.org/pdf/2201.02595v3)

**One-loop scattering.** For massless, minimally coupled loop fields the exact all-plus four-graviton amplitude is
$$-\frac{i}{(4\pi)^2}\left(\frac{\kappa}{2}\right)^4
 \left(\frac{[12][34]}{\langle12\rangle\langle34\rangle}\right)^2
 \frac{N_b-N_f}{240}(s^2+t^2+u^2).$$
In the SM symmetric-phase massless limit the four real scalar components, 12 vectors, 45 Weyls, and two graviton helicities give $N_b-N_f=30-90=-60$. Three additional sterile Weyls give $-66$. Pure GR gives $2$. The calculated coefficient is therefore $-30$ times the pure-gravity value in the minimal field-count limit and $-33$ with sterile Weyls. Thresholds and other external fields/helicities require their own calculation. [Doran–Monteiro–Wikeley Eq. (A.14)](https://www.alphaxiv.org/pdf/2312.13267v2?page=32), [Bern et al. Eq. (2.5)](https://www.alphaxiv.org/pdf/2611.12096v1?page=8)

**One-loop background curvature.** For the parity-even combination $(c_{\rm Weyl} C^2-a_{\rm Euler}E_4)/(4\pi)^2$ the free matter weights are $c_{\rm Weyl}=(n_s+3n_{\rm Weyl}+12n_v)/120$ and $a_{\rm Euler}=(2n_s+11n_{\rm Weyl}+124n_v)/720$. The minimal SM gives $(283/120,1991/720)$. With three sterile Weyls the pair is $(73/30,253/90)$. The Higgs adds the heat-kernel density $2(\xi-1/6)^2R^2/(4\pi)^2$ for curvature coupling $\xi$, which vanishes at conformal coupling and is $R^2/[18(4\pi)^2]$ at minimal coupling. The $\Box R$ term is scheme dependent. In pure on-shell vacuum gravity the Ricci invariants are removable at this order and the Euler term is topological in exactly four dimensions. In the SM-coupled EFT a field redefinition can transfer Ricci operators into matter operators. A background $C^2$ divergence alone does not introduce an exact asymptotic ghost pole in a perturbative EFT. [Duff Eqs. (30)–(31)](https://www.alphaxiv.org/pdf/hep-th/9308075v1?page=15), [Bastianelli–Martelli](https://www.alphaxiv.org/pdf/1610.02304v2)

**Two-loop curvature cubic.** In $D=4-2\epsilon$, Bern et al. give pure GR an $R_{\alpha\beta}{}^{\gamma\delta}R_{\gamma\delta}{}^{\rho\sigma}R_{\rho\sigma}{}^{\alpha\beta}$ counterterm coefficient $-209(\kappa/2)^2/[1440(4\pi)^4\epsilon]$ in their curvature convention. The pole in its all-plus matrix element has coefficient $209/24$ multiplying $K/\epsilon$, where $K=i(\kappa/2)^6 stu\, ([12][34]/(\langle12\rangle\langle34\rangle))^2/(4\pi)^4$. The infrared-subtracted $\ln\mu^2$ coefficient is $-K/4$ in pure GR. Evanescent counterterms change UV poles independently of physical scale dependence. The identical-helicity cut relation gives a state-count log coefficient $-(N_b-N_f)/8$ in units of $K$, yielding $15/2$ for the free massless minimally coupled SM field count and $33/4$ including free sterile Weyls. This is an application of a state-count formula in that limit, with no independent coupled two-loop evaluation here. Gravity plus one Weyl gives zero logarithm in the recent direct calculation, which illustrates the role of the spectrum and the distinction from its UV pole. The full interacting GR+SM two-loop pole and other helicity channels were not computed. The nonzero pure-gravity on-shell operator and the one-loop tests show that the audited chiral algebra does not close the original Einstein couplings. [Bern et al. Eqs. (7)–(10)](https://www.alphaxiv.org/pdf/1507.06118v1?page=4), [Bern et al. Eqs. (4.23)–(4.26)](https://www.alphaxiv.org/pdf/2611.12096v1?page=28)

## 4. Certified Link 1 floor and phenomenological tests

All Link 1 claims come from the four reports and their underlying receipts at pinned baseline `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. The upstream continuum solvers were not rerun for this track. The shared scales in the table are $\epsilon=m_{\rm IR}/M\in\{H_0/m_e,10^{-10},10^{-6}\}$ at $M=m_e$.

| Lane | Certified floor used here |
|---|---|
| A5 | Common conditional slice with $c_1=28.01$ and binding $\tilde b$ ceilings $(2539355299168082207482407,234817,504)$. The physical downward-transferred bounds are approximately $(4.779977\times10^{27},4.420097\times10^8,9.487086\times10^5)\ {\rm GeV}^{-1}$. $h\gamma$ and full coupled-channel positivity remain open. |
| A1c | Weakly coupled Einstein–Maxwell five-sum-rule matrix with non-diagonal even-spin PSD for the stated all-spin continuum and the $I_{\beta^2}$ correction. RN-WGC is evaluated in its harmonized mostly-plus EFT. A5 records $\beta_{\rm SM}$ near $+24.710$ to $+26.653\ {\rm GeV}^{-2}$ across specified light-spectrum choices. |
| A2d | Repaired $g_5$-free $hh$ $R^3/B_4$ functionals on the all-spin continuous heavy domain with the stated IR excisions. Joint raw $Mb$ ceilings $(32352662580064876080291995,2991706,6444)$. The exact $B_4$ tail floor used for transfer is $26509/1000$. |
| A3g | Specified $h\psi$ functionals at all spins and continuous masses. Raw ceilings are one below their $\tilde b$ values, giving $(84390605673628285723165963,7803746,16811)$. |

A negative residue gives negative spectral weight if its state couples through a real nonzero normalized source to a physical channel. A dipole also fails the nonnegative spectral measure hypothesis. This obstructs invoking the Wave 25 certificates directly. There is no computed shift in their ceilings or in the allowed Wilson coefficients. Such a comparison requires matched amplitudes and their normalization, IR scale, and source overlap. [Pinned file hashes and paths](source_provenance.json)

**GUT subcases.** A common-chirality $SU(5)$ $\mathbf{10}+\bar{\mathbf5}$ gives quartic $-2P_4+3P_2^2$ per generation. A common-chirality $\mathrm{Spin}(10)$ $\mathbf{16}$ gives $-P_4+\tfrac34P_2^2$ with $P_j$ in the vector $\mathbf{10}$. These follow by summing antisymmetric-tensor weights and even-parity spinor weights, respectively. Three copies retain the primitive quartic. Exceptional adjoint factorization admits local chiral anomaly cancellation with the cited extra fields, and still leaves the local Lorentzian pole defect. A different nonperturbative spectrum could change the conclusion only with an explicit positive factorization and a derived chiral SM sector.

**Observables.** The PDG 2026 reference Higgs mass is $125.13\pm0.11$ GeV. For the oblique fit with $U=0$, PDG Table 10.8 gives $S=0.008\pm0.071$ and $T=0.021\pm0.055$ with correlation $0.92$. Electroweak precision matching requires a breaking and mass mechanism, Higgs couplings and calculated precision corrections. None follows from the trace or factorization test. [PDG 2026 electroweak review §10.4.2 and Table 10.8](https://ccwww.kek.jp/pdg/2026/reviews/rpp2026-rev-standard-model.pdf)

Lee et al. report a gravitational-strength single-Yukawa exclusion at $38.6\,\mu{\rm m}$ at their 95% crossing, corresponding to about 5.11 meV by $\hbar c/\lambda$. Their potential has a Yukawa term $-\alpha Gm_1m_2 e^{-r/\lambda}/r$. A hypothetical nonderivative source for the massless dipole instead has a static $1/\boldsymbol{k}^4$ kernel, whose transform is $-r/(8\pi)$ up to an IR constant. The actual topological-density couplings do not furnish an ordinary matter monopole source. No fifth-force strength or range was assigned to $\rho$. [Lee et al. pp. 1, 5](https://www.alphaxiv.org/pdf/2002.11761v1?page=5)

The Super-Kamiokande 90% CL partial lifetimes exceed $2.4\times10^{34}$ years for $e^+\pi^0$ and $1.6\times10^{34}$ years for $\mu^+\pi^0$. The electron-mode value corresponds to a partial width of at most about $8.69\times10^{-67}$ GeV. Applying it requires baryon-violating Wilson coefficients, heavy thresholds, flavor structure and hadronic matrix elements. No decay rate was obtained from the quartic invariant. [Super-Kamiokande](https://www.alphaxiv.org/pdf/2010.16098v2?page=1)

## Verification scope

Task 0 was committed before calculation at `cb2c8c56e0f29a13a44ebf92e3105150e7fc96c0`. The receipts record exact byte identity, all three quarantine exit codes, the Pure-Init proofs, and the live negative controls. Explicit weights were checked at 125 decimal digits in addition to exact symbolic calculations. The computational evidence covers these anomaly polynomials, propagator residues and checked loop coefficients. An actual SM twistor lift, its global holomorphic anomalies, the full interacting two-loop GR+SM pole, and a successful phenomenological matching remain unresolved.

Reproduction in the branch worktree uses Lean 4.36.0, independently verified Arial fonts, and the dependency versions in the verification receipt. From the repository root run the following.

```sh
track=exploratory/wave31_B2_twistor_celestial_chiral_gravity_sm
nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project \
  --with sympy==1.14.0 --with mpmath==1.3.0 --with matplotlib==3.11.2 \
  python -W error "$track/reproduce.py" --check
```
