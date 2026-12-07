# Wave 35 C1 — Bulk-gauged Wilson–Dirac slab and lepton-number matching

**Verdict** `SCOPED_OBSTRUCTION_BULK_GAUGE_OR_DOUBLING_WALL`. The literal spatial quartics preserve an onsite continuous lepton number. A three-family Standard Model wall has a nonzero lepton-number index in a unit weak instanton. A fixed-finite-width slab with those couplings therefore cannot produce the target wall with standard lepton charges, its weak instanton amplitudes, and an unbroken, fully decoupled remainder. The obstruction holds for all values of the quartic couplings under these premises. The interacting Golterman–Shamir question for a regulator that preserves only lepton triality remains open. [Machine-readable verdict and premises](w35c1_interface.json) · [Primary-source evidence](literature.md)

## 1. Active matter and gauge links throughout a finite slab

Use an open $w$-slice chain and one periodic physical lattice site per slice. Each slice contains a two-component Wilson spinor for four flavors of unit $\mathbb Z_2$ charge and a dynamical spatial loop link. Each transverse step has its own dynamical $\mathbb Z_2$ link, including the links adjoining the walls. Put one static unit charge at each endpoint in the two-particle sector. In the electric basis the transverse flux to the right of slice $s$ is the prefix matter parity plus the prefix static charge, taken mod two. Gauss's law gives $2^w\binom{8w}{2}$ basis states at fixed matter number. Each onsite, loop, transverse, or plaquette term was checked against the Gauss constraint during assembly. The Wilson spatial phase multiplies the $\sin\theta$ and $\cos\theta$ hopping terms, and its gauge link flips the spatial electric flux. The transverse rank-one Wilson hopping flips the corresponding transverse flux. An electric term of $0.35$ per unit of link flux and a plaquette product with coefficient $-K_s$ are included. The interaction at the mirror is an attractive equal-strength density interaction for two complementary flavor pairs, with pair exchange of half that strength. It gives a small finite spectral control with exact charge conservation.

The `uniform` case uses $K_s=0.18$, and the tapered case uses $K_s=0.18(0.4)^s$ with $s=0$ at the physical side. The tapered case changes magnetic stiffness while keeping independently quantized links. Separately, the background comparison solves the slab's linearized transverse Euclidean gradient flow with normalized amplitudes $e^{-s k^2}$, and the disk's regular interior mode with normalized $I_1(kr)/I_1(kR_{\rm in})$. Here $R_{\rm in}$ is the matching radius and the disk ratio has the regular $r/R_{\rm in}$ limit at $k=0$. A constant slab Fourier mode experiences zero damping. Prescribing bulk links as functions of a boundary field changes the constraint and dynamical-variable content, so the finite gauge spectrum cannot be assigned to either flow geometry. The disk comparison covers the regular interior solution, outside the matching rim. [Slab background flow, PDF p. 8](https://www.alphaxiv.org/pdf/2606.05306v2?page=8) · [Disk interior flow, PDF pp. 4–5](https://www.alphaxiv.org/pdf/2606.05305v1?page=5)

At mirror coupling $g=4$ the computed low energies are as follows. The charged column is the lowest energy in the selected dressed addition/removal sectors relative to their centered chemical potential. It is a sector threshold, independent of whether the lowest state has probe overlap.

| Width | Gauss-space dimension | Neutral gap, uniform | Neutral gap, tapered | Charged threshold, uniform | Charged threshold, tapered |
|---:|---:|---:|---:|---:|---:|
| 2 | 480 | 0.346077 | 0.346077 | 1.433154 | 1.433154 |
| 3 | 2,208 | 0.272272 | 0.227592 | 0.947289 | 0.974656 |
| 4 | 7,936 | 0.222083 | 0.197278 | 0.576421 | 0.649334 |

The two profiles coincide at width two, where there is one plaquette. The electric term and the assembled kinetic and magnetic terms have a nonzero commutator. The neutral ground state at $g=4$ concentrates both particles at the mirror. At width four its left chiral occupation is below $10^{-8}$ for both profiles. The falling neutral gap is a property of the two-particle Gauss sector as a whole. The interwall dressed response decreases over the sampled widths. The data leave both its asymptotic rate and the effect of changing physical volume unresolved. Hermiticity on the positive counting-inner-product Gauss space gives exact unitary $e^{-itH}$ and positive $e^{-\Delta\tau H}$. Conserved flavor blocks retain the full multiplicities of the low neutral levels. The width-two whole-matrix dense check verifies those levels and measures the unitarity residual. [Finite spectra, occupation profiles and residuals](results.json)

![Finite neutral gap and dressed between-wall response](coupled_slab.png)

*At width four the neutral gap depends on the mirror pair coupling in both gauge profiles. At $g=4$ and imaginary frequency $0.1$, the dressed off-diagonal elementary response falls between widths two and four. The matrices are deterministic. The figure has no sampling error bars.* [Vector figure](coupled_slab.pdf)

## 2. Free relativistic Wilson dispersion and interacting finite response

For $d=1,3$ set $m(\mathbf p)=0.75-\sum_a(1-\cos p_a)$ and $D_w=m(\mathbf p)I+S$, with $S$ the open lower shift. The two diagonal blocks of the Hamiltonian are $A,-A$ with $A=\sin p$ for $d=1$ or $A=-\sum_a\sigma^a\sin p_a$ for $d=3$. The off-diagonal blocks are $D_w\otimes I$ and its adjoint. This represents a nearest-neighbor Wilson operator in the physical directions and a chiral open step across the slab. Squaring gives exact bands $E^2=\sum_a\sin^2 p_a+\sigma_j(D_w)^2$. At the origin the trial vector with consecutive ratio $-0.75$ bounds the lightest $\sigma_j$ by $0.75^w$; Weyl's singular-value bound gives $\sigma_{w-1}\ge 0.25$ with descending ordering. At a nonzero zone corner, $|m|\ge 1.25$ gives $\sigma_{\min}\ge |m|-1\ge 0.25$. Finite $w$ has an avoided zero at the origin. Sending $w$ to infinity in the free operator gives opposite velocities in $d=1$ and a left-handed physical Weyl cone and a right-handed mirror cone in $d=3$. The pole weights and both projected elementary and equation-of-motion Green matrices are determined by the archived eigenpairs and the explicit Bloch Hamiltonian. For the complete free elementary field over both walls and all slices, $R=(z-H)^{-1}$ gives $H_{\rm eff}=-H$ at zero frequency in this convention.

![Free relativistic Wilson poles and doubler thresholds](wilson_dispersion.png)

*The two low bands hybridize near the origin at width four. Marker area tracks the physical-wall residue. In three spatial dimensions the smallest nonzero-corner energy is separated from the low origin energy throughout the tested widths. These are deterministic free spectra.* [Vector figure](wilson_dispersion.pdf)

For the dynamical compactification, the exact charged sectors use a compensating static source at the physical wall and a transverse Wilson line for the mirror insertion. For the two elementary operators and their two equation-of-motion composites, the Lehmann representation sums the addition and transposed removal contributions with signed poles $\lambda_q=q(E-E_0)+\mu$ for addition/removal charge $q=\pm 1$. The composite amplitudes have an extra factor of $\lambda$ in this convention. At width two the full relevant charge-sector spectral decompositions reproduce the direct resolvent. Widths three and four use converged above- and below-charge-sector solves at zero twist. The exported $R(0)^{-1}$ values are finite matrices at the sampled twists. The smallest singular value of the four-probe $R(0)$ over the reported cases is about $0.00789$. A twist on one compact site is a boundary condition, so it does not provide a momentum derivative of the spatial interacting Green function. The finite matrices have only discrete poles and cannot establish a multiparticle continuum, its smoothness, or completeness of the field basis. [Pole amplitudes, matrix entries and resolvent residuals](results.json)

A complete set of fields in the sense of Golterman and Shamir must cover all primary massless poles and yield zero-free $R(\mathbf p,0)$ in the relevant charge sector. Their generalized theorem also uses assumptions about the reduced model at zero gauge coupling and its infrared fields. The free slab obeys the paired conclusion directly. The four finite dressed probes test particular physical and mirror channels. They cannot decide the interacting no-go hypotheses at infinite volume. The symmetry obstruction below is independent of whether the full reduced model has an additional massless composite, a propagator zero that persists in a complete basis, or a secondary nonanalyticity. [Golterman and Shamir, PDF pp. 13, 15–16](https://www.alphaxiv.org/pdf/2505.20436v3?page=16) · [Proceedings, PDF p. 6](https://www.alphaxiv.org/pdf/2603.15985v1?page=6)

## 3. Spatial 16-Weyl vertices, symmetry, and proton operators

Put the two spin components for each of the 16 internal fields on each chiral subspace of the Wilson spinor. The number-conserving kinetic Hamiltonian above acts on spin and transverse indices and is the identity on the internal components before gauging. Gauging multiplies each hopping by the corresponding link-representation matrix on its internal indices. The onsite Wilson mass is vectorlike, and the oppositely moving wall components of a given species carry the same microscopic $L$. The mirror-only interaction is a sum over physical sites of the following vertices and Hermitian conjugates. Writing $(fg)=\epsilon_{AB}f^{A\dagger}g^{B\dagger}$ for the spin contraction, the lift gives

$$
V_q=\epsilon_{ab}\sum_{ij}(Q^{ia}u^c_i)(Q^{jb}d^c_j),
\qquad
V_\ell=\epsilon_{ab}(L^a e^c)(L^b\nu^c).
$$

The exterior-algebra calculation gives 66 quark and six lepton monomials. All commute with the color and weak raising/lowering generators over the integers. Both vertices have $6Y=3B=L=0$ term by term. The center-compatible representations and gauge covariance make the symmetry exact in the microscopic Hamiltonian. This spatial lift uses explicit two-component spin contractions. As a local strong-coupling control, the 256-state lepton atom with $V_\ell+V_\ell^\dagger$ alone has a unique lepton-neutral ground state and gap $1.89897949$ at unit coupling. Its energies scale linearly with positive coupling because the atom omits the Wilson kinetic terms. The spatial Standard Model critical coupling and thermodynamic order parameters remain open.

Define the total gauge-invariant lepton charge over every site and slice using $L(L,e^c,\nu^c)=(1,-1,-1)$. Every displayed quadratic hopping, representation link, gauge term and literal quartic commutes with that charge for any gauge configuration, including a time-dependent classical gauge background. The physical trace or any state invariant under $U(1)_L$ obeys the exact charged-operator Ward identity. In particular, its correlator for an insertion of total $L=3$ vanishes. This applies equally to a product of three gauge-invariant $QQQL$ operators, one per family. The local Grassmann product is nonzero and its total charge is three.

In the target chiral theory in a weak bundle with unit instanton number, the lepton doublets supply one zero mode per family, and the singlets contribute none. The quark doublets supply three colored zero modes per family. The zero-mode-saturated weak correlator thus changes $B=L=3$ for three families. Its anomalous Ward identity is incompatible with the exact microscopic one if all infrared degrees of freedom and current map to the target fields and the rest is symmetric and fully decoupled. The unit instanton already exists with the covering-group color and hypercharge bundles trivial, so a choice of central quotient does not remove that test. In particular a regulator retaining charge inflow, an extra infrared sector, or a spontaneously broken exact lepton symmetry can avoid the premise at the price of changing the target. This argument concerns a fixed-finite-width onsite symmetry and its stated target limits. It places no restriction on how another regulator may explicitly reduce $U(1)_L$ to triality or take an inflow-dependent width limit. [Weak selection rule, PDF p. 5](https://www.alphaxiv.org/pdf/hep-ph/9603208v2?page=5) · [Anomalous vertex, PDF p. 8](https://www.alphaxiv.org/pdf/2501.01833v1?page=8)

With an exact unbroken $\mathbb Z_3^{\rm lep}$, $QQQL$ has charge $1$ and $u^cu^cd^ce^c$ has charge $2$ mod three. Ward identities then force their dimension-six Wilson coefficients to vanish in a symmetry-preserving matching, including radiative corrections. A weak instanton has charge $0$ mod three for three families. Triality therefore permits the Standard Model weak violation even though continuous $L$ forbids it in the literal regulator. No phenomenological proton-amplitude matching is credited. [Exact operator charge and generator checks](results.json)

## 4. Audited Link 1 and custody

The exact-rational replay reads and hashes the A5 C3/C4, A1c E3, A2d S4 and A3g G2 blobs at `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. At $M=m_e$, $c_1=28.01$, the A1c physical impact-parameter lower certificate and the A2d and A3g raw $Mb$ ceilings each exceed the A5 common cap at all three IR ratios. The exact conversions respect the A5 binding route and the unit shift reserved in A3g and A2d.

| $m_{\rm IR}/M$ | A5 binding $\widetilde b$ | A2d raw $Mb$ ceiling | A3g raw $Mb$ ceiling |
|---|---:|---:|---:|
| $H_0/m_e$ | 2539355299168082207482407 | 32352662580064876080291995 | 84390605673628285723165963 |
| $10^{-10}$ | 234817 | 2991706 | 7803746 |
| $10^{-6}$ | 504 | 6444 | 16811 |

The common window remains `LINK1-CONDITIONAL` with Core Link 1 `PARTIAL`. The slab calculation supplies none of the on-shell amplitudes needed to match this conditional floor. [Exact rational comparisons and source digests](w35c1_interface.json)

Task 0 was frozen at `67c76aa67812b9f89a66e5b6d54174a9476260e1` before domain computation. All three quarantined ancestry checks return exit code `1`. The frozen files match their exact SHA-256 values with zero bytes of diff. Lean 4.36.0 imports only `Init`, checks nine axiom-free finite arithmetic and Boolean statements, and rejects all nine live mutations at the altered declarations. The analytic Ward matching argument and diagonalizations are outside the Lean certificate. All numerical work used one local CPU thread at priority 19, with `$0` remote cloud spend and zero tracked cloud runs. [Bundle checksums](SHA256SUMS)

Reproduce from the track directory with Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, Matplotlib 3.10.6, Pillow 11.3.0, pytest 8.4.2, macOS Arial, `pdffonts`, and Lean 4.36.0.

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  nice -n 19 python3 -B reproduce.py --check
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 nice -n 19 python3 -B -m pytest -p no:cacheprovider -W error
```
