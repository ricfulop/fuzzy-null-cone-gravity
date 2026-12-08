# Wave 34 C — Coupled Lorentzian wall and lepton triality

**Verdict** `HOLD_EXACT_OPEN_GAP`. A dynamical cyclic gauge cell preserves an order-one gap above the six-state low band of an endpoint-projected wall. Its three-dimensional single-defect extension gives zero-energy surfaces, with paired crossings of opposite velocities in a longitudinal cut. Separately, the three-generation lepton-triality anomaly cancels on all four Standard Model gauge quotients on Spin backgrounds and on Spin$^c$ backgrounds with the specified $3(B-L)$ lift. A quartic on-site interaction preserves triality and has a unique ground state with exact gap one. The physical three-spatial-dimensional chiral spectrum and its gravitational matching remain open. [Results](results.json) · [Machine-readable interface](w34c_interface.json)

## 1. Gauss-law wall with dynamical flux

The predecessor's $C_8$ repair has row $(3,1,0,0,0,0,0,1)$, from $AA^\dagger+I$ with cyclic convolution $A=1+S$. We use its positive Gram eigenvalues $\lambda_k=3+2\cos(2\pi k/8)$ as a temporal transfer kernel on each link, with electric energy $E(k)=-0.35\log(\lambda_k/5)$. For the spatial plaquette we choose the bounded magnetic potential $-0.7 W(g)/5$ from the same row. In the flux basis it shifts the common loop flux by $\pm1$ with amplitude $-0.14$. The temporal Gram kernel and the spatial potential have distinct roles. This finite Hermitian generator defines its own positive Euclidean transfer operator.

Four copies of the width-$w$ SSH block $D_w=I/4+S_{\rm open}$ supply four left and four right complex edge modes, an eight-Majorana set per edge. We retain the two lowest singular-vector endpoints of each copy and set the dressed hopping coefficient $t_w=\sigma_{\min}(D_w)$. A trial vector with geometric entries and a single nonzero boundary residual gives $t_w\le4^{-w}$. The higher singular values are separated by at least $3/4$ through the singular-value perturbation bound from $S_{\rm open}$. In the constructed model the bulk modes are spectators. Local gauge coupling throughout the slab would mix the retained endpoint subspace with those modes and needs separate analysis. The construction is an extension of the interaction-wall control in W33-C. Araki et al. study eight Majorana flavors in a Euclidean wall model. Wang–Wen and Lu–Shao use different $3$-$4$-$5$-$0$ regulators. Craig leaves reflection positivity under overlap admissibility open, and Lu–Shao's free-overlap obstruction depends on locality and symmetry of the reflection. [Araki et al., pp. 1–2](https://www.alphaxiv.org/pdf/2608.29963v1?page=2) · [Wang and Wen, p. 38](https://www.alphaxiv.org/pdf/1307.7480v6?page=38) · [Lu and Shao, fermionic Villain model, pp. 8–11](https://www.alphaxiv.org/pdf/2608.02728v1?page=8) · [Craig, p. 63](https://www.alphaxiv.org/pdf/2610.09093v1?page=63) · [Lu and Shao, overlap reflection, p. 12](https://www.alphaxiv.org/pdf/2611.20084v1?page=12)

The four links are oriented $01,12,23,30$. Put right matter at vertex 1, left matter at 0, and static background charges $(2,2,0,0)$ in the four-particle block. With $q_0=2-N_R$, Gauss's law restricts the electric fluxes to $(k+q_0,k,k,k)$ modulo eight. Thus 286,720 matter-link basis states reduce to 560 gauge-invariant states. The right-to-left hop follows the path through vertices $1,2,3,0$ and changes $(q_0,k)$ to $(q_0+1,k-1)$. The flux on the direct edge stays fixed. Electric energy and dressed hopping have a nonzero commutator throughout the width scan.

The right wall Hamiltonian contains centered pair densities and a pair exchange,
$$
H_R=-\sum_{i<j}s_i s_j(2n_i-1)(2n_j-1)
 -(r_1^\dagger r_2^\dagger r_4r_3+\mathrm{h.c.}),\qquad s=(1,1,-1,-1).
$$
At zero tunneling it has a unique two-particle ground state with energy $-7$, the symmetric combination of $1100$ and $0011$, with the next right-wall energy $-5$. At fixed right occupation the gauge matrix is a weighted average of the $q_0=0$ matrix and one cyclic conjugate, since the magnetic matrix is circulant. Its ground energy is at least the $q_0=0$ ground energy. The latter is simple by irreducibility of the negative off-diagonal flux hopping, so $t_w=0$ gives an isolated six-state band from the two left particles. Let $g_0>0$ be its separation. The norm of the sum of four unit-strength dressed hoppings is at most four. Weyl's inequality then bounds the separation below by $g_0-8t_w$, approaching $g_0$ at large width within this projected family. The hopping has zero block inside the unperturbed ground space. Minimax and the Schur complement bound the band width by $(4t_w)^2/(g_0-8t_w)$ whenever the denominator is positive. The width-two spectrum is resolved by diagonalization, since the perturbative bound there is vacuous.

| Width | Endpoint hopping | Gap above the six-state band |
|---:|---:|---:|
| 2 | 0.0590170 | 0.2759451 |
| 3 | 0.0146583 | 0.2759467 |
| 4 | 0.00366232 | 0.2759467 |
| 5 | 0.000915531 | 0.2759467 |
| 6 | 0.000228882 | 0.2759467 |

The six-state bandwidth falls from $9.97\times10^{-7}$ at width two to $1.48\times10^{-11}$ at width four. The last widths approach floating-point resolution. The even right pair-imbalance probe has at least $0.99993$ total inelastic weight above the six-state band and small finite-width leakage below it. Tiny individual residues among nearly degenerate eigenstates are sensitive to eigenspace conditioning. Hermiticity implies exact unitarity and strictly positive $e^{-\Delta\tau H}$ for every finite $\Delta\tau>0$. At the sampled real time $t=0.73$, the maximum entry of $U^\dagger U-I$ is below $2.1\times10^{-13}$.

![Endpoint tunneling and gap](wall_width.png)

*The SSH endpoint hopping falls exponentially while the gap above the six-state band stays near 0.276. The dashed line is the variational upper bound. Values use deterministic finite matrices with no sampling interval.* [PDF](wall_width.pdf)

## 2. Momentum and the elementary–composite Green matrix

We built a translation-invariant cubic lattice of width-four cells. The charged defect sectors have three or five matter particles and a corresponding static compensating charge at vertex 0. A right probe also changes the electric divergence at 0 and 1 through the direct link, with the loop coordinate $k$ unchanged. The probes sequester the compensator in the same cell. This realizes a dressed correlator in explicit superselection sectors. It leaves propagation of an undressed gauge-charged asymptotic fermion outside the construction.

For each lattice direction $a$, a nearest-neighbor defect hop of strength $J_a$ exchanges $|j,q\rangle_{\mathbf r}|0\rangle_{\mathbf r+\hat a}$ with $|0\rangle_{\mathbf r}|j,q\rangle_{\mathbf r+\hat a}$ for every charged cell eigenstate $j$ and charge $q=\pm1$. Here $(J_x,J_y,J_z)=(0.02,0.01,0.01)$. Products of cell ground states are stationary and the single-defect sector is exactly invariant. The dispersive addition/removal energy is $\epsilon_{jq}(\mathbf p)=E_{jq}-E_0+\mu+2\sum_a J_a\cos p_a$. For $z=\omega+i0^+$, the computed Lehmann matrix is
$$
R(\mathbf p,z)=\sum_{j,q}\frac{w_{jq}}{z-q\,\epsilon_{jq}(\mathbf p)}
\begin{pmatrix}1&-q\,\epsilon_{jq}(\mathbf p)\\-q\,\epsilon_{jq}(\mathbf p)&\epsilon_{jq}(\mathbf p)^2\end{pmatrix}.
$$
Here $w_{jq}$ is the squared endpoint overlap in the exact cell matrices, and the second interpolator is $[H,c]$ using the spatial Hamiltonian. The exported pole energies and residues specify $R$ at all $\mathbf p,\omega$. The complete addition-plus-removal weight is one by CAR and the dressing isometry.

At $\mu=0$, the low left pole group with total weight $0.999999736$ has zero-energy surfaces in the three-dimensional zone. Each low mode has a smooth zero surface near the plotted cut $p_y=p_z=\pi/2$, since its $\partial\epsilon/\partial p_x$ is nonzero there. The cut has roots near $p_x=\pm\pi/2$ with opposite velocities of magnitude near 0.04. The associated right elementary weight is numerically tiny, approximately $5.9\times10^{-18}$ in the same group. The uncharged variant uses a fixed zero-defect stationary reference, because some single-defect energies descend below it. At $\mu=0.10$ the charged sectors instead have a positive minimum addition/removal energy of about 0.02 on the entire zone. The charged variant has nearly vanishing elementary $R_{00}(p,0)$, with $|R_{00}|\le 7.51\times10^{-4}$ across the $9^3$ grid and the longitudinal cut, and $R_{01}(p,0)=1$ by the sum rule. The combined determinant is within $2.3\times10^{-10}$ of $-1$ on the sampled grid for both faces. The data establish the paired or gapped response of this exact single-defect lattice. Its prescribed defect hop and two probes leave the complete set of interpolating fields and the physical relativistic continuum spectrum undetermined.

Golterman–Shamir's argument uses the zero-gauge-coupling reduced setup with a local fermion Hamiltonian, a relativistic massless fermion spectrum and a complete set of elementary and composite interpolators without propagator zeros. Their inverse zero-frequency Green matrix has to satisfy the relevant periodicity, Hermiticity and differentiability conditions. The paired-pole identity here follows directly from the chosen cosine dispersion. The test does not transfer their conclusion to an interacting microscopic Standard Model regulator. [Golterman and Shamir, v3, ``II–III and Appendix B](https://www.alphaxiv.org/pdf/2505.20436v3?page=13) · [Proceedings, pp. 5–6](https://www.alphaxiv.org/pdf/2603.15985v1?page=6)

![Exact defect propagation and Green matrix](spatial_poles.png)

*Both panels use the longitudinal cut at transverse momenta $\pi/2$. The left panel shows weight-averaged low addition and removal poles of the stationary width-four variant. The right panel shows the zero-frequency elementary element and combined determinant for the separate, gapped charging variant. The eigenmode-resolved weights are in the data. There is no sampling interval.* [PDF](spatial_poles.pdf)

## 3. Relative Dai–Freed class and strictly invariant quartics

Use left-handed fields with integer lifts $\ell(L,e^c,\nu^c)=(1,-1,-1)$ and $\ell=0$ on quarks and $H$. Normalize hypercharge by $y=6Y$. The three-family covering-group traces in twice-Dynkin units give $(\ell SU(3)^2,\ell SU(2)^2,\ell y^2,\ell^2 y,\ell\,\mathrm{grav}^2,\ell^3)=(0,3,-54,0,0,0)$. The pure Spin-$\mathbb Z_3$ lens-space cubic residue is zero mod nine. Removing the three singlets yields residue three, using representatives $0,1,2$. This is a negative control beyond reducing the cubic trace mod three. [García-Etxebarria and Montero, pp. 40–42](https://www.alphaxiv.org/pdf/1808.00009v3?page=41) · [Hsieh, Eq. 1.2](https://www.alphaxiv.org/pdf/1808.02881v1?page=3)

**Quotient-bundle calculation.** The map $(g_3,g_2,z)\mapsto(z^{-2}g_3,z^3g_2)$ has kernel $\mathbb Z_6$ and defines rank-three and rank-two bundles $(A,B)$ on all four quotients. The leptons see $B^*,\det B,\mathbf 1$. Put $x=c_1(U(1)_\ell)$ and $b=c_1(B)$. The degree-four pieces of $\operatorname{ch}(B^*)-\operatorname{ch}(\det B)-1$ are $(b^2/2-c_2(B))-b^2/2=-c_2(B)$. The degree-two sum weighted by $\ell^2$ vanishes, and the rank sums weighted by $\ell$ and $\ell^3$ vanish. The $x$-dependent six-form after subtracting the trivial lepton background is therefore $-3x\,c_2(B)$ on Spin. This uses Chern classes of honest bundles, including bundles that do not lift to the covering gauge group. For the four quotients the same $c_2(B)$ appears as follows.

| $\Gamma$ | Integer Chern class of $B$ in quotient coordinates |
|---|---|
| $1$ | $c_2(SU(2))+9t^2$, with $t=c_1(z)$ |
| $\mathbb Z_2$ | $c_2(U)+2c_1(U)^2$, with $U=zg_2$ and $B=U\otimes\det U$ |
| $\mathbb Z_3$ | $c_2(SU(2))+c_1(V)^2$, with $V=zg_3$ and $B=(\det V)\otimes g_2$ |
| $\mathbb Z_6$ | $c_2(B)$ of the defining rank-two bundle of $S(U(3)\times U(2))$ |

On Spin$^c$ take an independent determinant line $C$ with $c=c_1(C)$, using the odd fermion charges $s=3(B-L)=(1,-1,-1,-3,3,3)$. The index density then includes $e^{s c/2}$ for each field. The $x b c$, $x c^2$ and $x^2 c$ coefficients vanish by the weighted sums in the results, leaving the same $-3x c_2(B)$. The chosen Spin$^c$ structure is independent of the weak/hypercharge quotient. In particular, a neutral $\nu^c$ cannot get an odd Spin$^c$ charge from hypercharge alone. The audit is relative to the theory with the trivial lepton background and uses a specified Spin$^c$ lift. [Tong, pp. 3, 8–10](https://www.alphaxiv.org/pdf/1705.01853v2?page=8) · [Davighi, Gripaios and Lohitsiri, `4 and p. 46](https://www.alphaxiv.org/pdf/1910.11277v3?page=46)

**Global step.** Extend the flat triality line to a continuous test $U(1)_\ell$. The relative exponentiated eta invariant and the integral differential Chern–Simons character of $-3x c_2(B)$ have the same local curvature by the index calculation. Their difference is a flat bordism character of $BG_\Gamma\times BU(1)_\ell$. The four continuous gauge classifying spaces have even, free homology in the degrees used here. The first three descriptions follow from the product of unitary and special unitary groups. For $S(U(3)\times U(2))$, the determinant product gives a fibration over $BU(1)$, with the primitive Euler class $c_1(A)+c_1(B)$ and cohomology the polynomial quotient by this class. The Atiyah–Hirzebruch filtration in total degree five therefore has no 3-primary entries for Spin or Spin$^c$. On the discrete side, the kernel of forgetting $B\mathbb Z_3$ is 3-primary: after inverting three its positive-degree homology vanishes and the forgetful map splits by the trivial bundle. Its image in the continuous bordism group thus kills the flat remainder. Finally the differential first Chern class of a flat order-three line obeys $3\widehat x=0$, so the integral Chern–Simons response also vanishes on every such relative class. This proves relative triality anomaly cancellation for these backgrounds. As a second negative control, one family with $\nu^c$ leaves $-x c_2(B)$, which detects a unit weak instanton on $S^4$ times the triality holonomy on $S^1$. The proof concerns a specified fermion representation and does not construct dynamical geometry. [Dai–Freed and bordism treatment](https://www.alphaxiv.org/pdf/1808.00009v3?page=39) · [Even-degree quotient cohomology, pp. 23–32](https://www.alphaxiv.org/pdf/1910.11277v3?page=28)

**Explicit on-site mirror.** One family gives 16 complex oscillators, one per internal Weyl component. Use quartic creation vertices and their adjoints, with color indices $i,j$ and weak indices $a,b$,
$$
V_q=\epsilon_{ab}Q^{ia\dagger}Q^{jb\dagger}u_i^{c\dagger}d_j^{c\dagger},
\qquad
V_\ell=L^{1\dagger}L^{2\dagger}e^{c\dagger}\nu^{c\dagger}.
$$
We label creation operators by their physical field charges. Each vertex is an $SU(3)\times SU(2)$ singlet of zero hypercharge, $3(B-L)$ and integer lepton charge, and descends to each quotient. The code verifies the nonabelian quark commutators exactly and the lepton triality commutator exactly. The lepton operator $-(V_\ell+V_\ell^\dagger)$ couples only the vacuum and the fully filled state, giving eigenvalues $-1,0,+1$ of multiplicities $1,14,1$. The quark matrix $-(V_q+V_q^\dagger)$ splits into 1,523 sparse connected components. Exact rational $LDL^\top$ inertia gives precisely one eigenvalue below $-17/2$ and precisely one below $-15/2$, with no zero pivot at either test value. Hence the quark ground is simple and its gap exceeds one. The commuting even quark and lepton factors give a unique on-site ground state and exact unit gap on the 65,536-dimensional product. Particle–hole symmetry fixes diagonal densities at $1/2$. The gauge singlet ground and the inequivalent one-particle representations give zero off-diagonal normal bilinears. Gauge invariance forbids anomalous bilinears of distinct species, and the single $\nu^c$ orbital cannot pair with itself. Taking three on-site copies preserves the symmetry and gap. This supplies the quartic local interaction test, with no Lorentz spinor kinetic term, Wilson charge spectrum, or spatial wall stability included. [Tong, SMG construction for one SM generation, pp. 15–16](https://www.alphaxiv.org/pdf/2104.03997v3?page=16)

Both $QQQL$ and $u^cu^cd^ce^c$ are charged under exact triality. The on-site quartics show that breaking triality is unnecessary for this on-site gapping test. In a full regulator, protection of these proton operators requires that triality be exact in the microscopic theory and its vacuum. The quoted $3.29\times10^{15}$ GeV remains a conditional scale floor at a unit matched single-operator coefficient, using the Super-K partial lifetime and the lattice form factor. The present calculation yields neither that coefficient nor the cutoff-to-matching map. [Super-K, pp. 2 and 14](https://www.alphaxiv.org/pdf/2010.16098v2?page=14) · [Yoo et al., Table VIII](https://www.alphaxiv.org/pdf/2111.01608v1?page=21)

## 4. Wave 25 IR reference

The exact replay reads the A5 C3/C4, A1c E3, A2d S4 and A3g G2 blobs at `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` and checks each original SHA-256. On the certified A5 slice $M=m_e$, $c_1=28.01$, the A1c physical $b$ lower certificate lies above the A5 physical cap at all three IR ratios. The exact raw $Mb$ ceilings of A2d and A3g also lie above the A5 raw cap. The A5 conversion is $0.96188315$ times the binding $\tilde b$. A2d already reserves the unit shift and A3g uses $\tilde b_{\max}-1$.

| $m_{\mathrm{IR}}/M$ | A5 binding $\tilde b$ | A2d raw $Mb$ ceiling | A3g raw $Mb$ ceiling |
|---|---:|---:|---:|
| $H_0/m_e$ | 2539355299168082207482407 | 32352662580064876080291995 | 84390605673628285723165963 |
| $10^{-10}$ | 234817 | 2991706 | 7803746 |
| $10^{-6}$ | 504 | 6444 | 16811 |

This is the inherited conditional weak-coupling dispersive window. The wall has no on-shell amplitudes to match to those channels. Link 1 stays `LINK1-CONDITIONAL`. [Exact source paths and rational comparisons](w34c_interface.json)

## Reproduction and scope

Task 0 was committed before domain calculations at `a3c9067beb40f2255e07f6821cebaf5704ecc300`. The replay checks all four frozen hashes, zero bytes of diff, and all three quarantine ancestry exit codes. The remaining calculations use single-threaded local CPU at priority 19, with `$0` remote compute spend and zero tracked cloud runs. Lean 4.36.0 imports only `Init`, checks nine axiom-free finite arithmetic statements, and rejects nine live mutations at their intended declarations. The global bordism argument and exact rational matrix inertia are separate from this formal certificate. [Custody, spectral values and Lean checks](results.json) · [Bundle hashes](SHA256SUMS)

From the track directory, with Python 3.13, NumPy 2.3.3, SciPy 1.16.2, Matplotlib 3.10.6, Pillow, Arial and `pdffonts` available:

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  nice -n 19 python3 -B reproduce.py --check
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 nice -n 19 python3 -B -m pytest -p no:cacheprovider -W error
```

The byte replay targets this numerical and font environment. The matrices themselves and the arithmetic checks are independent of the plotting stack. The interface retains `fabricated_proxy_spectrum_used = false`, `link3_full_pass = false`, `link4_day0_pass = false`, and `gate5_credit = "OPEN"`.
