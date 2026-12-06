# W26-3A2 · Fractional D3-branes in the global $dP_5$ LVS model

**SCOPED_OBSTRUCTION. Day-0 Link 4 WITHHELD.** The exact complex-structure specialization used to identify the local larger Model I quiver forces singular points on the compact complete intersection and its O7 locus before the visible divisor is contracted. The obstruction applies to Table 3 with the literal equations (4.11). Establishing a smooth deformation or a different crepant phase with the same orientifolded brane category would require a separate calculation. [Geometry](https://www.alphaxiv.org/pdf/2106.11964?page=29), [specialization](https://www.alphaxiv.org/pdf/2106.11964?page=31), [local cone](https://www.alphaxiv.org/pdf/2106.11964?page=69).

![Candidate checks and reduced Hessian eigenvalue counts](summary.png)

The Hessian panel uses one fixed-input positive-energy point in the reduced model. The zero is exact in its action. The numerical entries describe a conditional effective theory on the smooth-family topological data.

## Exact geometry and tadpoles

| Quantity | Result and scope |
| --- | --- |
| Ambient and CY family | Rank-five reflexive ray polytope, nine integral polar vertices, 20 smooth fan charts, and a nef partition into two classes of multidegree $(4,2,2,2)$. The smooth family has $h^{1,1}=4$ as reported and $\chi=-96$ by exact toric integration, giving $h^{2,1}=52$. The threefold is a codimension-two complete intersection. |
| $\kappa$ and $c_2$ | In $(D_b,D_2,D_3,D_4)$, all four diagonal triples are $4$, and all mixed triples vanish. The $c_2$ pairings are $(40,4,4,4)$, equivalently $c_2=10D_b^2+D_2^2+D_3^2+D_4^2$ in rational cohomology. |
| Chamber and shrinkage | Dual rays to the published CY chamber are $(0,-1,0,0),(0,0,-1,0),(0,0,0,-1),(1,1,1,0),(1,1,0,1),(1,0,1,1)$. The published chamber combines compatible ambient phases. The arithmetic independently gives the wall classes of the one Table 3 fan, recorded in the JSON. The face $t_2=0$ shrinks $D_2$. A fiber class with square zero would require all four diagonal coefficients of its square in the triple pairing to vanish, so there is no K3 fiber divisor class. |
| Del Pezzo divisors | The SR generators $x_2x_3$, $x_2x_4$, $x_3x_4$ enforce pairwise disjointness. Generically each is a complete intersection of two quadrics in $\mathbb P^4$, with $K^2=4$, $\chi_{\rm top}=8$ and $\chi(\mathcal O)=1$. $D_2$ is the SM divisor. $D_3,D_4$ are the E3 divisors. |
| Orientifold | $x_5\mapsto-x_5$. In the even polynomial subspace the five additional ambient fixed strata are excluded by the nonzero coefficient of $x_5^2$ in the second equation. The only fixed divisor is $D_5=2D_b-D_2-D_3-D_4$, with no O3. On smooth members the O7 divisor is smooth with $D_5^3=20$, $\chi=88$ and $(h^{2,1}_+,h^{2,1}_-)=(7,45)$. At the specified quiver specialization its Jacobian has rank one at each of $P_7,P_8$. |
| D7 and Freed–Witten | Fix the SO(8) stack branch of Sec. 4.5 with $(n_b,n_2,n_3,n_4)=(1,0,0,0)$, four D7 plus four images on $D_5$, flux breaking to U(4), and $B=(D_b-D_3-D_4)/2$. The gauge-invariant flux on the four branes is $\mathcal F=(D_b-D_2)/2$, with opposite image flux. The D7 classes cancel $-8D_5$, the flux D5 charges cancel, and $\mathcal F+B-D_5/2=0$ gives the D7 quantization check. The two O(1) E3 fluxes can be set to zero in the gauge-invariant convention since $B\vert_{D_3,D_4}=-D_{3,4}\vert_{D_{3,4}}/2$ modulo integral classes. |
| E3 zero modes | The E3 divisors are disjoint from the fractional branes on $D_2$. Both E3–D7 chiral indices vanish. Their intersections with the D7 support have genus one in the smooth family. Degree zero alone leaves the possibility of vectorlike zero modes when the relevant degree-zero bundle is trivial. Vanishing of all such modes at a specified flux vacuum remains unverified. |
| Cover D3 accounting | O7 plus D7 curvature contributes $-44$, and D7 flux contributes $-4$. The larger Model I Chern character contributes $+8$ in the paper's covering convention. Thus $L_{\rm cover}=48$ and $Q_{\rm flux}+Q_{\rm mobile}\le 40$ is the conditional upper budget for these data. No integral $F_3,H_3$ pair, periods, fixed locus in complex-structure moduli space, or signed full tadpole was exhibited. The smooth-family budget cannot certify charge cancellation on the singular specialization. |

The ambient Chow-ring calculation uses the SR ideal and the divisor linear relations. It normalizes degree-five products on the toric fixed points and inserts the two defining classes when integrating on the threefold. The Euler and second Chern classes follow by adjunction. The chart test uses the charge matrix to compensate the coordinate sign reversal and explicitly checks the even polynomial support on the resulting fixed charts. [Toric and orientifold data](https://www.alphaxiv.org/pdf/2106.11964?page=29), [O7 and Hodge split](https://www.alphaxiv.org/pdf/2106.11964?page=30), [E3 and FW data](https://www.alphaxiv.org/pdf/2106.11964?page=32), [D3 charge](https://www.alphaxiv.org/pdf/2106.11964?page=36).

### Obstruction at the required quiver locus

Set $x_3=x_4=x_9=1$ near $D_2$. The specialization restricts the equations on $D_2$ to $F_1=x_1^2-x_7x_8$ and $F_2=x_1^2-x_6^2+x_5^2$. On $D_2$ the two equations are homogeneous quadrics, so terms of higher cone degree lift to terms vanishing on $D_2$.

Take $P_7$ on $D_2$ with $x_7=1$ and $x_1=x_5=x_6=x_8=0$, and take $P_8$ with $x_7$ and $x_8$ interchanged. Both points obey the SR chart conditions. The tangential derivative of $F_1$ along the opposite coordinate is $-1$. All tangential derivatives of $F_2$ vanish. A nonzero normal derivative at $P_7$ would require a monomial $x_2 x_3^{e_3}x_4^{e_4}x_7^{e_7}x_9^{e_9}$ with $e_9=1$ by the second charge row, $e_7=3$ by the first, and $e_4+e_7=2$ by the fourth. The nonnegative exponent condition fails. At $P_8$ the third charge row instead imposes $e_3+e_8=2$ with $e_8=3$. These contradictions hold for either equation and arbitrary higher-order coefficients compatible with the charge matrix.

Both ambient charts are smooth. The Jacobian rank is one in five variables for a codimension-two threefold. On the O7, removing the $x_5$ column leaves rank one in four variables for a codimension-two surface. This violates the smooth O7 gate. The Lean certificate checks the weight contradictions, the Jacobian minors and nonzero pivot, a residual gauge-invariant phase, a mixed-difference identity for a shift-invariant potential, and the gating implication. The geometric argument supplies the identification of the polynomial support and Jacobian with the certificate's inputs. [Weighted equations](https://www.alphaxiv.org/pdf/2106.11964?page=29), [quiver specialization](https://www.alphaxiv.org/pdf/2106.11964?page=31).

## Local quiver audit

| Check | Result |
| --- | --- |
| Covering chiral indices | Reconstructed directly from the eight fractional Chern characters. The larger model has cover ranks $(12,8,13,9,12,8,9,13)$ from $2F_a+2F_d$ and the free nodes. All eight rank-weighted indices vanish. |
| Quiver spectrum | The projected visible model has three left-right families, Higgs bidoublets, and a right-sector Higgs candidate. The indices give three families. Lifting every extra vectorlike pair requires the corresponding couplings and vacuum expectation values. |
| Gauge anomalies | $SU(3)^3$, $SU(3)^2Y$, $SU(2)^2Y$, gravitational–$Y$, and $Y^3$ vanish exactly for the three-family local MSSM spectrum with the Higgs pair. The $SU(2)$ doublet parity is even. |
| Hypercharge | The local Higgsing gives $Y=T_R^3+(B-L)/2$. The color and lepton fractional brane differences, including the image difference, have zero rank and anticanonical degree. Their ambient rational D5 pushforward vanishes because the restricted ambient divisor classes on $D_2$ are multiples of the hyperplane. This supports the visible-sector Stückelberg kernel test. A global massless vector on a smooth model still needs the full projected couplings and the global Higgs/D7 background. |
| Flavor and exotics | $D_5\cap D_2$ is nonempty. The projected fractional-brane–D7 Ext groups, the T-brane background on that locus, and the absence of lethal chiral exotics remain unverified. Anomaly cancellation constrains the total projected spectrum and does not determine the flavor Ext groups. |

The cover has net D7 charge zero, signed $\int \mathrm{ch}_2=8$, and $c_1$ of anticanonical degree zero. Equation (C.10) and the bound-state construction give $8+M$ at nodes 4 and 7 as in Eq. (2.61), while the prose following Eq. (C.13) prints $6+M$. The alternate counts are recorded separately in the output. They change the intrinsic $c_1$ even though its degree and $\int\mathrm{ch}_2$ agree. [Fractional branes](https://www.alphaxiv.org/pdf/2106.11964?page=12), [matter and Higgsing](https://www.alphaxiv.org/pdf/2106.11964?page=24), [larger Model I](https://www.alphaxiv.org/pdf/2106.11964?page=63).

## Full BBHL potential and reduced Hessian

The diagnostic fixes $S,U$ and removes the local $T_2$ sector by its D-term. It evaluates the full $K=-2\ln(\mathcal V+\xi/(2g_s^{3/2}))$, with $\xi=-\chi\zeta(3)/[2(2\pi)^3]>0$, in the supergravity F-term with two E3 exponentials, $a_3=a_4=2\pi$. The hidden $D$-term is canceled by a charged expectation value. Its leading soft contribution is the $F_{\rm up}|W_0|^2/\mathcal V^{8/3}$ uplift in Eq. (5.29), with $F_{\rm up}$ computed from Eq. (5.14) for charge 2. The paper's Table 4 uses the leading large-volume truncation. Retaining the full BBHL functional form shifts the numerical stationary points. The diagnostic uses geometric $\chi=-96$ and does not assume a D7/O7 correction to it. [BBHL potential and superpotential](https://www.alphaxiv.org/pdf/2106.11964?page=40), [T-brane uplift](https://www.alphaxiv.org/pdf/2106.11964?page=41), [table and assumptions](https://www.alphaxiv.org/pdf/2106.11964?page=44).

| Reduced calculation | Tuned zero energy | Positive energy |
| --- | ---: | ---: |
| $g_s$ input | $0.01$ | $0.01$ |
| $\mathcal V$ | $7096.22$ | $7664.09$ |
| $\tau_3=\tau_4$ | $39.88829$ | $39.89874$ |
| Minimum nonshrinking published Mori pairing | $4.46589$ | $4.46647$ |
| $\lvert W_0/A_s\rvert$ input | $5.81640\times10^{-105}$ | $5.87456\times10^{-105}$ |
| $\mathcal V^3 V/[e^{K_S+K_{cs}}\lvert W_0\rvert^2]$ | $0$ within solver tolerance | $0.01140494$ |
| Generalized real Hessian eigenvalues divided by $e^{K_S+K_{cs}}\lvert W_0\rvert^2$ | $0,\ 1.87669\times10^{-12},\ 0.00480114,\ 0.00481072,\ 0.00504614,\ 0.00505745$ | $0,\ 1.16926\times10^{-12},\ 0.00412826,\ 0.00413650,\ 0.00432309,\ 0.00433270$ |

The real metric is $2K_{i\bar j}$ in the real components. The numerical generalized eigenproblem uses this metric, pulled back to $(\log \mathcal V,\tau_3,\tau_4,\rho_b,\rho_3,\rho_4)$. The nonzero eigenproblem uses the Schur complement of the flat direction. The zero is algebraic because the specified terms depend on neither the bulk axion nor the hidden charged field phase. The local anomalous vector can eat the local axion. The hidden D7 vector has one gauge direction on the bulk axion and the T-brane phase. With axion and matter shifts $(q_b,q_\phi)$, $q_\phi\rho_b-q_b\arg\phi$ is a nonconstant invariant on that two-angle slice. There is therefore an uneaten flat phase in the stated truncation. Gauge fixing and kinetic mixing cannot create curvature for it. A gauge-invariant bulk-axion lifting term would change the action and needs microscopic zero-mode and charge data. The calculation leaves $T_2$'s saxion at the degeneration boundary, omits the full open-sector mass matrix, and has no flux-certified $S,U$ point. Consequently there is no fully stabilized candidate or controlled microscopic dS uplift from these numbers. [Volume axion and open-sector limitations](https://www.alphaxiv.org/pdf/2106.11964?page=47), [flux limitation](https://www.alphaxiv.org/pdf/2106.11964?page=48).

## Day-0 Link 4

| Candidate observables | Value |
| --- | --- |
| $M_s,M_{\rm KK},m_{3/2},m_{\mathcal V}$ | Null |
| $f_a,m_a,\Delta N_{\rm eff},\tau_p$ | Null |
| Frozen matrix verdict | WITHHELD before scoring. Zero rows evaluated and zero proxy spectra. |

The recorded Wave 25 pin is commit `39abb3a6f2f3f3f3c8344b75a90c144048e48a0a`. The pinned gate and classifier SHA-256 values were recomputed from the Git objects and recorded in the results. No spectrum was derived from the illustrative stationary point.

## Primary-source cross-check

- The $dP_0$ pair in 1206.5237 illustrates a trinification route and explicitly leaves flavor-brane embedding to separate work. Its local breaking pattern and global D-brane data were kept with that model. [Global embedding and moduli stabilisation](https://www.alphaxiv.org/pdf/1206.5237?page=7).
- 1306.3225 is an astrometry paper. The intended matching flavor treatment is 1304.0022. Its connected flavor-brane analysis and the related quiver transitions in 1304.2771 concern distinct global D-brane configurations. [Astrometry record](https://www.alphaxiv.org/pdf/1306.3225?page=1), [D3/D7 constraints](https://www.alphaxiv.org/pdf/1304.0022?page=1), [quiver transitions](https://www.alphaxiv.org/pdf/1304.2771?page=1).
- 1110.3333 exhibits finite-size chiral D7 stacks on a K3-fibered threefold, with perturbative terms for residual Kähler directions. Its matter data do not identify a fractional D3 visible sector at the audited singularity. [Chiral global models](https://www.alphaxiv.org/pdf/1110.3333?page=1).
- 1703.05818 is a Skyrme paper. The matching Cicoli–Muia–Shukla fiber paper is 1611.04612. It and 1709.01518 provide tests of loop and higher-derivative fiber-saxion terms for other geometries. [Skyrme record](https://www.alphaxiv.org/pdf/1703.05818?page=1), [fiber embedding](https://www.alphaxiv.org/pdf/1611.04612?page=4), [chiral fiber embedding](https://www.alphaxiv.org/pdf/1709.01518?page=4).
- 2106.11964 is the six-author $dP_5$ Model I source and the only global model audited here. The source presents a conditional large-volume stabilization calculation and leaves an explicit joint flux solution open. [Model and scope](https://www.alphaxiv.org/pdf/2106.11964?page=1), [flux limitation](https://www.alphaxiv.org/pdf/2106.11964?page=48).

## Reproduction

On the verification host, Python 3.13.7 with SymPy 1.14.0, mpmath 1.3.0, Matplotlib 3.10.6, pytest 8.4.2, Arial and Lean 4.36.0 reproduced the outputs. The verification is local and uses no tracked compute run. From this folder run the following commands.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 pytest -p no:cacheprovider -W error
nice -n 19 python3 -W error reproduce.py --check
```
