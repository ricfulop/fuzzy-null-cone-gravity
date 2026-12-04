# Wave 18A · Gauged matter parity on Sage 410 T2

**OBSTRUCTED. Recommend KILL for the fixed three-family divisor-product flux in the tested $Y_{31}$ phase.** On the explicit smooth fourfold with $(W_2,W_3,S_7,S_9)=(D_4,D_6,\bar K,\bar K)$, the unique vertical flux with the target total indices gives $(G_4+c_2/2)\cdot C_5=9895/128608$. A forced split singlet surface gives $-75973/96456$ on the same shifted class and requires no graph tuning. The original $(D_2,D_3)$ assignment also has a certified obstruction. The conclusion concerns these vertical fluxes and this phase.

| Required task | Verdict | Exact headline |
|---|---|---|
| 1. Base and assignment | VERIFIED_PASS V1 | $h^{1,1}(B)=6$, $\bar K^3=30$, $c_1c_2=24$, 11 Mori rays, $\tau_*=21$. Choose $(D_4,D_6)$. |
| 2. Equal-volume minimum | VERIFIED_PASS V2 | $\tau_{\rm eq}=3/2$ for $(D_4,D_6)$ and $5$ for $(D_2,D_3)$. Both stack volumes can be scaled to 24–26. |
| 3. Fourfold | VERIFIED_PASS V3 | Two explicit members, each smooth on 82 charts at each of two primes. $\chi=840$, Hodge $(11,0,121,572)$, $\operatorname{rank}L=29$, $|\operatorname{disc}L|=37{,}928{,}042{,}496$. |
| 4. Three-family flux | CRITICAL C1, MAJOR M1, VERIFIED_PASS V4 | Massless hypercharge and F-theory-limit primitivity. Interior primitivity fails. $N_{D3}=3847027/128608$ formally. Three integral surfaces of two types detect non-integrality, and the first positive integral vertical family number is 578,736 with negative tadpole. |
| 5. Dimension four | VERIFIED_PASS V5 | At intact gauged parity, $LQD$, $LLE$, $UDD$ and $LH_u$ are odd. $H_d$ is even and $L$ odd. |
| 6. Charged spectrum | OPEN O1 | Physical spectrum trigger failed. Total oriented indices and resolved weight classes are exported. |
| 7. Fallback | CRITICAL C2, MAJOR M2 | Smooth $(D_2,D_3)$ member gives graph pairing $43346197/17331814$. Sage 356 and 420 and two retwists yield no certified survivor. |

## 1. Base, assignment and the coupling window

**VERIFIED_PASS V1 (certified).** The integer Kreuzer–Skarke block at Sage index 410 supplies all nine primitive rays. Each stored maximal cone is unimodular, lies in a reflexive facet and has the closed fan wall incidences. The 13 distinct invariant wall classes generate the Mori cone. Two exact positive combinations remove redundant classes. Rational separating divisors certify that the remaining 11 rays are extreme. The exact basis and wall relations give $\bar K^3=30$, $c_1c_2=24$ and the two feasible stretch vertices. $J_*=(0,0,0,1,1,2,2,3,3)$ has $\frac12\bar KJ_*^2=21$. The smallest mixed vertex intersection $\frac12\bar K J_iJ_j$ is also 21. Adding a nef recession direction can only raise the volume. [Base calculation and certificates](base_screen.json)

The selection screen considered all 72 ordered pairs of distinct invariant divisors with $S_7=S_9=\bar K$. Exactly 42 intersect, and all 42 give effective coefficient bundles. The selected $D_4,D_6$ are smooth complete toric surfaces, hence have $h^{0,1}=h^{0,2}=0$. For coefficients $(d_1,d_2,d_3,d_5,d_6,d_7,d_8,d_9,d_{10})$, the section counts are $(13,11,5,18,18,14,18,18,14)$. The generic $d_3$ has the fixed part $D_1+D_5+D_8$, away from the two stacks as divisorial components. The remaining coefficients have no fixed toric divisor. [Decision ledger](decisions.tsv) [Coefficient data](geometry_410_4_6_graph5.json)

**MAJOR M2 (certified for the default slice).** Only four ordered pairs have the rigorous equal-volume lower bound at or below $3/2$. The unimodular exchange of the second and third lattice coordinates identifies $(D_4,D_6)$ with $(D_5,D_6)$ and their tadpole calculations. We used the lower KS index. In the $D_6,D_4$ orientation every anticanonical term vanishes to order at least two on $V(t,u_1,u_2,y)$ and $V(t,u_2,u_8,y)$. These orbit closures are present in the ambient and lie in the universal Jacobian. The symmetric orientation $D_6,D_5$ has the exchanged defect. Thus choosing those orientations on the basis of their larger formal tadpole would select a singular model. The exclusion here uses the bounded assignment screen recorded in the ledger. [Structural scan](structural_default.json) [Rejected-instance chart evidence](evidence/rejected_410_6_4_charts.json)

**VERIFIED_PASS V2 (certified).** A point in the stretch polyhedron is a convex combination of its two vertices plus a nef divisor. On an effective surface, all mixed intersection terms with a nef recession divisor are nonnegative. The mixed vertex matrix for $D_4$ has all four entries $3/2$. The exact feasible witness
$$
J_{\rm eq}=(0,0,0,1,3/2,5/2,5/2,3,7/2)
$$
attains this bound on both $D_4$ and $D_6$. The smallest Mori area is 1. Replacing $J_{\rm eq}$ by $sJ_{\rm eq}$ with $s^2\in[16,52/3]$ puts both gauge-stack volumes in $[24,26]$. The original $D_2,D_3$ attain their bound 5 at $J_*$ and need $s^2\in[24/5,26/5]$. These conditions set the tree $SU(2)$ and $SU(3)$ stack volumes. In the lead model $\tau_{\bar K}(J_{\rm eq})=111/4$, and positive volumes give $\tau_{\bar K}>\tau(W_2)+\tau(W_3)$ at every interior point. A simultaneous window of 24–26 for the two stack volumes and for $\tau_{\bar K}$ is therefore impossible. Neither the Kähler Hessian nor the normalized hypercharge coupling follows from stack equality. [Exact witness](handoff.json)

## 2. Explicit projective resolution and topology

**VERIFIED_PASS V3 (certified).** Start with $B\times\mathbb P^1\times\mathbb P^1$. Subdivide successively along $(e_0,t)$, $(f_0,y)$ and $(f_1,t)$, adding $e_1,f_1,f_2$ as the sums of the indicated adjacent rays. Here $e_0,f_0$ start as the two gauge-stack rays. These smooth projective toric blowups realize the top of Eq. (3.7), with pullbacks $w_2=e_0e_1$ and $w_3=f_0f_1f_2$. The fiber part of the SR ideal is $\{xt,xe_1,xf_2,ys,yf_0,te_0,e_0f_2,tf_1,sf_1,sf_2\}$. The supplied fan and full SR list include the base-dependent generators. The two integer coefficient tables give each exponent and coefficient of the anticanonical hypersurface. Every Cox monomial has class $-K_X$. [Graph on $D_5$](geometry_410_4_6_graph5.json) [Graph on $D_1$](geometry_410_4_6_graph1.json) [Cvetič, Lin, Liu and Oehlmann, Eqs. (3.4), (3.7)–(3.11)](https://arxiv.org/abs/1807.01320)

On each of the 82 charts, the ideal of $P$ and its five affine derivatives gives Gröbner basis $\{1\}$ on the locus still eligible to contain a singular point. If a covered chart overlaps a pending chart via the inversion of a single variable, that variable must vanish on any remaining singular locus. Each reported forced zero is replayable from the previously certified charts. Both graph members give full empty singular loci over $\mathbb F_{32003}$ and $\mathbb F_{1000003}$. The global relative rank-defect scheme has proper image over the local integer base. Since that image misses the closed point, it also misses the generic point. This proves geometric smoothness in characteristic zero. [Chart certificates on $D_5$](charts_410_4_6_graph5.json) [Chart certificates on $D_1$](charts_410_4_6_graph1.json)

The hypersurface adjunction gives $c_2(Y)=\sum_{i<j}D_iD_j$ restricted from the ambient. The exported reduced polynomial and full Gram cover all 66 products of the 11 divisor generators. The rank-29 integral image has Smith entries $1^{16},2^{10},4,4,2314944$, where exponents denote multiplicities. The Euler and second Chern integrals are $\chi=840$ and $\int c_2^2=760$, so $3\int c_2^2-\chi=1440$. Exact fixed-point localization independently reproduces the whole Gram and both integrals. [Chow and localization output](intersection_410_4_6.json)

The line bundle computation counts lattice weights using the reduced cohomology of the full fan subcomplex on the negative rays. The hypersurface exact sequences give $h^\bullet(\mathcal O_Y)=(1,0,0,0,1)$ and vanishing in degrees 1 through 3 of the toric divisor bundles and the hypersurface normal bundle. Serre duality gives the corresponding negative bundle vanishings. The toric Euler sequence and conormal sequence then give $h^{1,1}=11$ and $h^{2,1}=0$. The CY fourfold identities give $h^{3,1}=121$ and $h^{2,2}=572$. For the divisor-product lattice, the products include $\omega H^{1,1}$ for an ambient ample $\omega$. An element of the product span orthogonal to all products would be primitive of type $(2,2)$ with zero square. Hodge–Riemann excludes a nonzero such element. Thus the Gram image represents the product lattice faithfully over the rationals. [Cohomology calculation](hodge_cohomology.json)

A third Euler calculation pushes the adjunction polynomial through the three blowups in reverse order. For a codimension-two center cut by $a,b$, the exceptional divisor $e$ satisfies $\pi_*e=0$ and $\pi_*e^k=-ab\sum_{j=0}^{k-2}a^jb^{k-2-j}$ for $k\ge2$. For $S_7=S_9=\bar K=K$, the resulting formula with $A=W_2$ and $B=W_3$ is
$$
\frac{\chi(Y)}{24}=\int_{B_{\rm base}} \left(
K^3+\frac12 Kc_2(B_{\rm base})-\frac34 AK^2-\frac54 BK^2+
\frac12 A^2K+ABK+\frac98 B^2K
-\frac14 A^2B-\frac12 AB^2-\frac14 B^3\right)=35.
$$
This cross-check uses the fixed phase and the untwisted slice over a general smooth base with transverse stack divisors. [Closed Euler formula replay](euler_formula.py)

## 3. Flux, primitivity and full shifted integrality

**VERIFIED_PASS V4 (certified for the specified vertical constraints).** Solve in the rational image of all divisor products. Impose $G_4D_BD_B'=G_4[x]D_B=G_4E_iD_B=0$ for every base generator and Cartan divisor, and $G_4 D_{U(1)}D_B=0$ for each base generator. The last six constraints enforce the absence of flux-induced hypercharge gauging for all base axions. The combined constraints and target vector $(-3,0,3,0,3,0,-3,0,3)$ in order $(2_1,2_2,3_1,3_2,3_3,3_4,32,1_+,1_-)$ have rank 29 and a consistent augmented rank of 29. They fix the divisor-product flux uniquely. The reduced rational polynomial and its eleven coordinates in Eq. (3.19), using the specified residual singlet class, are recorded in the intersection output. [Flux and complete pairing matrix](intersection_410_4_6.json) [Cvetič et al., §§3.3–3.5 and Appendix A](https://arxiv.org/abs/1807.01320)

In the $Y_{31}$ Cox variables, the two quadratic coefficients $A',C'$ in the 17A residual calculation have classes $[d_1]+E_0+2[x]$ and $[d_7]+[x]+[t]$. The even singlet class is $[A'][C']-[y][A']-[s][C']-[t]F_0$. On this base the off-$W_3$ $t$ boundary includes two genuine one-weight singlet components. The common vanishing of $d_1,d_2,d_3$ is forced along the base orbit curves $D_1D_2$ and $D_2D_8$. The resulting fiber curve on $t=0$ has the even singlet weight. The saturation removes those two curves and leaves a zero-dimensional boundary. The exact transverse determinants give generic multiplicity one. Their classes are included in the total even singlet index of Eq. (3.20). Each component alone detects the non-integral flux. Additional matter checks pair the Table A.1 single-weight classes and the complementary Cartan components with the shifted flux. These and the toric product pairings are integral. Over $g_{3_2}$, the $F_1$ fiber polynomial factors since $d_6d_{10}-d_7d_9=0$, with the $x+\lambda t e_1 f_2$ branch represented by the single-weight class. [Residual tests](base_incidence_410_4_6_5.json) [Multiplicity checks](multiplicity_410_4_6_5.json) [Split and complementary weight pairings](probes.json)

**MAJOR M1 (certified).** Pullback of any base Kähler class is primitive in the F-theory limit, since $G_4J_B$ pairs to zero against every divisor and these span $H^2(Y,\mathbb Q)$. For an interior resolved $J$ use coordinates in the exported eleven-divisor basis. The $E_1,F_1,F_2$ rows of the primitive matrix impose $J_{F_1}=J_{F_2}=J_{E_1}=0$. The effective ruling over the transverse point $W_2=W_3=d_1=0$ on $e_1=f_0=t=0$ has class given by the wall relation $v_s+v_{f_2}=v_t+v_{f_0}$. Its area is $J_{F_2}$ in that basis. It must be positive in the interior, which excludes resolved-phase primitivity. The two-prime base chart checks confirm that the $d_1$ locus on $W_2\cap W_3$ is reduced, and its intersection degree is 1. The formal flux square is $654253/64304$ and $35-G_4^2/2=3847027/128608$ is positive and fractional. [Primitivity matrix](intersection_410_4_6.json) [Up-locus certificate](base_incidence_410_4_6_5.json)

**CRITICAL C1 (certified obstruction in full middle cohomology).** Write $X_{\mathrm{sh}}=G_4+c_2/2$. The split component $T_{12}=V(u_1,u_2,t)$ is an integral surface over the corresponding base orbit curve. The curve misses $W_3$, and $P=0$ on the full surface by the monomial vanishing above. The Chow and localization evaluations give $G_4\cdot T_{12}=20483/96456$ and $c_2\cdot T_{12}=-2$. The same holds over $D_2D_8$. Thus $X_{\mathrm{sh}}\cdot T_{12}=-75973/96456$. The fixed phase has this witness even away from graph-tuned loci. [Independent split surface test](probes.json)

The X17A graph construction gives two further integral surfaces. With $H=u_1$ or $u_5$, choose $d_9=-d_8-w_3m+HL_9$ and $d_{10}=m+HL_{10}$ in the coefficient bundles. The complete intersection
$$
C_i=V(u_i,x,yf_1f_2-s)
$$
lies in $Y$. On $x=0$ the coordinates $t,e_1,f_2$ are units. The graph and SR relations force $f_1,y,s$ to be units too. Multiplying the restricted quadratic by $f_1f_2$ gives $s^2(d_8+d_9+w_3d_{10})=0$ on the graph. Its image is $D_i$ times a fixed point in the original fiber product, away from the blowup centers on that graph, so it is an integral surface. Integrate in the ambient against $[D_i][x]([y]+F_1+F_2)$. [Graph equations and pairings](witness.json)

| Integral surface | $G_4\cdot C$ | $c_2\cdot C$ | $X_{\mathrm{sh}}\cdot C$ |
|---|---:|---:|---:|
| $C_1$ | $157199/385824$ | 5 | $1121759/385824$ |
| $C_5$ | $-54409/128608$ | 1 | $9895/128608$ |
| $T_{12}$ | $20483/96456$ | $-2$ | $-75973/96456$ |

Both graph-tuned members are in the smooth locus of the same irreducible coefficient space with fixed fan and stacks. The smooth open subset is connected over $\mathbb C$. Proper smooth transport preserves the integral classes, $c_2$ and the fixed polynomial flux. Thus each graph obstruction and family congruence holds throughout that smooth locus. The transported witness need not stay algebraic. The split witness directly certifies route (b) without this specialization. Torsion cannot change a rational evaluation on an integral cycle. At three families the class pairs integrally on $L$, lies outside the saturated image, and has order 385,824 modulo $L$. Its fractional square $12486189/64304$ supplies an independent necessary-condition failure. A projected graph need not itself be an integral glue vector. [Surface projections and pairings](witness.json)

**MINOR m1 (certified family arithmetic).** With the aggregate target (3.20) multiplied by $n/3$, the graph on $D_1$ requires
$$
157199n+2893680\equiv 0 \pmod{1157472},
\qquad n\equiv 578736\pmod{1157472}.
$$
At $n=578736$, a unimodular column lift of the Gram image gives a manifest integer linear combination of toric divisor products for $X_{\mathrm{sh},n}$. This attains the lower bound for positive shifted-integral family number. Its formal tadpole is $-189319882069$. The nonnegative tadpole allows only $0\le n\le7$, and there is no quantized vertical flux in that range on this target line. Requiring zero index on each resolved split even singlet component would further exclude any positive $n$ on that line. [Explicit integral representative](witness.json) [Pure-Init number certificate](Arithmetic.lean)

## 4. Matter parity and the dimension-four gate

**VERIFIED_PASS V5 (certified weights and selection rule).** Intersect the single-weight surfaces with $3D_{\mathbb Z_2}=3[x]+2F_1+F_2$ and an ample base divisor. Dividing by their base degree gives parity residues $(1,0,1,0,1,0,1,0,1)$ in the same representation order. The $x$ and $y$ bisection discriminants on the explicit members have odd-multiplicity factors upon specialization to a base chart line, as confirmed at both primes. In the $Y_{31}$ charge assignment $Q,L,u^c,d^c,e^c$ are odd and $H_u,H_d$ are even. The hypercharges identify $3_1$ with the up-type singlet and $3_3$ with the down-type singlet in the physical convention. $LQD$, $LLE$ and $UDD$ each carry three odd charges. $LH_u$ is odd as well. A base-dependent enhancement cannot generate these operators while the gauged symmetry is intact. Charged VEVs or changing to a different global gauge phase would change that premise. [Weight calculation](probes.json) [Bisection branch witnesses](bisections_410_4_6_5.json) [Cvetič et al., §§2–3.2 and Table 3.1](https://arxiv.org/abs/1807.01320)

**OPEN O1.** The spectrum task was gated on viable quantization. The formal total chiral indices and curve classes are available. Physical genera of normalized curves, line bundles, Higgs multiplicities and other vector-like pairs were not computed on the obstructed assignment.

## 5. Fallbacks and Wave 19

**CRITICAL C2 (certified).** Returning to the original X17B assignment $(D_2,D_3)$ on Sage 410 T2 gives a smooth graph-tuned member with 94/94 charts at each prime. Its three-family shifted class pairs $43346197/17331814$ on the integral graph over $D_1$, with formal tadpole $220274698/8665907$. This excludes the vertical three-family flux also on that assignment. Its $\tau_{\rm eq}=5$ still supplies an equal-volume geometric benchmark. [Fallback charts](charts_410_2_3_graph1.json) [Fallback graph pairing](probes.json)

For Sage 356 T0 $(D_1,D_0)$, the trial $D_4$-graph member fails the full smoothness test at both primes. Its formal numbers include $N_{D3}=4413827/140996$ and a candidate graph value $130048/35249$. The latter remains conditional on a smooth realization of the graph. Sage 420 T2 $(D_0,D_4)$ has a forced singular stratum $V(t,u_2,u_8,y)$ in this phase. Two one-step retwists of Sage 410 $(D_6,D_4)$ remove its forced coordinate strata, with $S_7=\bar K+D_4$ or $\bar K-D_2$ and $S_9=\bar K$. Both give fractional formal three-family tadpoles even though their toric pairings are integral. No tested alternative survives all cheap flux screens. Sage 356 is the remaining geometry candidate worth retuning if the program wants a different base, since its full smooth coefficient family was not ruled out and its benchmark stack volumes agree. Its tested vertical flux is a low-priority route. [Fallback and retwist probes](probes.json) [Failed 356 chart certificate](charts_356_1_0_graph4.json)

**OPEN O2.** For Wave 19 the decisive spectrum prerequisite is a marked integral $(2,2)$ lift $D$ with $D_{\rm vert}=X_{\rm sh}$ in the selected smooth geometry. Write $R=D-X_{\rm sh}$ in $L^\perp$. It must repair the three displayed residues, preserve the total target indices, and obey
$$
R^2=2(3847027/128608-k),\qquad k\in\{0,\ldots,29\}.
$$
The full divisor span implies primitivity for an orthogonal remainder. For either individual graph-projection line $R=r C_{i,\perp}$, integral pairing with $C_i$ leaves 33 choices within the nonnegative budget, and all give fractional tadpoles. The marked lift therefore needs a remainder outside each of those one-dimensional spans. A component-level zero-exotic condition additionally fixes $R\cdot T_{12}=-20483/96456$ and the corresponding $D_2D_8$ pairing. A solution or rigorous nonexistence result is the shortest route to a decision about whether to resume Higgs and exotic cohomology on this assignment.

## 6. Gate impact and reproduction

**VERIFIED_PASS V6.** C2 gains a full-lattice obstruction for two explicit smooth three-family vertical candidates. C4 gains the dimension-four parity rule and the ability to equalize the two non-Abelian tree stack volumes on these bases. C1 gains a Kähler feasibility bound, with moduli stabilization and the full coupling match outstanding. C3 and C5 acquire no passes. There is no proton lifetime or two-loop threshold result.

Start in this folder and run `python3 reproduce.py` for the full local replay or `python3 reproduce.py --check` to check the committed certificate package. The replay uses exact integers and rationals, two modular smoothness checks lifted by properness, and three Euler evaluations. Numerical optimization proposes Mori separating vectors. Their final rational inequalities are checked exactly. The output contains no numerical estimate treated as a certificate. The Lean file checks graph and split residues, the family congruence and sharp lower bound, and tadpole arithmetic. It does not formalize geometry, transport or Hodge theory. All arithmetic uses pure Init with the recorded axiom audit and three live mutations. [Machine handoff](handoff.json) [Lean replay](lean_result.json) [Input and code provenance](inputs/provenance.tsv)

Severity tally **2 CRITICAL, 2 MAJOR, 1 MINOR, 6 VERIFIED_PASS, 2 OPEN**. Work ran on local CPU with zero remote spend. The branch is local, with no push or pull request.

## Honest Open Limits

- The two smooth Sage 410 assignments exclude the specified divisor-product fluxes. The marked integral remainder problem and other resolution phases stay open.
- The 578,736-family minimum applies to the aggregate Eq. (3.20) index line. It has no available D3 budget. The component-level spectrum is more restrictive.
- The ranking covers intersecting toric stacks in the $S_7=S_9=\bar K$ slice. Retwist probes do not exhaust the effective cone. The fallback Sage 356 graph-pairing result is conditional.
- The dimension-four statement concerns the intact gauge phase and its computed charge assignments. A complete global analysis of all possible additional rational sections, parity-breaking VEVs and discrete anomalies is outside the certificate.
- Physical matter line bundles, stabilized moduli, Yukawa determinants, dimension-five proton decay, loop thresholds and Wilson matching remain open.
