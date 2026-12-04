# Wave 17 audit X17B

Audited 33e9d7857f022c91ba8181b4f79d5bfaea7eaeef (Track 17B, Claude Opus 5.5) from clean base 35f67a9beda43ede9f3e26620517ffbb4a975e1b. Audit assigned to GPT-6.2 Sol, effort xhigh. Frozen brief SHA-256 3cbc7c45348db7e1861d381308b756d55a2ffd1e795bd1508c376aa6194f7bc7. Local CPU and zero remote spend.

**Verdict. The P₃₉ complement reduction is SCOPE-CHANGED and quantization stays OPEN. P₃₉ and all three stretched-volume hits are CONFIRMED. The no-hit claim is SUPPORTED on the tested triangulations. Prioritize gauged matter parity on a higher-Picard-rank base.**

## Findings and disposition

The tally assigns one severity per finding below. The original track used a separate tally of its own results.

| Severity | Audited claim | Disposition |
|---|---|---|
| MAJOR | R1 is decisive both ways from complement torsion | SCOPE-CHANGED. Absence of order-three torsion suffices for STOP. GO requires a marked class computation in the free quotient. |
| MAJOR | Pairing on every $H_4(\pi^{-1}(D_i))$ is certified | SCOPE-CHANGED. Seven restrictions vanish geometrically. The toric pairing computation on four other restrictions does not verify equality in the full curve lattice. |
| MINOR | Exceptional strata for R1 | The P₃₉ base has an additional $A_1$ edge. Four facet-interior rays map into two distinct torus-fixed points. |
| MINOR | Scan figure exactness label | The scatter uses the upper endpoint for the bracketed row under an axis label that says “exact.” |
| VERIFIED_PASS | P₃₉ shifted flux arithmetic | Rank 33, order 3, discriminant 46,656,000, $x^2=148$, $x\cdot c_2=312$, and $x-S_Q/3\in L$. |
| VERIFIED_PASS | Cartan pairings and fibre dimension | Product Cartan restriction gives $\alpha_j=0$ on all curve classes, and all pinned fibres have dimension one. |
| VERIFIED_PASS | P₃₉ FRST and stretch | Independent complete enumeration, 1 FRST. Exact $\tau_*=84$. |
| VERIFIED_PASS | Three $\bar K^3=30$ hits | Independent fan, Mori, vertex and lattice reconstructions reproduced each hit. |
| VERIFIED_PASS | Family counts, projective rows and lower bounds | 708 polytopes, 8,492 projective rows, global stored-scan minimum 21, with one bracket. |
| VERIFIED_PASS | Scoped no-hit | Tested rows of families 18/10/6 have no hit at or below 26, including 844 new family-18 classes. |
| VERIFIED_PASS | Replay and adversarial controls | 31 pytest passes, 37 Lean statements, 8 live Lean mutations, 3 caught JSON mutations, 20/20 spot replay matches. |
| OPEN | Absolute quantization | P₃₉ and the order-five hit backgrounds remain open in full free integral cohomology. |
| OPEN | Family-wide coverage | Full no-hit statement over every FRST of families 18/10/6 is unsupported by this coverage. |

**Tally** 0 CRITICAL, 2 MAJOR, 2 MINOR, 7 VERIFIED_PASS, 2 OPEN.

## 1. Stop/go for the pinned P₃₉ flux

### Integral lattice and the decisive class

Write $T=\mathrm{tors}\,H^4(Y,\mathbb Z)$, $M=H^4(Y,\mathbb Z)/T$, and $L=\mathrm{im}[H^4(X,\mathbb Z)\to M]$. Products of ambient divisor classes generate $L$. The independent computation uses the published (B.7) flux and a separate exact fixed-point localization and Smith/Hermite reconstruction in [independent.py](independent.py). The preceding (B.6) display has the sign typo described by the Wave 16 audit. [Bies et al., §§2.2.2 and B.1](https://www.alphaxiv.org/abs/2102.10115)

| P₃₉ quantity | Independent exact value |
|---|---|
| $\mathrm{rk}\,L$ and nonunit Smith factors | 33, $[2,2,2,2,6,6,30,30,90]$ |
| $\lvert\operatorname{disc} L\rvert$ | 46,656,000 |
| $x$ on $L$ | $x\in L^\#$, $x\notin L$, order 3 in $L^\#/L$ |
| Representative | $x\equiv S_Q/3\bmod L$, $S_Q=(\bar K-e_1)e_4$ |
| $x^2$, $x\cdot c_2$, $G_4^2$ | $148$, $312$, $5/2$ |
| Wu and tadpole | $148-312\in2\mathbb Z$, $N_{D3}=22$ conditional on quantization |

The Gram quotient gives the actual restriction lattice modulo torsion when the rational restriction image has nondegenerate pairing. Here the product ray polytope is the free sum of the base and fibre ray polytopes. Every ray is embedded from a single factor. A mixed point has integral positive heights in both factors and hence cannot be on the boundary of the free sum. Facets and codimension-two faces are mixed, so their relative interiors give no lattice points. Batyrev's divisor count gives $h^{1,1}(Y)=\#\text{rays}(X)-5$ for the generic hypersurface. The ambient divisor map has full rank on these smooth hypersurfaces, with the same rational count on the smooth pinned member by deformation in the anticanonical system. Thus $JH^2(Y,\mathbb Q)$ for a restricted ample $J$ is inside the rational restriction image. Hard Lefschetz gives a nondegenerate pairing there, and Hodge–Riemann is definite on its primitive $(2,2)$ complement. This gives the required nondegeneracy. [Batyrev, §4.4](https://arxiv.org/abs/alg-geom/9310003)

GO means $x\in M$, equivalently $[x]\in\mathrm{Sat}_M(L)/L$, or $S_Q\in3M$. Since $6G_4=6x-3c_2$ and $3x\in L$, divisibility of $6G_4$ by 3 in $M$ is equivalent to integrality of $x$. The $S_Q$ test is equivalent to $S_Q\cdot z=0\bmod 3$ for every integral $4$-cycle by the universal coefficient theorem. One nonzero mod-three pairing suffices for STOP. A mod-three absolute-cohomology computation may test the image of integral $S_Q$ modulo reductions of $T$. Wu parity and the discriminant group establish compatibility of necessary conditions.

### What the complement computes

1. **Smooth ambient space.** $X=B\times F_{11}$ is compact and oriented, of real dimension ten. The independent determinant check gives $|\det|=1$ for each base and fibre maximal cone. The singular anticanonical model $X'$ is a different space.
2. **Ambient restriction over the integers.** Smooth complete toric cohomology is generated by degree-two divisor classes and has zero odd cohomology. In particular, $H^5(X,\mathbb Z)=0$. Put $I=\mathrm{im}[H^4(X,\mathbb Z)\to H^4(Y,\mathbb Z)]$; $I$ maps onto $L$. [Danilov, §10](https://doi.org/10.1070/RM1978v033n02ABEH002305)
3. **Duality.** The exact sequence of the pair gives $H^4(Y,\mathbb Z)/I\simeq H^5(X,Y;\mathbb Z)$. For $U=X\setminus Y$, excision/relative cohomology with compact support and Poincaré duality give $H^5(X,Y;\mathbb Z)\simeq H_5(U,\mathbb Z)$. Compactness and orientation concern $X$ and its open manifold $U$. Smoothness of $X'$ plays no role in this isomorphism. [Hatcher, §3.3](https://math.uchicago.edu/~farb/algtop2023/Hatcher.pdf#page=127)
4. **Integral torsion.** There is an exact sequence $0\to T/(T\cap I)\to H_5(U,\mathbb Z)\to M/L\to0$. If $T/(T\cap I)$ has no 3-primary part, the 3-primary groups agree. In general the 3-primary group of $M/L$ is the quotient of the 3-primary group of $H_5(U)$ by the corresponding image of $T$. Any class marked by $x$ is defined in $M/L$ only after proving $x\in M$.
5. **Affineness.** The product anticanonical contraction has $Y=f^{-1}(Y')$, where $Y'$ is an ample Cartier section on $X'$. The affine complement $U'=X'\setminus Y'$ is a complex algebraic variety of dimension five. Hamm's CW-dimension theorem makes $H_5(U',\mathbb Z)$ free as the kernel of the top cellular boundary. The theorem bounds $U'$, while the smooth resolution $U\to U'$ can have compact exceptional fibres. Torsion in $H_5(U)$ maps to zero in $H_5(U')$. Let $Z$ be the closed exceptional image and $E=f^{-1}(Z)$ in $U$. Properness and the isomorphism off $E$ identify the quotients $U/E$ and $U'/Z$. For these triangulable pairs, $H_5(U,E)\simeq H_5(U',Z)$. The pair sequence then places every torsion element of $H_5(U)$ in the image of $H_5(E)$. Its preimage may have infinite order, and this localization still leaves the matching and marking problem. [Hamm, *Zum Homotopietyp Steinscher Räume*](https://doi.org/10.1515/crll.1983.338.121)

The named test has a convenient cohomological formulation. Let $A=H^4(X,\mathbb Z)$, $r:A\to M$ be restriction, and take the ambient element $s$ restricting to $S_Q$. GO holds iff $s\bmod3$ is in $\ker(A/3A\to M/3M)$. The quotient of this kernel by the reduction of $\ker r$ is $(M/L)[3]$. It records **which** ambient classes become divisible. An unmarked nonzero group can come from other ambient classes, and its order or Smith form alone gives no positive verdict for this flux.

### Route (a) and a local piece of R1

- **VERIFIED_PASS.** On the fibre toric curves $u,e_2,e_1$, the anticanonical degree is zero. Only the $s_9,s_9,s_3$ monomials survive, respectively, and those monomials are nowhere zero on the corresponding toric curve. Hence the Cartan divisors are products $S_j\times\mathbb P^1_j$. Fibre integration of the ambient lift of $x$ yields $\alpha_j$ in the image of $H^2(B,\mathbb Q)$. All eleven base-divisor pairings for each $\alpha_j$ vanish by exact integration. This image contains a polarization restricted from $B$, so its intersection pairing on the smooth $S_j$ is nondegenerate by the Hodge index theorem. Therefore $\alpha_j=0$ in $H^2(S_j,\mathbb Q)$, including the pairing with transcendental curve classes. The 36 split Cartan surfaces are special cases of the same product calculation. The rank-14 claim is unnecessary for the extension.
- **VERIFIED_PASS.** $\bar K^2D_i$ in pinned order is $(3,0,3,0,0,6,0,0,0,0,6)$. For $D_2,D_4,D_5,D_7,D_8,D_9,D_{10}$, base chart ideals for $V(s_3,s_9)\cap D_i$ reduce to the unit ideal on every chart meeting $D_i$ over $\overline{\mathbb F}_{32003}$. Properness gives disjointness in characteristic zero. Hence $S_Q$ restricts trivially there, including on the transcendental cycles over $D_8,D_{10}$. On $D_1,D_3,D_6,D_{11}$, adjoining the two-variable Jacobian determinant on $D_i$ gives the unit ideal in all 26 charts meeting those divisors, so each positive-degree intersection consists of 3 or 6 reduced points in characteristic zero. **MAJOR.** Proportionality of intersections against ambient divisors only tests the image of those divisors. Turning the sum of the individual fibre classes into that integer times one class requires an integral homology argument or a sufficient description of $H^2(W_i)$. The condition $h^{2,0}(W_i)=0$ alone gives algebraicity of rational degree-two classes and does not establish toric generation.
- **VERIFIED_PASS.** The six fibre monomials are linearly independent. The only way a fibre can contain a surface is when all six coefficients vanish. Unit Gröbner bases over $\mathbb F_{32003}$ certify that the common zero scheme of the six pinned sections is empty on all 18 base charts. A nonempty characteristic-zero zero fibre would specialize by properness over $\mathbb Z_{(32003)}$. Every fibre is an effective Cartier curve on the integral surface $F_{11}$. Equidimensionality and smoothness of the base and Cohen–Macaulayness of $Y$ give flatness. Thus there are no whole surfaces over any of the pinned Yukawa points. [Bies et al., §2.2.1 and Appendix A](https://www.alphaxiv.org/abs/2102.10115)
- The five standard matter classes have divisor-product representatives and integral pairings with $x$. In each fibre decomposition in Appendix A.2, the components in a product Cartan divisor give intersections of that divisor with the appropriate base coefficient class. The chosen matter representative supplies the additional non-Cartan component. Flat pullback of the total matter curve class minus these components gives the remaining component. Over the singlet curve the standard representative and its residual component suffice. There is also an exact check for the entire $e_4$ divisor. The surviving monomials along $e_4$ are $s_3,s_9$ of fibre degree one, so $E_4=Y\cap(B\times e_4)$ is the graph blow-up of the smooth complete intersection $C_Q$. Its exceptional divisor is $S_Q$ inside $E_4$. The blow-up formula gives $H^2(E_4)$ generated by base pullbacks and this exceptional divisor. Here $C_Q$ is connected by the Koszul sequence and nef-big vanishing for $\bar K$. The exceptional divisor restricts from $\bar K-e_1$ by the pencil relation. Consequently the pushforwards of all $H_4(E_4)$ are in $L$. [Bies et al., Appendices A.2 and B.1](https://www.alphaxiv.org/abs/2102.10115)
- **Local R1 calculation.** The $D_6$–$D_{11}$ transverse slice has intermediate rays $D_8,D_{10}$ with the consecutive relation $v_{i-1}+v_{i+1}=2v_i$. The end-ray sublattice has index 3 in the transverse lattice. The plumbing intersection matrix is $\bigl(\begin{smallmatrix}-2&1\\1&-2\end{smallmatrix}\bigr)$, with cokernel $\mathbb Z/3$ for the link. The resolved transverse filling retracts to the two rational curves and has $H_1=0$. The $F'$ slice contracting $e_2,u$ has the same matrix, and the $e_1$ slice has $[-2]$ and link $H_1=\mathbb Z/2$. The other base edge $D_1$–$D_3$ has index two with intermediate ray $D_2$. Facet interior rays are grouped as $(D_4,D_5)$ and $(D_7,D_9)$. These are local link contributions. The matching maps along the exceptional strata and their intersections can kill such link classes, so these calculations give no global order-three class.

**Funding recommendation.** Defer R1 on P₃₉ in Wave 18. Treat the original 5–10 agent-days and under 10 CPU core-hours as a planning estimate for resolving the strata and unmarked group, with low confidence for the full class-marked problem. If R1 returns to the agenda, allocate a 1–2 agent-day design stage to specify the marked chain map for $s$ and its torsion lift before budgeting a full computation. Even GO leaves the pinned unit-stretch tree match excluded and the direct QSM dimension-four operators present. Keep its absolute flux verdict OPEN.

## 2. P₃₉ fan and stretch

**CONFIRMED.** The matrix $\left(\begin{smallmatrix}0&-2&-1\\0&-3&-2\\1&0&0\end{smallmatrix}\right)$ maps the P₃₉ ray set to the Sage 744 boundary points. The four facets each admit exactly one fine triangulation. The independent enumerator covers each facet with pairwise disjoint-interior, determinant-one triangles using exact Pick area and exact separating axes. A fine triangulation must use such triangles. Their matching along common primitive edges gives one fine star triangulation, which equals the pinned Stanley–Reisner fan. The integral ample class below certifies regularity.

From adjacent triples, solve the wall relations with the coefficients on the opposite rays fixed to $+1$. Exact conic membership or an exact separating divisor validates every extreme-ray decision. Independently localize $\bar K D_i D_j$ and solve all full-rank active sets on the stretch polyhedron. The volume minimum occurs at a vertex. The mixed intersection inequality for nef classes makes $\sqrt{\bar K J^2}$ concave on the nef cone, and adding a nef recession direction increases $\bar K J^2$ weakly. This gives an exact global certificate by vertex enumeration.

For P₃₉, the one feasible vertex has $\frac12\bar K J^2=84$. It is $J_*=D_3+D_5+3D_6+D_7+3D_8+3D_9+4D_{10}+6D_{11}$, with $D_1\sim D_3$. All ten primitive Mori rays bind, and the 17 distinct wall classes each have area at least one. The brief sets $J\cdot C\ge1$ on the Mori generators. Integral effective curves need not be nonnegative integral sums of those *extreme-ray* generators. Nevertheless the class here is integral and ample, so each integral effective curve has positive integral degree. Equivalently on a projective toric base, successive torus limits of effective cycles degenerate to effective integral sums of invariant curves. Including all effective curve classes leaves the four headline optima unchanged.

## 3. Hits, exact scan bounds and follow-up coverage

| Base | $h^{1,1}(B)$ | $\bar K^3$, $c_1c_2$ | Mori rays / binding | Exact $\tau_*$ | Exact $J_*$ in 0-based KS order | $\chi(Y)$ | $\lambda$ | $N_{D3}$ conditional | Order of $x\bmod L$ |
|---|---:|---|---:|---:|---|---:|---|---:|---:|
| Sage 410 T2 | 6 | 30, 24 | 11 / 10 | 21 | $(0,0,0,1,1,2,2,3,3)$ | 738 | 3/5 | 30 | 5 |
| Sage 356 T0 | 6 | 30, 24 | 8 / 6 | 24 | $(0,0,1,1,0,1,2,3,3)$ | 738 | 3/5 | 30 | 5 |
| Sage 420 T2 | 6 | 30, 24 | 9 / 9 | 24 | $(0,0,0,1,1,2,2,3,3)$ | 738 | 3/5 | 30 | 5 |

**CONFIRMED** on all three. The winning fans occur in the independent facet products, and the vertex checks give 2, 3 and 1 feasible stretch vertices respectively. The exact degree-four lattice has rank 37 in each case. The nonunit Smith factors for 356 and 410 are $[2^9,10^6,50,150]$, with exponents denoting repetitions. For 420 they are $[3^4,15,135^3,1350]$. All hit fluxes have $x^2=162$, $x\cdot c_2=342$, $G_4^2=3/2$, and index 3 for all five standard matter representations, independently calculated. The clean subject replay also reproduces transversality. The anticanonical fibre product gives a generic fibration on each base. The six coefficients are independent sections of the globally generated big line bundle $\bar K$ with 18 basis monomials on each hit, so the two gauge-stack sections can be generic, distinct and irreducible by Bertini and the birational anticanonical map. The generic six-section base locus is empty. [Cvetič et al., Eq. (3) and §II](https://www.alphaxiv.org/abs/1903.00009)

**Family counts.** The anticanonical polytope is the dual of the ray polytope. A boundary fine triangulation of the dual gives $2V-4$ triangles by the Euler relation for a sphere. Each simplex coned to the origin is unimodular because a reflexive facet has lattice height one. Thus $\bar K^3=2|\partial(\Delta^\circ)\cap M_B|-4$. The direct intersection calculations agree on all four headline fans. The full 4,319-block list yields 274, 373, 54 and 7 polytopes at 30, 18, 10 and 6. The paper's Eq. (10) allows 2 and 90 in the abstract base criterion; the list has none at those volumes, and §III gives the aggregate 708. [Cvetič et al., Eq. (10) and §III](https://www.alphaxiv.org/abs/1903.00009)

**Exact scan bounds.** The bound replay reconstructs the stored fan problem on every projective row, evaluates its rational feasible witness, and regenerates the rational polynomial identity for its lower bound. There are 8,491 exact minima and one exact bracket, Sage 4294 T2 at $7636/3\le\tau_*\le2548$. The verified family minima in order 30, 18, 10, 6 are 21, 30, 161 and 306. The global minimum 21 is over this union of scanned projective classes.

**Extended search.** The top ten family-18 polytopes are ranked by the old minimum with Sage index breaking ties. Three were already exhausted and replayed. Three more were exhaustively checked up to automorphisms by taking every facet-product choice and testing regularity. The other four each contribute 120 distinct, fresh projective classes, after excluding all prior sampled classes. The sampler shuffles the finite product with seed $517018+\text{Sage index}$, tests projectivity, and deduplicates modulo polytope automorphism. All 844 new bounds are exact. The lower bounds of the new rows never reach 26. The lowest new value is 68.

| Sage | Old minimum | Added projective classes | Search | Minimum among added classes |
|---:|---:|---:|---|---:|
| 768 | 30 | 0 | Exhaustive replay | — |
| 769 | 48 | 0 | Exhaustive replay | — |
| 770 | 57 | 0 | Exhaustive replay | — |
| 2313 | 57 | 120 | Seeded facet combinations | 100 |
| 2336 | 57 | 120 | Seeded facet combinations | 103 |
| 1700 | 58 | 120 | Seeded facet combinations | 84 |
| 1822 | 59 | 128 | Exhaustive expansion | 68 |
| 2004 | 59 | 123 | Exhaustive expansion | 69 |
| 2698 | 62 | 120 | Seeded facet combinations | 96 |
| 1832 | 64 | 113 | Exhaustive expansion | 78 |

**Coverage verdict.** SUPPORTED with exact certificate confidence on the explicitly listed FRSTs and the exhaustively checked polytope subset. The seeded expansion targets the nearest family only and carries no calibrated estimate of the chance of an unseen hit. A family-wide no-hit claim across all FRSTs of 18/10/6 is UNSUPPORTED.

## 4. Matter parity and Wave 18

The genus-one construction requires effective $W_2,W_3$ and all nine coefficient bundles. A necessary-condition probe on each hit sets $S_7=S_9=\bar K$ and chooses intersecting distinct toric divisors for $W_2,W_3$. In this slice the strongest condition is $[d_3]=\bar K-W_2-2W_3$ effective, because the other eight classes add effective divisors to it. The computation counts monomials whose divisor of zeros has the requisite orders and includes ones with no extra vanishing on each stack. [Cvetič et al., Eqs. (3.4) and (3.8)](https://www.alphaxiv.org/abs/1807.01320)

| Base | Example $(W_2,W_3)$ | $h^0(d_3)$ | Stack volumes at QSM $J_*$ |
|---|---|---:|---|
| Sage 410 T2 | $(D_2,D_3)$ | 2 | $(5,5)$ |
| Sage 356 T0 | $(D_1,D_0)$ | 9 | $(1,1)$ |
| Sage 420 T2 | $(D_0,D_4)$ | 5 | $(3/2,3/2)$ |

These are explicit coefficient-effectivity and tree-ratio checks, with indices in the same 0-based KS convention. Uniform scaling can take each equal positive volume to the target while preserving the lower bounds on curve areas. This removes the fixed unequal $\mathbb P^3$ tree ratio in these examples. The rank increase gives room to solve a volume equation, and the computation is the evidence of equality here. Genericity in codimension two and three, geometry of the top, and the existence of a shifted-quantized realistic chiral flux remain open for these examples.

**Wave 18 recommendation.** Prioritize matter parity on Sage 410 T2. The single next computation is a shifted-integral vertical-flux feasibility calculation for $(W_2,W_3,S_7,S_9)=(D_2,D_3,\bar K,\bar K)$ at its equal-volume locus, with the target chiral spectrum, massless hypercharge and nonnegative D3 tadpole enforced. Start from an explicit resolved top and track the integral image or a decisive nonintegral pairing. This advances C2 on a route whose dimension-four selection rule can address C4. The audit advances C1 only under the tree and unit-stretch assumptions, excluding the pinned P₃₉ point and confirming a base-selection screen on the three hit fans. It moves C2 by specifying the classes to test, with neither C2 nor C4 newly passed here. The direct construction retains the geometric LQD, LLE and UDD operators.

## 5. Reproduction and handoff

- [Independent calculations](independent.py) and [exact output](independent.json) contain reconstruction data, the 18-chart certificate, local link indices, and coefficient witnesses.
- [Expanded sampling and 20 exact spot replays](sampling.json), [sampling code](scan_replay.py) and [all-row certificate summary](all_bounds.json) document the finite coverage.
- [Reproduction entry point](reproduce.py) uses a clean Git archive of the frozen subject plus the pinned section data from ddc1b73. The [subject tests](replay_pytest.log) passed 31/31, with zero failures, skips and warnings. [No-scan replay](replay_no_scan.log) matched all eight regenerated comparisons. The 20 spot replay polytopes include all hits, P₃₉ and the bracketed case. [Hygiene results](hygiene.json) record discarding all three independent on-disk mutations of hit $\tau_*$, the first Smith invariant and $x\cdot x$.
- Lean 4.36.0 from the pinned toolchain compiled all 37 subject statements, pure Init, zero warnings, zero sorry, no native_decide, axioms within $\{\texttt{propext},\texttt{Classical.choice},\texttt{Quot.sound}\}$. All eight live mutations broke Lean compilation. The proofs cover arithmetic from exported lattice and stretch arrays. The fan and topology arguments are mathematical and computational checks outside Lean.
- The subject archive matched its published local mirror before replay. All subject text files were UTF-8 without control characters outside tabs and newlines. Both histories descend from the pinned base and exclude all three quarantined commits. The regenerated subject figure passed visual inspection and used ArialMT and Arial-BoldMT. The original plot's axis label says exact for points that include a bracketed upper endpoint.

## Honest Open Limits

The absolute quantization tests have neither an integral representative of the shifted flux nor a detecting four-cycle. The local link calculation leaves the global complement gluing and the marked divisor restriction uncomputed. The four positive-degree $W_i$ cases lack an independent full homology comparison of their fibre curves. The family exclusions cover tested or exhausted triangulations, with unsampled classes left open. The matter-parity examples establish effectivity and equality of two stack volumes under the tree formula. They leave resolution, full flux quantization, thresholds, moduli, and the physical spectrum open.
