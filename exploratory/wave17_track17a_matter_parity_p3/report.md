# Wave 17A · Shifted flux for the matter-parity model over ℙ³

**KILL recommendation for the vertical flux on row (2, 1, 5, 2), in the specified Y₃₁ resolution phase.** The three-family flux has integral pairings on every divisor product and a formal D3 tadpole of 44. An explicit integral surface instead gives $(G_4+c_2/2)\cdot C=1/2$. The same surface obstructs every family number on this vertical line. A remainder flux with nonzero pairing against this surface remains a different, open possibility.

All certificates below use exact arithmetic. The finite-field checks certify characteristic-zero statements through the projective integral models. The coupling requirement is a tree-level comparison expressed in inverse-coupling units.

| Task | Verdict | Headline |
| --- | --- | --- |
| 1. Geometry | VERIFIED_PASS V1–V3 | Smooth projective fourfold, 39 charts at each of 32,003 and 1,000,003. $\chi=1086$, Hodge $(6,0,167,736)$, $L$ of rank 11 and absolute discriminant 663,552. |
| 2. Flux and quantization | CRITICAL C1, MAJOR M1–M2, VERIFIED_PASS V4 | Three-family vertical flux fixed by the target indices, $G_4^2=5/2$, formal $N_{D3}=44$, $x\cdot C=1/2$. No family number on the vertical line. |
| 3. Physical spectrum | OPEN O1 | The quantization trigger failed. The handoff records the curve dictionary, oriented indices and charges. |
| 4. Dimension four and adjoints | VERIFIED_PASS V5, MINOR m1, OPEN O2 | $LQD$, $LLE$ and $UDD$ are parity odd. The quadric and plane have $h^{0,q}=(1,0,0)$. Up and down loci have 6 and 22 points. |
| 5. Couplings | VERIFIED_PASS V6, OPEN O3 | $\tau_*=2$, tree $\alpha_2^{-1}/\alpha_3^{-1}=2$. At tree $\alpha_3^{-1}=24$–26 the required relative inverse threshold is $-24$ to $-26$. |
| 6. Handoff | VERIFIED_PASS V7 | Geometry and spectrum JSON plus independent intersection replay and pure-Init arithmetic. |

## 1. Geometry and characteristic-zero certificate

**VERIFIED_PASS V1.** Cvetič, Lin, Liu and Oehlmann Table 3.2 gives formal tadpoles $33,43,38,44,39$. The largest, 44, belongs to $(n_2,n_3,s_7,s_9)=(2,1,5,2)$ with $(W_2,W_3,S_7,S_9)=(2,1,5,2)H$. Its coefficients $(d_1,d_2,d_3,d_5,d_6,d_7,d_8,d_9,d_{10})$ have degrees $(3,3,3,3,4,4,1,2,2)$. Use base coordinates $[w:a:b:c]$, $W_3=V(w)$ and $W_2=V(wa+a^2+bc)$. The quadric is smooth and cuts the plane transversely in a smooth conic. [Primary source, §3 and Table 3.2](https://arxiv.org/abs/1807.01320)

**VERIFIED_PASS V2.** The projective ambient $X$ is a smooth toric sixfold. Start with the three twisted projective lines over ℙ³ specified by the rays in [geometry.py](geometry.py). Subdivide the cones on $(e_0,t)$, $(f_0,y)$, $(f_1,t)$ in that order. Each adds the sum of the adjacent rays and gives a projective blow-up of a smooth invariant center. The fiber Stanley–Reisner generators are $xt,xe_1,xf_2,ys,yf_0,te_0,e_0f_2,tf_1,sf_1,sf_2$. The complete ideal includes $abcf_i$ for $i=0,1,2$, and $ze_0,ze_1$. The 67 maximal cones are supplied. The quadric equation $Q=e_0e_1-z(wa+a^2+bc)$ with $w=f_0f_1f_2$ embeds the actual fivefold ambient $A$ in $X$. Since $ze_0$ and $ze_1$ are forbidden, $A$ lies in $z\ne0$. The second equation $P$ is (3.7) in this chart. Homogenize its terms without $e_0$ by multiplying by $z$. Its class plus $[Q]$ equals $-K_X$. The integer coefficient table in the handoff gives every nonzero monomial coefficient, including the two tuned quadratics used in §2. [Geometry handoff](p3_geometry_handoff.json)

For each prime, the 39 charts with $z$ outside their maximal cones cover $A$. The finite-field computation reduces the relative singularity ideal $(Q,P,I_2(\mathrm{Jac}(Q,P)))$ to the unit ideal on the part of each chart still eligible to contain a singular point. On overlaps a previously certified chart inverts all current coordinates outside its cone. If exactly one such coordinate occurs it must vanish at any remaining singular point. The chart log records those restrictions and tests their order. When $Q$ is linear in a coordinate with unit coefficient, elimination gives the equivalent hypersurface Jacobian test. The full-rank locus has the expected codimension two in the smooth $X$. The equations are sections on the same projective model over $\mathbb Z_{(p)}$. The closed rank-defect locus has proper image in the local base. Its empty geometric special fiber precludes a generic-fiber rank defect. Adjunction and the cohomology calculation give a smooth connected Calabi–Yau fourfold over characteristic zero. [Chart engine](charts.py) [32,003](charts_32003.json) [1,000,003](charts_1000003.json)

**VERIFIED_PASS V3.** Exact fixed-point localization and independent Chow reduction integrate the ambient class $[P][Q]$. The adjunction calculation gives $c_2(Y)=\sum_{i<j}D_iD_j-[P][Q]$ restricted to $Y$, $\int_Y c_2^2=842$ and $\int_Yc_4=1086$. For the Hodge calculation, the toric line-bundle algorithm counts characters with reduced cohomology on the full subcomplex of negative rays. The finite-dimensionality of each cohomology group bounds the contributing sign regions. The implementation bounds their vertices exactly and sums weights along the three linearly equivalent base rays. The Koszul columns give $h^\bullet(\mathcal O_Y)=(1,0,0,0,1)$ and $H^i(Y,\mathcal O_Y(D))=0$ for $i=1,2,3$ for $D=P,Q$ and every toric $D_i$. Serre duality gives the same vanishings for the negatives. The Euler and conormal sequences therefore give $h^{1,1}=7-1=6$ (the only trivial toric summand is $D_z$) and $h^{2,1}=0$. The Calabi–Yau index identities give $h^{3,1}=167$ and $h^{2,2}=736$. [Hodge replay](hodge.py)

The restricted ambient divisors span $H^2(Y,\mathbb Q)$, and their product subspace is nondegenerate. Lefschetz decomposition splits off the cup products with an ambient ample class, leaving a primitive $(2,2)$ part with positive Hodge–Riemann form. The 21 generators in degree four have an integral basis of 11 chosen products. The Smith entries are $(1,1,1,1,1,1,2,2,2,288,288)$. This calculation identifies the integral image $L$ of divisor products. [Intersection replay](intersections.py) [Arithmetic data](arithmetic.json)

## 2. Flux, explicit obstruction and scope

**VERIFIED_PASS V4.** Use the coefficients $(1/12,7/24,-1/48,-5/6,1/48,5/24)$ of (3.18)–(3.19). The reconstructed oriented indices for $(21,22,31,32,33,34,Q,11,12)$ are $(-3,0,3,0,3,0,-3,3,0)$. The base-base, KK-bisection/base, three Cartan/base and hypercharge/base pairings vanish. With $h^{1,1}=6$, this verifies $G_4\wedge H=0$ for the F-theory limit and vanishing of the flux-induced hypercharge gauging by $H$. The rank of the joint linear constraints and matter indices on $L_\mathbb Q$ is 11. Fixing all target indices, including the zeros, fixes the vertical flux. The D3 calculation gives $1086/24-\frac12(5/2)=44$, reproducing Table 3.2. Thus $\chi/24=181/4$ is independently computed and agrees with the paper's tadpole after subtracting the flux contribution. The 44 is a formal result for an unquantized flux. [Primary source, §§3.3–3.5](https://arxiv.org/abs/1807.01320)

**MAJOR M1.** For the appendix formulas, two residual computations are important. On $e_0=0$, write $P$ as $t(xA+t e_1 f_2 B)$ with $A=d_5 f_1f_2 y^2+d_6sy+d_7 f_0s^2$. The intersection $E_0[A]$ includes $E_0E_1$ once. Removing that component gives $[S_{21}]=E_0(3H+2[y]+F_1+F_2-E_1)$. It has zero pairing against $H^2$ as required for a matter surface. On the full ambient write $P=f_1y^2 A'+syB'+f_0s^2C'$ in the $z=1$ charts, with
$$
\begin{aligned}
A'&=d_1e_0x^2+d_5f_2xt+d_8e_1f_2^2t^2,\\
B'&=d_2e_0f_0f_1x^2+d_6xt+d_9e_1f_2t^2,\\
C'&=d_3e_0f_0f_1x^2+d_7xt+d_{10}e_1f_2t^2 .
\end{aligned}
$$
On $A'=C'=0$ the two vanishing factors $y,s$ contribute $[y][A']$ and $[s][C']$. The remaining common-root incidence includes $t=f_0=0$ over $W_3\cap\{d_1=0\}$ once. There $x,e_0,f_1,y$ are units and the generic linear equations from $B',C'$ in $f_0,t$ have independent rows. The top and coordinate boundary rank tests bound the other common-root loci on the base by dimension zero, after excluding this identified residual component. The resulting class is $[S_{12}]=[A'][C']-[y][A']-[s][C']-[t]F_0$. In the chosen row it differs from a literal Table A.1 transcription by $4H^2$. With the literal transcription $S_{12}\cdot H[x]=-8$ and the tabulated flux would fail transversality. The residual class restores both transversality and the index targets. The other matter-surface inputs follow Table A.1. [Base checks](base_32003.json) [Primary source, Appendix A](https://arxiv.org/abs/1807.01320)

**MAJOR M2.** Interior resolved-phase primitivity fails, with a different obstruction from the zero *generic* fiber area in the direct QSM. Write $J$ on $(H,t,y,E_1,F_1,F_2)$. The row $G_4\cdot[t]\cdot J$ is $3(J_t-J_{F_2})$. A fiber over any of the six transverse base points $W_2=W_3=d_1=0$ contains the ambient toric ruling from $e_1=f_0=t=0$. The restriction of $P$ to the ruling is proportional to $d_1$. The wall relation $v_s+v_{f_2}=v_t+v_{f_0}$ gives the ruling its degree row $(0,-1,0,0,0,1)$. Primitivity would force zero area for this effective fibral curve. The base-limit result remains valid.

**CRITICAL C1.** The class $x=G_4+c_2/2$ pairs integrally on $L$, with $x^2=207$ and order 24 in $L_\mathbb Q/L$. These tests missed the following integral graph surface. Write $p_0=w+a+b+c$, $\ell=a+2b+3c$, $m=2w+a+3b+5c$. Set $d_{10}=\ell m+p_0 L_{10}$ and $d_9=-d_8\ell-wm+p_0L_9$, with the specified integer linear forms in the handoff. In $A$ take
$$
C=V\bigl(p_0,\,x,\, y f_1 f_2-s\ell\bigr).
$$
The surface maps birationally onto $p_0=0$. On $x=0$, the coordinates $t,e_1,f_2$ are units. Away from $f_1=0$, the graph equation and the quadratic identity $d_8\ell^2+d_9\ell+d_{10}w=0$ on the plane imply $P=0$. On $f_1=0$, $s$ is a unit and the base image is the single point $p_0=w=\ell=0$. The fibers of $x=0$ in $A$ have dimension at most one. In fact the graph in this bisection ambient is the blow-up of the plane at that point, with the two-variable ideal $(w,\ell)$ on the plane. Thus there is no extra surface in the boundary. The regular complete intersection in $A$ defines an integral fundamental cycle in $Y$ and pushes to $[Q]H[x]([y]+F_1+F_2)$ in $X$. This pushforward uses the graph's equations inside $A$ and does not multiply by $[P]$ a second time.

Both intersection methods give $G_4\cdot C=0$ and $c_2\cdot C=1$. Consequently
$$
\left(\frac n3G_4+\frac12 c_2\right)\cdot C=\frac12
$$
for any family number $n$. This is route (b) and an obstruction in full integral middle cohomology, independent of torsion and the saturation of $L$. Since the constraints fix the vertical part for every $n$, there is no smallest integral vertical family number. With the fixed transverse stack pair, the smooth complex coefficient locus is a nonempty Zariski open in an irreducible space. Proper smooth transport takes the universal divisor classes, $c_2$, and the integral homology obstruction to its other members. The transported cycle need not stay algebraic. The calculation applies to this row with the same resolution phase and vertical index/flux conditions. It gives no result for another row. [Geometry and flux handoff](p3_geometry_handoff.json)

A general flux could add a remainder orthogonal to the divisor products. The certificate computes $C^2=5$ by the normal sequence and $C_{\rm vert}^2=-1/2$ by the Gram projection. Thus the nonvertical class $C_\perp=C-C_{\rm vert}$ has square $11/2$. At three families even an addition $rC_\perp$ alone cannot solve quantization. Integral pairing with $C$ would require $r$ to be an odd integer divided by 11, and then $207+(11/2)r^2$ fails the integral square test. A general remainder can have more than one component.

## 3. Spectrum and geometric couplings

**OPEN O1.** Task 3 was conditional on quantization passing or remaining viable. The vertical obstruction triggers the stop. The curve handoff records the arithmetic chiral indices, base degrees and charges where determined. No genus, physical line bundle, spin choice, vectorlike multiplicity or two-sided Higgs cohomology result is asserted here.

**VERIFIED_PASS V5.** Pairing the explicit matter surfaces with $H(3[x]+2F_1+F_2)$ and dividing by their base degrees gives the mod-two charges. $Q,L,u^c,d^c,e^c$ are odd, the $22$ Higgs curve and exotics $32,34,12$ are even, and the $I(0,-)$ singlet is odd (bidegree $(1,1)$ on the generic split fiber). All three forbidden operators are products of three odd fields. On $W_2\cap W_3$ the odd doublet's two $LQ$ intersections are $Y_5,Y_6$, with even triplets $34,32$. The direct base checks give disjointness from $d^c$ at those points. $Y_2$ is the two-$L$ locus with the even singlet, whereas $Y_1$ has $L$, the even Higgs and the odd electron singlet. The $Y_9$–$Y_{11}$ triplet incidences in Table B.1 have an even triplet. An odd $UDD$ coupling is forbidden also at any special curve incidence. For each stack, the resolution sequence of a plane or quadric in ℙ³ and Serre duality give $h^{0,q}=(1,0,0)$. Hence the unbroken, trivially twisted bulk adjoint sector has no chiral zero modes. [Primary source, Tables 3.1 and B.1](https://arxiv.org/abs/1807.01320)

**MINOR m1.** The printed matter-name column swaps the two odd triplets relative to their hypercharges. The oriented hypercharges of $31,33$ are $-2/3,+1/3$ and the quark doublet's physical orientation has $+1/6$ since its oriented index is negative. Therefore the up Yukawa is $Y_8=W_2\cap W_3\cap\{d_1=0\}$ with $H_u$, and the down Yukawa is $Y_7=W_2\cap W_3\cap\{g_{33}=0\}$ with $H_d$. Their reduced point counts are $2\cdot1\cdot3=6$ and $2\cdot1\cdot11=22$. Full base-chart Jacobian tests at both primes lift by properness. The lepton Yukawa is $Y_1$, the $21\cdot22\cdot11$ enhancement. Its Table B.1 locus class has degree 98 on this row. [Base certificate](base_32003.json) [Primary source, Eq. (3.20) and Table B.1](https://arxiv.org/abs/1807.01320)

**OPEN O2.** The lepton number 98 is the published class evaluation, without a separate reduced-point calculation. The allowed loci give geometric couplings. Their ranks and the dimension-five proton-decay amplitudes remain open.

## 4. Unit stretch and threshold difference

**VERIFIED_PASS V6.** On ℙ³ write $J=jH$. The Mori generator is a line and $J\cdot\text{line}=j$, so $j\ge1$ and $\tau_* =\min 2j^2=2$. In common Einstein-frame tree normalization the plane and quadric give inverse gauge couplings in ratio $1:2$. In additive inverse-coupling units, equality requires $\Delta_2-\Delta_3=-\alpha_{3,\mathrm{tree}}^{-1}$. At tree $\alpha_3^{-1}=24$–26 this is a reduction of the relative inverse coupling by 24–26 units. This lies outside a small relative threshold around those tree values.

**OPEN O3.** Two-loop running including hypercharge and explicit thresholds requires a matching scale, a stabilized geometry and mass spectrum. The numeric difference above is the gap at the comparison scale. The base stretch calculation does not determine C1, and the relative gap does not establish a two-loop unification solution.

## 5. Reproduction, gate impact and handoff

**VERIFIED_PASS V7.** The machine handoffs are [p3_geometry_handoff.json](p3_geometry_handoff.json) and [p3_spectrum_handoff.json](p3_spectrum_handoff.json). The Python checks compare every serialized field with regeneration. The pure-Init Lean certificate verifies the supplied integer Gram basis, Smith row and column operations and inverse matrices, pairing and parity arithmetic, chiral indices, and tadpole. It does not formalize the toric geometry, chart arguments or cycle class construction. Four live mutations are rejected. [Lean certificate](Arithmetic.lean) [Replay result](lean_result.json)

Run in this folder with the stated thread caps.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
uv run --isolated --no-project --with sympy==1.14.0 --with passagemath-singular==10.8.15 python charts.py
python3 reproduce.py
python3 lean_check.py
python3 -m pytest -p no:cacheprovider -W error -v
```

**Severity tally.** 1 CRITICAL (C1 finding), 2 MAJOR, 1 MINOR, 7 VERIFIED_PASS, 4 OPEN.

**Definition-of-Done impact.** C2 acquires a vertical quantization exclusion for the lead row and an adjoint-free geometry. C4 acquires an exact dimension-four parity check plus a required relative threshold; the proton lifetime and full unification stay open. C3 acquires labeled Yukawa loci with no rank claim. C1 acquires the unit-stretch bound only. C5 remains unevaluated. Remote spend was zero. This branch is local, with no push or pull request.

## Honest Open Limits

- **OPEN O4.** The full integral primitive middle lattice and the complete Hodge locus are undetermined. For a nonvertical flux with the same vertical projection, cancellation of the half-integer on $C$, an integral square and the D3 budget are necessary conditions. The span of this single graph component cannot do it at three families. Other resolution phases and other rows have not been tested.
- The conditional physical spectrum, stabilized moduli, Yukawa determinants, dimension-five decay, two-loop thresholds and Wilson matching remain open.
