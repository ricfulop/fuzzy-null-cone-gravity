# Wave 21A · Compact Klein $2+2+1$ stop/go

**STOP for the printed parity assignment and for its sign-corrected ordinary matter-line realization on the smooth quadric in $\mathbb P^3$. Recommend HOLD for the wider Klein route.** The compact hypercharge pairing works. The printed $c$ character conflicts with tracelessness. In the repaired ordinary non-R diagonal Tate realization, $10_5$ supplies one even and one odd $u^c$, where Table 10 requires two odd modes. With the other down quarks assigned their required odd characters, the even $u^c$ permits a $UDD$ insertion dressed by the same singlet used for the Higgs mass.

| Task | Verdict | Exact result or scope |
|---|---|---|
| 0. Freeze | PASS | Design committed at $\texttt{e5b9434}$, from $\texttt{35f67a9}$ |
| 1. Base and kernel | PASS | Integral matrix $(1\ \ 1)$, Smith row $(1\ \ 0)$, $F_Y=(-1,1)$, $F_Y^2=-2$ |
| 2. Cover and geometry | STOP literal, PASS for repaired coefficient and generic-fibre checks | $p(c)$ is forced to be $-1$. One effective class row per ruling orientation. Exact $C_2\times C_2$, split $I_5$, eight marked non-minimal points |
| 3. Flux and spectrum | PASS for target indices, STOP for ordinary equivariant Table 10 realization | $N=(1,0,-1;-1,2,1,-2,0)$. Five net family counts are $3$. Two Higgs index pairs. On $10_5$, $u^c$ multiplicities are $(1,1)_{\text{even,odd}}$ |
| 4. Parity and vacuum | STOP for the ordinary realization | The desired characters forbid all three dimension-four operators and allow both dimension-five operators. The realized even mode allows dressed $UDD$. The proposed even singlet insertion is algebraically allowed |
| 5. Verdict | STOP scoped, HOLD wider route | No GO. The generalized marked candidate needs the equivariant $10_5$ matter complex, including its two point loci and gluing |

“CERTIFIED” below refers to exact calculations or deductions under stated hypotheses. “CITED” marks inputs from the literature or program audits. No NUMERICAL inference enters the verdict.

## 1. Compact base, normal bundle and integral flux

**VERIFIED_PASS V1 — CERTIFIED.** Take $B=\mathbb P^3$ with hyperplane $H$. In homogeneous coordinates $X_{ij}=u_i v_j$, the quadric $S=\{w=0\}$ has $w=X_{00}X_{11}-X_{01}X_{10}$. Let $A,B'$ denote the fibre-divisor classes $\mathcal O_S(1,0),\mathcal O_S(0,1)$, using Poincaré duality for their two-cycles. The intersection matrix has zero diagonal and off-diagonal entries one. Both ruling curves map to the line generator in ambient $H_2$, since they have projective degree one and $H_2(\mathbb P^3,\mathbb Z)=\mathbb Z$. Right multiplication of $(1\ \ 1)$ by $\left(\begin{smallmatrix}0&-1\\1&1\end{smallmatrix}\right)$ gives $(1\ \ 0)$. There is no torsion or unsaturated image. Therefore $\ker i_*=\mathbb Z(B'-A)$, and $F_Y=B'-A$ has square $-2$. For $(d,e)$ its restriction degree is $d-e$.

The normal bundle is $\mathcal O_S(2,2)$, hence $t=-c_1(N_{S/B})=(-2,-2)$, $c_1(S)=(2,2)$ and $\eta=(14,14)$. The hypercharge class pairs to zero with $H|_S,c_1(S),\eta$ and the Kähler class inherited from the base. This gives the integral masslessness condition on the surface class. In the local bulk convention where the off-diagonal $(3,2)_{\pm5/6}$ modes see $\mathcal O_S(\pm F_Y)$, both twists are acyclic by Künneth and the cohomology of $\mathcal O_{\mathbb P^1}(-1)$. The roots within the unbroken colour and weak blocks see zero Cartan difference. In $6Y=\operatorname{diag}(-2,-2,-2,3,3)$ normalization the adjoint charge difference across the blocks is five. The local twist uses $F_Y$ for that difference and does not, by itself, exhibit the quantized Cartan cycle or a separate $F_Y/5$ line bundle. The localized indices below use the paper's effective restrictions, including its convention for the universal shifts. **CITED.** The global masslessness mechanism and bulk no-exotic convention are from Donagi–Wijnholt and Beasley–Heckman–Vafa. [Donagi–Wijnholt, §§2.2 and 4.3.1](https://www.alphaxiv.org/abs/0808.2223) [Beasley–Heckman–Vafa II, §10](https://www.alphaxiv.org/abs/0806.0102) [Mayrhofer–Palti–Weigand, §§2–3](https://www.alphaxiv.org/abs/1303.3589)

**MINOR m1 — CERTIFIED.** With $J=jH$, the ruling area is $j$ and $\tau_S=\tfrac12\int_B [S]J^2=j^2$. Thus $\tau_S=24$–$26$ lies at $j\in[\sqrt{24},\sqrt{26}]$. The volume does not fix the stabilized gauge coupling.

**CITED program scope.** X17B $\texttt{bf106c0}$, report §§4–6, provides the three hit bases and the toric-stack probe. X18A $\texttt{3dd2915}$, report §§2 and 5, supplies the integral toric surface and gauge-height checks for its $Y_{31}$ family. X19A $\texttt{2ae6e50}$, report F2, proves zero kernel in its toric and flat-compatible nef G01 scope. The present $S$ is a non-toric embedding of an abstractly toric surface in a different base and uses the ordinary split $SU(5)$ Tate model. The additional flatness premise in the G01 nef proof has not been applied to it. X19B $\texttt{06b2b4d}$, report §8 and the S3′ prescription, motivates checking actual integral cycles at the point fibres. No $Y_{31}$ surface or quantization result is transported onto this model.

## 2. Cover, equivariance and singular loci

**CITED.** Use Romão, Karozas, King, Leontaris and Meadowcroft §§3.2.2, 4 and 5, plus the $2+2+1$ traceless ansatz reviewed by Dudas–Palti. The compact $3+2$ examples and Tate-divisor methods show how local cover data can constrain a global construction. They supply no $2+2+1$ global flux for the quadric tested here. [Romão et al., (3.9)–(3.16), §§4–5](https://www.alphaxiv.org/abs/1512.09148) [Dudas–Palti, §§2.3 and 4.2](https://www.alphaxiv.org/abs/1007.1297) [Marsano–Saulina–Schäfer-Nameki, §§3–4](https://www.alphaxiv.org/abs/0912.0272) [Marsano–Saulina–Schäfer-Nameki, §§2.3–2.7](https://www.alphaxiv.org/abs/1107.1718) [Dolan et al., App. C.2.1](https://www.alphaxiv.org/abs/1102.0290) [Hayashi et al., §§2 and 4.5](https://www.alphaxiv.org/abs/0910.2762)

**VERIFIED_PASS V2 — CERTIFIED.** In the affine $s$-chart, write
$$
C_5 = (a_1+a_2s+a_3s^2)(a_4+a_5s+a_6s^2)(a_7+a_8s)
    = \sum_{k=0}^5 b_k s^{5-k}.
$$
Here $a_2=-c(a_6a_7+a_5a_8),\ a_3=ca_6a_8$, giving $b_1=0$ identically. The expansion gives $[b_k]=\eta-kc_1$. Put $\chi_1=(p,q),\ \chi_2=(r,r)$, as forced by $N_2=0$. Since $N_1=1$, $p=q+1$. The necessary conditions $c$ effective, $a_4$ effective and $a_7$ effective give $q\ge 7,\ r\ge4,\ q+1+r\le12$. These imply $q=7,r=4$. All remaining bundles are effective for this row. Reversing $F_Y$ and exchanging the two rulings gives the other orientation. No nonprimitive kernel class pairs to one with an integral divisor.

| Section | Bidegree | $h^0$ | Dimension in the marked coordinate eigenspace |
|---|---:|---:|---:|
| $a_1$ | $(4,3)$ | 20 | 12 |
| $a_2$ | $(6,5)$ | 42 | 18 |
| $a_3$ | $(8,7)$ | 72 | 40 |
| $a_4$ | $(0,0)$ | 1 | 1 |
| $a_5$ | $(2,2)$ | 9 | 3 |
| $a_6$ | $(4,4)$ | 25 | 15 |
| $a_7$ | $(0,1)$ | 2 | 2 |
| $a_8$ | $(2,3)$ | 12 | 4 |
| $c$ | $(2,0)$ | 3 | 1 |

The two dependent-section rows give dimensions before the trace-product constraint. Explicit nonzero trace products appear in [reproduce.py](reproduce.py).

**CRITICAL CR1 — CERTIFIED.** Let $p(a_1),p(a_4),p(a_7)=(i,j,k)$. The rescaling $s\mapsto-s$ forces signs
$$
(a_1,\ldots,a_8)\ \mapsto\ (i,-i,i,j,-j,j,k,-k).
$$
Consequently $a_6a_8$ has character $-jk$ and $p(a_3)=p(c)(-jk)=i$ requires $p(c)=-ijk$. The equation for $a_2$ gives the same relation, since both terms in $a_6a_7+a_5a_8$ have character $jk$. Equation (5.22) gives $+ijk$, so its literal assignment fails for every choice of $i,j,k$ with the nonzero factors of the design. With Table 10's $(-1,+1,-1)$, $c$ has forced sign $-1$ instead of $+1$. This correction is inferred from the published equations. The Table 10 matter-curve labels survive it, while $\theta_3=c$ and the stripped discriminant singlet $\theta_6=c(a_6a_7+a_5a_8)^2-4a_1a_6a_8$ join $\theta_7$ among the odd singlet labels in the paper's defining-equation convention. Appendix A's singlet superpotential does not implement this repaired character assignment unchanged. [Romão et al., (3.12), (5.9)–(5.24), Tables 5, 7 and 9, App. A](https://www.alphaxiv.org/abs/1512.09148)

**VERIFIED_PASS V3 — CERTIFIED for the repaired marked member.** Use the base involution $u_1\mapsto-u_1$, leaving $v$ fixed. Let $x=u_1/u_0,\ y=v_1/v_0$ in the following affine polynomials, unrelated to the Tate fibre coordinates. Use the usual Segre linearizations. In order $a_1,\ldots,a_8,c$, the polynomial eigencharacters are $(+,-,+,+,-,+,+,-,-)$. Tensor the first and third cover factors by the sign character to use the paper's coefficient convention. Their twists cancel on the product and leave $c$'s sign unchanged. This explicitly distinguishes line-bundle section characters from wavefunction characters. The two compact quadratic discriminants, dividing the first by the known square $x^2$, specialize at $y=0$ to
$$
-15x^8-48x^6-40x^4-12x^2-4,\qquad -4x^4-11x^2-8.
$$
They are squarefree and coprime. A polynomial square class that is trivial in $\mathbb C(x,y)$ has even divisor multiplicities in $\mathbb C[x,y]$. Its nonzero specialization would be a square up to a scalar. Hence neither reduced discriminant nor their product is a square before specialization. The two quadratic splitting fields are independent, the quadratic factors cannot share a root, and the rational linear root is distinct. The generic function-field group is precisely the non-transitive group generated by $(12)$ and $(34)$. The specialization also supplies an open genericity test within the marked eigenfamily.

The $b_k$ have signs $(-,-,+,-,+)$ in order $k=0,2,3,4,5$. For every degree $d$ here, a monomial of bidegree $(d,d)$ lifts to a degree-$d$ monomial in the Segre coordinates with the same sign. Thus the leading sections lift equivariantly to $\widetilde b_k$ on $\mathbb P^3$. Since $w$ is odd, the compact Tate sections
$$
(A_1,A_2,A_3,A_4,A_6) =
(\widetilde b_5,w\widetilde b_4,w^2\widetilde b_3,w^3\widetilde b_2,w^5\widetilde b_0)
$$
are even of degrees $4,8,12,16,24$. The base determinant and the fibre-differential character of the diagonal lift are both $+1$, preserving the residue holomorphic four-form on the smooth locus. The leading discriminant is $-w^5 b_5^4 P_5$, where $P_5=b_4b_3^2-b_2b_3b_5+b_0b_5^2$. Both $b_5$ and $P_5$ are nonzero as functions on $S$, and the two tangent lines to the nodal cubic are rational over $\mathbb C(S)$. Thus the generic split $I_5$ is exact, with $(\operatorname{ord}_S f,\operatorname{ord}_S g,\operatorname{ord}_S\Delta)=(0,0,5)$. The lifts can vary by $w$-multiples of the requisite parity. Away from $S$ the base action is free and the independent even variations in $A_4,A_6$ span values and first jets at generic points. For example, on a chart with one nonzero coordinate in each sign eigenspace, invariant products of pairs of coordinates locally span invariant differentials there. Multiplying by nonvanishing even coordinate powers reaches the required remaining degrees. Thus a generic extension need not have another forced higher discriminant component off $S$.

**MAJOR M1 — CERTIFIED.** On $S$ there are generic ten-curve $I_1^*$ and five-curve $I_6$ orders away from mutual intersections and other enhancements. In the marked model $a_4=1$, so $10_3$ is absent. Put $A=a_6a_7+a_5a_8$ and $D=a_6a_7^2+a_8(a_5a_7+a_4a_8)$. On $a_1=0$ the restrictions $(b_4,b_3)$ are $(-cAa_4a_7,-ca_5D)$, and on $a_7=0$ they are $(a_1a_4a_8,a_5a_8(a_1-ca_4a_8))$. These give the $b_5=b_4=0$ and $b_5=b_3=0$ codimension-three loci, with conventional $E_6$ and $D_6$ orders on the open strata with the complementary leading section nonzero and generic next Tate terms. Intersections of the five loci are marked by the simultaneous vanishing of their polynomials, with resolved fibre types dependent on the higher Tate terms.

There are two inevitable all-$b_k$-zero schemes $V(a_1,c)$ and $V(a_7,a_8)$. Their intersection lengths are respectively six and two when proper. In the witness they are reduced and pairwise disjoint. The six points are the roots of $5y^3+3y^2+2y+1$ and $2y^3+y+4$ on the two fixed rulings. Each ruling has one more point at $a_7=0$. Exact gcds and a resultant rule out additional all-$b_k$-zero points in the marked member. At these eight points the leading Tate orders are at least $(1,2,3,4,6)$ in the base maximal ideal, so $(f,g,\Delta)$ have orders at least $(4,6,12)$ for every extension of the marked coefficients. Equivalently, over each point at least one entire spectral-cover factor vanishes as a polynomial, and the projectivized cover has a one-dimensional fibre. This is a point-locus certificate before resolving the elliptic fourfold. At the six $a_1=c=0$ points the $5_{13}$ quadratic jet, in local coordinates $a_1,c$, is $a_1^2+a_6a_7^2c^2$ with $a_6a_7\ne0$. Thus these six Higgs-curve singularities are ordinary nodes. [Reproduction and exact leading restrictions](reproduce.py)

## 3. Hypercharge pairings, indices and the up-quark parity obstruction

**MINOR m2 — CITED repair checked.** The repeated $M_{5_{13}}$ in Eq. (6.1) cannot reproduce Table 10. Use the X20A $\texttt{a8108e1}$ inference $M_{5_{15}}=-2,\ M_{5_{13}}=0$, which restores the multiplicities in the Table 4 formulas and $\sum M=0$. These eight $M$'s are net index inputs. Eq. (6.1) does not specify a trace-free integral $G_4$ class with those periods. [Romão et al., Eq. (6.1) and Tables 4 and 10](https://www.alphaxiv.org/abs/1512.09148)

**VERIFIED_PASS V4 — CERTIFIED target arithmetic.** The matter polynomial is $b_5=a_1a_4a_7$ for the tens, and $P_5$ is the product of the last five equations below. The signs are the repaired semi-local curve labels. Use $(M,M-N,M+N)$ for $(Q,u^c,e^c)$ and $(M,M+N)$ for triplet and doublet in the signed $\mathbf5$ convention. Negative fiveplet indices yield the desired conjugate matter or down Higgs.

| Curve | Defining equation | Class | Label | $F_Y\cdot\Sigma$ | $M$ input | Indices |
|---|---|---|---:|---:|---:|---|
| $10_1$ | $a_1$ | $(4,3)$ | $-$ | $1$ | $2$ | $(2,1,3)$ |
| $10_3$ | $a_4$ | $(0,0)$ | $+$ | $0$ | $0$ | $(0,0,0)$ |
| $10_5$ | $a_7$ | $(0,1)$ | $-$ | $-1$ | $1$ | $(1,2,0)$ |
| $5_1$ | $A$ | $(4,5)$ | $-$ | $-1$ | $0$ | $(0,-1)$ |
| $5_{13}$ | $a_1^2-a_1(a_5a_7+2a_4a_8)c+a_4Dc^2$ | $(8,6)$ | $+$ | $2$ | $0$ | $(0,2)$ |
| $5_{15}$ | $a_1-a_5a_7c$ | $(4,3)$ | $-$ | $1$ | $-2$ | $(-2,-1)$ |
| $5_{35}$ | $D$ | $(4,6)$ | $+$ | $-2$ | $0$ | $(0,-2)$ |
| $5_3$ | $a_5$ | $(2,2)$ | $-$ | $0$ | $-1$ | $(-1,-1)$ |

The sum yields three net copies of each SM family representation. The nonzero Higgs restriction degrees give two up and two down doublet indices, and each Higgs triplet index is zero. The bulk acyclicity calculation establishes zero charged bulk exotics for its local twist. The net curve indices leave vectorlike curve exotics, including triplets, unconstrained.

**MAJOR M2 — CERTIFIED component warning.** In the marked parity family $a_5=u_0u_1 q_2(v_0,v_1)$. The witness $q_2=v_0^2+v_0v_1+v_1^2$ has distinct roots. Thus $5_3$ has four components with restrictions $(-1,-1,+1,+1)$, despite zero total hypercharge degree. Cohomology on that reducible curve requires flux distributions and gluing. It cannot be inferred from the $(-1,-1)$ index of the total curve.

**CRITICAL CR2 — CERTIFIED within the diagonal non-R Tate and ordinary rank-one matter sheaf realization.** A holomorphic base involution preserving $S$ and the nonzero kernel flux preserves each ruling, since exchange sends $F_Y$ to $-F_Y$. Up to projective conjugation it flips neither, one, or both of the two ruling coordinates. Choose involutive $2\times2$ lifts $U,V$. The Segre lift $U\otimes V$ always has determinant $+1$, and $w$ has sign $\det U\det V$. For a zero-section-preserving diagonal Tate lift, take the usual fibre rescaling $(X,Y)\mapsto(\lambda^2 X,\lambda^3 Y)$. A non-R parity must preserve the holomorphic four-form. The residue then gives $\lambda=+1$ in this frame, so all $A_n$ are invariant. Even allowing an overall sign of the $b_k$ characters, $A_1$ fixes that common sign and $A_2=w\widetilde b_4$ forces $w$ odd. Exactly one ruling flips. In the natural Segre convention $b_0=ca_6^2a_8^2$ is odd, which forces $c$ odd. Its class $(2,0)$ permits this only on flipping the first ruling. This is the nontrivial involution of the $10_5$ curve, which is a copy of the first $\mathbb P^1$.

The linear sheet supplies a rank-one effective zero-mode line bundle on the smooth $10_5$ curve in the ordinary flux description. The required index $2$ means $\mathcal L_{u^c}\cong\mathcal O_{\mathbb P^1}(1)$ by Riemann–Roch, including every spin or ramification contribution in $\mathcal L_{u^c}$. Its $H^1$ vanishes. On $H^0$, the two degree-one homogeneous monomials have opposite parity. Twisting the linearization by a sign just exchanges the labels. Thus the multiplicities are $(1,1)_{\mathrm{even,odd}}$, incompatible with Table 10's $(0,2)$. This conclusion concerns the effective rank-one line on the entire smooth curve. Extra point modules, inter-curve gluing or a symmetry outside the stated lift can invalidate that hypothesis and require a different calculation.

## 4. Couplings and the scope of strict C4

For notation use $2t_1+2t_3+t_5=0$. All three dimension-four monomials $LQD,LLE,UDD$ have label $(-1)^3=-1$ for the intended Table 10 wavefunctions. Even VEV insertions preserve that selection. $QQQL$ and $u^cu^cd^ce^c$ are even and the combination $10_1\,10_1\,10_5\,\bar5_3$ is neutral before singlet dressing because $2t_1+t_5+2t_3=0$. This reproduces the dimension-five pattern in binding erratum 25 and in §6.3 of the Klein paper. Allowed charges do not determine either coefficient.

The ordinary quadric mode test changes the $UDD$ result. With $u^c_{\text{even}}$ from $10_5$ and the intended odd down modes from $\bar5_{15},\bar5_3$, the charge of $u^c_{\text{even}} d^c_{15} d^c_3$ is $t_5-t_1$. The two down fields are on distinct curves. The $\theta_2$ charge $t_1-t_5$ cancels it, and the dressed product is even. This is exactly the charge and even singlet insertion used in $5_{13}\bar5_{35}\theta_2$ for the Higgs mass. Hence the chosen VEV cannot enforce the required $UDD$ exclusion with these realized parity eigenvalues. No nonzero overlap or proton rate is claimed.

**OPEN O1.** As a semi-local coupling rule, the Higgs mass needs the charge-$(t_1-t_5)$ member of the $\theta_2$ pair, which is even. The Yukawa prescription can use $\theta_5$ and $\theta_1$ and/or $\theta_8$ with the needed charge orientations, all even. Set the odd $\theta_3,\theta_6,\theta_7$ labels and their relevant conjugate VEVs to zero. Products of the allowed even VEVs cannot break the parity; linear terms in an odd field are forbidden at such a locus. This is a parity-preserving VEV prescription, with the existence of a compact F- and D-flat vacuum unverified. The $2\times2$ Higgs mass needs a sufficiently hierarchical pair of singular values to leave $N_H=1$ at low energy. The schematic §6.3 coupling gives no compact rank or scale computation. The light charged exotic count and the number of light Higgs pairs are unknown. [Romão et al., §§6.1–6.3](https://www.alphaxiv.org/abs/1512.09148)

**MAJOR M3 — CERTIFIED conditional anomaly.** If one also tries to keep the two perpendicular $U(1)$'s globally massless, the Table 10 spectrum yields a mixed $Y\,U(1)\,U(1)$ matrix
$$
3\sum_{10} N_{10} q_{10}q_{10}^T+\sum_5 N_5 q_5q_5^T
=-2\begin{pmatrix}9&6\\6&4\end{pmatrix}
$$
in the basis $t_1=(1,0),t_3=(0,1),t_5=(-2,-2)$ with ordinary SM $Y$. The factor three follows from the weighted $u^c,e^c$ splittings in a ten, and the fiveplet term follows from its doublet shift. In the absence of extra anomaly carriers or Stückelberg terms, both local $U(1)$'s cannot remain massless. The matrix's null direction is $(2,-3)$. This concerns continuous enhancements of the repaired candidate and does not establish the fate of a discrete parity. **CITED.** The distinction between geometrically massless and massive $U(1)$'s for the anomaly test is in the original analyses. [Mayrhofer–Palti–Weigand, §2](https://www.alphaxiv.org/abs/1303.3589) [Palti, cubic anomaly constraints](https://www.alphaxiv.org/abs/1209.4421)

## 5. Decision and next computation

| Criterion | Result and evidence class |
|---|---|
| C1 · Controlled stabilized vacuum | CERTIFIED geometric volume ray only. Moduli stabilization OPEN |
| C2 · Quantized three-family spectrum | CERTIFIED integral surface kernel and exact target arithmetic. ORDINARY realization fails the equivariant target. Shifted quantization, compact indices and absence of light exotics OPEN for generalized realizations |
| C3 · Yukawas | CITED local singlet-compensated couplings. Explicit rank-three matrices and overlap scales OPEN |
| C4 · Exact dimension-four rule and unification | CERTIFIED STOP for the marked ordinary embedding. The repaired algebraic labels alone would pass the rule, while the ordinary equivariant modes permit $UDD\theta_2$. Flux-sensitive unification OPEN |
| C5 · Physical scales and thresholds | CITED framework. No stabilized scales or threshold matching computed |

**OPEN O2.** The decisive next UV computation for the broader repaired route is the equivariant $10_5$ matter complex on the marked Tate model, beginning with a crepant chart over the two $a_7=a_8=0$ points of $10_5$. Compute the contributions of those endpoints and gluing to the other ten curve to the virtual even/odd multiplicity. Proceed with this embedding only if the geometric complex admits the required $(0,2)$ while keeping the rest of Table 10, including its odd down modes. This is a cheaper discriminator than the complete shifted lattice. The degree-one line calculation is the reference result for the complex without extra contributions.

**OPEN O3.** The compact lift here is a singular Tate model. A compact smooth crepant phase, actual point-fibre cycles, matter-surface periods, $G_4+c_2/2$ integrality and the D3 tadpole all remain to be checked on one member. This is the point-surface screen required by X19B. A new embedding or alternative equivariant matter sheaf lies outside the STOP certificate.

**OPEN O4.** The unified $SU(5)$ starting normalization and the geometric volume window do not compute flux-dependent gauge unification. The flux corrections, threshold contributions and stabilized input would have to be calculated together. [Mayrhofer–Palti–Weigand, §3](https://www.alphaxiv.org/abs/1303.3589)

The STOP narrows Definition-of-Done Gate 1's candidate set and gives Gate 2 an exact cut on the prescribed family parities and dimension-four rule. Neither gate closes. X20A's ranking is the cited baseline below. Updated chances are judgment ranges for both C2 and current C4 within one wave, conditional on the stated scope and with no probability model.

| Rank | Remaining route | One-wave chance | Next discriminator |
|---|---|---:|---|
| 1 | Rank-two $U(1)^2$ or $U(1)\times\mathbb Z_2$ | 5–10% | Effective compact equality assignment with both Higgs curves, the full dimension-four screen and an integral index flux |
| 2 | Rigid $E_7$ remnant | 3–8% | Primitive Stückelberg and instanton charge lattice with marked $56$ and $133$ charges |
| 3 | G01 non-nef movable or non-toric divisor | 3–7% | Flat-compatible GUT divisor with a kernel class and marked Higgs restrictions |
| 4 | Non-minimal $F_2$ tops | 2–5% | New height equality and point-fibre screen alongside the parity test |
| 5 | Generalized repaired Klein route | 1–4% | A changed compact matter complex or divisor that avoids the $10_5$ equivariant-index obstruction |
| 6 | Semi-local $D_4$ | 1–3% | Compact equivariant construction and integral kernel with the desired pairings |
| 7 | Split inner Enriques Wilson line | 1–3% | Bulk exotic lift on an actual split $I_5$ preserving the selection rule |

The reduced Klein estimate reflects the new obstruction and the non-minimal points. The slight reduction for $D_4$ reflects the distinction between section signs and equivariant mode counts that its compact lift would also need to address. The remaining ranges retain X20A's judgments. The excluded G05 fold is outside these remaining routes. **CITED.** X20A $\texttt{a8108e1}$, $\texttt{landscape.md}$, $\texttt{results.json}$ and $\texttt{report.md}$.

## Reproduction and severity

| Severity | Count | Findings |
|---|---:|---|
| CRITICAL | 2 | Literal trace-character contradiction, ordinary $10_5$ equivariant-index obstruction |
| MAJOR | 3 | Eight non-minimal points and six Higgs nodes, reducible $5_3$ restriction, conditional continuous anomaly |
| MINOR | 2 | Exact volume ray, cited Eq. (6.1) repair verified against indices |
| VERIFIED_PASS | 4 | Integral kernel, effective class solve, corrected cover and generic Tate, Table 10 target arithmetic |
| OPEN | 4 | Vacuum and light spectrum, generalized equivariant matter complex, compact resolution and shifted flux, flux-sensitive unification |

[Decisions](decisions.tsv), [exact reproduction](reproduce.py), [portable handoff](handoff.json) and [tests](test_reproduce.py) use local CPU. There is no numerical scan, remote job, source download, figure or Lean artifact. All source-specific literature inputs are labeled CITED. Reproduction used Python 3.13, SymPy 1.14.0 and pytest 8.4.2. The deterministic replay checks the complete serialized handoff, including an individual mutation of every scalar leaf.

## Honest Open Limits

The exact STOP applies to the literal equations and to the sign-repaired smooth-quadric embedding with the tested non-R diagonal Tate lift and ordinary rank-one $10_5$ matter bundle. Other divisors, different lifts and singular or glued matter complexes can change the equivariant index. The eight marked points are non-minimal in the singular Tate model. No resolved point-supported spectrum or compact $G_4$ lattice was obtained. Table 10 input indices leave the actual exotic multiplicities, Higgs mass matrix, singlet vacuum and unified coupling open.
