# Wave 18 X18B audit of matter parity over ℙ³

**CONFIRMED** for row 43’s specified three-family divisor-product flux. The integral surface $S$ gives $x\cdot S=11/3$. The $S_\perp$ escape is excluded by another integral surface. General fluxes outside the divisor-product span and the row-33 three-family point remain **OPEN**. The ℙ³ hot-backup recommendation is **HOLD**.

Audit branch `research/wave18-audit-x18b-p3-row43-integrality-2026-12-03` starts at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. Track 18B is pinned at `159077e3595d2048b13b52a5d4e840bd58877148`. The exact data and programs are linked in [Reproduction](#reproduction).

## Required probes

| Probe | Verdict | Evidence |
|---|---|---|
| Row 43 witness | **CRITICAL · CONFIRMED** | 39/39 charts over $\mathbb F_{32003}$. Over $\mathbb Q$, $S$ is a smooth irreducible ruled surface, with $(G\cdot S,c_2\cdot S,x\cdot S)=(2/3,6,11/3)$. The residual sheet gives $34/3$. |
| Flux uniqueness and escapes | **VERIFIED_PASS** in $L_\mathbb Q$ · **OPEN** outside it | Both ranks are 10. Smith form $(1^6,3^2,144^2)$, $G^2=2$, $N_{D3}=43$. The $a=-3/2$ candidate pairs to $29/2$ on an integral skew cubic-line surface. After full local Cartan projection, the only necessary survivor in the enlarged span has $a=3$, $N_{D3}=2$. |
| Row 33 | **OPEN** | 22 class pairings are integral, $|K^\perp|=16$, $\operatorname{ord}(x)=4$. One explicit smooth member carries the four requested sections. Their perpendicular Gram has determinant 3680 and trivial kernel. Six-family $x_6\in L$ with $N_{D3}=24$. |
| Upstream hygiene | **VERIFIED_PASS** with a **MINOR** mutation gap | 27 tests passed. All 22 pipeline stages ran. Lean checked 22 theorems and killed five live mutations. Archive and source mirror agree on 73 files. |

## Row 43 witness and deformation

**VERIFIED_PASS.** The complete six-dimensional ambient comes from a twisted product of projective-line bundles over ℙ³ and three star subdivisions. The fan has 67 maximal cones, each of determinant ±1. The equations use the coefficients of the archived `e1s` and `gen` records and the monomials of Eq. (3.7). The chart code uses a fresh Jacobian rank test with elimination only when a pivot derivative is a unit constant. Every ignored $z$-cone has a face covered by a retained cone once $z$ is inverted. The SR pairs $e_0z,e_1z$ and $Q=e_0e_1-zW_2$ exclude $z=0$. Both explicit members passed all 39 remaining charts at 32003. The proper projective family is defined over a localization of $\mathbb Z$ containing this prime. A generic singular locus would have closed image containing the special prime, contradicting the unit ideals. The same argument lifts the smoothness of the cubic $W_2$ on the witness member. Track 18B’s full replay accepted four members at each of its two primes. [Witness certificate](e1s_certificate.json) · [Reference certificate](gen_certificate.json) · [Primary construction, pp. 8, 11–14](https://www.alphaxiv.org/pdf/1807.01320?page=8)

**CRITICAL.** The line has equations $L_1=w+2a-b+c$ and $L_2=a+b-2c$, with $w=f_0f_1f_2$. The rational chart tests check $W_2$, $d_1$ and $d_5$ on this line through $Q,P\in I_S$. At $e_1=s=0$, the SR ideal makes $x,z,y,f_1,f_2$ nonzero, and $e_0,t$ are a homogeneous pair with no common zero. Thus the ambient locus over the line is a projective-line bundle over $\ell\simeq\mathbb P^1$. Its toric vanishing conditions and the transverse line equations give the reduced irreducible scheme. Independently the codimension-four Jacobian test gives smoothness on its eight nonempty rational charts. Its ambient class is $E_1H^2[s]$. On $e_1=0$ over $\ell$, $P$ factors as $xs$ times the residual polynomial

$$
e_0 f_0 f_1 x(d_2 y+d_3 f_0s)+zt(d_6 y+d_7 f_0s).
$$

The residual is a distinct smooth complete-intersection surface on 28 nonempty rational charts. The whole Cartier class over the line is $E_1H^2[P]$ and decomposes into $S$ and $R$ with multiplicity one. The calculated triples $(G,c_2,x)$ pair to $(2/3,6,11/3)$ on $S$ and $(-2/3,24,34/3)$ on $R$. Their sum is $(0,30,15)$ on $E_1|_\ell$. The self-intersection is $S^2=10$, its vertical projection has square $2/9$, and its perpendicular part has square $88/9$. The noninteger denominator is 3. [Intersection data](intersection.json) · [Rational chart checks](e1s_certificate.json)

**VERIFIED_PASS.** The common parameter space of homogeneous coefficients in the fixed ambient has irreducible affine total parameter space. The smooth-fibre locus with $d_8\ne 0$ is a connected complex open set containing the witness and the reference member. Ambient divisor products and $c_2$ define flat sections of the rational cohomology local system. The nine generic matter classes used in the chiral constraints are their generic cohomology classes from Table A.1, with X17A’s positive-singlet residual subtraction included. The rank calculation uses those generic classes and the six $H D$ conditions. It gives the same ambient rational class before specialization, including when matter curves split at the witness. The transported integral homology class of $S$ therefore obstructs this same shifted class on every smooth member of this family. A transported class need only be integral and can lose its algebraic representative on a general member. [Intersection implementation](intersection.py) · [Matter classes, Table A.1](https://www.alphaxiv.org/pdf/1807.01320?page=21)

## Flux rank, family line, and escape directions

**VERIFIED_PASS.** Exact fixed-point integration with independent rational tangent weights gives $\chi=1056$ and $c_2^2=832$. The rank of the six test divisors is independently at least six by their quartic products. Track 18B’s line-bundle cohomology replay gives $(h^{1,1},h^{2,1},h^{3,1},h^{2,2})=(6,0,162,716)$. Its zero Koszul upper bounds suffice for the normal/Euler sequences used there. The ambient products span the six rational divisor directions on row 43. Hermite reduction on the generator lattice and Smith reduction on its integral Gram give $\lvert A_L\rvert=186624$ and Smith form $(1^6,3^2,144^2)$. Stacking the $H D$ and generic index conditions gives rank 10 on the rank-10 span. The single class agrees with the corrected Eq. (3.19) vector $(1/24,1/3,-1/24,-2/3,1/24,0)$, and the printed vector fails. The Eq. (3.19) map itself has rank 5. The formal tadpole is 43, and the shifted class has order 12 in $L^*/L$. All 14 other tested row-43 surfaces pair integrally, and the integer toric products do as well. The section and residual sheets are the only obstructions in this sample. [Intersection data](intersection.json) · [Replay record](upstream_replay.json)

**MINOR.** For $G_n=(n/3)G$, $x_n\cdot S=3+2n/9$, so integrality requires $9\mid n$. At $n=9$ the class still has order 4 modulo $L$ and $N_{D3}=35$. At $n=18$ it lies in $L$, with $N_{D3}=8$. [Family marks](intersection.json)

**MAJOR.** A full local Cartan test uses the 27 lines of the smooth cubic. Let $p:E_1\to W_2$, $j:E_1\hookrightarrow Y$, and $T_f=j_*p^*f$. The divisor self-intersection formula gives $p_*j^*T_f=-2f$, from the Cartan degree of the generic $E_1$ fibre. Equivalently $T_f\cdot T_g=-2 f\cdot g$. The line classes generate the cubic Picard lattice. Primitive directions $f\cdot H_{W_2}=0$ can pass $G\cdot E_1H=0$ while inducing a nonzero local $SU(2)$ Cartan field strength. Preserving the full local non-Abelian algebra requires the total $p_*j^*G$ to vanish. This excludes pure nonzero Cartan additions without compensation and tests the gauge-breaking inference. The affine surfaces give the same primitive directions with opposite sign, since the $E_0+E_1$ restriction over a line is the full pullback of that base curve. The inherited flux has zero pairing on every such line and hence zero local Cartan pushforward. [Fibre charges and scan](intersection.json) · [Cartan convention, pp. 8 and 11](https://www.alphaxiv.org/pdf/1807.01320?page=11)

**MAJOR.** The sole numerical survivor of the exact $x'\cdot S\in\mathbb Z$, $N_{D3}'\in\mathbb Z_{\ge0}$ scan along $S_\perp$ is $a=-3/2$, with $G'\cdot S=-14$ and $N_{D3}'=32$. An integral skew line $\ell'$ exists on $W_2$. The fibre charge $q=E_1\cdot\mathrm{fibre}(S)=-1$ and $\pi_L(T_{\ell'})=E_1H/3$ give

$$
S_\perp\cdot T_{\ell'}=q\left(\ell\cdot\ell'-\tfrac13\right)=\tfrac13,qquad
x'\cdot T_{\ell'}=15-	frac12=\tfrac{29}{2}.
$$

This closes the entire one-dimensional escape including its only necessary survivor. It also shows explicitly that $S_\perp$ changes the local Cartan field strength. The locus $\ell$ lies in the factor of the $2_2$ matter discriminant arising when $d_1=d_5=0$ there. The computed charges include $q=-1$ and hypercharge $1/2$. The local index $-14$ on $S$ alone would not imply a net excess in the full representation because other components can compensate it. The fractional skew-line mark already excludes the candidate without a spectrum argument. [Escape arithmetic](intersection.json) · [Matter loci and charges, pp. 10–11](https://www.alphaxiv.org/pdf/1807.01320?page=10)

**OPEN.** In the enlarged space of the witness and the entire primitive local Cartan lattice, the gauge-preserving direction is

$$
U=S_\perp+\tfrac{q}{2}T_{\ell-H_{W_2}/3},\qquad U^2=82/9.
$$

The perpendicular correction removes the full local $SU(2)$ Cartan projection and leaves the ambient transversality, other ambient indices and hypercharge tests fixed. The same two necessary arithmetic tests now leave $a=3$, $N_{D3}'=2$, $x'\cdot S=31$ and $G'\cdot S=28$. This is an exact possibility under those two tests. Four multiples of $x'=x+3U$ give an integral combination of $L,S,T_\ell$. The candidate is integral exactly when that marked class reduces to zero in $M/4M$. The mark, exact physical spectrum and additional global conditions for this candidate are open.

For the general escape, at a fixed complex structure use $M=H^4(Y,\mathbb Z)/\mathrm{tors}$ and the full integral Hodge lattice $M\cap H^{2,2}(Y)$. Find $u\in M\cap H^{2,2}(Y)$ with $\pi_L(u)=x$, impose the marked Cartan pushforwards and any separately required split-component index constraints on $u-c_2/2$, and require an integral nonnegative tadpole. Writing $u=x+\eta$ reduces the latter bound to $\eta^2\le86$, with the corresponding integer tadpole. Since the rational divisor directions on row 43 come from the ambient, an ample ambient restriction makes $\eta$ primitive. Hodge–Riemann makes the norm positive on this real $(2,2)$ space, so the affine lattice search is finite once the marked Hodge lattice is known. The criterion is for a fixed member and for the stated conditions. A very-general no-go or a global Noether–Lefschetz classification would require further geometric information. [Escape arithmetic](intersection.json)

## Row 33 and the marked order-four test

**VERIFIED_PASS.** The row-33 double lift keeps $W_3$ a non-toric cubic. Its complete intersection uses both $e_0e_1=zW_2$ and $f_0f_1f_2=vW_3$. Homogenizing the fibre polynomial adds one $[v]$ to its class. That class restricts trivially because the second lift misses $v=0$, so the adjunction class used for integration is valid. The fixed-point intersection calculation separately gives $\chi=864$, $G^2=6$, $N_{D3}=33$, $x^2=192$, Smith form $(1^5,3^3,48,144)$ and shifted order 4. Hence $x$ is purely 2-primary in $A_L$. All 22 proposed surface pairings are integral at class level. Their projected group $K$ has order 11664 and its annihilator in $A_L$ has order 16. The six-family class has zero residue in $A_L$ and $N_{D3}=24$. The mark of $\pi_L(\mathrm{sec}_{e_1|y})$ equals that of $x$, even though its perpendicular square is 6. [Intersection data](intersection.json)

**VERIFIED_PASS.** Seed 331 produces an explicit row-33 member with smooth $W_3$ and 44/44 smooth charts at 32003. Here $W_2$ is the plane $a+b+c+d=0$, and $W_3$ contains the skew lines with $a=b=0$ and $c=d=0$. All four requested sections are cut over their designated lines and have the expected dimension and smooth special fibres. Their rational containment follows from the exact imposed line restrictions on $d_3,d_7,d_{10}$ and the lift equations. Properness gives smoothness over $\mathbb Q$ for the complete intersections. These certificates upgrade four of the original class-level section calculations. [Member coefficients](trial33.json) · [Row-33 certificate](row33_certificate.json)

**VERIFIED_PASS within the cycle-class scope.** At $f_1=0$ the two split $g_{3_2}$ ideals factor the surviving biquadric over $g_{3_2}=d_6d_{10}-d_7d_9=0$. They cut expected-dimension cycles in the special fibre, lift as proper complete-intersection cycles, and have shifted pairings 63 and 84 for their total classes. Both split ideals are singular on the tested special fibre. Smoothness, irreducibility and pairings of any further separately reduced components remain open. Adding the two total projected classes leaves the class-level annihilator order at 16. [Chart checks](row33_certificate.json) · [Split class pairings](intersection.json)

**MAJOR.** The four simultaneous sections in the order $e_0|y,e_1|y,f_1|y,f_2|y$ have perpendicular Gram

$$
\begin{pmatrix}
8&1&0&0\\
1&6&0&-1\\
0&0&10&0\\
0&-1&0&8
\end{pmatrix}.
$$

The $E_0$/$E_1$ pair meets in one point over the intersection of their lines away from $W_3$. The $E_1$/$F_2$ pair shares a rational fibre where the $E_1$ line meets $W_3$ transversely. The clean excess line has degree $-2-(-1)-0=-1$ using the two fibre normal degrees. All other pairs are disjoint by their base lines or the SR relations. The six off-diagonal degrees use the same simultaneous member. Every projection pairing between the four is zero, so this is also the raw Gram. Its leading minors are $8,47,470,3680$, which prove that its integer perpendicular kernel is zero. [Mutual intersection calculation](intersection.py) · [Gram data](intersection.json)

**OPEN.** An integral lift of $x$ in $L_\mathbb Q$ exists exactly when its residue belongs to the saturation subgroup $L_{\rm sat}/L$. Any verified integral test surface supplies a constraint on that subgroup through its projection pairing in the discriminant form. For a broader set of proven integral surfaces, the Gram-kernel method certifies **PASS** if a kernel combination has projected residue $x$ and its perpendicular parts cancel. Hodge–Riemann supplies the cancellation implication when ambient Kähler primitivity is certified. If additional divisor directions appear, check the primitive Lefschetz pairing for the expanded set. The present positive-definite four-by-four form directly excludes a relation among these four perpendicular classes. A kernel miss cannot certify **OBSTRUCTED** unless the test set is proved to generate the requisite part of integral cohomology. A new nonintegral surface pairing can independently certify **OBSTRUCTED**. Hermite and Gram arithmetic at this scale runs in seconds. Four sections need six off-diagonal intersections, while a joint set of 22 could need up to 231. Constructing simultaneous members and computing excess intersections dominate the cost. No bounded runtime is established for certifying a full generating set.

**Wave 19.** Compute the marked residue of $4x$ in $(H^4(Y,\mathbb Z)/\mathrm{tors})/4$ on the certified row-33 member. This one marked divisibility test decides both ways. A nonzero class obstructs. A zero class proves integrality of the specific three-family shifted flux. A marked integral chain computation or a certified presentation of the inclusion and its Smith transformations would suffice. An unmarked discriminant, torsion order, or larger Gram rank alone leaves the question open. The four-section computation gives a verified inexpensive negative result for that particular proposed shortcut. [Handoff](audit_handoff.json)

## Phase, parity, and hygiene

**MAJOR.** For the $e_1f_1\to e_0f_2$ flip, $S$ avoids the locus because $f_1=s=0$ is forbidden. On the common smooth neighbourhood the flux pairing and the Chern restriction are unchanged for a transported flux. This certifies the same obstruction for that transportation. The replay of $f_0t\to f_2s$ gives $14/3$ for the marked strict-transform class. That result remains class-level. Present evidence neither proves transport for every other flux choice in either phase nor settles non-toric chambers. [Replay record](upstream_replay.json)

**VERIFIED_PASS.** For the graph $C$, the symbolic replay gives $c_2\cdot C-s_7(s_9+n_3)=-2(2n_3+5)$. An independent class-level test on $(1,2,5,3)$ has $c_2\cdot C=7$ and $c_2\cdot\mathrm{sec}_{e_1|s}=4$ against reference parity 1. The identity is specific to $C$. The prose about $C_y$ differing whenever $n_2$ is odd is too broad because its additional term is $n_2(n_2+n_3+s_7+s_9)$, which can be even when $n_2$ is odd. [Parity probe](intersection.json)

**VERIFIED_PASS.** The clean 73-file archive matches the upstream mirror byte for byte. Both pinned branches descend from the required base and exclude the three quarantined ancestors. The text scan found no disallowed controls. The pristine suite passed 27 tests with zero failures, skips or warnings. The full 22-stage replay passed. Differences in serialized scientific JSON were timing fields only. Lean 4.36.0, pure Init, passed 22 arithmetic theorems, no warnings or sorry, and all five live mutants failed compilation. Its axioms were `propext`, `Classical.choice` and `Quot.sound`. This proves arithmetic about supplied vectors and integers. The geometric and cohomological identifications rely on the separate certificates. [Replay and mutation log](upstream_replay.json)

**MINOR.** The upstream suite catches all three requested handoff mutations and all three raw geometry mutations across its relevant tests. The standalone recomputation test for the witness accepts a mutated serialized raw $x\cdot S$ because it recomputes from the other raw fields and never compares that field. The handoff test catches the raw mismatch, even when the handoff’s copy of $x\cdot S$ is mutated in sync. Track 18B disclosed one short historical load-cap breach. The audit used the load guard and capped threads for its replay and independent launch stages. [Replay and mutation log](upstream_replay.json)

## Severity by original claim

| Claim | Severity | Disposition |
|---|---|---|
| F1 Witness excludes row 43 | CRITICAL | Confirmed for the unique specified flux in $L_\mathbb Q$. |
| F2 Odd-primary detection by fibral sections | MAJOR | Confirmed on the sampled surfaces. |
| F3 Row-33 gap | MAJOR | Order 4 persists. The order-16 bound uses the original class-level surface set. |
| F4 Eq. (3.19) redundancy | MINOR | Rank 5 verified. |
| F5 Family divisibility | MINOR | $9\mid n$ verified and the $n=18$ point is in $L$. |
| F6 Escape along $S_\perp$ | MAJOR | Initial survivor verified. A second integral surface excludes it. A Cartan-compensated necessary survivor remains. |
| F7 Parity scope | MINOR | $C$ identity survives. The universal reading and the quoted odd-$n_2$ shortcut for $C_y$ do not hold. |
| F8 Load breach | MINOR | Upstream disclosure retained. |
| F9 Explicit smoothness | VERIFIED_PASS | Four upstream models replayed. Two independently checked. |
| F10 Geometry, Hodge, lattice | VERIFIED_PASS | Independent Chern and lattice results, replayed Hodge bounds. |
| F11 Flux uniqueness | VERIFIED_PASS | Independent rank, target indices, corrected vector and norm. |
| F12 Engine agreement | VERIFIED_PASS | Fresh third computation agrees on the decisive witness and residual. |
| F13 Six-family control | VERIFIED_PASS | $x_6\in L$ and $N_{D3}=24$ on row 33. |
| F14 Fibred toric phases | MAJOR | First flip transport certified under the stated hypothesis. Second still class-level. |
| F15 Graph-$C$ identity | VERIFIED_PASS | Symbolic replay and independent parity probe. |
| F16 Non-toric chambers | OPEN | No new chamber coverage. |
| F17 General flux and saturation | OPEN | Exact fixed-member criterion given. Full marked Hodge lattice remains unknown. |
| X1 New row-33 geometry | VERIFIED_PASS | Explicit smooth fourfold and four simultaneous smooth sections. |
| X2 Gram-kernel proposal | MAJOR | Four-section integer kernel is zero. General method supplies a one-way constructive certificate absent generation. |
| X3 Mutation coverage | MINOR | Upstream standalone witness test misses the raw field. The cross-check catches it. |

**Tally.** CRITICAL 1 · MAJOR 5 · MINOR 5 · VERIFIED_PASS 7 · OPEN 2.

## Definition-of-Done and recommendation

**HOLD** the ℙ³ hot backup. Gate 1 gains a certified flux-consistency exclusion for the tested row-43 construction. Gate 2 loses that candidate for derived three-family matter parity with this flux and gains a certified row-33 geometry on which to decide quantization. Neither gate closes. The row-38 smooth-member caveat remains and the row-33 three-family shifted flux is still open. The promotion condition for closing the ℙ³ scan has not been met. The topology-fixed tree coupling ratio is a separate limitation of the ℙ³ cases. The decision to kill or pivot remains with the orchestrator.

## Certified versus numerical

The intersection, residue, kernel, excess, and tadpole calculations are exact. The smoothness tests use exact finite-field ideals and a characteristic-zero properness lift, and the row-43 surface ideals were checked over $\mathbb Q$. The singular split surface observations are specific to the tested prime. No floating-point quantity decides a physics or geometry verdict. Load observations are operational only.

## Reproduction

From this folder, run `python3 reproduce.py` for the independent audit or add `--with-upstream-replay` to replay Track 18B from its pinned archive. All stages run under the local thread and load caps. The independent suite passed 13 tests with zero failures, skips or warnings. Spend was zero on remote resources. The branch was committed locally with no push or PR. [Independent intersection results](intersection.json) · [Smoothness and surfaces](row33_certificate.json) · [Upstream replay](upstream_replay.json) · [Machine handoff](audit_handoff.json) · [Method decisions](decisions.tsv)

## Honest Open Limits

1. Row 43 is obstructed for its unique target flux in the divisor-product rational span over the fixed smooth family. The mark is stable under smooth deformation and the specified first flip transport. The second flip remains at class level and non-toric chambers remain open.
2. The $S_\perp$ line is closed. The Cartan-compensated $a=3$ case passes two necessary conditions and still needs a full shifted-lattice test and a physical spectrum on the tuned member. Other $(2,2)$ directions need a marked Hodge computation. The scan did not classify all fluxes or enhanced spectra.
3. Row 33 has a certified smooth member, four simultaneous smooth sections, and expected-dimension split matter cycles. The twenty-two-class annihilator uses class-level input outside the independently certified cycles. The split ideals’ further components and the full marked cohomology inclusion were not computed. The four-section kernel cannot decide the order-four class.
4. The Hodge and phase arithmetic and the symbolic parity identity were replayed from Track 18B. The independent Hodge check uses the replayed zero bounds and the ambient divisor-rank result. The independent parity probe is class-level for row 38.
