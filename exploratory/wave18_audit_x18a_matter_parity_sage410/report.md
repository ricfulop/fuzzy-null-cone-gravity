# Audit X18A · Gauged matter parity on Sage 410 T2

**Audited commit.** Track 18A, `47eea863d50ee55289a53c71a212776c29d65aab`. It puts the $Y_{31}$ model of Cvetič, Lin, Liu and Oehlmann ([1807.01320](https://arxiv.org/abs/1807.01320)) on Sage 410 T2, with $(W_2,W_3)=(D_4,D_6)$ and $S_7=S_9=\bar K$.

**18A's own verdict.** OBSTRUCTED, recommend KILL.

**Audit verdict.**

- **C1 and C2 are CONFIRMED and strengthened.** In both Sage 410 assignments, *graph-free* toric integral surfaces lie in every member and certify that the unique vertical three-family flux is not quantized. The graph surfaces and the transport argument are no longer needed.
- **The flux construction is correct for this base.**
- **The remainder escape route O2 cannot be reached from any known algebraic cycle.**
- **New: tree-level gauge-coupling unification is excluded for every $Y_{31}$ realization.** This holds for any base, any $S_7,S_9$, and whenever $d_3,d_8\not\equiv0$: $\alpha_1^{-1}/\alpha_2^{-1}\ge 11/5$. On the $S_7=S_9=\bar K$ slice the bound is $29/5$, and at $J_{\rm eq}$ the ratio is $43$.

**Recommendation for Wave 19.** A different $\mathbb Z_2$-parity fibration (Section 8). The orchestrator decides.

| Brief item | Verdict |
|---|---|
| (a) C1 / C2 | **CONFIRMED / CONFIRMED.** Both are strengthened to graph-free toric witnesses. The flux construction is correct for this base. |
| (b) Flux space | Symmetric dimension 5 and index rank 5. The flux is unique (kernel 0), with no family. The aggregate target is reachable. No integral point exists, because $x\notin H^4(Y,\mathbb Z)$. |
| (c) Genericity | Fibers are flat everywhere. $d_1=d_2=d_3\equiv0$ along $D_1D_2$ and $D_2D_8$ is forced by the base: the coefficient bundles have fixed parts. This gives extra exotic-singlet matter components, not an unphysical assignment, and those components carry fractional vertical chirality. |
| (d) Volume statements | The gauge-volume statements are correct (gate C1). The $\tau_{\bar K}$ window is the wrong proxy for C4; the correct hypercharge coupling rules out tree-level unification. |
| (e) Severity tally of the 18A claims | 2 CRITICAL, 1 MAJOR, 3 MINOR, 5 VERIFIED_PASS, 2 OPEN (Section 7). Wave 19 recommendation: a different $\mathbb Z_2$-parity fibration. |

All numbers below are exact rationals from the audit's own engine: `ring.py`, `fivefold.py`, `core.py` and `linalg.py`. 18A code was only replayed, never imported.

## 1. Probe 1: is the flux right?

**VERIFIED_PASS (certified).** I rebuilt the fivefold independently.

- **Construction.** Start from $B\times\mathbb P^1\times\mathbb P^1$ with star subdivisions $(e_0,t)\to e_1$, $(f_0,y)\to f_1$, $(f_1,t)\to f_2$. Then enumerate the anticanonical polytope directly. The 129 monomials decompose exactly into the $b_i$ of (3.1) with the exceptional factors of (3.7). The coefficient classes (3.8) are *derived*, not assumed, with section counts $(13,11,5,18,18,14,18,18,14)$.
- **Vertical lattice.** It has rank 29 and Smith form $1^{16}2^{10}4^2\,2314944$. So $|\operatorname{disc}L|=37{,}928{,}042{,}496$, and the prime $4019$ in $2314944=576\cdot4019$ is the source of every large denominator below.
- **Constraints.** I imposed $G\cdot D_\alpha\cdot D=0$ for every base generator $D_\alpha$ and every toric divisor $D$. This is $G\perp D_\alpha\cdot H^{1,1}(Y)$, which contains transversality, the Cartan rows and *all* massless-$U(1)$ Stückelberg rows. Adding the hypercharge rows $G\cdot D_{U(1)}\cdot D_\alpha=0$ with $D_{U(1)}$ from (3.11) does not raise the rank, so they are redundant.
- **Flux space.** The constraint rank is 24, so the symmetric space has dimension 5. The index map on the nine Table A.1 surfaces has rank 5. Its four relations are satisfied by the target $(-3,0,3,0,3,0,-3,0,3)$.
- **Anomalies.** All five vanish identically on the symmetric space: $SU(3)^3$, $SU(3)^2U(1)$, $SU(2)^2U(1)$, $U(1)^3$ and $U(1)$-gravitational. This uses the Table 3.1 weights, where $3_2$ is a $\mathbf 3$ and the rest are $\bar{\mathbf 3}$.
- **The 17A residual singlet class.** It agrees with the literal Table A.1 $1_+$ class on the whole symmetric space.
- **Toric checks of two Table A.1 classes.** $S_{3_1}=V(f_0,t)$ and $S_{(3,2)}=E_1F_0$ as toric complete intersections, checked on all 136 products.
- **Unique flux.** The flux is unique: the kernel is 0, so there is no family. Its values:
  - $G^2=654253/64304$;
  - formal $N_{D3}=35-G^2/2=3847027/128608$;
  - $x=G+c_2/2$ pairs integrally with $L$;
  - $x$ has order $385{,}824$ in $L^*/L$;
  - $x_{\rm vert}^2=12486189/64304$.

  All of these equal 18A's values.

**Whether the $D_1D_2$ and $D_2D_8$ components belong in the index target.** On this base, $d_1=d_2=d_3$ vanish identically on the curves $D_1D_2$ and $D_2D_8$. The surfaces $T_{12}=V(t,u_1,u_2)$ and $T_{28}=V(t,u_2,u_8)$ are extra components of the exotic even-singlet matter over those curves. Two facts settle the question:
- They are *non-vertical*: $S^2-S_{\rm vert}^2=220271/144684>0$, so by Hodge–Riemann they are not in $L_{\mathbb Q}$.
- The vertical flux gives each of them chirality $G\cdot T=20483/96456$.

Whether or not they are counted in the aggregate $1_+$ target, the flux puts a fractional index on an integral matter surface. That is already a quantization failure.

## 2. Probe 2: the CRITICAL witnesses

**CRITICAL C1 confirmed (certified).** A toric stratum $V(\sigma)$ lies in *every* member when each of the 129 anticanonical monomials vanishes on it. Enumerating these strata gives five graph-free integral surfaces in $Y$ for $(D_4,D_6)$:

| Surface | $G\cdot S$ | $c_2\cdot S$ | $x\cdot S$ | $S^2$ | $S^2-S_{\rm vert}^2$ |
|---|---:|---:|---:|---:|---:|
| $T_{12}=V(t,u_1,u_2)$ | $20483/96456$ | $-2$ | $-75973/96456$ | 2 | $220271/144684$ |
| $T_{28}=V(t,u_2,u_8)$ | $20483/96456$ | $-2$ | $-75973/96456$ | 2 | $220271/144684$ |
| $V_1=V(t,u_1,y)$ | $-16577/96456$ | $2$ | $79879/96456$ | 2 | $218471/144684$ |
| $V_8=V(t,u_8,y)$ | $-16577/96456$ | $2$ | $79879/96456$ | 2 | $218471/144684$ |
| $V_5=V(t,u_5,y)$ | $1263/4019$ | $-2$ | $-2756/4019$ | 2 | $12919/8038$ |

- **The surfaces are well formed.** Each is a smooth complete toric surface, hence irreducible and reduced. Its class in $X$ is the transverse product of three toric divisors.
- **Self-intersections.** These come from $c(N_{S/Y})=\prod_{\rho\in\sigma}(1+D_\rho)/(1+[Y])$. Adjunction $c_2\cdot S=\chi(S)-K_S^2+S^2$ holds for all five.
- **Mutual intersections.** The general clean-intersection formula gives the $A_5$ Cartan matrix along the chain $T_{12}-V_1-V_5-V_8-T_{28}$.
- **The 18A numbers are reproduced exactly:**
  - $G\cdot T_{12}=20483/96456$ and $c_2\cdot T_{12}=-2$;
  - the graph surfaces: $x\cdot C_1=1121759/385824$ with $c_2\cdot C_1=5$, and $x\cdot C_5=9895/128608$ with $c_2\cdot C_5=1$.

**18A's transport argument is valid, and it is no longer needed.**
- **Why it is valid.** The smooth locus is the complement of a proper closed discriminant in an irreducible coefficient space, so it is connected over $\mathbb C$. Ehresmann's theorem then makes $H^4(Y,\mathbb Z)$ locally constant, and $G$ and $c_2$ are restrictions of fixed ambient classes.
- **Why it is not needed.** The toric witnesses exist in every member, including the generic one. They certify $x\notin H^4(Y,\mathbb Z)$ on any smooth member of the $S_7=S_9=\bar K$, $(D_4,D_6)$ family. Torsion cannot change a rational pairing with an integral cycle.

**Cross-check with the Track 18B fibral-section method (certified for this audit; method from commit `159077e`, itself under audit X18B).**

18B's idea is to use surfaces that lie in $Y$ only on tuned members. I computed $x\cdot V(\sigma)$ for all 192 toric 3-faces of the fivefold (`fibral.py`). 190 of them pair fractionally, but only the five above lie in every member.

The cheapest fibral-section case is $V(e_1,u_1,y)$: the $SU(2)$ exceptional divisor at $y=0$ over the curve $D_1\cap W_2$.
- It lies in $Y$ once a **single** $b_7$ coefficient is switched off.
- The audit generated that tuned member itself (`tune.py`, seed 18) and certified it smooth on 82 of 82 charts over $\mathbb F_{32003}$.
- On it, $x\cdot V(e_1,u_1,y)=21009/128608$. This detects the $4019$-primary part of $x$ independently of $T_{12}$.
- Other fibral-section faces also detect the $3\cdot4019$ part ($12057$), but they need three coefficients switched off.

By flat transport this is a second, independent obstruction. Adding this witness to the O2 test changes nothing (Section 4).

**CRITICAL C2 confirmed (certified).** For $(D_2,D_3)$, everything reproduces 18A:

| Quantity | Value |
|---|---|
| $\chi$ | 768 |
| $\operatorname{rank}L$ | 35 |
| Smith form of $L$ | $1^{28}2^{6}\,7071380112$ |
| $G^2$ | $114068652/8665907$ |
| formal $N_{D3}$ | $220274698/8665907$ |
| graph value $x\cdot C_{u_1}$ | $43346197/17331814$ |

Three graph-free toric surfaces also obstruct this assignment, with mutual intersection $\operatorname{diag}(2,2,2)$:
- $V(t,u_0,y)$ and $V(t,u_7,y)$ have $x\cdot S=-17390110/8665907$;
- $V(t,u_5,y)$ has $x\cdot S=-7042447/8665907$.

On the $D_1$-graph member, no family number $n$ quantizes $x_n\cdot C_{u_1}$, because the parity of $2\cdot8331\,n+5\cdot25997721$ is always odd.

**Genericity (c).** The flatness screen (`flatness.py`) runs over every base orbit and every fiber lift.
- **No non-flat fibers**, for either assignment.
- **What vanishes in $(D_4,D_6)$:**
  - $d_3\equiv0$ on $D_1$, $D_5$ and $D_8$, where the bisection $[t]$ splits and produces $V_1$, $V_5$ and $V_8$;
  - $d_1=d_2=d_3\equiv0$ on $D_1D_2$ and $D_2D_8$, which gives an $I_2$-type split producing $T_{12}$ and $T_{28}$.

  These are forced by the fixed parts of the coefficient bundles on this base. They add matter and section-like surfaces rather than making the assignment unphysical. The vertical flux cannot quantize them.

**Spot-check of the $(D_2,D_3)$ graph value and transport (certified).** The $D_1$-graph member of $(D_2,D_3)$ is smooth on 94 of 94 charts over $\mathbb F_{32003}$. Its polynomial vanishes identically on $V(u_1,x,yf_1f_2-s)$. The audit builds the polynomial itself and uses 18A's coefficient table only as data. All three graph surfaces are contained in their members.

## 3. Probe 3: fourfold and base

**VERIFIED_PASS (certified).**

- **Smoothness.** I replayed the charts at $p=32003$ with my own fan and polynomial. Both graph members of $(D_4,D_6)$ are smooth on 82 of 82 charts. Every forced zero is justified by an earlier certified chart sharing a facet. The fans equal 18A's, and all 129 terms are anticanonical monomials of the audit polytope.
- **Euler number.**
  - Torus fixed-point localization gives $\chi=840$ and $\int c_2^2=760$, which agrees with the linear-relation intersection ring.
  - 18A's closed formula $\chi/24=\int_B(\dots)$, evaluated on the base ring, equals localization on **all 42** intersecting stack assignments of Sage 410. That validates the formula, not just its value at $(D_4,D_6)$.
  - $3c_2^2-\chi=1440$ holds everywhere.
- **Hodge numbers.** The Batyrev / Klemm–Lian–Roan–Yau formulas on the reflexive 5d polytope give $(h^{1,1},h^{2,1},h^{3,1},h^{2,2})=(11,0,121,572)$, with $\chi=6(8+11+121-0)=840$. So $h^{2,1}=0$.
  - Here $\Delta$ has 129 points and 48 vertices, and $\Delta^*$ has 17 points.
  - **MINOR (new).** $-K_X$ is *not* nef on the 18A fan: the base locus of $|-K_X|$ is exactly the toric witness surfaces. So Batyrev's formula applies through birational invariance, not directly. $X$ uses exactly the non-facet-interior boundary points of $\Delta^*$, so $Y$ and the MPCP hypersurface share the generic Laurent polynomial. They are then $K$-equivalent smooth or canonical Calabi–Yau varieties with equal stringy Hodge numbers. 18A's line-bundle route is unaffected.
  - For $(D_2,D_3)$, $\Delta$ is not reflexive, so no Hodge claim is made there.
- **Volumes.**
  - The stretched polyhedron has 13 distinct wall classes and two exact vertices.
  - $\tau(D_4)$ has all four vertex entries equal to $3/2$, so $\tau_{\rm eq}=3/2$. For $(D_2,D_3)$, $\tau_{\rm eq}=5$.
  - At $J_{\rm eq}=(0,0,0,1,3/2,5/2,5/2,3,7/2)$ every wall has area at least 1, with $\tau_{W_2}=\tau_{W_3}=3/2$ and $\tau_{\bar K}=111/4$.

**(d) The correct reading of the volume statements.**

- **Gate C1 (Kähler feasibility).** 18A's statements are correct geometry. The two stack volumes can be set equal and scaled into 24–26 inside the stretched cone. Nothing about stabilization follows.
- **Gate C4 (couplings).** 18A's sentence "$\tau_{\bar K}>\tau(W_2)+\tau(W_3)$, so a 24–26 window for $\tau_{\bar K}$ is impossible" uses the wrong proxy.
  - The tree hypercharge coupling follows from the height pairing $b=2\bar K-\tfrac12W_2-\tfrac23W_3$ of (3.22), which I verified on all base pairs. It is $\alpha_Y^{-1}=b\cdot J^2$, with $\alpha_1^{-1}=\tfrac35\alpha_Y^{-1}$, $\alpha_2^{-1}=\tau(W_2)$ and $\alpha_3^{-1}=\tau(W_3)$.
  - **Normalization check.** $W_2=W_3=\bar K$ gives $b=\tfrac56\bar K$ and exact $\sin^2\theta_W=3/8$.
  - **CRITICAL (new, certified).** At $\alpha_2=\alpha_3$, effectivity of $[d_3]+[d_8]=2\bar K-W_2-2W_3$ forces $\tau_{\bar K}\ge\tfrac32\tau$. Hence
$$
\frac{\alpha_1^{-1}}{\alpha_2^{-1}}\ \ge\ \frac{11}{5}\quad(\text{any }S_7,S_9),\qquad \ge\ \frac{29}{5}\quad(S_7=S_9=\bar K),\qquad =43\ \text{at }J_{\rm eq}.
$$
  - Both bounds are sharp LP optima over all nine coefficient classes; the sharpness witness is in the Lean file. Only an identically vanishing $d_8$ would allow a ratio of 1.
  - So tree-level unification is excluded for the whole $Y_{31}$ family on every base, including the fallbacks 356 and 420. This is about volumes alone; threshold corrections were not computed.

## 4. Probe 4: escape routes

**OPEN O2 → assessed: not reachable from known cycles (MAJOR, certified within scope).** A lift is an integral algebraic class $D$ with $D_{\rm vert}=x_{\rm vert}$; then $G'=D-c_2/2$ is quantized with the same chiralities. Every such $D$ has
$$
N_{D3}=-60-\tfrac12\,(D^2-D\cdot c_2),
$$
using $3c_2^2-\chi=1440$. Here $c_2$ has zero remainder along every witness. I checked this formula on an explicit lift, where it gives the direct value exactly.

1. **The witnesses alone are not enough.** $x_{\rm vert}\notin L+\sum\mathbb Z\,S_{j,\rm vert}$ for the toric set, and no integer-coefficient witness lift exists.
2. **Adding a tuned-member surface.** With $C_{u_1}$, $C_{u_5}$ or the tuned $V(e_1,u_1,y)$ added (each algebraic only on its tuned member), explicit integral lifts $D=l+\sum n_jS_j$ do exist. But their coefficient lattice has index $296{,}312{,}832$. All of the roughly $2.3$–$3.6\times10^5$ integer points of each nonnegative-tadpole ellipsoid miss the coset, so **no explicit lift has $N_{D3}\ge0$.**
3. **Saturation-independent test.** Take any integral $D$ in $V\oplus\operatorname{span}(S_{j,\rm rem})$. It must pair integrally with every witness, have $D^2\in\mathbb Z$, and satisfy Wu parity. Over every candidate within the D3 budget, **no candidate has integral $D^2$**:

   | Witness set | Candidates checked |
   |---|---:|
   | $(D_4,D_6)$ toric | 322,699 |
   | $(D_4,D_6)$ toric $+C_{u_1}$ | 5,253,567 |
   | $(D_4,D_6)$ toric $+C_{u_5}$ | 5,258,470 |
   | $(D_4,D_6)$ toric $+V(e_1,u_1,y)$ (tuned) | 3,372,928 |
   | $(D_2,D_3)$ toric | 957 |
   | $(D_2,D_3)$ toric $+C_{u_1}$ | 17,508 |

The real relaxation needs only $R^2\ge130605239/1014138384\approx0.13$ against a budget of $2N_0\approx59.8$. So the tadpole is not the obstruction; the lattice is. Any quantized lift needs integral Hodge classes beyond $L$, the toric witnesses and the graph surfaces, that is a deeper Noether–Lefschetz locus. That is at least as hard as the X17A R-3 problem, and no cheap certificate for it exists.

**MAJOR (new, certified): the fallbacks are obstructed graph-free.** I ran the same pipeline on the other two hit bases.

- **Sage 356 T0, $(D_1,D_0)$.**
  - Its flux matches 18A: $\chi=834$, $N_{D3}=4413827/140996$.
  - It has **14** graph-free toric surfaces with fractional $x\cdot S$.
  - $V(e_0,u_4,y)$ alone excludes *every* family number $n$ by parity, since $x_n\cdot S=-3345n/105747-3/2$.
  - This refutes 18A's statement that 356's "full smooth coefficient family was not ruled out" as a vertical-flux route: retuning cannot remove toric surfaces that lie in every member.
- **Sage 420 T2, $(D_0,D_4)$.**
  - The forced singular stratum $V(t,u_2,u_8,y)$ is confirmed.
  - Three toric surfaces with fractional $x\cdot S$ also obstruct the flux.
  - $V(t,u_2,y)$ excludes every $n$ by parity.

**Fallback ranking (most to least promising).**
1. Another $\mathbb Z_2$-parity fibration. It is the only option not hit by both no-gos.
2. Remainder or non-vertical flux on 410. It needs new algebraic classes, and the C4 no-go still applies.
3. Other assignments on 410. The C4 no-go is assignment-independent, $(D_2,D_3)$ is killed graph-free, and the reversed orientations are singular (M2).
4. Sage 356 T0. Obstructed graph-free for every $n$, plus the C4 no-go.
5. Sage 420 T2. Singular, obstructed graph-free, plus the C4 no-go.

## 5. Probe 5: hygiene of 18A

**VERIFIED_PASS (certified).** All checks ran in a shared clone detached at `47eea86` (`rerun_x18a.py`).

- **18A's own tests and replay.** Its pytest gives **13 passed** (0 failed, 0 skipped, `-W error`), and `reproduce.py --check` also gives 13 passed.
- **Lean.**
  - 18A's `Arithmetic.lean` has 7 theorems, 0 warnings and 0 `sorry`. It uses no `native_decide`, and its axioms are $\subseteq$ {propext, Quot.sound}.
  - Three audit mutations are each rejected through `lean --stdin`: the graph residue, the family minimum and the tadpole numerator.
- **JSON mutations.** Three mutations are each caught by 18A's tests, and each file was restored byte-for-byte (sha256), leaving the clone clean:

  | Mutation | Test that caught it |
  |---|---|
  | $x\cdot T_{12}$ in `probes.json` | `test_split_witness_and_selection_rule` |
  | flux square in `intersection_410_4_6.json` | `test_flux_and_family` |
  | $\chi$ in `intersection_410_4_6.json` | `test_euler_hodge_and_gram` |

- **Ancestry.** Main `35f67a9` is the parent (one commit), and no quarantined commit is an ancestor. Nothing outside the 18A folder changed, and the commit message has no banned token.
- **Mirror and file contents.** The 18A mirror is byte-identical to the commit (`diff -r` empty). The files contain no control characters and no banned token.

## 6. Other 18A claims

- **V1 and V5 (certified).**
  - V1: $\bar K^3=30$ and $\tau_*=21$ at $J_*$ are reproduced.
  - V5: the $\mathbb Z_2$ residues from $3[x]+2F_1+F_2$ against an ample base class, divided by base degree, are $(1,0,1,0,1,0,1,0,1)$ in the order $(2_1,2_2,3_1,3_2,3_3,3_4,(3,2),1_+,1_-)$. This is 18A's selection-rule input.
- **M1 (certified).** The kernel of $J\mapsto(G\cdot J\cdot D)_D$ is 8-dimensional modulo linear equivalence: the six base pullbacks plus two more directions. The ruling of $V(e_1,f_0,t)$ over the single point of $W_2\cap W_3\cap\{d_1=0\}$ lies in $Y$ (degree 1) and has zero area on the whole kernel, so no interior Kähler class is primitive. The statement is correct, but the severity is downgraded to **MINOR**. F-theory needs primitivity only in the F-theory limit, which holds. Non-primitivity at finite fiber volume is the expected 3d Coulomb-branch potential of a chiral flux: $G\cdot E_i\cdot E_j$ encodes the one-loop Chern–Simons terms.
- **M2 (certified).** Forced singular strata:
  - $(D_6,D_4)$: $V(t,u_1,u_2,y)$ and $V(t,u_2,u_8,y)$;
  - $(D_6,D_5)$: $V(t,u_1,u_3,y)$ and $V(t,u_3,u_8,y)$;
  - none for $(D_4,D_6)$, $(D_5,D_6)$, $(D_2,D_3)$ or $(D_3,D_2)$.
- **m1 (certified).**
  - The graph congruence $n\equiv578736\pmod{1157472}$ is reproduced.
  - Graph-free, $T_{12}$ alone forces $289368\mid n$, while the D3 budget allows only $n\le7$.

## 7. Severity tally of the 18A claims

| 18A claim | 18A label | Audit verdict | Audit severity |
|---|---|---|---|
| V1 base and assignment | VERIFIED_PASS | CONFIRMED | VERIFIED_PASS |
| V2 equal-volume minimum | VERIFIED_PASS | CONFIRMED, reading changed (d) | VERIFIED_PASS |
| V3 fourfold | VERIFIED_PASS | CONFIRMED (one prime, localization, Batyrev) | VERIFIED_PASS |
| V4 three-family flux | VERIFIED_PASS | CONFIRMED | VERIFIED_PASS |
| V5 dimension-four parity | VERIFIED_PASS | CONFIRMED (weights) | VERIFIED_PASS |
| V6 gate impact | VERIFIED_PASS | SCOPE-CHANGED: the C4 entry is overstated | MINOR |
| C1 lead obstruction | CRITICAL | CONFIRMED, strengthened (graph-free) | CRITICAL |
| C2 fallback obstruction | CRITICAL | CONFIRMED, strengthened (graph-free, 356 and 420 too) | CRITICAL |
| M1 interior primitivity | MAJOR | CONFIRMED, downgraded (expected physics) | MINOR |
| M2 orientation selection | MAJOR | CONFIRMED | MAJOR |
| m1 family arithmetic | MINOR | CONFIRMED, strengthened | MINOR |
| O1 spectrum | OPEN | unchanged | OPEN |
| O2 remainder lift | OPEN | not reachable from known cycles | OPEN |

**Tally: 2 CRITICAL, 1 MAJOR, 3 MINOR, 5 VERIFIED_PASS, 2 OPEN** (13 claims).

**New audit findings:**
- CRITICAL: the tree-unification no-go.
- MAJOR: the O2 known-cycle no-go.
- MAJOR: the graph-free kills of 356 and 420.
- MINOR: $-K_X$ is not nef, so the Hodge numbers rest on birational invariance.

## 8. Wave 19 recommendation

**Recommend: a different $\mathbb Z_2$-parity fibration.** The orchestrator decides.

**Evidence.**
1. On all three toric hit bases, the $Y_{31}$ vertical three-family flux is killed by surfaces that exist in every member. Kills on 410 $(D_4,D_6)$ and 356 are independent of smoothness tuning; 410 $(D_2,D_3)$ falls to the same toric surfaces, and 420 is also singular.
2. The only known escape (O2) needs new algebraic classes. No lift in the span of every known witness passes $D^2\in\mathbb Z$ within the D3 budget.
3. Even a successful lift leaves gate C4 closed: tree-level unification is impossible in $Y_{31}$ ($\ge 29/5$ on the slice).

**Cheap first filters for the next fibration.** Both take seconds:
- the exact unification LP over its coefficient classes, with the QSM-like limit $W_2=W_3=\bar K$ as the target;
- the graph-free toric-witness screen.

Both are base-independent or base-cheap and should run before any flux work.

**Escalation.** If no $\mathbb Z_2$-parity fibration with QSM-like coupling structure exists within the program's catalog, the honest reading is that matter parity on these toric hit bases is dead within scope.

## 9. Certified versus numerical

**Certified (exact rational or integer arithmetic, or a Groebner basis $\{1\}$):**
- flux space, ranks and uniqueness;
- all pairings and self-intersections;
- witness containment, by monomial vanishing;
- Smith forms;
- Euler numbers by two methods;
- Batyrev Hodge numbers;
- the unification LP (exact vertex enumeration, plus a Farkas pair in Lean);
- the family congruences;
- the explicit-lift coset test;
- one-prime chart smoothness, made characteristic-zero by properness of the singular scheme over $\mathbb Z_{(p)}$;
- the 18A replay.

**Numerical (floating point used only to *enumerate*):** the Fincke–Pohst ellipsoid enumerations in `lift.py`. The radius has a $10^{-3}$ margin, and every survivor is re-checked exactly. A missed point would need a float error above $10^{-3}$ on values of size about 60.

**Lean (`Audit.lean`, pure Init 4.36.0).** It has 18 theorems, 0 warnings and 0 `sorry`, and uses no `native_decide`. Its axioms are $\subseteq$ {propext, Classical.choice, Quot.sound}, and four live mutations are rejected. It certifies:
- non-integrality of $x$ on $T_{12}$, $V_1$, $V_5$ and the $(D_2,D_3)$ witnesses;
- the family congruence against the budget;
- the parity kills on 356 and 420;
- the unification bounds and their sharpness;
- the fourfold numerology.

It does not formalize the geometry.

## 10. Reproduction

Run these from this folder:
- `python3 reproduce.py --check` runs pytest on the committed outputs.
- `python3 reproduce.py --scratch <empty dir>` is the full replay. It runs the exact scripts, the three `uv`-isolated passagemath-singular chart replays, the 18A clean clone, then the handoff and pytest. It caps threads and waits while the load is above 24. Spend is \$0 on local CPU.

**Files.**
- `audit_flux.json`: flux, witnesses, glue, family, primitivity, parity and fallbacks.
- `lift.json`: O2.
- `volumes.json`: the volume and unification results.
- `topology.json`, `flatness.json`, `smooth_*.json` and `rerun_x18a.json`.
- `fibral.json` and `tuned_410_4_6_e1_u1_y.json`: the 18B-method cross-check.
- `handoff.json` and `decisions.tsv`.
- `inputs/provenance.tsv`.

## Honest Open Limits

- **Smoothness.** Replayed at one prime (32003) on the three 18A graph members, with characteristic zero by properness. The generic member is smooth because smoothness is open in the connected coefficient family. Smoothness of the Sage 356 $(D_1,D_0)$ generic member was not tested; its graph-free obstruction applies to any smooth member.
- **O2.** The no-go covers remainders in the span of the known witnesses: the toric surfaces, plus one graph or tuned fibral-section surface at a time. Members carrying several tuned surfaces at once, or other Noether–Lefschetz classes, are not excluded.
- **18B method.** It was used only as a finder: the tuned surface and its smoothness were certified here. Only the cheapest fibral-section tuning was tested for smoothness. The full integral Hodge lattice $H^{2,2}(Y,\mathbb Z)$ was not computed.
- **The unification no-go.** It is tree level: gauge kinetic functions equal divisor volumes, with no thresholds, no moduli stabilization and no Kähler-cone saturation beyond effectivity. It assumes $d_3,d_8\not\equiv0$ and the $Y_{31}$ coefficient classes (3.8). The second top (Table 4.1) and other $\mathbb Z_2$ models of 1807.01320 were not screened.
- **Matter surfaces.** These are Table A.1 transcriptions. Two are checked against toric complete intersections and the $1_+$ residual against the literal class. The others are tested only through anomaly cancellation and index relations.
- **V5.** Checked at the level of weights and parity residues. Discrete anomalies and the global structure of the $\mathbb Z_2$ were not re-derived.
- **Hodge numbers.** $(D_4,D_6)$ relies on Batyrev's formula plus birational invariance of stringy Hodge numbers. No independent cohomology computation was done in this audit; 18A's line-bundle computation agrees.
- **Out of scope.** The spectrum (O1), Yukawas, proton decay and thresholds were not addressed.
