# Wave 21 Track 21B — strict C4 with a second gauge charge

**OPEN. Recommend HOLD.** Four hypercharge embeddings on three minimal $F_5$ top pairs pass the exact operator-charge screen. Canonical C04 fails for every remnant order. None of the survivors has a certified integral three-family flux. For the $I\times A$ massless assignment, the necessary chiral index system admits rational solutions, while the integral ambient divisor-product lattice fails on the marked $\mathbb P^3$ row and all 27 tested product-base rows.

| Required task | Verdict | Result |
|---|---|---|
| Task 0 — design | VERIFIED_PASS | Commit 1679075 precedes enumeration. Five published $F_5$ orbits, C04/C05 alias controls and $F_6$/minimal $F_2$ rank/equality controls. |
| Task 1 — equality and charges | VERIFIED_PASS for the generic spectra | 17 finite embeddings and 7 equality faces. Canonical C04 has seven ordinary non-Abelian branches plus $Q$. Saturation removes a charged singlet previously counted as possible. |
| Task 2 — exact selection | VERIFIED_PASS at charge level | 2,180 family-permutation orbits and 15,260 assignment–remnant cases. C04 gives 900 assignments and zero survivors. Ten rows survive across four embeddings. |
| Task 3 — flux | OPEN | No integral witness. Marked $\mathbb P^3$ rational ranks are $10/10$, and integral ambient products give $\chi_Q\in9\mathbb Z$. The 27 product-base rows also fail integral image membership. |
| Task 4 — stop/go | OPEN / HOLD | Four marked class tuples support the required curve degrees. A full integral index witness or an exhaustion of those flux lattices remains open. |

**Severity tally.** 0 CRITICAL, 3 MAJOR, 1 MINOR, 3 VERIFIED_PASS, 1 OPEN across the numbered findings below. Charge, height, volume, index and lattice results use exact arithmetic. CPU timings are numerical.

## Findings

### 1. VERIFIED_PASS — finite top class and equality

Lin and Weigand's five reflection orbits cover the nine combinations of minimal split $A_1,A_2$ tops over $dP_2=F_5$. Dual-polygon and top-node maps identify C04 as $I\times A$ and C05 as $I\times C$, with inherited hypercharges $\omega_1$ and $-\omega_1$. Generic $F_6$ has $SU(2)\times U(1)$ and one toric Abelian generator. Separate rank-increasing specializations are outside this generic rank screen. Minimal $F_2$ is the cited X19A control under erratum 25. Eight top pairs admit SM hypercharge with the sharp tree bound $11/5$, and the other eight have incompatible hypercharge. [Lin–Weigand §§3–5 and Appendix A](https://www.alphaxiv.org/abs/1406.6071), [Klevers et al. §§3.3.2–3.3.3](https://www.alphaxiv.org/abs/1408.4808), [Cvetič et al. §§3–4](https://www.alphaxiv.org/abs/1807.01320)

Normalize $Y=a\omega_1+b\omega_2$ by $Y(Q)=1/6$. Any assignment excluding $LH_u$ must have a $Y$-compatible doublet character independent of $Q$. Otherwise $H_u$ and $L$ have opposite parent characters and $LH_u$ is neutral under every subgroup. Solving $Y(D)=\pm1/2$ for each independent doublet gives the 17 finite embeddings and handles the continuum of formal $Y$ choices on proportional characters.

Set $v(D)=D\cdot J^2$ and normalize $v(W_2)=v(W_3)=1$. The heights obey $\alpha_1^{-1}=(3/5)v(b_{YY})$ and $\alpha^{-1}_{2,3}=v(W_{2,3})/2$. Equality requires $v(b_{YY})=5/6$. I reconstructed the top rays from anticanonical exponents and computed height corrections by exact transverse toric localization. The full $I\times A$ height agrees with (7.11)–(7.13) after switching the sign of the intersection form. The exact LP includes eight coefficient-volume inequalities. Its recession cone is pointed since $v_{\bar K}=0$ forces both homogeneous twists to vanish. Vertices and rays define the full closed region. At inherited C05, $2v(d_2)+v(d_8)+v(d_{10})=4v_{\bar K}-5$ gives $\alpha_1^{-1}/\alpha_2^{-1}\ge8/5$. Canonical C04 forces six active effective classes to be trivial, giving $(W_2,W_3,S_7,S_9)=(\bar K,\bar K,2\bar K,0)$ for the inherited $Y$. [Lin–Weigand Table 2.1 and §7](https://www.alphaxiv.org/abs/1406.6071)

| Top | Finite embeddings | Feasible $(a,b)$ | Charge survivors |
|---|---:|---|---:|
| $I\times A$ | 3 | $(0,-1/2),(1,0)$ | 3 |
| $I\times B$ | 3 | $(0,-1/2)$ | 0 |
| $I\times C$ | 3 | None | 0 |
| $III\times A$ | 4 | $(-1/2,0),(0,-1/2)$ | 3 |
| $III\times B$ | 4 | $(-1/2,1/2),(0,-1/2)$ | 4 |

### 2. MINOR — C04 singlet correction and canonical branches

Off the stacks, saturation of (2.10) by $w_2,w_3$ leaves the first residual $S_4$ equation equal to the generic nonzero constant $-b_0b_2^2+b_2c_1d_0-c_1^2d_2$. Hence the preliminary X19A $(Y,q')=(1,1)$ singlet is absent on the canonical generic member. The $S_2$ singlet with $(Y,q')=(1,0)$ survives as two residual equations of class $\bar K$. The neutral $S_6$ with $q'=\pm1$ has an off-stack transverse solution on a $\mathbb P^3$ control, with determinant $-3$ in the two nonconstant coefficients. The proposed charge-two $S_5$ is absent off the stacks at C04. [Lin–Weigand §2.1](https://www.alphaxiv.org/abs/1406.6071)

In the C04 basis, the constant roots $r_i$ of $d_1z^2+d_2z+d_3$ give the two $e_1$ doublet branches $d_5w_3r_i^2+d_6r_i+d_7=0$ and the two $f_2$ down-antiquark branches $d_6r_i+d_7=0$. Each pair has identical charges. The $e_0$ doublet has $(Y,q')=(1/2,1)$, each $e_1$ doublet has $(1/2,0)$, and the surviving $f_1$ up antiquark has $(-2/3,-2/3)$. The $f_0$ and $f_2$ down antiquarks have $(1/3,-2/3)$ and $(1/3,1/3)$. The missing $f_0$ up-antiquark condition $d_1=0$ and the other generic unit triplet condition are absent. These surviving non-Abelian branches have positive class on the canonical $\mathbb P^3$ control. The charge tables project every generic charged matter and singlet type on all seven equality embeddings. The underlying parent charge pairs for noncanonical orbits are the published toric component results. I recomputed the $Y,q'$ projection, residual non-Abelian polynomials, C04 factorization and off-stack singlet saturation. [Lin–Weigand Tables 3.1, 4.1, 5.1, B.3, C.1 and C.3](https://www.alphaxiv.org/abs/1406.6071)

### 3. VERIFIED_PASS — exact family and remnant search

The code scans three-element multisets of loci for each family and all oriented single Higgs pairs. The two Higgs states may be on the same curve. It retains independent flavors in the antisymmetric $LLe^c$ and $u^cd^cd^c$ contractions and requires a perfect matching of the three-family charge support graphs. A perfect matching gives a necessary condition for rank three. The calculations supply neither matrix entries nor Yukawa determinants.

I use a complementary generator evaluating to one on the primitive integer kernel character of $Y$. Quark charges may be fractional before summing fields into an SM invariant. Every operator charge tested is an integer. The exact rule tests neutrality in the quotient by the connected SM group. For a VEV subset with nonzero charge gcd $d$, the effective orders under raw Stückelberg order $n$ are $\gcd(n,d)$, ranging over all divisors of $d$. With $d=0$, all $n>M$ give the same neutrality decisions as a continuous charge, where $M$ is the largest absolute operator charge. Here $M=2$ on every populated embedding. A remnant-neutral dangerous operator fails the exact rule irrespective of a specific geometry or holomorphic VEV dressing. The exhaustive scan finds 2,180 continuous rows and 13,080 Stückelberg equivalence cases, no order-$\ge2$ elementary Higgs remnant on a populated assignment, and ten charge survivors. Every survivor has bare required terms and no VEV. [Berasaluce-González et al. §2](https://www.alphaxiv.org/abs/1106.4169), [Cvetič and Lin §2](https://www.alphaxiv.org/abs/1706.08521)

For C04 the proof also works without enumeration. The up Yukawa forces $q'(H_u)=1$ and $\mu$ forces $q'(H_d)=-1$ for every nontrivial remnant or the continuous rule. Two $d^c$ with charge $1/3$ admit bare $UDD$, so at least two must have charge $-2/3$. Their down Yukawa and their $UDD$ both carry charge $-2$. Allowing the down term allows the forbidden term, regardless of any dressing.

### 4. MAJOR — four charge assignments

Each family sits on the indicated curve, with a star marking conjugation. The Higgs pair consists of opposite states of a single doublet curve, as permitted by the frozen class-level rule. Requiring geometrically distinct Higgs curves leaves zero surviving rows in the tested inventory. The shared curve's degree against $J$ on the four marked $(\mathbb P^1)^3$ examples is 26, 22, 31 and 25 in table order. The base classes of every required curve have positive degree there. All four required operator charges vanish, and an empty VEV set meets the coincidence test. [Lin–Weigand §§5–6 and Appendix D](https://www.alphaxiv.org/abs/1406.6071)

| Embedding | $u^c,d^c,L,e^c,H_u,H_d$ | $LQD,LLE,UDD,LH_u$ | $QQQL,uude$ | Charge tests pass |
|---|---|---|---|---|
| $I\times A,\ Y=-\omega_2/2$ | $T_2^*,T_4^*,D_1^*,S_5^*,D_2^*,D_2$ | $(-1,-1,-1,-1)$ | $(0,0)$ | Continuous and every $n\ge2$ |
| $III\times A,\ Y=-\omega_2/2$ | $T_2^*,T_3^*,D_2,S_3^*,D_3^*,D_3$ | $(1,1,1,1)$ | $(0,0)$ | Continuous and every $n\ge2$ |
| $III\times B,\ Y=(-\omega_1+\omega_2)/2$ | $T_2^*,T_1^*,D_1,S_1^*,D_3,D_3^*$ | $(1,1,2,1)$ | $(-1,1)$ | Continuous and every $n\ge3$ |
| $III\times B,\ Y=-\omega_2/2$ | $T_1^*,T_2^*,D_2,S_3^*,D_3^*,D_3$ | $(1,1,2,1)$ | $(-1,1)$ | Continuous and every $n\ge3$ |

With two massless vectors the kinetic term uses the full height matrix. The marked $I\times A$ matrix against $J^2$ has entries $b_{11}=44/3$, $b_{12}=20/3$ and $b_{22}=80/3$. Along $Y=-\omega_2/2$, the coefficient is $20/3$ at $v(W_2)=v(W_3)=8$. A real linear shift of the complementary generator by $Y$ can diagonalize the tree kinetic form while preserving $Y$ and the charges of SM invariants. Both gauge currents enter physical amplitudes and the full matrix enters RG running. After the extra field acquires a mass, its surviving two-derivative kernel kinetic term is the $YY$ entry at tree level below that mass. The calculation supplies tree equality and leaves two-loop running and thresholds open.

### 5. MAJOR — anomaly and gauging restrictions

The light MSSM profile gives $q'=B-L-Y$ for $I\times A$ and $q'=-(B-L)$ for $III\times A$. In both, the two mixed non-Abelian and two mixed Abelian anomalies vanish. The extra gravitational and cubic anomalies are $(-3,-3)$ and $(3,3)$, respectively. Three SM-neutral singlets of charge $+1$ or $-1$, respectively, would cancel these anomalies if realized by the flux. Both $III\times B$ profiles give $A_{SU(3)^2q'}=0$, $A_{SU(2)^2q'}=-3$, $A_{Y^2q'}=3/2$ and $A_{Y(q')^2}=0$. This excludes the massless branch with the stated parent chiral profile and SM-neutral singlets. In the absence of other chiral contributions, the $SU(2)$ instanton condition gives $n\mid3$ for the discrete branch with remnant-preserving heavy masses and quantized axion couplings. Only order three survives that necessary condition. For a positive discrete result I require the mixed non-Abelian conditions in doubled fundamental-index normalization, the mixed gravitational condition modulo $n$ (or $n/2$ if even-order heavy Majorana shifts are admissible), and the remaining Abelian and nonlinear anomalies accounted for in the complete lattice or an explicit UV embedding. The latter is open. [Ibáñez–Ross](https://doi.org/10.1016/0370-2693(91)91614-2), [Ibáñez](https://www.alphaxiv.org/abs/hep-ph/9210211)

A rank-one integer gauging must have $Y$ in its kernel. Its nonzero Smith invariant gives the gcd of the primitive axial periods, with the independent action evaluated after quotienting by the connected SM group. On the marked three-divisor examples the mixed non-Abelian conditions alone allow an abstract row proportional to $(1,1,-3)$ for the A tops and $(3,0,-3)$ for $III\times B$ in the signed convention used here. Adding $k(b_{YY})=A_{Y^2q'}$ and $2k(b_{Yq'})=A_{Y(q')^2}$ forces $k=0$ in both A-top examples and yields ranks $3/4$ in both B-top examples. The tests fix the parent hypercharged chiral index profile to the selected MSSM. Additional parent chirality that is vectorlike under the remnant can change those continuous anomaly targets. The abstract row alone gives no marked flux or primitive discrete model. [Bies–Mayrhofer–Weigand §2.2](https://www.alphaxiv.org/abs/1706.08528), [Li–Taylor Appendix A](https://www.alphaxiv.org/abs/2207.14319), [Berasaluce-González et al. §2](https://www.alphaxiv.org/abs/1106.4169)

### 6. MAJOR — marked ambient flux exclusions for the $I\times A$ survivor

For the $\mathbb P^3$ row, $W_2=W_3=3H$, $\alpha=2H$, $\beta=0$. The residual classes in source order have degrees $(0,4,2,2,1,0,4,0)$. I use the relative Chow relations of Table 5.2 and (5.6) together with dimension cutoffs on classes supported over one or two stacks. The class of $Q$ pairs as $E_0(F_0+F_2)[Y]$. An independent sequence of codimension-two blowup pushforwards reproduces its ambient pairing row. The Shioda intersections verify the charges and signs of the six tested matter classes. For $T_4^*$ I subtract the excess $F_0$ component over $c_1=b_2=0$ from the binomial surface class. [Lin–Weigand §5 and §7](https://www.alphaxiv.org/abs/1406.6071)

In the three-dimensional source flux subspace, zero gauging and $\chi_Q=3$ fix the coefficients to $(-1,-3/2,9/4)$. They give $\chi_{D_1^*}=-3$ and $\chi_{T_2}=41$, against targets $+3$ and $-3$. With all ambient products the necessary system is consistent over $\mathbb Q$, with ranks $10/10$. Every integral ambient product pairs with $Q$ in $9\mathbb Z$, excluding the target 3 on this lattice without using any singlet rows.

One marked $(\mathbb P^1)^3$ example has $W_2=(2,1,1)$, $W_3=(1,2,1)$, $\alpha=(1,1,2)$ and $\beta=0$. The partial massless target gives ranks $25/25$. A mod-two functional annihilates each integral product pairing column and has odd evaluation on the target. The sweep tests 17 equal-$J$ rows on $(\mathbb P^1)^3$ and 10 on $\mathbb P^2\times\mathbb P^1$. Every row is rationally consistent and fails integral image membership on the tested lattice. The exact tests include transversality, non-Abelian gauge preservation, both Abelian gauging columns and six necessary index pairings.

### 7. OPEN — decisive flux gap

The next class-level calculation is membership of the full three-family vector in the saturated integral matter-surface and divisor-product lattice for a fixed $I\times A$ or $III\times A$ equality row. A different base, including a $\tau_*$ hit base, can also change that image. The estimated cost is 2–6 CPU core-hours once the ambient phase and explicit residual surfaces are fixed. The two $III\times B$ variants need a parent anomaly-consistent, marked massive embedding with independent stack classes. Their class-level check is estimated at 4–8 CPU core-hours after the base and any heavy hypercharged parent indices are specified. Both are planning estimates and exclude shifted quantization and point-fibre tests.

### 8. VERIFIED_PASS — Definition-of-Done impact

Gate 1 narrows the candidate set by closing canonical C04 under arbitrary remnant order and identifying four other equality embeddings with charge-level proton protection. Gate 2 gains scoped integral ambient-lattice exclusions and marked-base gauging restrictions. Both gates remain open. Prior scoped results for the QSM, minimal $F_2$, $\mathbb P^3$ $Y_{31}$, G01 hit bases, G05 and quadric Klein remain the construction-level landscape. The four new embeddings have no demonstrated compact strict-C4 solution. Any broadening of C4 is the user's decision.

| Criterion | Evidence class | Status |
|---|---|---|
| C1 — stabilized moduli and positive Hessian | CITED scope | Effective compact class tuples supplied. Stabilization, control and Hessian are open. |
| C2 — one light Higgs pair, three generations, no light exotics | CERTIFIED partial tests | Necessary chiral indices and ambient lattices checked on marked rows. Full integral spectra and vectorlike mode counts remain open. |
| C3 — derived rank-three Yukawas | CERTIFIED charge test with CITED loci | All required terms charge-permitted. No rank-three determinant or overlaps computed. |
| C4 — proton safety and unification | CERTIFIED class and selection tests | Exact dimension-four charge exclusions and normalized tree equality coexist in four embeddings. Both dimension-five exclusions hold at charge level for $III\times B$. A compact flux, two-loop match and quantitative lifetime remain open. |
| C5 — matched four-dimensional graviton coefficients | CITED scope | Outside this computation. |

## Honest Open Limits

- The generic minimal $F_5$ toric class and the cited rank/equality controls define the scope. Parent charges outside the explicitly checked $I\times A$ surfaces use published toric degrees. Boundary-specific additional splittings and charged sectors beyond the generic inventories remain open. The search permits all stated charge assignments wherever the available class information allows them.
- Ambient product exclusions do not determine the saturated integral matter-surface lattice or give an obstruction on all bases. The complete mixed-gauging restrictions on marked bases assume the stated parent hypercharged chiral indices.
- Compact resolution, shifted $G_4+c_2/2$ quantization, the point-fibre screen, D3 tadpole and flux-sensitive unification belong to the next stage.
- Full reproduction used about 159 process CPU seconds. Development probes and verification were also local and stayed within the 16 core-hour cap. Lean was not used. No figures were needed.
