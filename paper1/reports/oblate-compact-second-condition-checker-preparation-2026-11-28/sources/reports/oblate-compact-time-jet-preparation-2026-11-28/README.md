# Compact odd data: finite time jets and the next preservation test

**Independently reviewed analytical preparation.** Work in the original
fixed $N=3$, $m=0$, equatorially odd polar linearization at
$\epsilon=1/100$ on $I=[1,2]$. The accepted compact-source condition supplies
compact canonical velocity at zero initial momentum. It does not establish
preservation of that condition. This note derives the next test and proves
that every prescribed finite time-jet order admits an infinite-dimensional
space of compact initial configurations. The data may depend on the chosen
order. No new residual is evaluated and no scientific code is executed.

## Operators and the smooth Dirichlet reduction

Abbreviate $H=V''$ and $K=K_{\rm eff}$. These are the formal compact-test
symmetric operators of the [accepted Hamiltonian setup](sources/oblate_spatial_domain.tex).
Both are local differential expressions with smooth coefficients on a
neighborhood of the closed shell. Their definition uses the accepted
[fixed-shell spatial and shift inverses](../oblate-shift-complement-pass-2026-11-28/README.md).
There is no retained kernel-shift column in this odd sector. The other
symmetry sectors remain zero in the following construction.

Write $\mathcal B=LKL^*$ for the scalar lapse operator and reserve $B$ for
the original endpoint momentum trace. A scalar argument of $L^*$ denotes
its radial coefficient multiplying the odd harmonic $x$. The
[odd-lapse certificate](../oblate-odd-lapse-sign-pass-2026-11-28/README.md)
and its [Dirichlet derivation](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md)
give
$$
 \mathcal B F=-\frac1r\left[P(r)(F/r)'\right]',\qquad
 P=r^4k>0,\qquad D=\mathcal B_D^{-1}.
 \tag{1}
$$
Here $D$ maps a smooth scalar source to the unique smooth solution with
zero values at both endpoints. This uses only the scalar Dirichlet
realization; it is not a realization of every original generator.

Preserving $LKp=0$ determines the lapse for any smooth $q$:
$$
 \alpha[q]=-DLKHq,\qquad
 \mathcal A=H-L^*DLKH,\qquad \mathcal E=K\mathcal A.
 \tag{2}
$$
The time-independent linearized equations and interior identities are
$$
 \dot q=Kp,\quad \dot p=-\mathcal A q,\quad
 \ddot q=-\mathcal E q,\qquad
 LK\mathcal A=0,\quad L\mathcal E=0.
 \tag{3}
$$
The last two identities follow from $\mathcal B D=1$. They hold as smooth
interior differential identities, hence against all compact radial tests.
The inverse $D$ makes $\mathcal A$ and $\mathcal E$ generally nonlocal.
We do not assume that these operators preserve compact support on all
smooth or all compact data.

## The compact support implication that permits iteration

For a nonempty open interval $J$ with compact closure in $(1,2)$, let
$$
 \mathcal Q_c(J)=\{q\in C_c^\infty(J;\mathbb R^3):Lq=0\}.
$$
The [compact-source analysis](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md)
identifies this space with two free profiles $u,X\in C_c^\infty(J)$:
$$
 q=\mathcal P(u,X)=
 \left(u,X,\frac{(aX)'-aX/r-\beta_\lambda u-\beta_X X}{\beta_V}\right),
 \qquad \beta_V>0.
 \tag{4}
$$
Its source $b_q=-LKHq$ is compact, and the affine moment
$\int_1^2 r b_q\,dr$ vanishes. Define
$$
 I_q(r)=\int_1^r t b_q(t)\,dt,\qquad
 \mu(q)=M_2(q)=\int_1^2 I_q(r)P(r)^{-1}\,dr.
 \tag{5}
$$
The accepted compact-lapse equivalence and locality of $H,K,L^*$ imply
$$
 \begin{split}
 q\in\mathcal Q_c(J),\quad \mu(q)=0
 &\ \Longrightarrow\ \alpha[q],\mathcal A q\in C_c^\infty(J),\\
 &\hspace{32mm}\mathcal E q\in\mathcal Q_c(J).
 \end{split}
 \tag{6}
$$
For the vector-valued term $\mathcal A q$, the space in (6) has three
components. The scalar lapse can fill gaps in the support of $q$, but
remains compact inside the chosen interval $J$. Indeed its homogeneous
equation on either outer collar, together with zero value and zero slope
at the adjacent shell endpoint, makes it vanish on that entire collar.
The identity $L\mathcal E=0$ supplies the scalar constraint at the next
iteration.

The [accepted point residual](../oblate-compact-residual-point-pass-2026-11-28/README.md)
proves that $\mu$ is nonzero on $\mathcal Q_c((1,2))$. The first condition
therefore has codimension exactly one globally. No independence of a
later condition is assumed here.

## Arbitrary finite time jets

Define nested spaces in order:
$$
 E_0(J)=\mathcal Q_c(J),\qquad
 E_{j+1}(J)=\{q\in E_j(J):\mu(\mathcal E^j q)=0\}.
 \tag{7}
$$
Inductively, membership in $E_j(J)$ ensures that
$\mathcal E^i q\in\mathcal Q_c(J)$ for $0\le i\le j$.
Thus the next functional in (7) is evaluated on compact constrained
data, where (5)--(6) apply. Each step takes the kernel of one linear
functional on the previous space, so
$$
 \operatorname{codim}_{\mathcal Q_c(J)}E_n(J)\le n.
 \tag{8}
$$
Every $E_n(J)$ is infinite dimensional because $\mathcal Q_c(J)$ is
isomorphic to $C_c^\infty(J)^2$.

**Finite-jet statement.** For every such $J$ and every finite integer
$n\ge1$, the configurations $q_0\in E_n(J)$, with $p_0=0$, supply formal
canonical time derivatives through order $2n$ and lapse time derivatives
through order $2n-1$, all compactly supported in $J$. In particular every
radial endpoint jet of these coefficients vanishes.

To prove the indexing, differentiate the constant-coefficient-in-time
system (3) formally at the initial instant. With $j\ge0$,
$$
 \begin{aligned}
 q^{(2j)}&=(-1)^j\mathcal E^j q_0,& q^{(2j+1)}&=0,\\
 p^{(2j+1)}&=(-1)^{j+1}\mathcal A\mathcal E^j q_0,
 &p^{(2j)}&=0,\\
 \alpha^{(2j)}&=(-1)^j\alpha[\mathcal E^j q_0],
 &\alpha^{(2j+1)}&=0.
 \end{aligned}
 \tag{9}
$$
The conditions with $j=0,\ldots,n-1$ make the nonzero momentum
derivatives through $2n-1$ and lapse derivatives through $2n-2$ compact.
Applying $K$ gives $q^{(2n)}$ compact as well; the intervening odd lapse
derivatives and even momentum derivatives vanish. Including
$\alpha^{(2n)}$ requires the next condition.

The constraints and their corresponding differentiated interior
consistency equations hold for these formal jets by $Lq_0=0$ and
$LK\mathcal A=0$. Complementary-shift jets inherit compact support from
$s_R[p]=-A_R^{-1}J_R^*p$. The absent odd kernel shift and the other
decoupled sectors introduce no extra row in this construction.

For general compact $q_0,p_0$ with $Lq_0=0$ and $LKp_0=0$, the two
configuration branches instead start at $q_0$ and $Kp_0$:
$$
 q^{(2j)}=(-1)^j\mathcal E^j q_0,\qquad
 q^{(2j+1)}=(-1)^j\mathcal E^j Kp_0.
 \tag{10}
$$
The same tests must be applied in order on both branches. No dimension
or independence count for the general momentum sector is inferred.

## The first condition not supplied by the existing certificate

For $q_0\in E_1$ and $p_0=0$, the acceleration
$q^{(2)}=-\mathcal E q_0$ is already compact and constrained.
The next condition is
$$
 \mu(\mathcal E q_0)=0\quad\text{on }\ker\mu.
 \tag{11}
$$
It controls $\alpha^{(2)}=-\alpha[\mathcal E q_0]$ and
$p^{(3)}=\mathcal A\mathcal E q_0$. If (11) fails, the lapse
acceleration has nonzero increasing-$r$ slopes at both ends. Applying
the [odd momentum-trace criterion](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md)
to the compact configuration $-\mathcal E q_0$ shows that
$Bp^{(3)}=0$ fails at both endpoints. The old point certificate proves
$\mu\ne0$; it does not evaluate (11) or prove a second independent
condition.

## An adjoint criterion and its local homogeneous ambiguity

Retain the accepted formal test and covector
$$
 F_*=r\int_1^r P^{-1}\,dt,\qquad
 w_0=HKL^*(F_*x),\qquad \mu(q)=\langle w_0,q\rangle
 \quad(q\in\mathcal Q_c).
 \tag{12}
$$
Let $\chi_D=D LK w_0$ and put
$$
 w_1=HK(w_0-L^*\chi_D).
 \tag{13}
$$
For $q\in\ker\mu\subset\mathcal Q_c$, both $q$ and $\alpha[q]$
are compact. Compact adjoint moves give
$$
 \begin{aligned}
 \mu(\mathcal E q)
 &=\langle HKw_0,q\rangle+\langle LK w_0,\alpha[q]\rangle\\
 &=\langle HKw_0,q\rangle+\langle\chi_D,\mathcal B\alpha[q]\rangle\\
 &=\langle w_1,q\rangle .
 \end{aligned}
 \tag{14}
$$
The second line uses $\mathcal B\chi_D=LK w_0$ and compactness of
$\alpha[q]$, not a boundary-free identity for unrestricted original
generator arguments. This proves (14) only on the stated kernel.

The pairing $\nu(q)=\langle w_1,q\rangle$ defines a linear functional
on all of $\mathcal Q_c$. Since $\mu\ne0$, (11) is automatic exactly
when $\nu=c\mu$ on $\mathcal Q_c$ for one real constant $c$.
For any smooth covector $v$, define its two compact-kernel residuals by
$$
 \begin{aligned}
 h_v&=v_V/\beta_V,\\
 R_\lambda[v]&=v_\lambda-\beta_\lambda h_v,\\
 R_X[v]&=v_X-(a/r+\beta_X)h_v-a h_v'.
 \end{aligned}
 \tag{15}
$$
Then $\langle v,\mathcal P(u,X)\rangle=
\int(R_\lambda[v]u+R_X[v]X)\,dr$.
Consequently automaticity requires both residuals of $w_1$ to equal
the corresponding residuals of $c w_0$ throughout the shell, with the
same constant. A nonzero value of one residual of $w_1$ alone is
insufficient.

A local particular solution of $\mathcal B\chi=LK w_0$ may replace
$\chi_D$ when testing independence. On a connected interior interval,
every homogeneous solution is $c_1r+c_2F_*$. Since $L^*(rx)=0$,
changing the particular solution by that amount changes $w_1$ by
$-c_2w_0$. This only changes the constant in the proportionality test.
In particular a sufficient point test is a separated nonzero value of
$$
 \mathscr{W}_{\lambda}=
 R_\lambda[w_0]\,(R_\lambda[w_1])'
 -(R_\lambda[w_0])'R_\lambda[w_1].
 \tag{16}
$$
This expression is unchanged by the homogeneous ambiguity. Equivalently,
two distinct values of $R_\lambda[w_1]/R_\lambda[w_0]$ on one connected
neighborhood where the denominator is nonzero suffice, provided they
use one common particular solution. Independent normalizations at two
points cannot be compared in that ratio test. A zero or unresolved
point test establishes neither proportionality nor independence.
No quantity in (13), (15) for $w_1$, or (16) has been evaluated here.

## Limits of the finite-order construction

One can extend $\mu$ as $\widetilde\mu(v)=\langle w_0,v\rangle$
on smooth closed-shell configurations and write
$E_n(J)=\mathcal Q_c(J)\cap\bigcap_{j<n}
\ker(\widetilde\mu\mathcal E^j)$. This is only shorthand for the
ordered induction: earlier conditions restore compactness before the
compact-lapse equivalence is used. For a noncompact $v$, vanishing of
$\widetilde\mu(v)$ alone has no such implication.

The assertion is **for each finite order there are infinitely many
initial configurations**, not that one nonzero configuration works to
all orders. A countable family of linear conditions can separate every
smooth profile, for example point evaluations on a countable dense set.
Thus $E_\infty(J)=\bigcap_nE_n(J)$ might be zero. It is formally
$\mathcal E$-invariant by construction, but its nontriviality remains
unproved. Even a nonzero all-orders formal jet would not by itself
provide a solution, convergence of a Taylor expansion, a well-posed
flow, or an invariant common domain for the original generators.

No nonlinear stabilization, final Dirac classification, physical
degree-of-freedom count or change of regulator follows from this note.
The next concrete scientific question is independence in (11), not a
rerun of the already accepted point residual.
