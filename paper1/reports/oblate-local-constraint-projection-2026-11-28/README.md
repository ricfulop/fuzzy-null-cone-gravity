# A local constraint projection for odd Hamiltonian time jets

**Independently reviewed analytical result; the graph identity remains untested.** On the fixed
odd shell, eliminating the Dirichlet lapse changes a local differential
expression for the configuration acceleration operator by a term with
one scalar coefficient. This coefficient is a weighted radial mean. It
vanishes on the first compatible compact space. There the local
expression preserves support even across gaps, and its powers give all
the ordered compatibility tests. A differential identity on two free
profiles would construct nonzero all-orders formal data. Whether that
identity holds remains open.

## A first integral of the scalar constraint

Use the original static linearization on $I=[1,2]$ in the real odd polar
$N=3$, $m=0$, $\ell=1$ sector at fixed $\epsilon=1/100$. Write
$q=(q_\lambda,X,q_V)$, $p$ for its dual momentum, $H=V''$ for the
formal bulk curvature Hessian, and $K=K_{\rm eff}$. Both $H$ and $K$
are local differential expressions, formally symmetric with the radial
pairing $dr$ on compact tests. The odd shift complement has a smooth
pointwise inverse. A scalar lapse profile denotes its coefficient of
$x$. The [odd Dirichlet result](../oblate-odd-lapse-sign-pass-2026-11-28/README.md)
gives $P=r^4 k>0$ smooth on $I$, and the interior scalar operator
$$
 \mathcal B\alpha=LKL^*\alpha
 =-\frac1r\big[P(\alpha/r)'\big]' .
 \tag{1}
$$
Its Dirichlet realization has a unique smooth solution for each smooth
source. For smooth closed-shell $q$, take $\mathcal B\alpha[q]=-LKHq$ with
both endpoint values zero. Put $\mathcal A q=Hq+L^*\alpha[q]$ and
$\mathcal E q=K\mathcal A q$. The formal canonical equations in this
sector are $\dot q=Kp$, $\dot p=-\mathcal A q$, and $\ddot q=-\mathcal E q$.

For any retained configuration $v$, set $U_v=\beta_\lambda v_\lambda+
\beta_X v_X+\beta_V v_V$, where $a,\beta_\lambda,\beta_X,\beta_V$ are the
smooth coefficients of the [compact scalar row](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md)
and $\beta_V>0$. Define the first-order row
$$
 \mathscr C[v]=\tfrac12\{r(av_X)'-av_X-rU_v\}.
 \tag{2}
$$
Differentiating (2) gives $\mathscr C[v]'=r[(av_X)''-U_v'-U_v/r]/2=rLv$.
Thus $L=r^{-1}\partial_r\mathscr C$. On a connected interval $Lv=0$
makes $\mathscr C[v]$ a spatial constant. Compact support forces it to
be zero. For general closed-shell data the constant must be determined
from traces or other conditions.

Write $y=(\lambda,V)$ for the two radial coefficient indices and
$\beta=(\beta_\lambda,\beta_V)^{\mathsf T}$. Define a covector $N(t)$ by
$$
 N(t)_y=\tfrac12\beta t,\qquad
 N(t)_X=\tfrac12[a(t'+t/r)+\beta_X t].
$$
The [compact adjoint formula](../oblate-odd-compensated-stationarity-2026-11-28/README.md)
gives $L^*\alpha=N(\alpha'-\alpha/r)$. In particular $t'+t/r=\alpha''$
for this $t$. In the formal adjoint of (2), moving the derivative off
$(av_X)'$ differentiates $rf$. Consequently
$$
 \begin{aligned}
 (\mathscr C^* f)_y&=-r\beta f/2,\\
 (\mathscr C^* f)_X&=-[a(rf'+2f)+r\beta_X f]/2,\\
 \mathscr C^* f&=-N(rf),\qquad
 L^*\alpha=-\mathscr C^*((\alpha/r)').
 \end{aligned}
 \tag{3}
$$

## The local projection

**Identity.** As interior differential expressions,
$$
 \mathscr C K\mathscr C^*=P
 \tag{4}
$$
where $P$ on the right acts by multiplication. Indeed, apply (1) and (3)
to compact smooth $\alpha$. They give
$\partial_r[(\mathscr C K\mathscr C^*-P)(\alpha/r)']=0$. The quantity
in brackets after applying the operator is constant and compactly
supported, hence zero. To test a general smooth $f$ near any interior
point, take a local primitive of $f$, multiply it by a smooth cutoff
supported in that neighborhood and equal to one on a smaller one, and
multiply the product by $r$. This compact $\alpha$ has $(\alpha/r)'=f$
near the point. Locality now proves (4) for every smooth $f$. Smooth
coefficients extend the resulting values to the endpoints on smooth
closed-shell arguments. This proof uses compact-test adjunction only.

Define the operators in the following product order:
$$
 \begin{aligned}
 \Pi_C &= I-K\mathscr C^*P^{-1}\mathscr C,\\
 K_c &= \Pi_C K=K-K\mathscr C^*P^{-1}\mathscr C K,\\
 \mathcal A_{\rm loc}&=(I-\mathscr C^*P^{-1}\mathscr C K)H,\qquad
 \mathcal E_{\rm loc}=K\mathcal A_{\rm loc}=K_cH.
 \end{aligned}
 \tag{5}
$$
Equation (4) gives $\mathscr C\Pi_C=0$ and $\Pi_C$ fixes $\ker\mathscr C$.
Hence $\Pi_C^2=\Pi_C$ and its range on smooth interior arguments is
$\ker\mathscr C$. Reversing the factors under the compact pairing shows
$K_c$ is formally symmetric. All expressions in (5) are differential,
and $\mathscr C\mathcal E_{\rm loc}=0$. The positive scalar compression
in (4) leaves the sign and analytic realization of $K_c$ to be determined.

## One scalar Dirichlet correction

For smooth $q$ on $I$, write $v=KHq$ and define
$$
 J_0=\int_1^2 P^{-1}\,dr,\qquad
 \overline C(q)=J_0^{-1}\int_1^2 \mathscr C[v]P^{-1}\,dr .
$$
The lapse equation gives $[P(\alpha/r)']'=\mathscr C[v]'$. Integration
and the two Dirichlet values therefore give
$$
 P(\alpha/r)'=\mathscr C[v]-\overline C(q).
 \tag{6}
$$
Use the smooth unrestricted test $F_*(r)=r\int_1^r P^{-1}\,dt$ and
$z_*=KL^*F_*$. By (3), $L^*F_*=-\mathscr C^*(P^{-1})$; hence (4)
gives $\mathscr C[z_*]=-1$. Applying (3) to (6) gives the full-shell split
$$
 \begin{aligned}
 \mathcal A q &= \mathcal A_{\rm loc}q-\overline C(q)L^*F_*,\\
 \mathcal E q &= \mathcal E_{\rm loc}q-\overline C(q)z_*,
 &\mathscr C[\mathcal E q]&=\overline C(q).
 \end{aligned}
 \tag{7}
$$
Only the coefficient $\overline C(q)$ is global in these forces. Reconstructing
the lapse profile itself requires integrating (6).

For compact $q$, the local configuration $v=KHq$ is compact. Thus
$I_q(r)=\int_1^r t(-Lv)(t)\,dt=-\mathscr C[v](r)$. The compact source
functional $\mu(q)=M_2(q)=\int_1^2 I_q P^{-1}\,dr$ equals
$-J_0\overline C(q)$. In particular the compact acceleration formula is
$$
 \mathcal E q=\mathcal E_{\rm loc}q+\frac{\mu(q)}{J_0}z_* ,
 \qquad
 \mathcal A q=\mathcal A_{\rm loc}q+\frac{\mu(q)}{J_0}L^*F_* .
 \tag{8}
$$
The first condition is known to be nonzero on compact constrained data.
Together with $\mathscr C[z_*]=-1$, this gives rank one for the
acceleration correction on the full compact constrained space.

## Compact support and the ordered kernels

Let $\mathcal Q_c(J)$ be the smooth configurations compactly supported
in a connected open $J\subseteq(1,2)$ and satisfying $Lq=0$. This
includes the choice $J=(1,2)$. The [finite time-jet recursion](../oblate-compact-time-jet-preparation-2026-11-28/README.md)
at $p_0=0$ sets $E_0(J)=\mathcal Q_c(J)$ and imposes
$\mu(\mathcal E^j q)=0$ on $E_j(J)$ to obtain $E_{j+1}(J)$.
For $q\in E_1(J)$ the correction in (8) vanishes. In particular,
$$
 \operatorname{supp}\mathcal A q\ \cup\ \operatorname{supp}\mathcal E q
 \ \subseteq\ \operatorname{supp}q .
 \tag{9}
$$
This includes interior gaps. On a gap the lapse can equal $cr$ by (6);
its adjoint contribution there vanishes by (3).

For every $q\in\mathcal Q_c(J)$, even if $\mu(q)\ne0$,
$\mathcal E_{\rm loc}q$ is compactly supported in $\operatorname{supp}q$
and belongs to $\ker\mathscr C\subseteq\ker L$ by (5). Thus all powers
of this local expression act on $\mathcal Q_c(J)$, and
$$
 E_n(J)=\bigcap_{0\le j<n}\ker(\mu\mathcal E_{\rm loc}^{\,j})
 \qquad\text{inside }\mathcal Q_c(J).
 \tag{10}
$$
For the proof start with the zeroth power. Whenever the first $j$ tests
vanish, applying (8) successively gives
$\mathcal E^i q=\mathcal E_{\rm loc}^{\,i}q$ through $i=j$. The next
test is therefore the same on either side of (10), proving it by
induction. Taking the intersection over $n$ characterizes $E_\infty(J)$.
This argument uses each compact-lapse equivalence on its ordered domain.

## Necessary conditions on a smooth trace-preserving trajectory

Suppose a twice time-differentiable trajectory of radially smooth data
in this odd sector obeys the bulk equations and maintains $Lq=0$, full
metric Dirichlet values, the free-shift momentum annihilator $Bp=0$, and
Dirichlet lapse values at both ends. Assume sufficient mixed regularity
to differentiate the traces and (2). The [odd momentum trace calculation](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md)
then requires $X'=\alpha'=0$ at each end. The spatial constant $\mathscr C[q]$
equals $raX'/2$ at a metric Dirichlet endpoint, so it vanishes throughout
the shell for all times under these hypotheses. Differentiating in time
and using $\dot q=Kp$, $\ddot q=-\mathcal E q$ yields
$$
 \mathscr C[Kp]=0,\qquad \overline C(q)=0 .
 \tag{11}
$$
At a Dirichlet endpoint $\alpha'=r(\alpha/r)'$. With (11), equation (6)
therefore gives $\mathscr C[KHq](1)=\mathscr C[KHq](2)=0$. The metric
velocity must also satisfy $Kp=0$ at each end. These deductions allow
smooth data extending up to the endpoints. They are necessary conditions
along a trajectory that already preserves the traces. Sufficiency for a
domain, an energy estimate, and the boundary range of the evolution
operator remain open.

## A sufficient differential identity for compact all-orders data

Use the compact parametrization on $J$,
$$
 \mathcal P(u,X)=
 \left(u,X,\frac{(aX)'-aX/r-\beta_\lambda u-\beta_X X}{\beta_V}\right).
 \tag{12}
$$
The inverse reads off the first two profiles. By (5),
$\mathcal E_f=\mathcal P^{-1}\mathcal E_{\rm loc}\mathcal P$ is a local
two-by-two differential operator on arbitrary compact pairs.

Take the first two residual pairs $\rho_i=(f_i,h_i)$ from the
[local tensor recursion](../oblate-compact-all-orders-closure-preparation-2026-11-28/README.md).
Thus $\ell_i(\mathcal P(u,X))=\int_J(f_i u+h_i X)\,dr$,
$\ell_0=\mu$, and $\ell_1(q)=\mu(\mathcal E q)$ on $E_1$. The
[second-condition certificate](../oblate-compact-second-condition-pass-2026-11-28/README.md)
gives a neighborhood of $3/2$ on which
$W=f_0 f_1'-f_0'f_1\ne0$ (the certified Wronskian is $\beta_V^2 W$).
Work on an open interval $U$ in this neighborhood. The equations
$h_i=d_g f_i'+e_g f_i$ for $i=0,1$ uniquely prescribe
$$
 d_g=\frac{f_0h_1-f_1h_0}{W},\qquad
 e_g=\frac{h_0f_1'-h_1f_0'}{W},\qquad
 \mathscr T X=(d_g X)'-e_g X .
 \tag{13}
$$
Adding a constant multiple of $\rho_0$ to $\rho_1$ preserves the two
equations and their solution. This covers the local first iterate:
$\mu\mathcal E_{\rm loc}$ and $\ell_1$ agree on $\ker\mu$ by (8). Since
$\mu\ne0$ on the full compact space, their difference there is a constant
multiple of $\mu$. Testing $u$ and $X$ separately gives the same relation
between residual pairs.

The proposed test is the identity of scalar differential operators
$$
 (1,-\mathscr T)\,\mathcal E_f\binom{\mathscr T}{1}=0
 \quad\text{on }U .
 \tag{14}
$$
If it holds, $\mathcal E_f$ maps each compact graph pair
$(\mathscr T X,X)$ to another such pair: its second output supplies the
new profile, and (14) gives its first. All outputs preserve compact
support in $U$. Integration by parts in the first residual gives
$\int_U(f_0\mathscr T X+h_0 X)\,dr
=\int_U(h_0-d_g f_0'-e_g f_0)X\,dr=0$.
Every iterate on the graph therefore annihilates $\mu$. By (10), every
$X\in C_c^\infty(U)$ yields a datum $\mathcal P(\mathscr T X,X)\in
E_\infty(U)$ under (14). The $X$ component makes this family infinite
dimensional and its members nonzero whenever $X\ne0$.

The coefficient functions in (13) have not been evaluated, and (14)
has not been verified. A failed identity would rule out invariance of
this particular graph only. Existence of nonzero all-orders data and
finite stabilization remain open. The projection alone supplies neither
positivity nor an inverse estimate for $K_c$. The
[compact kinetic injectivity theorem](../oblate-odd-compact-kinetic-injectivity-2026-11-28/README.md)
applies to $K$ on compact odd momenta. Convergence of formal jets, a
common invariant domain for the original generators, well-posed evolution,
nonlinear stabilization and the final Dirac and physical degree counts
remain separate obligations.
