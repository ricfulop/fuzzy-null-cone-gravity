# A local tensor recursion and a finite closure criterion for compact odd data

**Analytical preparation at revision e9c4fe0.** On the original static oblate
shell, all ordered compact compatibility functionals have local tensor
representatives. If one residual pair is an exact constant linear combination
of its predecessors on an interval, the ordered spaces stabilize there at
every later stage. This note proves the reduction and the conditional theorem.
Whether such an identity holds on any interval remains open.

## Ordered compact data

Fix $N=3$, $m=0$, $\ell=1$, the equatorially odd polar sector,
$\epsilon=1/100$, $I=[1,2]$, and initial momentum $p_0=0$. All radial
derivatives are at fixed $\epsilon$. Use the endpoint traces and formal
interior equations of the [finite time-jet analysis](../oblate-compact-time-jet-preparation-2026-11-28/README.md).
There is no odd kernel-shift column. Write $H=V''$ for the compact bulk
curvature Hessian on retained coefficients, $K=K_{\rm eff}$, and
$$
 \mathcal B=LKL^*,\qquad D=\mathcal B_D^{-1},\qquad
 \alpha[q]=-DLKHq,\qquad \mathcal A=H-L^*DLKH,\qquad
 \mathcal E=K\mathcal A .
 \tag{1}
$$
Here $D$ is the smooth [odd scalar Dirichlet inverse](../oblate-odd-lapse-sign-pass-2026-11-28/README.md)
on the full shell. A scalar profile in $L^*$ multiplies the odd harmonic $x$.
The coefficients of (1) are time independent and $\mathcal B D=1$ implies
$L\mathcal E=0$ in the interior. The formal equations give
$\dot q=Kp$, $\dot p=-\mathcal A q$ and $\ddot q=-\mathcal E q$.

Let $J\subseteq(1,2)$ be a nonempty connected open interval, including the
choice $J=(1,2)$. Define $\mathcal Q_c(J)=\{q\in C_c^\infty(J;\mathbb R^3):Lq=0\}$
with profiles extended by zero to the shell. Put $\mu=M_2$, the compact
lapse-source functional. The [compact-source derivation](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md)
gives, on $\mathcal Q_c(J)$,
$$
 \mu(q)=\langle w_0,q\rangle,\qquad
 w_0=HKL^*(F_*x),\qquad F_*(r)=r\int_1^r P(t)^{-1}\,dt,\qquad P=r^4k>0 .
 \tag{2}
$$
On this compact constrained space $\mu(q)=0$ is equivalent to compactness
of the Dirichlet lapse. In that case its source vanishes outside a compact
subinterval of $J$, and both the lapse and its slope vanish at each shell
endpoint. Uniqueness for the homogeneous scalar equation on either outer
collar gives $\alpha[q]\in C_c^\infty(J)$. Locality of $H,L^*,K$ then gives
$\mathcal A q\in C_c^\infty(J;\mathbb R^3)$ and $\mathcal E q\in\mathcal Q_c(J)$.
Define the spaces in order:
$$
 E_0(J)=\mathcal Q_c(J),\qquad
 E_{j+1}(J)=\{q\in E_j(J):\mu(\mathcal E^j q)=0\}.
 \tag{3}
$$
Each earlier condition restores the compactness needed for the next test.

## One step for a physical tensor

For a smooth physical covariant tensor $z$ of the stated symmetry and
regular at the angular poles, form the full linearized spatial Einstein tensor
on the flat background $\sigma$. Define
$$
 F[z]=\delta G[z]-\tfrac12\sigma\,\operatorname{tr}_\sigma\delta G[z],
 \qquad w[z]=T^*G F[z].
 \tag{4}
$$
Here $G$ in $T^*G$ denotes the DeWitt pairing, $T$ embeds the retained
metric coefficients, and $w[z]$ is a retained coefficient **covector**.
For compact retained tests $u$ its normalization is
$\langle w[z],u\rangle=(4\pi)^{-1}\int (Tu)^{ij}\delta G_{ij}[z]\,dV$.
For $z=Tv$ this gives $w[Tv]=Hv$. Formula (4) also applies to physical
tensors outside the retained image. On this flat background $w$ annihilates
metric Lie variations. These identifications use the
[formal bulk Hessian](../oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md).

Use hats for components in $(dr,r\,dx,r\,d\phi)$, $\delta=\epsilon/r^2$,
and $\Pi_5,\Pi_6$ for the angular DeWitt projections onto the five and six
tensor spans of the [local projector derivation](../oblate-compact-second-condition-preparation-2026-11-28/README.md).
The sixth column adds $C_\perp=(1-\Pi_5)C$, with
$g=G_\delta(C_\perp,C_\perp)<0$. The physical radial pairing has density
$r^2G_\delta\,dr$. The Gram inverses are smooth on the closed shell. Set
$$
 \widehat z_0=\frac{4C_\perp}{\epsilon g},\qquad
 \widehat{Sz}=2\Pi_6\widehat{F[z]},\qquad
 \mathcal U v=HK(v-L^*DLKv)
 \tag{5}
$$
for smooth retained covectors $v$ on the closed shell in the last formula.
Restore the physical tensor before taking each Einstein variation.
The metric representative of $KL^*(F_*x)$ gives $w[z_0]=w_0$.

**One-step identity.** For every such smooth odd tensor $z$ on the closed
shell, there is a real constant $c_z$ with
$$
 w[Sz]=\mathcal U w[z]+c_z w_0 .
 \tag{6}
$$
To see which facts propagate to the next step, write $F=F[z]$, $v=w[z]$,
$\chi=DLKv$. The linearized Bianchi identity makes $G(F,\mathcal L_\xi\sigma)=0$
for compact vector fields $\xi$. Splitting the shift Lie variation into its
retained and normal parts and using $A_R=-n_R^*G n_R/2$ for its normal
complementary shift columns $n_R$ gives $TKv\equiv2\Pi_5 F$ modulo metric
Lie variations, with the projector here transported to physical components.
For a compact scalar test $f$ put $Z_f=(1-\Pi_5)\nabla^2(fx)$, so
$\widehat Z_f=b_f C_\perp$, $b_f=\delta(rf'-f)/(2r^2)$. The Bianchi
identity gives $G(\nabla^2(fx),F)=0$. The flat Hessian is also DeWitt
orthogonal to Lie variations under compact testing. Hence
$L_fKv=-G(Z_f,F)$. Combining this with
$\mathcal B(f,\chi)=-G(Z_f,Z_\chi)/2$ gives
$$
 \int (rf'-f)\Lambda\,dr=0,\qquad
 \Lambda=\frac{\delta}{2}(g b_\chi-2t),\qquad
 t=G_\delta(C_\perp,\widehat F).
 \tag{7}
$$
Integration against compact $f$ gives $(r\Lambda)'+\Lambda=0$.
Consequently $r^2\Lambda$ is constant, and $r^2\delta=\epsilon$ makes
$d_z=g b_\chi-2t$ constant on the connected shell. In normalized components
$\widehat Z_\chi=2(t/g)C_\perp+(d_z/g)C_\perp$. The first summand is
twice the projection of $\widehat F$ onto the sixth orthogonal direction.
Since $TKL^*\chi\equiv-Z_\chi$, the restored tensor $TK(v-L^*\chi)$
is congruent modulo Lie variations to $Sz+(\epsilon d_z/4)z_0$.
Applying (4) proves (6), with $c_z=-\epsilon d_z/4$. Only the
divergence identity for the full Einstein variation of $z$ entered this
argument. It applies afresh to each restored $Sz$.

## Iteration and the compact adjoint identity

Construct $z_{j+1}=Sz_j$, $w_j=w[z_j]$, $\ell_j(q)=\langle w_j,q\rangle$.
For each finite $j$ the tensor is smooth on the full shell: (4) is
differential, and (5) uses angular projections with smooth nonsingular
Gram matrices. The construction is local in radius and does not require
evaluating $D$ or any of the constants $c_z$. Linearity and (6) imply
$$
 w_j=\mathcal U^j w_0+\sum_{i<j}c_{ji}\mathcal U^i w_0,\qquad c_{ji}\in\mathbb R .
 \tag{8}
$$
Indeed $w_{j+1}=\mathcal U w_j+c_{z_j}w_0$. This yields a triangular
change of witnesses with unit diagonal. Its constants are common to the
whole connected interval, so it preserves the span of each initial
segment of functionals there.

For any smooth retained covector $v$ on the full shell and any $q\in E_1(J)$,
both $q$ and $\alpha[q]$ are compact. Write $\chi=DLKv$. Formal adjoints on
compact tests give
$$
 \begin{aligned}
 \langle v,\mathcal E q\rangle
 &=\langle HKv,q\rangle+\langle LKv,\alpha[q]\rangle\\
 &=\langle HKv,q\rangle+\langle\chi,\mathcal B\alpha[q]\rangle
 =\langle\mathcal U v,q\rangle .
 \end{aligned}
 \tag{9}
$$
In the second line $\mathcal B\chi=LKv$ and $\mathcal B\alpha[q]=-LKHq$.
Compact support of $\alpha[q]$ removes the boundary term when moving
$\mathcal B$; $q$ removes the remaining boundary terms. No endpoint
trace of $v$ is needed. Equations (6) and (9), with $\mu(q)=0$, now give
$$
 \ell_{j+1}(q)=\ell_j(\mathcal E q)\qquad(q\in E_1(J),\ j\ge0).
 \tag{10}
$$
For $q\in E_j(J)$, (3) puts $\mathcal E^i q$ in $E_1(J)$ for $0\le i<j$
and $\mathcal E^j q$ in $\mathcal Q_c(J)$. Repeated application of (10)
therefore gives
$$
 \ell_j(q)=\mu(\mathcal E^j q)\quad(q\in E_j(J)),\qquad
 E_n(J)=\{q\in\mathcal Q_c(J):\ell_0(q)=\cdots=\ell_{n-1}(q)=0\}.
 \tag{11}
$$
Each pairing exists on all of $\mathcal Q_c(J)$. Equation (11) identifies
it with the ordered compact lapse test on the domain supplied by (3).

## A necessary and sufficient criterion for finite stabilization

Write the free compact profiles as $u,X\in C_c^\infty(J)$ and put
$$
 q(u,X)=\left(u,X,\frac{(aX)'-aX/r-\beta_\lambda u-\beta_X X}{\beta_V}\right),
 \qquad \beta_V>0 .
$$
They parametrize all of $\mathcal Q_c(J)$. For a smooth covector $v$ set
$$
 h_v=v_V/\beta_V,\qquad
 \rho[v]=\left(v_\lambda-\beta_\lambda h_v,
 v_X-(a/r+\beta_X)h_v-a h_v'\right),\qquad \rho_i=\rho[w_i].
 \tag{12}
$$
Integration by parts moves the derivative off $(aX)'$ and yields
$\langle v,q(u,X)\rangle=\int_J\rho[v]\cdot(u,X)\,dr$.

**Finite closure theorem.** Fix an integer $m\ge1$. Then
$E_{m+1}(J)=E_m(J)$ if and only if there are real constants
$d_0,\ldots,d_{m-1}$ such that
$$
 \rho_m(r)=\sum_{i=0}^{m-1}d_i\rho_i(r)\qquad\hbox{for every }r\in J .
 \tag{13}
$$
One set of constants must work for both components. If (13) holds, then
$\mathcal E E_m(J)\subseteq E_m(J)$ and $E_\infty(J)=E_m(J)$. In particular
the all-orders space is infinite dimensional, with algebraic codimension
$\dim\operatorname{span}\{\ell_i|_{\mathcal Q_c(J)}:0\le i<m\}\le m$.

Indeed (13) gives the same relation among the functionals by (12), hence
$\ell_m=0$ on $E_m(J)$. Conversely, if the two successive spaces coincide,
$\ell_m$ vanishes on the kernel of $q\mapsto(\ell_0(q),\ldots,\ell_{m-1}(q))$.
It factors through that map's image in $\mathbb R^m$. Extending the induced
linear functional from this image to $\mathbb R^m$ gives constants $d_i$.
Testing $u$ and $X$ independently in (12) yields (13) on $J$. Equivalently,
the remainder $v=w_m-\sum_{i<m}d_iw_i$ lies in the formal image of $L^*$
on $J$: solve $\chi'-\chi/r=2h_v$ there with unrestricted scalar
potential, as in the compact-source derivation.

For invariance take $q\in E_m(J)\subseteq E_1(J)$. The support implication
makes $\mathcal E q$ compact and constrained. For $0\le i<m$,
$\ell_i(\mathcal E q)=\ell_{i+1}(q)=0$, using (13) for the last equality
at $i=m-1$. Equation (11) gives $\mathcal E q\in E_m(J)$, so all iterates
stay in this space and satisfy the ordered tests. This proves stabilization
at every later stage. The two free compact profiles make $\mathcal Q_c(J)$
infinite dimensional, which gives the stated dimension conclusion.

## Outstanding identity and scope

On any $J$ containing $r_0=3/2$ the [accepted second-condition certificate](../oblate-compact-second-condition-pass-2026-11-28/README.md)
already gives independence of the first two functionals. The first
possible closure identity there is $\rho_2=d_0\rho_0+d_1\rho_1$.
The nonzero Wronskian of their first components at $r_0$ means that the
value and first derivative of the proposed first-component identity would
determine the two candidate constants uniquely. Certification still requires
both component identities throughout $J$. The six angular columns have
radially varying coefficients and give no finite dimension bound on the
sequence of residual functions. This report leaves (13) untested at every
stage.

Closure on one interval would supply nonzero all-orders formal data
supported there. Closure on $(1,2)$ would also establish finite codimension
for the full compact constrained space. Finite stabilization is sufficient
for nontriviality of the intersection. If every stage cuts further, the
intersection could still contain nonzero data or could be zero.
The invariance in the theorem concerns the configuration acceleration
$\mathcal E$. In the zero initial momentum branch it supplies compact
coefficients at every order of the formal Hamiltonian time jet. Convergence
of those jets, existence of an invariant common domain for the original
generators, and well-posed Hamiltonian evolution remain separate obligations.
