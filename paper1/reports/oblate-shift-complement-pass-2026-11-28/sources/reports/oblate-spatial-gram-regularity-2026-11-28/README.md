# Uniform spatial Legendre regularity on the fixed oblate shell

This is an analytic result for the original metric-coefficient Galerkin action. It supplies the spatial Gram inverse required by the [domain compatibility note](../oblate-linearized-domain-compatibility-preparation-2026-11-28/README.md), at $\epsilon=1/100$ on $1\le r\le2$. It does not supply the separate shift-complement inverse or a common boundary domain. No new symbolic or numerical checker was executed.

## Statement and normalization

At the static spacetime-flat oblate background, $\alpha=1$, $\beta=0$, $V=0$, and
$$
\sigma_\epsilon=\operatorname{diag}(\Sigma/\rho,\Sigma/d,\rho d),\qquad
\rho=r^2+\epsilon,\quad\Sigma=r^2+\epsilon x^2,\quad d=1-x^2.
$$
Let $T_\epsilon$ map the actual spatial coefficient variations $(\delta\lambda,\delta V,\delta X,\delta C)$ to $\delta\sigma$. Use the normalized angular DeWitt form
$$
G_\epsilon(U,V)=\frac1{4\pi}\int dx\,d\phi\,\Sigma
\bigl(\overline{U}_{ij}V^{ij}-\overline{\operatorname{tr}_{\sigma_\epsilon}U}\operatorname{tr}_{\sigma_\epsilon}V\bigr),
\qquad W_\epsilon=T_\epsilon^*G_\epsilon T_\epsilon.
$$
One can instead use real harmonics and the real symmetric form. Complex conjugation here merely expresses the real system in the signed complex basis. Overall positive action constants do not affect invertibility.

For any fixed retained cutoff $N\ge3$ with the original shared scalar cutoff for $\lambda$ and $X$, $W_\epsilon$ is invertible whenever $0\le\epsilon/r^2\le1/100$. In particular it is uniformly invertible throughout the stated shell. The explicit inverse bound below uses the positive **round tensor norm**, not an unnormalized Euclidean coefficient norm. The DeWitt form itself remains indefinite.

## Round retained space

Set $\sigma_0=dr^2+r^2q$, with $q=\operatorname{diag}(1/d,d)$. Its coefficient tangent is
$$
(T_0v)_{rr}=\delta\lambda,\qquad
(T_0v)_{rA}=r^2q_{AB}\delta V^B,\qquad
(T_0v)_{AB}=\delta X q_{AB}+\delta C_{AB}.
$$
Use the positive inner product
$$
(U,V)_0=\frac1{4\pi}\int dx\,d\phi\,r^2\,\overline{\widehat U}_{ij}\widehat V_{ij},
$$
where hats denote round orthonormal components. At each fixed $r$, let $S_0=\operatorname{im}T_0$ in this Hilbert space. The finite coefficient map $T_0$ is injective by the scalar/vector/tensor harmonic decomposition.

The round DeWitt operator is $D(U)=U-\operatorname{tr}(U)I$. It has eigenvalues $1$ on tracefree tensors and $-2$ on pure trace tensors. The space $S_0$ is invariant under $D$: its radial scalar and angular trace share the same scalar harmonic band, while its mixed vector and angular tracefree tensor pieces are tracefree. Thus $D_0=D|_{S_0}$ has $\|D_0^{-1}\|=1$ in the positive norm above. This step uses invariance; it does not assume that an arbitrary compression of an indefinite form is nondegenerate.

## Exact perturbation bound

Write $\delta=\epsilon/r^2$. In the round orthonormal frame,
$$
M=\sigma_0^{-1/2}\sigma_\epsilon\sigma_0^{-1/2}
=\operatorname{diag}\left(\frac{1+\delta x^2}{1+\delta},\,1+\delta x^2,\,1+\delta\right).
$$
Each eigenvalue lies in $[(1+\delta)^{-1},1+\delta]$. The density ratio is $s=\Sigma/r^2=1+\delta x^2$, so $1\le s\le1+\delta$.

The actual embedding also changes with the background. At $V=0$ it changes only the two $rA$ components, multiplying them relative to $T_0$ by $1+\delta x^2$ and $1+\delta$. Denote this diagonal map on symmetric tensors by $F_\epsilon$. Then
$$
\|F_\epsilon-I\|\le\delta,\qquad \|F_\epsilon\|\le1+\delta.
$$
To express the deformed contraction in the round frame, set
$$
L_\epsilon U=M^{-1/2}F_\epsilon(U)M^{-1/2}.
$$
All these maps act diagonally on matrix entries in this frame. Their entry factors lie between $(1+\delta)^{-1}$ and $(1+\delta)^2$. Consequently
$$
\|L_\epsilon-I\|\le\eta=(1+\delta)^2-1,\qquad
\|L_\epsilon\|\le1+\eta.
$$
These uniform chart estimates also bound the smooth tensors at the coordinate poles by continuity.

The pointwise operator representing the deformed Gram is $sL_\epsilon^*DL_\epsilon$. Since $\|D\|=2$,
$$
\|sL_\epsilon^*DL_\epsilon-D\|
\le 2\delta(1+\eta)^2+2\eta(2+\eta).
$$
For $\delta\le1/100$, $\eta\le201/10000<1/40$, and the right side is bounded by
$$
\frac{2}{100}\left(\frac{41}{40}\right)^2
+\frac{2}{40}\frac{81}{40}
=\frac{9781}{80000}<\frac18.
$$
Integration against the positive round measure and orthogonal compression to $S_0$ cannot increase the operator bound. Thus the operator $A_\epsilon$ representing $W_\epsilon$ on $S_0$ satisfies
$$
\|A_\epsilon-D_0\|<\frac18,
\qquad
\|A_\epsilon^{-1}\|\le\frac{8}{7}
$$
by the Neumann-series criterion. In coefficient coordinates this means
$$
\left\|\bigl(H_0^{-1/2}W_\epsilon H_0^{-1/2}\bigr)^{-1}\right\|\le\frac87,
\qquad H_0=T_0^*(\cdot,\cdot)_0T_0.
$$
The bound is uniform in $r$ on $[1,2]$ at $\epsilon=1/100$ and is independent of the retained cutoff. Along $0\le\epsilon/r^2\le1/100$, the real symmetric form therefore has the same inertia as the round form. At $N=3$ this is $(35,9)$ and at $N=4$ it is $(70,16)$, in agreement with the earlier spatial Hessian convention. These are unreduced kinetic signatures, not physical ghost or mode counts.

## What this removes and what remains

The angular coefficients and their integrals are analytic in $r$ on an open shell about $[1,2]$ with positive $r,\rho,\Sigma$. The uniform nondegeneracy makes the finite Gram inverse analytic there, after possibly shrinking the open shell. This justifies $P_p=TW^{-1}p$ and the retained DeWitt projector at this background, including arbitrary canonical coefficient momenta, subject to whichever radial spaces are subsequently chosen.

The proof supplies neither the inverse of the temporal shift block $A_R$ at the fixed deformation nor the validity of $K_{\rm eff}$ on a common operator domain. It does not establish boundary trace preservation, a nonlinear constraint stratum, a physical null-boundary action, final Dirac classification, or physical degrees of freedom. It also does not identify the original coefficient-Galerkin action with any reduction-first regulator.

The source and independent hand-review references are recorded in [provenance.json](provenance.json). This report uses analytic inequalities only; no scientific module was imported and no experiment was launched in preparing it.
