# Explicit shift-adjoint traces on the fixed oblate shell

**Independently reviewed analytic derivation.** This note concerns the original metric-coefficient Galerkin action at the static oblate background. It makes the shift Green form in the [domain compatibility preparation](../oblate-linearized-domain-compatibility-preparation-2026-11-28/README.md) explicit in spatial coefficient coordinates. It supplies the annihilator of unrestricted retained shift endpoint values. It does not establish preservation of these traces by the Hamiltonian flow or a common generator domain. No scientific checker was run.

## Setting and canonical tensor

Use $I=[1,2]$, $\epsilon=1/100$, $d=1-x^2$, and
$$
\sigma=\lambda\,dr^2+\gamma_{AB}dy^A dy^B,\qquad
\lambda=\frac{\Sigma}{\rho},\quad
\gamma=\operatorname{diag}(\Sigma/d,\rho d),\quad
\Sigma=r^2+\epsilon x^2,\quad\rho=r^2+\epsilon.
$$
The spatial coefficient $V$ and the background shift vanish. Take smooth real coefficient profiles with retained scalar degrees $0\leq\ell<N$ and both vector polarizations at $1\leq\ell<N$, for fixed $N\geq3$. Statements in a signed complex basis are their Hermitian versions.

To distinguish the Gram matrix from the angular shift, write
$$
\mathsf W=T^*GT,\qquad c=\mathsf W^{-1}p,\qquad
P_p=Tc,\qquad K=2\mathsf W^{-1}.
$$
Here $G$ is the normalized DeWitt pairing with angular factor $1/(4\pi)$, integrated also in $r$ when it appears below. The [uniform spatial Gram proof](../oblate-spatial-gram-regularity-2026-11-28/README.md) makes this conversion valid for arbitrary canonical coefficient momenta at this fixed background throughout the shell. In particular $c$ is a dual coefficient vector, not the original coordinate momentum components.

At $V=0$, the actual coefficient embedding is
$$
(Tc)_{rr}=c_\lambda,\qquad
(Tc)_{rA}=\gamma_{AB}c_V^B,\qquad
(Tc)_{AB}=c_X q_{AB}+c_{C,AB},
$$
where $q=\operatorname{diag}(1/d,d)$ and $c_C$ is tracefree with respect to $q$.

Let $s=(b,\omega)$ be a retained shift descriptor, with $\omega$ denoting the temporal angular coefficient called $W$ in the canonical source. Its actual spatial vector and covector components are
$$
v_s=(b/\lambda)\partial_r+\omega^A\partial_A,\qquad
(v_s)_r=b,\qquad(v_s)_A=\gamma_{AB}\omega^B.
$$
The following calculation is for the full retained descriptor space, with independently free endpoint values of both $b$ and $\omega$. Restricting descriptors to their background kernel or imposing endpoint values would change the annihilator.

## Green form and cancellation of the radial component

For a smooth covariant symmetric tensor $P$, set
$$
M^{ij}(P)=P^{ij}-\sigma^{ij}\operatorname{tr}_\sigma P,
\qquad \vartheta(P)=\gamma^{AB}P_{AB}.
$$
Metric compatibility and symmetry give
$$
G(P,\mathcal L_v\sigma)
=-\frac1{2\pi}\int_{I\times S^2}v_j\nabla_iM^{ij}(P)\,dV
+\frac1{2\pi}\int_{\partial I\times S^2}n_iM^{ij}(P)v_j\,dA.
$$
This is the first-order shift integration by parts. Radial derivatives in $J_s$ are included; only endpoint values of $s$, not its derivatives, occur in this Green form. For $P=P_p$, the left side equals $\langle p,J_s\rangle$ because the retained DeWitt projector can be removed against a retained tensor.

At an endpoint, $n_r\,dA=\pm\Sigma\,dx\,d\phi$, with plus at the outer endpoint. Since the background metric is block diagonal,
$$
M^{rr}=\frac{P_{rr}}{\lambda^2}
-\frac1\lambda\left(\frac{P_{rr}}\lambda+\vartheta(P)\right)
=-\frac{\vartheta(P)}\lambda,
\qquad
M^{rA}=\frac1\lambda\gamma^{AB}P_{rB}.
$$
Thus the complete endpoint density reduces to
$$
n_iM^{ij}v_j\,dA
=\pm\rho\bigl[-b\,\vartheta(P)+P_{rB}\omega^B\bigr]dx\,d\phi.
$$
In particular $P_{rr}$ cancels; no condition on its endpoint value follows from this Green form. Including both oriented endpoints, its boundary term is
$$
\mathfrak b_J(P,s)
=\frac1{2\pi}\left[
\rho\int_{S^2}\bigl(-b\,\vartheta(P)+P_{rB}\omega^B\bigr)dx\,d\phi
\right]_{r=1}^{r=2}.
$$
The measure inside these integrals is $dx\,d\phi$. All oblate factors have already been included; there is no additional $\Sigma$, area density, or radial measure to insert.

## Necessary and sufficient finite endpoint traces

At each endpoint separately, the shift boundary form vanishes for every retained $b,\omega$ if and only if
$$
c_V=0,\qquad
\int_{S^2}Y_{\ell m}\,\vartheta(Tc)\,dx\,d\phi=0
\quad(0\leq\ell<N)
$$
in a real scalar basis (use $\overline{Y_{\ell m}}$ in a complex basis).

To prove necessity, first set $b=0$. Since $P_{rB}=\gamma_{BC}c_V^C$ and $c_V$ belongs to the same retained vector space as $\omega$, the allowed choice $\omega=c_V$ gives
$$
\int_{S^2}\gamma_{BC}c_V^B c_V^C\,dx\,d\phi=0.
$$
The angular metric is positive definite, so $c_V=0$. This uses positivity of the mixed angular block, not positivity of the indefinite DeWitt form. Setting $\omega=0$ and varying every scalar harmonic gives exactly the displayed moments. Conversely these two conditions kill both summands. Endpoint values may be varied independently using smooth radial extensions, so cancellation between the two ends cannot weaken either endpoint condition.

The scalar trace is explicitly
$$
\vartheta(Tc)=a_r(x)c_X+\gamma^{AB}c_{C,AB},\qquad
a_r(x)=\frac1\Sigma+\frac1\rho>0.
$$
Let $\Pi_L$ denote the round scalar projection onto degrees at most $L=N-1$, and define $H_r u=\Pi_L(a_r u)$ on that finite scalar space. For every nonzero real retained $u$,
$$
\int uH_ru\,dx\,d\phi=\int a_r u^2\,dx\,d\phi>0.
$$
Thus $H_r$ is invertible, and the scalar moments are equivalently
$$
c_X=-H_r^{-1}\Pi_L(\gamma^{AB}c_{C,AB}).
$$
Consequently the trace annihilator is parameterized by arbitrary $c_\lambda$ and $c_C$, with $c_V=0$ and $c_X$ determined by this equation. It imposes $2(N^2-1)+N^2=3N^2-2$ independent real conditions on arbitrary endpoint momenta. Its dimension is $3N^2-8$ within the $6N^2-10$ spatial coefficient traces: respectively $19$ at $N=3$ and $40$ at $N=4$. These are dimensions of an unconstrained endpoint Green-form annihilator, not ranks of Dirac constraints or numbers of physical boundary states. Restricting to bulk-constrained data can change the independence question.

## Relation to the remaining domain problem

The lapse Green identity uses area moments of a metric variation $Th$. The moments above have the same angular trace expression but act on the momentum-dual tensor $P_p$. They are conditions on different canonical arguments. As a limited kinematic check, $TKp=2P_p$ shows that these momentum traces eliminate the area-moment and mixed-component traces of the pure kinetic metric velocity. The full velocity also contains $TJ[s]$; after complement elimination it contains the $J_RA_R^{-1}J_R^*$ contribution and the null shifts. Those terms have not been shown to preserve the metric traces.

Likewise, preservation of the momentum traces requires evaluating them on $\dot p=-V''q-L^*\delta a$ with bulk-compatible shift and lapse choices. This note does not establish fixed-deformation invertibility of $A_R$, a coefficient expansion of the $V''$ boundary concomitant, an invariant operator domain, or a physical null-boundary variational principle. The full non-null shift secondary still includes $A(s,s_1)$ in addition to $J_s^*p$. Nothing here identifies the original coefficient action with a reduction-first regulator or supplies a final constraint or degree-of-freedom count.

The source pins and review status are recorded in [provenance.json](provenance.json).
