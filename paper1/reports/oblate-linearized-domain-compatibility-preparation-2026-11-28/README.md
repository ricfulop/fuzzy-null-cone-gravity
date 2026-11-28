# Oblate linearized domain compatibility

**Analytical preparation, unexecuted.**  This note advances the
common-domain gate for the original Paper I coefficient action at the
fixed static oblate background.  It keeps the compact-test canonical
identities separate from endpoint Green forms and records the extra
trace data that would be needed to use the original generators on a
shared radial shell.

The background is

$$
\sigma_\epsilon
=\frac{\Sigma}{\rho}dr^2+\frac{\Sigma}{1-x^2}dx^2
  +\rho(1-x^2)d\phi^2,\qquad
\rho=r^2+\epsilon,\qquad
\Sigma=r^2+\epsilon x^2,
$$

with $a=h_{tt}=-1$, $b=h_{tr}=0$, $W=A_t=0$, vanishing spatial
momentum, and $\Lambda=0$.  The canonical definitions are those of
`paper1/sections/canonical_oblate.tex` at source
`cae4d6104c1d7e3b65693331787a2c3d75eae674`: the ADM variables are

$$
\alpha^2=-h_{tt}+h_{tr}^2/\lambda,\qquad
\beta^r=h_{tr}/\lambda,\qquad
\beta^A=A_t^A-\beta^rA_r^A .
$$

All formulas below are linearized at this static point unless explicitly
labelled otherwise.  Smooth compactly supported radial tests remain the
baseline.  Endpoint statements are candidate trace restrictions on a
fixed positive-radius shell $I=[r_-,r_+]$; none is yet a physical null
boundary condition or an invariant Hamiltonian domain.

## Compact-test operators to extend

Let $T$ send retained spatial coefficient variations to covariant
spatial tensors and let $G$ be the integrated DeWitt form

$$
G(U,V)=\frac1{4\pi}\int_I dr\int dx\,d\phi\,\sqrt{\sigma}
       (U_{ij}V^{ij}-\operatorname{tr}U\,\operatorname{tr}V).
$$

Let

$$
W=T^*GT,\qquad K=2W^{-1},\qquad
P_p=TW^{-1}p=\frac12TKp .
$$

The tensor $P_p$ is the DeWitt-dual representative of a coefficient
momentum $p$.  Boundary pairings of shift generators must be written
as

$$
\langle p,J_s\rangle=G(P_p,\mathcal L_{v_s}\sigma),
$$

not with an arbitrary spatial tensor in place of $P_p$.

For a retained lapse descriptor $f$ and shift descriptor
$s=(b,W)$, set

$$
v_s=(b/\lambda)\partial_r+W^A\partial_A,\qquad
TJ_s=\Pi\mathcal L_{v_s}\sigma,\qquad
L_fh=\frac12G(\nabla^2f,Th).
$$

Here $\Pi$ is the $G$-orthogonal projector onto the retained spatial
tangent.  The shift Hessian is

$$
A(s,t)=-\frac12G(n_s,n_t),\qquad
n_s=(1-\Pi)\mathcal L_{v_s}\sigma .
$$

The normal response $n_s$ is algebraic in the radial profiles because
the $\partial_rb$ and $\partial_rW$ pieces of $\mathcal L_{v_s}\sigma$
are retained tangents.  The tangent vector $J_s$ still contains those
radial derivatives, so its adjoint $J_s^*$ is a genuine radial
integration-by-parts operation.

At the fixed static background, split shift coordinates into a
nondegenerate complement $s_R$ and kernel coordinates $u^k$.  The
compact-test quadratic Hamiltonian has the form

$$
H_2=\frac12\langle p,Kp\rangle+\langle p,J[s]\rangle
    +\frac12A(s,s)+\frac12\langle q,V''q\rangle
    +\langle\delta a,Lq\rangle .
$$

The kernel of $A$ has zero cross block with the complement, so the
secondary equation in the complement gives

$$
s_R=-A_R^{-1}J_R^*p .
$$

On substituting this algebraic solution,

$$
K_{\rm eff}=K-J_RA_R^{-1}J_R^*
$$

and the reduced linearized equations are

$$
\dot q=K_{\rm eff}p+J_ku^k,\qquad
\dot p=-V''q-L^*\delta a,\qquad
\mathcal T_f(p)=L_fK_{\rm eff}p.
$$

At $\epsilon=1/100$ the raw Green formulas for $L$ and for a chosen
tensor $P$ paired with $\mathcal L_v\sigma$ require only the oblate
metric.  Turning the latter into the canonical shift map for arbitrary
coefficient momenta also requires invertibility of the spatial Gram
matrix $W=T^*GT$, because $P_p=TW^{-1}p$ and the retained projector
both use that inverse.  Any endpoint calculation involving
$K_{\rm eff}$ must further carry its own certificate that the chosen
complement block $A_R$ is invertible at that deformation.  The previous
exact theorems supply sufficiently small nonzero oblateness for the
relevant angular blocks, but no numerical threshold containing
$1/100$.

The reduced lapse chain also uses

$$
L_fK_{\rm eff}L_g^*=-\frac12G(Z_f,Z_g).
$$

The last displayed identity used the compact flat identity
$G(\nabla^2f,\nabla^2g)=0$.  The endpoint checker has now verified, for
one retained quadrupole on $I=[1,2]$ at $\epsilon=1/100$, the two
boundary defects that obstruct applying this identity to unrestricted
Dirichlet lapse profiles.  It has not checked $J,J^*$, $V''$, or the
composite $K_{\rm eff}L^*$ on an endpoint domain.

## Green forms and trace choices

The table separates the original differential operator from the
currently known or still-to-be-expanded boundary concomitant.

| map | compact-test identity | Green boundary form on $\partial I$ | candidate trace restriction | preservation condition |
|---|---|---|---|---|
| Lapse secondary $L$ | $\delta C_a[f]=L_fh$ | The scalar-curvature form $(8\pi)^{-1}\int_{\partial I\times S^2} n_i(f\nabla_jP^{ij}(U)-P^{ij}(U)\nabla_jf)dA$, where $P^{ij}(U)=U^{ij}-\sigma^{ij}\operatorname{tr}U$.  For $f=0$ at the endpoints it reduces to $(8\pi)^{-1}[\rho\int(\partial_rf)\gamma^{AB}U_{AB}\,dx\,d\phi]_{r_-}^{r_+}$. | Either use compact/clamped lapse profiles, or restrict to Dirichlet lapses $f=0$ and require the retained endpoint moments of $\gamma^{AB}U_{AB}$ to vanish for every spatial variation $U=Th$ in the metric domain. | If the area-moment trace $A_\ell(q)=0$ is imposed, the flow must also satisfy $D A_\ell(q)[\dot q]=0$ with $\dot q=K_{\rm eff}p$ plus any surviving null-shift coordinate velocities $J_ku^k$. |
| Lapse adjoint $L^*$ | $L^*$ is the Hessian test covector in the compact DeWitt pairing. | Same form as $L$, now read as the defect between the strong scalar-curvature operator and its formal adjoint. | For Dirichlet lapses $f=0$, a domain can put the area-moment trace condition on $h$; a stronger alternative sets both $f$ and $\partial_rf$ to zero.  The $H^1_0\to H^{-1}$ reduced form does not by itself define the strong Hessian. | The metric velocity $K_{\rm eff}L^*f$ must obey every metric trace condition used before the next $L$ operation.  The $J^*$ endpoint conditions apply separately to each momentum covector argument through the $\Sigma$-weighted shift-flux traces below. |
| Shift map $J$ | $TJ_s=\Pi\mathcal L_{v_s}\sigma$ and $G(P_p,\Pi\mathcal L_{v_s}\sigma)=G(P_p,\mathcal L_{v_s}\sigma)$. | With $M^{ij}(P_p)=P_p^{ij}-\sigma^{ij}\operatorname{tr}P_p$, $$G(P_p,\mathcal L_v\sigma)=-\frac1{2\pi}\int_I v_j\nabla_iM^{ij}(P_p)\,dV+\frac1{2\pi}\int_{\partial I\times S^2}n_iM^{ij}(P_p)v_j\,dA.$$ On the static oblate endpoint, $n_iM^{ij}v_j\,dA=\pm\Sigma(M^{rr}b+M^{rA}\gamma_{AB}W^B)dx\,d\phi$. | The simplest domain sets the radial and angular shift descriptors to zero at both endpoints.  If endpoint shifts are free, the retained moments, under $dx\,d\phi$, of $\Sigma M^{rr}(P_p)$ and $\Sigma M^{rA}(P_p)\gamma_{AB}$ conjugate to $b$ and $W^B$ must vanish for the DeWitt-dual momenta $P_p$. | Any imposed momentum-flux trace $B_s(p)=0$ must satisfy $D B_s(p)[\dot p]=0$, where $\dot p=-V''q-L^*\delta a$ at this fixed quadratic Hamiltonian. |
| Shift adjoint $J^*$ | $J_s^*p$ is the momentum-dependent part of the linearized shift secondary smeared with $s$; for a non-null shift row the full linearized secondary is $J_s^*p+A(s,s_1)$, while for a null shift $k$ it reduces to $J_k^*p$. | The first-order differential map $J$ has the same boundary concomitant after radial integration by parts: endpoint values of the shift descriptor pair with $P_p$, with no endpoint derivatives of the descriptor. | Dirichlet shift descriptors give a clean adjoint for arbitrary smooth momenta.  Free endpoint descriptors require momentum flux constraints. | The flux constraints are not known to be preserved on the reduced linearized constraint surface.  A violation for an arbitrary off-constraint $p$ would be only kinematic non-invariance. |
| Unit-lapse curvature Hessian $V''$ | $V''J_k=0$ for background-null shift sections $k$ in the compact-test linearization, by flat spatial diffeomorphism invariance. | Here $V''$ is the coefficient-covector-valued formal bulk Hessian of the actual normalized curvature Hamiltonian $V=-(4\pi)^{-1}\int\sqrt\sigma R$.  For coefficient variations $u,v$ with tensors $U=Tu$, $\widetilde V=Tv$, let $\Theta_V=-(4\pi)^{-1}\Theta_{\rm EH}$ be the full boundary one-form from varying the density, normal, connection and inverse metric.  The Green form has the ordering $$\langle u,V''v\rangle-\langle v,V''u\rangle=\int_{\partial I}(\delta_U\Theta_V[\widetilde V]-\delta_{\widetilde V}\Theta_V[U]).$$ The boundary-completed second variation would be symmetric; this row concerns only the bulk formal adjoint. | Compact or clamped metric variations kill this form.  The previously checked endpoint area moment kills only the lapse Green form and is not enough for this higher-order concomitant. | Clamped metric traces must be preserved by $\dot q=K_{\rm eff}p+J_ku^k$.  Their first derivatives add endpoint conditions on $p$ and on null-shift coordinates $u^k$. |
| Reduced composition $K_{\rm eff}L^*$ | Compactly, $L_fK_{\rm eff}L_g^*=-G(Z_f,Z_g)/2$. | $K$ and $A_R^{-1}$ are algebraic at the fixed complement, but $J_R^*$ and the two $L$ legs contribute the boundary forms above.  The compact cancellation of $G(\nabla^2f,\nabla^2g)$ also has the mean-curvature boundary term $-(4\pi)^{-1}\int H\partial_nf\,\partial_ng\,dA$ for Dirichlet $f,g$. | Use compact lapse profiles, or impose value-and-slope conditions strong enough to kill both the original lapse form and the two-Hessian form, plus whichever shift-adjoint traces are needed by $J_R^*$. | A nondegenerate reduced weak form on $H^1_0$ is only a form extension until these strong traces are shown to be compatible with $K_{\rm eff}$ and $J_R^*$. |

The $J$ boundary expression uses the covector component of the shift.
At the diagonal oblate background, $v_r=b$ and $v_A=\gamma_{AB}W^B$,
which is why the endpoint density contains the area factor
$n_r dA=\pm\Sigma\,dx\,d\phi$ rather than the lapse scalar factor
$n^r dA=\pm\rho\,dx\,d\phi$.

The displayed $V''$ line is exact as a variational formula, but not yet
a coefficient-expanded endpoint identity.  The expansion is unavoidable
before deciding whether any natural trace condition weaker than
clamping is invariant under the retained Hamiltonian flow.

## Candidate endpoint domain

A conservative smooth shell domain that cancels every boundary form in
the table is

$$
f=\partial_rf=0,\qquad b=0,\qquad W=0,\qquad
q_1=\partial_rq_1=0
\quad\text{at }r=r_\pm ,
$$

with dual momentum traces chosen so that the right-hand sides of
$\dot q=K_{\rm eff}p+J_ku^k$ obey the same value and derivative
conditions.  This domain is likely too small for physical boundary
data, but these traces cancel the individual Green forms on a fixed
shell.  A composed domain also has to ensure that the eliminated
coordinate

$$
s_R[p]=-A_R^{-1}J_R^*p
$$

and all intermediate images produced by $K_{\rm eff}$ obey the chosen
$J/J^*$ endpoint traces.

A less restrictive lapse-motivated domain would keep Dirichlet lapse
values but require only the retained endpoint area moments

$$
\int_{S^2} Y_{\ell m}\gamma^{AB}\delta\sigma_{AB}\,dx\,d\phi=0
\quad(\ell<N)
$$

at $r_\pm$.  The analytic Green identity gives this condition for every
retained harmonic; the verified lapse endpoint checker supports its
selected $m=0$, $\ell=2$ instance for the original scalar-curvature
Green form.  It is not closed under Hamiltonian evolution unless the
corresponding moments of $\gamma^{AB}\dot\sigma_{AB}$ also vanish.
Since $\dot\sigma$ is
obtained from $K_{\rm eff}p$ and the remaining null-shift velocities,
this is a new endpoint restriction on momenta and null-shift
coordinates, not an automatic consequence of the compact-test
constraints.

Therefore the common-domain problem becomes a trace-preservation
problem.  For a set of endpoint traces

$$
\mathcal B_q(q)=0,\qquad \mathcal B_p(p)=0
$$

one must check

$$
\mathcal B_q(K_{\rm eff}p+J_ku^k)=0,\qquad
\mathcal B_p(-V''q-L^*\delta a)=0
$$

on the linearized constraint surface, after the nondegenerate shift
complement has been eliminated.  There are no additional algebraic
$\dot p$ terms in the fixed quadratic Hamiltonian displayed above;
moving to a nonlinear neighborhood would require rederiving this
block structure on a specified differentiable function-space domain.
Failure for arbitrary off-constraint data only shows kinematic
non-invariance of the proposed trace space.  A genuine obstruction
needs admissible data satisfying the linearized constraints and all
endpoint traces for which no retained shift coordinate $u^k$ and lapse
perturbation $\delta a$ preserve the traces.

## Smallest useful next calculation

The next checker should stay on the fixed $N=3$, axisymmetric $m=0$,
$\epsilon=1/100$, $I=[1,2]$ shell and test the remaining original
endpoint maps before any final Dirac language is introduced.  The
axisymmetric probe sees the $n_zK_z$ background-null descriptor.  The
$n_xK_z$ and $n_yK_z$ descriptors sit in $m=\pm1$ sectors and require
a subsequent all-magnetic extension.

1. **Shift Green identity.** Build an arbitrary retained spatial
   tensor $P=Tc$ directly and build a retained shift descriptor
   $v=(b/\lambda)\partial_r+W^A\partial_A$.  Verify directly that
   $G(P,\mathcal L_v\sigma)$ minus the bulk momentum-constraint
   pairing is the divergence of the radial and angular fluxes, and
   that the radial endpoint flux is
   $n_iM^{ij}(P)v_j\,dA$ with the common $1/(2\pi)$ normalization.
   Positive controls should leave $b$ or $W$ nonzero at one endpoint;
   zero controls should impose endpoint Dirichlet shifts.  The same
   checker can assign $p=Wc$ for the displayed $P=Tc$, but arbitrary
   canonical momenta require a separate certificate that the spatial
   Gram matrix $W$ is invertible on the shell.
2. **Curvature-potential diffeomorphism identity.** For the
   axisymmetric $N=3$ non-rotation kernel descriptor $n_zK_z$, expand the
   bilinear concomitant of the unit-lapse spatial curvature potential
   on $(U,\mathcal L_v\sigma)$.  Compactly the volume term is
   zero; the checker should prove which endpoint flux remains when
   $v$ or $U$ has a nonzero endpoint trace.
3. **Trace preservation.** Encode the endpoint area-moment trace and
   the shift-flux trace, then compute their first Hamiltonian
   derivatives using the compact-test linearized equations.  The
   pass/fail object should distinguish a purely kinematic failure from
   a counterexample on data satisfying $Lh=0$, $J_k^*p=0$,
   $\mathcal T(p)=0$, the endpoint traces, and all bulk consistency
   equations required on the chosen realization. For those same data,
   first show that at least one choice of the remaining shift coordinates
   $u^k$ and lapse perturbation $\delta a$ satisfies all bulk consistency
   equations, including $\dot{\mathcal T}_f=-L_fK_{\rm eff}(V''q+L^*\delta a)=0$.
   Then show that every such choice violates at least one required
   endpoint trace-preservation condition.

Completion criteria for this preparation are intentionally modest:
export exact Green flux identities, sign/factor controls, and a table
of which candidate traces cancel which endpoint terms.  A follow-up
would then search for admissible trace-preservation counterexamples or
prove invariance of a chosen trace domain.  Neither calculation would
by itself prove a common physical null-boundary theory, stabilize the
nonlinear oblate constraint stratum, or classify the final constraints.

## Relation to the c925 local obstruction

The accepted direct-state certificate and Noether linkage prove that
one specified $N=3$ mixed spacetime tangent is a solution of the
retained linearized Euler equations but cannot be the tangent of a
$C^2$ exact retained bulk family on a common spacetime neighborhood.
That is a failure of linearization stability for the retained Euler
presentation.

It does not prove that the intrinsic exact-solution set is singular:
a redundant equation such as $x^2=0$ has a smooth zero set and an
enlarged linearization.  It also does not choose endpoint trace spaces.
The common-domain gate asks a different question: whether the original
canonical generators, their adjoints, and the Hamiltonian vector field
can be placed on one radial function space whose traces are preserved.

## Provenance

No scientific checker was imported or executed, no experiment was
launched, and no prior report, manuscript, GOAL, or verification source
was edited for this preparation.  The accompanying
`provenance.json` records the exact source commit and the hashes of
the owning definitions and reports read for this note.
