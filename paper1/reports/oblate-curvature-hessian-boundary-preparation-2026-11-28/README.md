# Curvature-Hessian boundary current on the oblate shell

**Analytical preparation, unexecuted.**  This note expands the
unit-lapse spatial-curvature Hessian row that was left implicit in the
linearized domain-compatibility table.  It works with the original
metric-coefficient Galerkin action and the static flat oblate spatial
metric at source `b3840d1c642bfa3b0ee36aaa78500ab338ca3ea5`.

Let

$$
V_{\rm curv}[\sigma]
=-\frac1{4\pi}\int_I dr\int dx\,d\phi\,\sqrt\sigma\,R[\sigma],
$$

with no spatial boundary term added.  If $T$ maps a retained
coefficient variation $u$ to the covariant tensor $U=Tu$, then
$V''v$ is a **coefficient covector**, while the boundary current below
is written for the two metric tensors $U=Tu$ and
$\widetilde V=Tv$.  This distinction matches the compact quadratic
Hamiltonian

$$
H_2=\frac12\langle p,Kp\rangle+\langle p,J[s]\rangle
    +\frac12A(s,s)+\frac12\langle q,V''q\rangle
    +\langle\delta a,Lq\rangle .
$$

The result cancels only one individual Green form.  It does not choose
a domain for the composed $K_{\rm eff}L^*$ operator, prove preservation
of traces by Hamiltonian flow, produce a bulk-compatible constrained
endpoint counterexample, add the still-separate fixed-deformation
$A_R$ certificate, or select a physical null-boundary action.

Only the first metric variations enter the antisymmetric current.  The
second derivative of the coefficient-to-metric embedding is symmetric
in the coefficient directions $u,v$, so its contribution cancels on
antisymmetrization, including in the surface variation.  In the formal
bulk Hessian it also multiplies the vanishing background Einstein
tensor.  This is a statement about the formal bulk Euler covector;
the surface one-form can survive at the flat background when endpoint
values are free.

## Einstein-Hilbert surface one-form and direct current

All indices below are raised with the fixed spatial background
$\sigma$.  On the oblate family

$$
\sigma=\frac{\Sigma}{\rho}dr^2+\frac{\Sigma}{1-x^2}dx^2
       +\rho(1-x^2)d\phi^2,\qquad
\rho=r^2+\epsilon,\qquad
\Sigma=r^2+\epsilon x^2,
$$

one has $\sqrt\sigma=\Sigma$.  Let $\nabla$ be the
Levi-Civita connection of $\sigma$ and write
${\rm tr}U=\sigma^{ij}U_{ij}$.  The first variation of the
unnormalized density is

$$
\delta\int \sqrt\sigma R[U]
=\int \sqrt\sigma\,(-{\cal G}^{ij}U_{ij})
 +\int_{\partial I\times S^2} n_i\theta^i_{\rm EH}[U]\,dA ,
$$

where, equivalently as a vector density on a coordinate shell,

$$
{\boldsymbol\theta}_{\rm EH}^{\,i}[U]
=\sqrt\sigma\,\theta_{\rm EH}^i[U],
\qquad
\theta_{\rm EH}^i[U]
=\nabla_jU^{ij}-\nabla^i{\rm tr}U .
$$

The normalized curvature potential has

$$
{\boldsymbol\Theta}_V^{\,i}[U]
=-\frac1{4\pi}{\boldsymbol\theta}_{\rm EH}^{\,i}[U].
$$

Using the densitized vector avoids separately varying the area element
and the unit normal.  On $I=[r_-,r_+]$ the divergence theorem gives the
oriented bracket

$$
\int_{\partial I\times S^2} n_i\Omega^i\,dA
=\left[\int_{S^2}{\boldsymbol\Omega}^{\,r}\,dx\,d\phi
  \right]_{r_-}^{r_+},
\qquad
{\boldsymbol\Omega}^{\,i}=\sqrt\sigma\,\Omega^i .
$$

Geometrically, $n^r=\pm\sqrt{\rho/\Sigma}$ and
$n_r\,dA=\pm\Sigma\,dx\,d\phi$; the plus sign is the outer endpoint and
the minus sign is the inner endpoint.

To fix a pointwise representative without relying on a chosen
Einstein-Hilbert symplectic potential, define

$$
u={\rm tr}U,\qquad v={\rm tr}\widetilde V,\qquad
a_j=\nabla^iU_{ij},\qquad b_j=\nabla^i\widetilde V_{ij}.
$$

One direct integration-by-parts current is

$$
\begin{aligned}
H^i(U,\widetilde V)=&
2(U^{ij}b_j-\widetilde V^{ij}a_j)
-(U^{jk}\nabla^i\widetilde V_{jk}
  -\widetilde V^{jk}\nabla^iU_{jk})\\
&-(U^{ij}\nabla_jv-\widetilde V^{ij}\nabla_ju)
-(u\,b^i-v\,a^i)
 +(u\nabla^iv-v\nabla^iu).
\end{aligned}\tag{1}
$$

On the flat oblate background,

$$
\begin{aligned}
2\,\delta G_{ij}[\widetilde V]
&=\nabla_i b_j+\nabla_j b_i-\nabla^2\widetilde V_{ij}
  -\nabla_i\nabla_j v\\
&\quad-\sigma_{ij}\left(\nabla^k b_k-\nabla^2v\right),
\end{aligned}
$$

and the same formula with $U,a,u$ replacing $\widetilde V,b,v$.
Taking the divergence of (1) cancels the first-derivative products and
gives the exact identity

$$
\nabla_iH^i
=2\left(U^{ij}\delta G_{ij}[\widetilde V]
        -\widetilde V^{ij}\delta G_{ij}[U]\right). \tag{2}
$$

At this vacuum background the compact bulk Hessian of
$V_{\rm curv}$ is

$$
\langle u,V''v\rangle_{\rm bulk}
=\frac1{4\pi}\int U^{ij}\delta G_{ij}[\widetilde V]\,dV.
$$

Thus (2) gives the antisymmetric formal-Hessian concomitant

$$
\boxed{
\langle u,V''v\rangle-\langle v,V''u\rangle
=\frac1{8\pi}
 \int_{\partial I\times S^2} n_iH^i(Tu,Tv)\,dA
}
$$

or, in endpoint coordinates,

$$
\langle u,V''v\rangle-\langle v,V''u\rangle
=\frac1{8\pi}
\left[\int_{S^2}\Sigma\,H^r(Tu,Tv)\,dx\,d\phi\right]_{r_-}^{r_+}.
\tag{3}
$$

## Relation to the variation-of-$\Theta$ form

For a covariant metric variation $U$, the connection variation is

$$
C^k{}_{ij}[U]=\delta_U\Gamma^k{}_{ij}
=\frac12\sigma^{k\ell}
  \left(\nabla_iU_{j\ell}+\nabla_jU_{i\ell}-\nabla_\ell U_{ij}\right).
$$

When the second metric direction $\widetilde V_{ij}$ is held fixed as a
covariant tensor, varying the background metric changes its raised
components and its trace by

$$
\delta_U\widetilde V^{ij}
=-U^i{}_a\widetilde V^{aj}-U^j{}_a\widetilde V^{ia},
\qquad
\delta_U({\rm tr}\widetilde V)=-U^{ab}\widetilde V_{ab},
\qquad
\delta_U\sqrt\sigma=\frac12\sqrt\sigma\,{\rm tr}U .
$$

Therefore

$$
\begin{aligned}
\delta_U{\boldsymbol\theta}_{\rm EH}^{\,i}[\widetilde V]
=\sqrt\sigma\Big[&
\frac12({\rm tr}U)
  \left(\nabla_j\widetilde V^{ij}
        -\nabla^i{\rm tr}\widetilde V\right)\\
&+\nabla_j(\delta_U\widetilde V^{ij})
  +C^i{}_{jk}[U]\widetilde V^{kj}
  +C^j{}_{jk}[U]\widetilde V^{ik}\\
&+U^{ia}\nabla_a{\rm tr}\widetilde V
  +\nabla^i(U^{ab}\widetilde V_{ab})\Big].
\end{aligned}\tag{4}
$$

The six terms in (4) are, respectively, the density variation, the
change in index raising, the two connection variations in the
divergence, the change in the inverse metric in
$\nabla^i{\rm tr}\widetilde V$, and the change of the scalar trace.

Antisymmetrizing this expression gives the domain table's formal
ordering

$$
\langle u,V''v\rangle-\langle v,V''u\rangle
=\int_{\partial I}
 \left(\delta_U\Theta_V[\widetilde V]
      -\delta_{\widetilde V}\Theta_V[U]\right).
$$

Writing

$$
S^{ij}=U^i{}_a\widetilde V^{aj}
      -\widetilde V^i{}_aU^{aj}=-S^{ji},
$$

the expanded formula (4) gives

$$
\frac{\delta_U{\boldsymbol\theta}_{\rm EH}^{\,i}[\widetilde V]
      -\delta_{\widetilde V}{\boldsymbol\theta}_{\rm EH}^{\,i}[U]}
     {\sqrt\sigma}
=-\frac12H^i+\nabla_jS^{ij}. \tag{5}
$$

Consequently

$$
{\boldsymbol\omega}_V^{\,i}
=-\frac1{4\pi}
 \left(\delta_U{\boldsymbol\theta}_{\rm EH}^{\,i}[\widetilde V]
      -\delta_{\widetilde V}{\boldsymbol\theta}_{\rm EH}^{\,i}[U]\right)
=\frac{\sqrt\sigma}{8\pi}H^i
 -\frac{\sqrt\sigma}{4\pi}\nabla_jS^{ij}.
$$

For the radial flux, $S^{rr}=0$ and
$\sqrt\sigma\nabla_jS^{rj}=\partial_A(\sqrt\sigma S^{rA})$ is an
angular divergence, so the superpotential has zero integral on each
closed endpoint sphere.  It should not, however, be mixed with $H^r$
in a pointwise radial-density check.  The boundary-completed second
variation of $V_{\rm curv}$ would add a surface term and be symmetric.
Here $V''$ means only the coefficient-covector-valued formal bulk
Hessian that appears in $\dot p=-V''q-L^*\delta a$.

## Endpoint traces that kill this form

Every summand in (1) contains either an undifferentiated metric
variation or the derivative of a product of the two variations.  Hence
the current (1), and hence the form (3), vanishes pointwise on an
endpoint sphere whenever both metric arguments have zero covariant
tensor value there:

$$
U_{ij}|_{S_\pm}=0,\qquad
\widetilde V_{ij}|_{S_\pm}=0 .
$$

Tangential derivatives vanish because the tensor traces vanish as
functions on the endpoint sphere, and normal derivatives only appear
multiplied by the other metric value.  No normal-derivative trace is
needed for this individual antisymmetric Green form, although the
stronger clamped condition $U=\nabla_nU=0$ also kills it and is useful
for the separate two-Hessian lapse flux.

In retained coefficient variables, the checkable sufficient version of
(3) is to set the endpoint values of all spatial metric coefficients
to zero:

$$
\delta\lambda=0,\qquad \delta V^A=0,\qquad
\delta X=0,\qquad \delta C_{AB}=0
\quad\text{at }r=r_\pm .
$$

The angular metric and the round metric are nondegenerate on the
sphere, so these coefficient traces imply $T\delta q=0$ as a covariant
tensor.  The lapse area-moment condition
$\Pi_{N-1}(\gamma^{AB}U_{AB})=0$ is much weaker: it kills the
Dirichlet lapse Green defect but leaves the $rr$, $rA$, and tracefree
angular endpoint values that enter (1).

A concrete tracefree angular fixture shows why that weakness matters
already at the individual boundary form.  Let

$$
U_{AB}=F(r)\,C_{{\rm axial},2,0\,AB},\qquad
\widetilde V_{AB}=G(r)\,C_{{\rm axial},2,0\,AB},
$$

with all $rr$ and $rA$ components zero.  The oblate angular metric is
diagonal, while the $m=0$ axial tracefree tensor is off-diagonal, so
$\gamma^{AB}U_{AB}=\gamma^{AB}\widetilde V_{AB}=0$ pointwise.  The
only radial current is nevertheless

$$
H^r
=-\lambda^{-1}(FG'-GF')\,
  C_{{\rm axial},2,0}^{AB}C_{{\rm axial},2,0\,AB},
\qquad \lambda=\Sigma/\rho. \tag{6}
$$

The last factor is the angular norm formed with $\gamma^{AB}$:
nonnegative pointwise and positive on an open subset, so its sphere
integral is positive.  Taking $F=(r-1)^2$ and $G=(r-1)^2(r-2)$ on the
shell $[1,2]$ leaves only the outer Wronskian, $FG'-GF'=1$, so the
oriented form (3) is strictly negative.  This is
an unconstrained test of one Green current; it is not a
bulk-compatible endpoint obstruction.  In this fixture
$U^i{}_a\widetilde V^{aj}$ is symmetric in
$U,\widetilde V$, so $S^{ij}=0$ and the $H^i$ and
variation-of-$\Theta$ representatives agree pointwise.

## Smallest coefficient check

A bounded symbolic checker for this row can stay at fixed
$N=3$, $m=0$, $\epsilon=1/100$, and $I=[1,2]$:

1. Construct the oblate Christoffels, a generic pair of retained
   covariant metric variations $U=Tu$ and $\widetilde V=Tv$, and the
   full direct current (1).
2. Independently construct the coordinate-density difference
   $\langle u,V''v\rangle-\langle v,V''u\rangle$ from the variation of
   the curvature-potential bulk Euler density, then verify that it
   equals $\partial_i(\Sigma H^i)/(8\pi)$ with the positive
   $1/(8\pi)$ normalization.
3. Reduce the radial flux at $r=1$ and $r=2$ with independent endpoint
   values and normal derivatives for both metric arguments.  Verify
   that setting the metric values to zero makes the flux vanish while
   leaving normal derivatives free.
4. Add sign and factor controls: swap the two arguments to check
   antisymmetry, flip the overall sign or $1/(8\pi)$ factor, and use
   the axial tracefree fixture to confirm that the lapse area moment
   alone does not kill the current.

A pass would fill the missing $V''$ concomitant in the domain table and
identify a sufficient trace condition for that individual formal
adjoint.  It would still leave the fixed-deformation $A_R$ inverse, the
intermediate-image traces in $J_R^*$, the preservation of the selected
traces on admissible constrained data, and any physical null-boundary
completion for later work.

## Provenance

No scientific checker was imported or executed, no experiment was
launched, and no frozen atlas, shift-complement or manuscript source
was edited for this preparation.  The accompanying `provenance.json`
records the source commit and the hashes of the owning definitions and
reports read for this note.
