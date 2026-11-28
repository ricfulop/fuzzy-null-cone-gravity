# Compact injectivity of the odd eliminated kinetic map

**Independently reviewed analytical result.** No scientific checker was executed. Work at the
original static oblate background, in the real odd polar $N=3$, $m=0$,
$\epsilon=1/100$ sector on the shell $1\le r\le2$. The fixed-shell
[shift-complement certificate](../oblate-shift-complement-pass-2026-11-28/README.md)
and its [mathematical contract](../oblate-shift-complement-preparation-2026-11-28/README.md)
give the pointwise inverse of the selected shift complement. This note records
a compact-support consequence for the eliminated kinetic operator
$$
 K_{\rm eff}=2W^{-1}-J_RA_R^{-1}J_R^* .
$$

Let $p$ be a smooth retained momentum covector in this odd sector, compactly
supported in $(1,2)$. Then
$$
 K_{\rm eff}p=0\quad\Longrightarrow\quad p=0 .
 \tag{1}
$$

Combined with the independently reviewed
[compensated-stationarity theorem](../oblate-odd-compensated-stationarity-2026-11-28/README.md),
this gives the following corollary on the first compatible space
$$
 E_1\cap\ker\mathcal E=\{0\}.
 \tag{2}
$$
It does not assert an inverse norm, surjectivity, injectivity on noncompact
covectors, a statement about arbitrary $\mathcal Q_c\cap\ker\mathcal E$,
or the nonexistence of nonstationary all-orders data.

## Projection identity

Write $T$ for the retained spatial embedding and $G$ for the normalized
spatial DeWitt pairing
$$
G(U,V)=\frac1{4\pi}\int \sqrt{\det\sigma}\,
(U_{ij}V^{ij}-\operatorname{tr}_\sigma U\,\operatorname{tr}_\sigma V)\,dr\,dx\,d\phi.
\tag{3}
$$
For a retained complementary shift descriptor $s$, split its Lie variation as
$$
\mathcal L_{v_s}\sigma=TJ_Rs+n_s,\qquad n_s\perp_G\operatorname{im}T,
\tag{4}
$$
and use the accepted sign convention
$$
 W=T^*GT,\qquad A_R(s,t)=-\frac12G(n_s,n_t).
 \tag{5}
$$
Equivalently, the augmented Gram Schur complement is
$F-H^*W^{-1}H=-2A_R$.

Assume $K_{\rm eff}p=0$ and set
$$
 c=W^{-1}p,\qquad s=A_R^{-1}J_R^*p .
 \tag{6}
$$
The fixed-shell pass makes $A_R^{-1}$ a smooth pointwise matrix. The formal
adjoint $J_R^*$ is a differential operator, so compact $p$ gives compact $s$.
These are the original fixed-background operators from the
[lapse consistency reduction](source-snapshots/lapse-consistency-README.md).
Equation (1) gives
$$
 2c=J_Rs,\qquad p=\frac12 WJ_Rs.
 \tag{7}
$$
Compact support removes the integration-by-parts boundary term in the
$J_R$--$J_R^*$ adjunction, hence
$$
\begin{aligned}
G(TJ_Rs,TJ_Rs)
 &=2\langle p,J_Rs\rangle \\
 &=2\langle J_R^*p,s\rangle \\
 &=2A_R(s,s)
 =-G(n_s,n_s).
\end{aligned}
\tag{8}
$$
The cross term in (4) vanishes by the definition of $n_s$, and therefore
$$
G(\mathcal L_{v_s}\sigma,\mathcal L_{v_s}\sigma)=0.
\tag{9}
$$
The radial derivatives of the shift profile are all still present in $J_Rs$;
the normal block $A_R$ itself contains no radial derivatives.

## Flat compact Lie energy

The background spatial metric is flat. Put $D_{ij}=\nabla_i(v_s)_j$ and
$F_{ij}=D_{ij}-D_{ji}=(dv_s^\flat)_{ij}$. Compact integration by parts on
the flat shell gives
$$
\int D_{ij}D^{ji}\,dV=\int(\nabla_i v^i)^2\,dV .
\tag{10}
$$
with the same [normalized DeWitt pairing](source-snapshots/canonical_oblate.tex)
used by the original coefficient action.
Expanding the DeWitt pairing of $\mathcal L_v\sigma=D+D^{\mathsf T}$ then
leaves exactly
$$
G(\mathcal L_v\sigma,\mathcal L_v\sigma)
=\frac1{4\pi}\int F_{ij}F^{ij}\,dV .
\tag{11}
$$
This is the full antisymmetric tensor contraction. If the two-form norm is
defined by $|dv^\flat|_{\Lambda^2}^2=\tfrac12F_{ij}F^{ij}$, then (11) is
equivalently $(2\pi)^{-1}\int|dv^\flat|_{\Lambda^2}^2\,dV$. Thus (9) forces
$$
dv_s^\flat=0
\tag{12}
$$
pointwise.

## The retained odd descriptor

In the real odd $m=0$ sector the selected complementary descriptors are the
profiles multiplying $b_1$ and $W_{{\rm p},1}$. The polar harmonic convention
implemented in the
[shift-complement checker](source-snapshots/check_shift_complement.py)
uses $Y_1=x$ and angular component
$$
\omega^x=\omega(r)(1-x^2).
$$
With
$$
\gamma=\operatorname{diag}(\Sigma/d,\rho d),\qquad
\rho=r^2+\epsilon,\qquad \Sigma=r^2+\epsilon x^2,\qquad \lambda=\Sigma/\rho,\qquad d=1-x^2,
$$
the physical shift vector and covector are
$$
v_s=(b\,x/\lambda)\partial_r+\omega(1-x^2)\partial_x,
\qquad
v_s^\flat=b(r)x\,dr+\Sigma\,\omega(r)\,dx .
\tag{13}
$$
Consequently
$$
dv_s^\flat
=\left(\partial_r(\Sigma\omega)-\partial_x(bx)\right)dr\wedge dx
=\left((r^2\omega)'-b+\epsilon x^2\omega'\right)dr\wedge dx .
\tag{14}
$$
Because $\epsilon>0$, the $x^2$ coefficient of (12) gives
$\omega'=0$. The constant coefficient then gives
$$
b=2r\omega .
\tag{15}
$$
The compact support of $s=(b,\omega)$ forces the constant $\omega$ to vanish,
so $s=0$. Equation (7) then gives $p=0$.

## Corollary on the first compatible space

Let
$$
H=V'',\qquad K=K_{\rm eff},\qquad
D=(LKL^*)_D^{-1},
$$
and
$$
\alpha[q]=-DLKHq,\qquad
\mathcal A=H-L^*DLKH,\qquad
\mathcal E=K\mathcal A .
\tag{16}
$$
The [compact time-jet construction](../oblate-compact-time-jet-preparation-2026-11-28/README.md)
defines $E_1$ by imposing the first compact lapse-source condition on the
compact scalar-row space $\mathcal Q_c$. For $q\in E_1$, the Dirichlet lapse
$\alpha[q]$ is compact, and locality of $H$ and $L^*$ makes $\mathcal A q$ a
compact odd momentum covector.

If also $\mathcal E q=0$, then
$$
K_{\rm eff}\mathcal A q=0.
$$
By (1), $\mathcal A q=0$. The compensated-stationarity theorem proves
$$
\mathcal Q_c\cap\ker\mathcal A=\{0\},
$$
so $q=0$. This proves (2).

## Scope

The compactness hypotheses are essential:

- (1) uses compact $p$ first to justify the $J_R^*$ adjunction and then to
  eliminate the remaining closed shift profile.
- The corollary uses the $E_1$ condition to know that $\alpha[q]$ and
  $\mathcal A q$ are compact. For arbitrary $q\in\mathcal Q_c$, the
  covector $\mathcal A q$ may be noncompact.

The result supplies no quantitative lower bound for $K_{\rm eff}$, no
surjectivity theorem, no injectivity on noncompact momentum covectors, and no
exclusion of arbitrary $\mathcal Q_c\cap\ker\mathcal E$. It also leaves
nonstationary all-orders $E_\infty$ data, a common Hamiltonian domain, a
well-posed flow, nonlinear stabilization, final Dirac classification, and the
physical degree count open.

The source pins are listed in [provenance.json](provenance.json).
