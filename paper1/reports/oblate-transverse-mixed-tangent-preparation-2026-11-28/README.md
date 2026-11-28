# Transverse mixed tangents on the oblate background

**Analytical preparation.** At $N=3$, $\Lambda=0$, $\epsilon=1/100$, a single certified stationary polar germ $e$ gives three specified obstructed mixed tangents. With common radial profiles $f,w$, the diagonal pairings for the two transverse directions equal $-1/2$ times the longitudinal pairing. The transverse calculation below is by hand. Its inputs are the accepted c925 stationary germ, the manuscript's bulk Noether argument, and the coefficient conventions pinned in [provenance.json](provenance.json). The full atlas is unnecessary for this calculation.

## First-order solutions and retained tests

Work on an open radial interval $I$ containing $1$. Put $x=\cos\theta$, $d=1-x^2$, $\rho=r^2+\epsilon$, $K=\partial_\phi$, and $q=\operatorname{diag}(1/d,d)$ in the $(x,\phi)$ chart. Let $h$ be one of the real Cartesian functions $(n_x,n_y,n_z)=(\sqrt d\cos\phi,\sqrt d\sin\phi,x)$. Choose real $f,w\in C_c^\infty(I)$, set $g_h=F_{fhK}(c_0)$, and test with $\xi=whK$. Here $P_c$ retains the round coefficient harmonics through degree two and $Q_c=1-P_c$. The tangent $g_h$ and the test $\xi$ use independent radial profiles. [Atlas conventions](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/91642c87ac632240b5e037a5e927cfd1a376804c/paper1/verification/oblate_null_shift_atlas_20261128/README.md)

Write $\mathrm d_S$ for angular exterior differentiation. The covector $\kappa=q(K,\cdot)=d\,\mathrm d\phi$ satisfies $\gamma_0(K,\cdot)=\rho\kappa$ and $\mathcal L_K\gamma_0=0$. The coefficient generator at the background therefore gives
$$
(g_h)_\gamma=\rho f(\mathrm d_Sh\otimes\kappa+\kappa\otimes\mathrm d_Sh),
\qquad (g_h)_V=f'hK,\qquad
(g_h)_a=(g_h)_b=(g_h)_\lambda=(g_h)_W=0.
$$
The round Killing one-form $\kappa$ and gradient $\mathrm d_Sh$ both belong to degree-one multiplets. Their symmetric product has angular degree at most two, and round trace and tracefree projection preserve this bound. Likewise $hK$ has degree at most two. Thus $g_h$ is retained, as is $F_\xi(c_0)$ with $f$ replaced by $w$. In particular $\xi$ is an allowed angular-shift test. Retaining $f'hK$ in $V$ supplies the radial-angular part of the spacetime Lie variation. Under the metric reconstruction $R$, $DR(c_0)g_h=\mathcal L_{fhK}g_0$; covariance at the vacuum solution gives $E_{\rm full}^{(1)}[g_h]=0$ in every coefficient channel. This argument uses the explicit background geometry at the fixed deformation. [Coefficient generator and Noether identity](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/91642c87ac632240b5e037a5e927cfd1a376804c/paper1/reports/oblate-nonlinear-null-preparation-2026-11-27/README.md)

The accepted c925 certificate supplies the real, stationary, axisymmetric $e$ solving all 22 retained $m=0$ Euler rows. Axisymmetry of the background and linearized operator kills the other magnetic rows. The discarded coefficient Euler density
$$
D[e]=6\mathscr E_{X,4}^{(1)}[e]-\mathscr E_{C_{\rm p},4}^{(1)}[e]
$$
is nonzero at $r=1$ for the certified second free-coordinate unit vector. Hence every $e+g_h$ solves the full retained linearized system. [Germ certificate and proof review](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/91642c87ac632240b5e037a5e927cfd1a376804c/paper1/reports/oblate-stationary-state-germ-pass-2026-11-28/README.md)

## Diagonal coefficient variation

Set $H_h=DF_\xi(c_0)g_h$. Its base scalars and $W$ vanish. Its $V$ component is $wf'[hK,hK]=0$; the affine $\partial_r\xi$ in $F_\xi V$ has zero coefficient derivative. The angular block is $\mathcal L_\xi(g_h)_\gamma$. This is a derivative in coefficient space. In a separate metric reconstruction check the second derivative $D^2R$ would enter the chain rule. [Coefficient and reconstruction definitions](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/91642c87ac632240b5e037a5e927cfd1a376804c/paper1/verification/oblate_null_shift_atlas_20261128/atlas_core.py)

Define $u\odot v=u\otimes v+v\otimes u$. Since $\mathcal L_{hK}\kappa=d\,\mathrm d_Sh$ and $\mathcal L_{hK}\mathrm d_Sh=\mathrm d_S(h\partial_\phi h)$,
$$
(H_h)_\gamma=\rho wf\bigl(2d\,\mathrm d_Sh\otimes\mathrm d_Sh
 +\kappa\odot\mathrm d_S(h\partial_\phi h)\bigr).
$$
For either transverse $h$, $\langle h\partial_\phi h\rangle_\phi=0$, with $\langle\cdot\rangle_\phi=(2\pi)^{-1}\int_0^{2\pi}\cdot\,\mathrm d\phi$. The three averages of $(\partial_x h)^2$, $(\partial_x h)(\partial_\phi h)$ and $(\partial_\phi h)^2$ are $x^2/(2d),0,d/2$, respectively. Thus the $m=0$ angular block in coordinate order $(x,\phi)$ is $\rho wf\,\operatorname{diag}(x^2,d^2)$. Its round half-trace and remaining tracefree $xx$ entry are
$$
X=\tfrac12\rho wf(1-x^4),\qquad C_{xx}=-\tfrac12\rho wf\,d .
$$
Only the even scalar and polar tensor enter this axisymmetric block. Matching the leading powers of $P_4=(35x^4-30x^2+3)/8$ and $E_{4,0;xx}=P_4''/2=(105x^2-15)/4$ leaves lower-degree pieces entirely in the retained band. The discarded $m=0$ coefficients are
$$
(X_4,C_{\rm p,4})=\rho wf\,(-4/35,\ 2/105).
$$
The full transverse test also has $m=\pm2$ components. The coefficients displayed here concern only its pairing with the axisymmetric residual.

**Independent sign check.** On the unit sphere $\sum_i\mathrm d_S n_i\otimes\mathrm d_S n_i=q$ and $\sum_i n_i\partial_\phi n_i=0$. Summing the three *unaveraged* diagonal angular blocks with the same $f,w$ gives $2\rho wf\,d\,q$. This is pure round trace of degree at most two. Consequently $\sum_i Q_c H_{n_i}=0$. A quarter-turn about the symmetry axis exchanges the two transverse diagonal tests and preserves their $m=0$ coefficients. Each therefore contributes $-1/2$ of the longitudinal discarded $m=0$ block, independently reproducing the signs above from the accepted longitudinal coefficients $\rho wf(8/35,-4/105)$. [Longitudinal map and normalization](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/91642c87ac632240b5e037a5e927cfd1a376804c/paper1/reports/oblate-stationary-seed-preparation-2026-11-27/README.md)

## Nonzero pairing and local consequence

The manuscript gives the necessary condition $B_\xi[c_1]=E_{\rm full}^{(1)}[c_1][Q_cDF_\xi(c_0)c_1]=0$ on a retained solution tangent. For $c_1=e+g_h$ the residual equals $E_{\rm full}^{(1)}[e]$. For transverse $h$, $DF_\xi e$ has only $m=\pm1$; the round projector preserves magnetic number. Azimuthal integration therefore eliminates this term and the $m=\pm2$ part of $H_h$. For $h=n_z$, the polar self-pairing vanishes by azimuthal reflection, as in the manuscript. The remaining coefficient densities already include the angular average and the single spacetime volume factor. With $B_i=B_{w n_iK}[e+g_{n_i}]$ one obtains
$$
B_x=B_y=-\frac{2}{105}\int_I \rho wf\,D[e]\,\mathrm dr,\qquad
B_z=\frac{4}{105}\int_I \rho wf\,D[e]\,\mathrm dr .
$$
Choose the supports in a neighborhood of $1$ where $D[e]$ has fixed nonzero sign, with $fw\geq0$ and positive overlap. All three pairings are nonzero. In the Noether expansion, $E_{\rm full}(c_0)=0$ and $Q_cF_\xi(c_0)=0$ eliminate both terms containing the second amplitude derivative of the putative family. Thus each specified tangent is obstructed for a retained bulk solution family on a common spacetime neighborhood containing the test support, $C^2$ in amplitude in a topology controlling Euler jets, even with time-dependent second-order corrections. [Manuscript proof and hypotheses](https://github.com/ricfulop/fuzzy-null-cone-gravity/blob/91642c87ac632240b5e037a5e927cfd1a376804c/paper1/sections/oblate_local_obstruction.tex)

The count of three refers to the displayed choices of tangent and test. The two transverse choices are related by an axial rotation of the same polar germ. Independence of constraints, obstruction of $e$ alone or every gauge representative, global radial boundary conditions, other cutoffs, final Dirac classification and physical degree counting remain outside this calculation.
