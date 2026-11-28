# Frequency factorization of the axial higher-vertex contributions

This analytic preparation preserves the first target in the
[contracted four-point handoff](contracted-four-point-implementation.md).
It supplies no new gravitational coefficient or loop value. All derivatives
below are of the same canonical homogeneous Hamiltonians, evaluated at zero.
The [axial cubic audit](h5-pairing-audit.md) supplies the normalized diagonal
cubic Hessian and the integrated two-dimensional propagator blocks used here.

The external mode remains the zero-based electric-axis mode 1. Write
$q=e_{Q_1}$ and $p=e_{P_1}$ for its normalized canonical unit directions, and

$$
v_r=q+\Omega_r p,\qquad \sum_{r=1}^4\Omega_r=0.
$$

These are amputated directions. The separate external denominators
$\Omega_r^2+11/2$, the source convention, all ten internal modes, bare Weyl
ordering and $\hbar=1$ remain unchanged. The symbols $q,p$ here are unit
phase-space vectors, not the raw spatial tensors or inverse-Gram momentum
coefficients used by directional energy evaluations.

Let $e_j$ denote the elementary symmetric polynomial of degree $j$ in the
four frequencies. For the specified target
$(1/5,-9/20,4/5,-11/20)$,

$$
e_1=0,\qquad e_2=-237/400,\qquad e_4=99/2500.
$$

## 1. Sixth-order tadpole

Momentum reversal makes $H_6$ even in all canonical momenta simultaneously.
With two internal Q legs, or two internal P legs, only an even number of
external P legs can survive. Define three frequency-independent spatial
combinations, for $j=0,2,4$,

$$
\mathcal T_j=\sum_{i=0}^{9}\left[
\frac{D^6H_6[q^{4-j},p^j,e_{Q_i},e_{Q_i}]}{4\omega_i}
+\frac{\omega_i}{4}D^6H_6[q^{4-j},p^j,e_{P_i},e_{P_i}]
\right].
$$

Repeated arguments denote repeated directional derivatives. Expansion over
the four distinct external labels gives exactly

$$
\boxed{T_6=\mathcal T_0+e_2\mathcal T_2+e_4\mathcal T_4.}
$$

There is no additional binomial or Taylor-factorial multiplier: each choice
of external P labels contributes its product of frequencies, and their sum
is precisely $e_j$. Every momentum sector remains present. In particular
$\mathcal T_4$ includes the internal-PP sixth derivative of the pure $p^6$
sector. The static zero-frequency check sees only $\mathcal T_0$.

## 2. Fifth/cubic pair

For each retained internal mode define six derivatives

$$
\begin{array}{ll}
A_i=D^5H_5[q,q,q,Q_i,Q_i],&B_i=D^5H_5[q,p,p,Q_i,Q_i],\\
C_i=D^5H_5[q,q,q,P_i,P_i],&D_i=D^5H_5[q,p,p,P_i,P_i],\\
X_i=D^5H_5[q,q,p,Q_i,P_i],&Y_i=D^5H_5[p,p,p,Q_i,P_i],
\end{array}
$$

where $Q_i,P_i$ abbreviate the normalized unit directions. Let
$\gamma_i=D^3H_3[q,Q_i,Q_i]$; this is the cubic Hessian coefficient, not a
canonical Gram-correction coefficient. The pure-configuration cubic makes it
independent of which external singleton is selected.
This fifth-order reduction requires the specified coordinate-only, diagonal
cubic Hessian as well as momentum parity.

For singleton $r$, write $e_j^{\bar r}$ for the symmetric polynomial of the
other three frequencies. Momentum parity and multilinearity give

$$
(B_{\bar r})_{QQ}=A_i+e_2^{\bar r}B_i,\qquad
(B_{\bar r})_{PP}=C_i+e_2^{\bar r}D_i,\qquad
(B_{\bar r})_{QP}=e_1^{\bar r}X_i+e_3^{\bar r}Y_i.
$$

The audited integrated cubic block is

$$
(K_r)_i=\frac{\gamma_i}{\omega_i(4\omega_i^2+\Omega_r^2)}
\begin{pmatrix}1&\Omega_r/2\\\Omega_r/2&-\omega_i^2\end{pmatrix}.
$$

Its symmetric off-diagonal contraction contributes
$\Omega_r(B_{\bar r})_{QP}$, with both off-diagonal entries included.
Frequency conservation supplies the identities

$$
e_1^{\bar r}=-\Omega_r,\qquad
e_2^{\bar r}=e_2+\Omega_r^2,\qquad
\Omega_r e_3^{\bar r}=e_4.
$$

The last identity also holds when a frequency is zero; no division by that
frequency is used. Define

$$
U_i=A_i-\omega_i^2C_i,\qquad V_i=B_i-\omega_i^2D_i,
$$

$$
S_{0,i}=\sum_{r=1}^4\frac1{4\omega_i^2+\Omega_r^2},\qquad
S_{2,i}=\sum_{r=1}^4\frac{\Omega_r^2}{4\omega_i^2+\Omega_r^2}
=4-4\omega_i^2S_{0,i}.
$$

Substitution into the unchanged ordered-partition factor
$P_{53}=-(1/2)\sum_rK_r:B_{\bar r}$ gives

$$
\boxed{
P_{53}=-\frac12\sum_i\frac{\gamma_i}{\omega_i}
\left\{S_{0,i}[U_i+e_2V_i+e_4Y_i]+S_{2,i}[V_i-X_i]\right\}.
}
$$

For numerical evaluation near zero frequency, the positive defining sum for
$S_2$ avoids cancellation in $4-4\omega^2S_0$. At zero frequency the formula
reduces to $-(1/2)\sum_i\gamma_iU_i/\omega_i^3$; it does not set the internal
PP derivatives to zero.

## 3. Two frequency multiplets and eleven combined spatial quantities

The fixed basis has $\omega_E^2=11/2$ for its five electric modes and
$\omega_B^2=13/2$ for its five magnetic modes. For each parity multiplet
$\sigma$, define four weighted sums

$$
(\mathcal U_\sigma,\mathcal V_\sigma,\mathcal X_\sigma,\mathcal Y_\sigma)
=\sum_{i\in\sigma}\frac{\gamma_i}{\omega_\sigma}
(U_i,V_i,X_i,Y_i).
$$

Then

$$
P_{53}=-\frac12\sum_{\sigma=E,B}
\left\{S_{0,\sigma}[\mathcal U_\sigma+e_2\mathcal V_\sigma+e_4\mathcal Y_\sigma]
+S_{2,\sigma}[\mathcal V_\sigma-\mathcal X_\sigma]\right\}.
$$

Thus the frequency dependence of these two higher-vertex families is encoded
by eight fifth-order weighted sums and three sixth-order weighted sums.
This is a count of combined scalar functionals, **not eleven oracle calls,
eleven primitive derivatives, or a demonstrated cost reduction**. The sums
retain every internal mode. The earlier proved axial pair multiplicities
may organize their evaluation, but no numerical equality or vanishing
contribution is inferred from a single directional energy value.

The previously reported two $H_5$ directions and mixed $H_6$ direction do not
determine these quantities. They remain required spatial calculations.
Direct coefficient/jet extraction must keep the canonical normalization and
derivative factorial convention. Step-free polarization provides a separate
comparison, with its cancellation error recorded.

If absolute error bounds for the combined quantities are available, real
Euclidean frequencies give the conservative transfers

$$
|\delta T_6|\le\epsilon_{T_0}+|e_2|\epsilon_{T_2}+|e_4|\epsilon_{T_4},
$$

$$
|\delta P_{53}|\le\frac12\sum_\sigma\left[
S_{0,\sigma}\epsilon_{U_\sigma}
+|e_2S_{0,\sigma}+S_{2,\sigma}|\epsilon_{V_\sigma}
+S_{2,\sigma}\epsilon_{X_\sigma}
+|e_4|S_{0,\sigma}\epsilon_{Y_\sigma}\right].
$$

These inequalities presume the frequency weights are exact; numerical weight
and final summation errors must be added separately. Missing coefficient
errors remain unavailable, never zero. Signed cancellations inside the spatial
sums must not be mistaken for small uncertainty. The two appearances of the
same $\mathcal V_\sigma$ are collected before taking its absolute weight.

## 4. Remaining observable and validation requirements

The quartic bubble, quartic/cubic/cubic triangle and cubic box are still
required. The existing phase-space loop API treats absent Hessian blocks as
zero, so supplying only cubic/quartic blocks computes only those families.
It must not be labelled a complete four-point result before the two higher
families above are added with their uncertainties and conventions checked.

The resulting quantity is still the prescribed finite-mode contracted
phase-space 1PI coefficient. Connected exchanges, self-energy and external-leg
terms, vacuum prescription, Lorentzian continuation, physical external states,
renormalization and the controlled physical cutoff limit are separate
obligations. This factorization changes neither the chosen global extension
nor the physical region/corner theory and inserts no occupation or spectral
projection into loop intermediate states. No numerical or operator-completion
claim follows from it.
