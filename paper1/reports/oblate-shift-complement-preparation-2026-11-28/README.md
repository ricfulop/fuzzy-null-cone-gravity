# Fixed-shell shift-complement certificate: mathematical contract

**Preparation only.** No interval certificate has been computed. The proposed calculation addresses the remaining algebraic shift-complement inverse for the original coefficient-Galerkin action, at $N=3$, $\epsilon=1/100$, throughout the shell $1\le r\le2$. The [spatial Gram proof](../oblate-spatial-gram-regularity-2026-11-28/README.md) already supplies the separate spatial inverse. Neither result would establish a nonlinear differential-operator inverse or an invariant common boundary domain.

## Radial normalization before certification

Put $\delta=\epsilon/r^2$, $a=\sqrt\delta=1/(10r)$, $d=1-x^2$, $\widehat\rho=1+\delta$, and $\widehat\Sigma=1+\delta x^2$. The shell is equivalent to
$$
a\in[1/20,1/10],\qquad \delta\in[1/400,1/100].
$$
In the coframe $(dr,r\,dx,r\,d\phi)$, the spatial metric becomes
$$
\widehat\sigma=\operatorname{diag}
(\widehat\Sigma/\widehat\rho,\widehat\Sigma/d,\widehat\rho d).
$$
For a tensor $U$, normalized components are $\widehat U_{rr}=U_{rr}$, $\widehat U_{rA}=U_{rA}/r$, and $\widehat U_{AB}=U_{AB}/r^2$. The actual retained embedding is therefore the normalized $r=1$ embedding $T_\delta$ with invertible coefficient rescalings
$$
(c_\lambda,c_V,c_X,c_C)\longmapsto
(c_\lambda,r c_V,c_X/r^2,c_C/r^2).
$$
The volume density contributes the common positive factor $r^2$.

The radial shift requires differentiation at fixed $\epsilon$ before normalization. For a unit scalar descriptor $b=Y$, with the exact retained $b'$ term removed, its components are
$$
D_{rr}=-\frac{2r\epsilon dY}{\rho\Sigma},\qquad
D_{rA}=\partial_A Y-\frac{\partial_A\lambda}{\lambda}Y,
\qquad D_{AB}=\frac{2r\rho}{\Sigma}Yq_{AB}.
$$
After the tensor rescaling, this column is $r^{-1}R_b(\delta)$, where $R_b$ is the frozen `fields()` column at $r=1$. Angular shift columns become $U_W(\delta)$ without this extra factor. The omitted terms $2b'Y$ in the radial component and $\gamma_{AB}(W^B)'$ in the mixed component are exact retained tangents. They are annihilated by the normal projection; radial derivatives have not been frozen.

Consequently the physical shift Gram at radius $r$ is congruent to the normalized one, with the common positive factor $r^2$ and column scaling $S_s=\operatorname{diag}(r^{-1}\text{ on }b,1\text{ on }W)$. Pointwise nonsingularity for every $a$ in the interval gives the required fixed-background uniform shell result. A single rational-radius witness cannot replace this interval requirement.

## Complement and augmented Gram

For a fixed nonnegative magnetic number $m$, let $T$ be the spatial tangent columns and $D_R$ the following derivative-free shift columns. Negative magnetic blocks are conjugates.

| $m$ | spatial columns | selected shift columns | augmented size |
|---|---:|---|---:|
| 0 | 12 | $b_1,W_{{\rm p},1},b_2,W_{{\rm p},2}$ | 16 |
| 1 | 10 | $b_1,W_{{\rm p},1},b_2,W_{{\rm p},2}$ | 14 |
| 2 | 6 | $b_2,W_{{\rm p},2},W_{{\rm a},2}$ | 9 |

These are the columns selected by the archived leading principal minors. Those old minors are regression data and prove only the sufficiently-small-deformation statement. The new calculation must establish finite-$\delta$ regularity of these particular blocks.

With the same normalized DeWitt pairing, set
$$
W=T^*GT,\qquad H=T^*GD_R,\qquad F=D_R^*GD_R,
\qquad \Gamma_R=\begin{pmatrix}W&H\\H^*&F\end{pmatrix}.
$$
Since $W$ is invertible,
$$
\det\Gamma_R=\det W\det(F-H^*W^{-1}H),\qquad
F-H^*W^{-1}H=G(ND_R,ND_R)=-2A_R.
$$
Thus an augmented nonsingularity certificate supplies the chosen shift-complement inverse without expanding the finite-$\delta$ symbolic matrix $W^{-1}$. This argument does not require the indefinite DeWitt form to be positive.

The exact finite tangent kernel from the prior rank proof has real dimension seven at $N=3$, so the full 25-dimensional shift block has rank at most 18. The selected complex complement dimensions give the matching real lower bound $4+2\cdot4+2\cdot3=18$ if every augmented block is nonsingular. Any use of this upper bound must retain its original exact finite-deformation hypotheses and source pins.

## Remove tangential degeneracy exactly

At $\delta=0$, the selected shifts are retained tangents. Let $C_0$ give their round coefficient vectors:
$$
\begin{array}{c|l}
b_\ell & X_\ell=2,\quad V_{{\rm p},\ell}=1\ (\ell\ge1)\\
W_{{\rm p},\ell} & X_\ell=-\ell(\ell+1),\quad C_{{\rm p},\ell}=2\ (\ell\ge2)\\
W_{{\rm a},\ell} & C_{{\rm a},\ell}=2\ (\ell\ge2).
\end{array}
$$
All unlisted coefficients vanish. Use the **finite oblate** embedding in the subtraction,
$$
\widetilde D_R=\delta^{-1}(D_R-T_\delta C_0).
$$
The checker must establish exact divisibility and a regular limit at zero before evaluating the scaled columns. Subtracting retained tangents leaves normal parts unchanged. For $k$ selected columns, the augmented determinant is multiplied by $\delta^{-2k}$; it therefore has the same zero set on the shell. A constant unit complex phase on an axial column is also an invertible congruence and may be used to obtain an exactly real matrix, but all imaginary residuals must vanish exactly after that transformation.

At zero deformation, the Schur complement of the scaled augmented matrix must reproduce the selected archived leading DeWitt Gram, with the same phases and normalization. A wrong subtraction, harmonic convention, or trace sign must fail this control.

## Exact angular moments on parameter intervals

After rational cancellation, each angular integrand must be represented and checked exactly as a polynomial in $x$ divided by a scalar function of $a$ and a power of $1+a^2x^2$. Any remaining $x$-dependent denominator outside this form is a structural failure. Odd powers integrate to zero. The normalized even moments are
$$
J_{n,k}(a)=\frac12\int_{-1}^1
\frac{x^{2n}}{(1+a^2x^2)^k}\,dx.
$$
For $k=0$, $J_{n,0}=1/(2n+1)$. For integer $k\ge1$,
$$
J_{n,k}(a)=\sum_{j=0}^\infty
(-1)^j\binom{k+j-1}{j}\frac{a^{2j}}{2n+2j+1}.
$$
The ratio of successive absolute terms is at most $k a^2$. Provided the checker verifies $k a_{\max}^2<1$ for every encountered denominator power, consecutive partial sums bracket the exact moment, and the next term bounds the remainder. These are exact rational bounds at rational $a$. The integral is nonincreasing in $a\ge0$, so on $[a_-,a_+]$ the lower bound at $a_+$ and upper bound at $a_-$ enclose the full cell. Coefficient functions of $a$ still require ordinary outward interval evaluation, including denominator separation.

Independent finite-deformation normalization anchors are available without a large determinant: the retained $V_{{\rm axial},1,0}$ column has DeWitt norm $4(1+\delta)^2/3$, while the $\lambda_{0,0}$--$X_{0,0}$ pairing is $-[1+(1+\delta)J_{0,1}(\sqrt\delta)]$. They check the single density factor and the trace term beyond the zero-deformation limit.

## Uniform nonsingularity by an inverse residual

For an interval matrix $\mathcal A$ enclosing one scaled augmented matrix throughout a parameter cell, choose a rational matrix $Q$, for example the entrywise interval midpoint. If $Q$ is nonsingular, calculate its inverse in exact rational arithmetic and enclose
$$
E=I-Q^{-1}\mathcal A.
$$
If the exact interval upper bound satisfies
$$
\max_i\sum_j\sup|E_{ij}|<1,
$$
then every represented matrix is nonsingular: $Q^{-1}A=I-E(A)$ has a convergent Neumann inverse. The method works for indefinite matrices. It avoids repeated interval elimination and does not infer nonsingularity from a floating determinant.

A singular midpoint or a bound that fails to separate from one is an unresolved cell. The bounded search may subdivide it. Acceptance requires complete coverage, including both endpoints, for all three magnetic blocks. Separate partitions for different blocks are sufficient if each covers the full parameter interval. Exhausted search limits, partial coverage, or an interrupted calculation cannot certify a uniform inverse. Structural errors must not be caught as ordinary refinement misses.

## Required controls, evidence, and scope

The implementation must independently control the round leading minors, finite density/trace anchors, exact retained kernel directions, total radial normalization, moment brackets, and the inverse-residual test. Manufactured cases must reject a singular matrix, a matrix singular inside a proposed cell, a missing coverage interval, a false rational zero, and unsupported denominator forms. The output must bind the sources and reference data, preserve cell bounds and interval evidence, and distinguish a completed bounded but inconclusive search from a proved uniform certificate. Exact rational output must remain serializable without disabling the interpreter's integer-string protection.

The planned first invocation is one local, single-thread process with a 900-second wall and 2 GiB sampled process-group RSS limit. Runtime is unmeasured. The existing authorization cutoff is unchanged. Implementation, source review, manufactured controls, and execution results are separate evidentiary stages.

A positive result would supply the algebraic $A_R(r)^{-1}$ at this fixed static background on the shell, together with the already established spatial inverse. It would not prove that the nonlinear secondary map is an isomorphism on a radial function space, preserve the shift or lapse traces, establish the curvature-Hessian adjoint domain, complete stabilization, choose a null-boundary theory, or identify physical degrees of freedom. It would not equate the original action with a reduction-first model.
