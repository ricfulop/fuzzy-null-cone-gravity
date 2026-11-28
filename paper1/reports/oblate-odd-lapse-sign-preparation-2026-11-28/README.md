# Exact odd lapse factor and a fixed-shell sign certificate

**Analytical preparation; the proposed sign certificate is unexecuted.** The original $N=3$ coefficient-Galerkin model has one odd axisymmetric polar lapse channel. Its exact compact-test reduced form factors through $rF'-F$. The remaining fixed-deformation invertibility question is the sign of one angular Schur complement. A five/six-column Gram certificate can settle that sign without solving a constrained shell profile or assuming the small-deformation result already covers $\epsilon=1/100$.

Work at $\epsilon=1/100$, $1\le r\le2$, with $\rho=r^2+\epsilon$, $\Sigma=r^2+\epsilon x^2$, $d=1-x^2$ and $\lambda=\Sigma/\rho$. All definitions are those of the original static oblate linearization. The [spatial Gram proof](../oblate-spatial-gram-regularity-2026-11-28/README.md) and [shift-complement certificate](../oblate-shift-complement-pass-2026-11-28/README.md) supply its algebraic inverses. They do not determine the new Schur sign. The [trace-preservation result](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md) supplies a different endpoint condition; its Cauchy-Schwarz inequality does not determine this indefinite Gram residual either.

## Exact factorization at fixed epsilon

Let $\Pi$ be the DeWitt-orthogonal retained spatial projector and $P_{\mathcal N}$ the projector onto the normal shift image. Set $\mathcal P=(1-P_{\mathcal N})(1-\Pi)$. Their orthogonal ranges are nondegenerate by the accepted inverse results. Write $dr\odot dx=dr\otimes dx+dx\otimes dr$.

The scalar $rx$ is the Cartesian coordinate $z$ of the flat oblate metric, so $\nabla^2(rx)=0$ exactly. For an arbitrary smooth radial $F$, the product rule gives
$$
\nabla^2(Fx)=xF''\,dr^2+(F'-F/r)\bigl(x\nabla^2r+dr\odot dx\bigr).
$$
The $F''$ term is a retained $\lambda_1$ tangent. For the unit radial shift descriptor $b=x$, its vector is $v_b=x\,\operatorname{grad}_\sigma r$, and
$$
D_b=\mathcal L_{v_b}\sigma=2x\nabla^2r+dr\odot dx .
$$
Since $\mathcal P D_b=0$, the residual Hessian is therefore
$$
Z_{Fx}=\mathcal P\nabla^2(Fx)
      =\frac{rF'-F}{2r}\,\mathcal P(dr\odot dx). \tag{1}
$$
Radial differentiation here is at fixed $\epsilon$. Equation (1) keeps the symmetric mixed-component factor of two and vanishes for $F=r$ without approximation.

## A sixth column with a regular round limit

Use the coframe $(dr,r\,dx,r\,d\phi)$, $\delta=\epsilon/r^2$, $s=1+\delta x^2$, and $R=1+\delta$. The metric is $\operatorname{diag}(s/R,s/d,Rd)$ in this coframe. Its physical angular density is $r^2s$. Define the normalized angular pairing
$$
G_\delta(U,V)=\frac1{4\pi}\int_{S^2}s\,
 \bigl(U_{ij}V^{ij}-\operatorname{tr}U\operatorname{tr}V\bigr)\,dx\,d\phi .
$$
Let $E$ have entries $E_{rx}=E_{xr}=1$ and all other entries zero. The normalized retained vector column is $T_{V_{{\rm p},1}}=sE$. The new regular column is
$$
C=\frac{E-T_{V_{{\rm p},1}}}{\delta}=-x^2E .
$$
The five old columns in this parity sector are
$$
U=\left(T_{\lambda_1},T_{X_1},T_{V_{{\rm p},1}},
 \frac{D_{b_1}-2T_{X_1}-T_{V_{{\rm p},1}}}{\delta},
 \frac{D_{W_{{\rm p},1}}+2T_{X_1}}{\delta}\right).
$$
Here the $D$ columns are the normalized unit-radius, derivative-free shift columns; their removed radial derivative terms are retained tangents. All subtractions use the finite oblate embedding. Reflection symmetry isolates these five columns inside the accepted $m=0$ augmented block. Consequently $\Gamma_5=\operatorname{Gram}_\delta(U)$ is nondegenerate throughout the shell. The new certificate will also recheck this small block directly.

Put $h_i=G_\delta(U_i,C)$, $c=G_\delta(C,C)$ and
$$
\Gamma_6=\begin{pmatrix}\Gamma_5&h\\h^{\mathsf T}&c\end{pmatrix},\qquad
g(\delta)=c-h^{\mathsf T}\Gamma_5^{-1}h . \tag{2}
$$
The mixed-component pairing has weight $2Rd/s$ in integrals over $0\le x\le1$. The new entries have the independent anchors
$$
c=2R\int_0^1\frac{d x^4}{s}\,dx,\qquad
h_V=-2R\int_0^1d x^2\,dx=-\frac{4R}{15},\qquad
h_b=2R\int_0^1\frac{d x^4(3+\delta x^2)}{s^2}\,dx,
$$
with every other $h_i$ zero. The last expression uses the mixed entry $-x^2(3+\delta x^2)/s$ of the scaled radial shift. These anchors test the density, signs, and actual vector embedding.

The tensor $dr\odot dx$ has coframe components $E/r$. Removing its retained part in (1) yields
$$
\widehat Z_{Fx}=\frac{\delta(rF'-F)}{2r^2}\,\mathcal P_\delta C.
$$
Restoring the density factor $r^2$, the compact-test lapse bracket is
$$
\mathcal B(F,H)=L_{Fx}K_{\rm eff}L_{Hx}^*
 =\int_1^2 k(r)(rF'-F)(rH'-H)\,dr,
\qquad k(r)=-\frac{\delta^2}{8r^2}g(\delta). \tag{3}
$$
The factor $-1/2$ between this bracket and the residual DeWitt pairing is separate from the mixed-component factor in (1). The archived leading coefficient $-16/525$ predicts $g(0)=-64/525$; this is an exact regression target at zero, not a sign certificate on $\delta\in[1/400,1/100]$.

## Sufficient finite-shell certificate

The proposed method is `n3_odd_lapse_gram_inertia_v1`. Reuse the frozen moment and rational-interval implementation as an authenticated dependency. On $a=\sqrt\delta\in[1/20,1/10]$, certify both $\Gamma_5$ and $\Gamma_6$ over a complete gap-free cell cover. Normalize angular entries into even moments of $(1+a^2x^2)^{-j}$ with scalar rational coefficients. Bound coefficients and denominators over whole cells and moments by exact alternating-series endpoint bounds. Outward rounding of each resulting entry to an 80-bit dyadic grid may enlarge, and must never narrow, these enclosures.

For each matrix and cell, form the exact rational entrywise midpoint $Q$, compute $Q^{-1}$, and require a strict interval row-sum bound on $I-Q^{-1}\Gamma$ below one. Record normalized moment terms, entry intervals, $Q$, $Q^{-1}$ and row bounds. This proves nonsingularity for every matrix in the cell, with no positive-definiteness assumption.

At one accepted cell for each size, compute an exact symmetric congruence $S^{\mathsf T}QS=D$ with invertible rational $S$ and one- or two-dimensional diagonal blocks. Verify that identity and count the signs of $D$ exactly. The same strict Neumann bound keeps the straight segment from $Q$ to the true symmetric Gram nonsingular, so the inertia transfers. Continuity and the complete cover keep it constant across the connected shell.

Schur inertia additivity in (2) then determines the sign of $g$: the inertia of $\Gamma_6$ differs from that of $\Gamma_5$ by one positive or one negative direction. The expected inertias, in (negative, positive) order, are $(1,4)$ and $(2,4)$, but the checker must infer the actual sign rather than assume it. Either nonzero constant sign suffices for a signed Dirichlet inverse. A positive bracket in (3) specifically requires $g<0$. The existing certificate does not supply the additional sixth-column pairings or their sign.

Controls must check (1), fixed-$\epsilon$ coframe scaling, the finite-tangent subtractions, the three mixed anchors, the zero-deformation Schur coefficient, exact inertia congruences including a two-by-two pivot, and rejection of sign/factor/density defects, a norm bound equal to one, an interior singularity, a gap, and unsupported moment tails. Outward rounding and large-rational serialization also require direct manufactured controls. No such new controls have been executed at preparation time.

A complete validated certificate is distinct from an exhausted search. A clean unresolved artifact has false certificate flags, no inferred Schur sign, and only its accepted prefix of cells; it establishes no shell inverse. Structural or operational failures exit nonzero. The planned single local child has a 300-second wall limit, 2 GiB sampled process-group RSS threshold, one thread, Python 3.12 and SymPy 1.14.0. Runtime is unmeasured. The existing authorization cutoff is unchanged.

## Conditional Dirichlet solvability and endpoint compatibility

If $g$ has a fixed nonzero sign, smoothness and compactness bound $|k|$ away from zero on this fixed shell. The substitution $F=ry$ gives $rF'-F=r^2y'$. After choosing the overall sign of the form, Dirichlet Poincare yields coercivity on $H^1_0([1,2])$ and a unique weak solution for every $H^{-1}$ source in this odd scalar channel. This is the continuous extension of the compact-test reduced form.

For smooth source $b(r)$ in the coefficient pairing $\int bF\,dr$, the strong equation is
$$
-(r^4k y')'=rb,\qquad y(1)=y(2)=0 . \tag{4}
$$
Let $B(r)=\int_1^r\tau b(\tau)\,d\tau$. Its unique solution has
$$
y'(r)=\frac{c_0-B(r)}{r^4k(r)},\qquad
c_0=\frac{\displaystyle\int_1^2 B(r)/(r^4k(r))\,dr}
          {\displaystyle\int_1^2 1/(r^4k(r))\,dr}.
$$
The denominator cannot vanish when $k$ has a fixed nonzero sign. This also proves smooth Dirichlet lapse-rate solvability for a prescribed smooth source in the same channel. It does not make the source of either equation physically admissible.

The endpoint slopes are determined by the solution. Since $y=0$ there, $F'(r)=(c_0-B(r))/(r^3k(r))$ at either end. Thus imposing zero slopes in addition to Dirichlet values requires the two source conditions
$$
\int_1^2 r b(r)\,dr=0,\qquad
\int_1^2\frac{B(r)}{r^4k(r)}\,dr=0. \tag{5}
$$
These are compatibility functionals for the reduced scalar boundary problem, not an obstruction on constrained gravitational data. Such data restrict the source $b$, and (5) might hold on their allowed source space. The original endpoint trace result further requires $X_1'=0$. A real constrained obstruction would need the same nonzero shell datum to satisfy all bulk constraints and consistency requirements, admit bulk-compatible multipliers, and fail a necessary endpoint condition for every such choice.

Neither this preparation nor a passing sign certificate would establish a common invariant generator domain, a physical null-boundary action, nonlinear stabilization, final Dirac classification or a physical degree count. In particular the original Hessian Green identity for Dirichlet tests with free slopes cannot be replaced by the compact identity used to derive (3). Original-operator endpoint terms and propagation remain separate requirements.
