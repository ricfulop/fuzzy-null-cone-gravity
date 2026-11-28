# Fixed-shell odd lapse sign

**Prepared source.** This checker addresses the reduced linearized lapse form on the static oblate shell at $N=3,\ell=1,m=0,\epsilon=1/100,r\in[1,2]$. The radial domain is the Dirichlet extension of the scalar form derived with compact tests. The prepared controls and shell calculation await a tracked invocation. Runtime is unmeasured.

## Tensor and sign conventions

Write $f=F(r)x$, $\delta=\epsilon/r^2$, $a=\sqrt\delta$, $R=1+\delta$, $s=1+\delta x^2$, $d=1-x^2$. Use the unhalved symmetric product of one-forms. At fixed $\epsilon$ the Cartesian coordinate $rx$ has zero spatial Hessian. In the coframe $(dr,r\,dx,r\,d\phi)$, with $E_{rx}=E_{xr}=1$ and all other entries zero, the full Hessian obeys
$$
\widehat{\nabla^2(Fx)}
=xF''\,e_{rr}+\frac{rF'-F}{2r^2}(D_{b_1}+E).
$$
Here $D_{b_1}$ is the finite, derivative-free radial-shift Lie column at normalized radius one. The projector off retained tangents and normal shifts kills the first term and $D_{b_1}$. The actual retained polar tangent is $V=sE$, hence $C=(E-V)/\delta=-x^2 E$.

The first five columns are $\lambda_1,X_1,V,(D_{b_1}-2X_1-V)/\delta,(D_{W_{\rm p,1}}+2X_1)/\delta$. Append $C$ for the sixth. With the normalized DeWitt Gram, write $\Gamma_6=\left(\begin{smallmatrix}\Gamma_5&h\\ h^T&c\end{smallmatrix}\right)$ and $g=c-h^T\Gamma_5^{-1}h$. The physical compact-test form has weight $k(r)=-\delta^2g/(8r^2)$ multiplying $(rF'-F)(rH'-H)$. At zero deformation the archived regression predicts $g(0)=-64/525$. The finite-shell sign is inferred independently from inertia.

## Inputs and evidence

The child accepts `--config CONFIG --output OUTPUT`; the intended output is `outputs/odd-lapse-certificate.json`. It resolves the four pinned dependencies from the snapshotted Paper I directory and checks their bytes before use. It loads the authenticated shift helper at commit `a4fc1ecaf90ad73a1d93ed052c9f935c41c473ff`. The spatial Gram report, shift-complement pass report and leading lapse JSON are data at `73b3f744fffb5d978cee5b641dac3388a73705e0`. The leading reference must uniquely identify the $L=2,m=0,\ell=1$ profile $(1,-1)$, coefficient $-16/525$ and bracket factor $-1/2$. Output hashes bind the child, config and all four inputs.

The upper triangle contains 21 ordered entries. Each term stores $(n,k)$ and the descending rational coefficient lists of the numerator and denominator in $\delta$ for the coefficient of $x^{2n}/s^k$. A full symbolic recomposition checks every integrand before integration. For replay, use Horner interval evaluation in $[a_-^2,a_+^2]$, 24 terms of the alternating moment bracket at the cell endpoints, and monotonicity of the moments. After summing the terms, floor the lower and ceil the upper endpoint on the $2^{-80}$ grid. These enlarged entry intervals are the ones used in the proof. Both matrices use the same cells and identical leading principal intervals. The search admits at most 256 leaves and depth 16.

Each accepted cell stores both full interval matrices, the exact midpoint matrices $Q$, their checked rational inverses, and the row sums of the interval absolute upper bounds of $I-Q^{-1}\Gamma$. A strict maximum below one includes the whole segment from $Q$ to the actual symmetric Gram. On the first accepted cell after full coverage, exact symmetric elimination supplies an invertible rational $S$ with $S^TQS=D$ for each matrix. The proof checks the transformation and reads the inertia from nonzero scalar pivots and zero-diagonal two-dimensional exchange pivots. Continuity across the closed cover carries the two inertias throughout the shell. Their difference gives the sign of $g$.

The eight manufactured control groups cover the Cartesian Hessian, general radial jets and both coframe indices, the five-column basis and scaled sixth column, independent mixed Gram formulas, the archived leading Schur value, rational inertia, Neumann rejection cases, and moment, rounding and large-rational serialization. The independent mixed integrands for $(C,C),(V,C),(\widetilde D_b,C)$ are respectively $2Rd x^4/s$, $-2Rd x^2$ and $2Rd x^4(3+\delta x^2)/s^2$. Missing density, a reversed coupling and a doubled mixed Hessian term are deliberate rejected defects.

## Outcomes and scope

The phases, in execution order, are input verification, odd column construction, integrand normalization, manufactured controls, shared interval cover, inertia anchor, result assembly and atomic final export. An unresolved cover skips the inertia anchor. A passed record contains both verified congruences, the derived sign and a signed Dirichlet inverse flag. The positive-bracket flag requires a negative Schur sign. A bounded inconclusive search exports the accepted left prefix, a reason, null sign and anchor, and false certificate flags. Both outcomes exit zero on successful publication. Structural or runtime failures propagate. Publication uses an atomic no-overwrite link.

For either certified sign, $F=ry$ reduces the smooth Dirichlet equation to $-(r^4 k y')'=r b$ with zero endpoint values. The same result applies to a prescribed smooth lapse-rate source in this single channel. Smoothness and compactness give qualitative nonvanishing. Endpoint slopes require separate source compatibility conditions. Physical inverse-norm estimates, original generator traces, a common invariant domain, final Dirac classification and physical degrees of freedom lie outside this certificate.

[Mathematical contract](../../reports/oblate-odd-lapse-sign-preparation-2026-11-28/README.md) | [Existing shift-complement certificate](../../reports/oblate-shift-complement-pass-2026-11-28/README.md) | [Original endpoint conditions](../../reports/oblate-constrained-trace-preservation-preparation-2026-11-28/README.md)
