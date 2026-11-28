# Second compact condition in the odd sector

**Source preparation.** The checker tests independence of the first two compact compatibility conditions at zero initial momentum in the original static, linearized $N=3$, $m=0$, odd polar sector. It uses one interior radius $r_0=3/2$ at fixed $\epsilon=1/100$, with $\delta_0=1/225$. Its sign and runtime await a tracked invocation. The [method note](../../reports/oblate-compact-second-condition-preparation-2026-11-28/README.md) gives the compact adjoint argument and the reduction modulo metric Lie variations.

## Geometry

The six normalized columns $B_j$ are the three retained tangents, the two scaled shift columns and $C=-x^2 E_{rx}$, where $E_{rx}$ has both symmetric mixed entries equal to one. Write $S_r=\operatorname{diag}(1,r,r)$ and $U_j=S_r B_j(\epsilon/r^2) S_r$. The checker works in the physical coordinates $(r,x,\phi)$ over $\mathbb Q(r,x)$ before specialization. The normalized Gram density is $\Sigma/r^2$. Each Gram entry uses the DeWitt contraction, including its negative trace product.

For an amplitude $u(r)$ the stencil uses the coefficient of each ordinary derivative $u^{(\ell)}$ in $\delta G[u U_j]$. It obtains the four polar components from the meridional metric $h$ and circle radius $l=\sqrt{g_{\phi\phi}}$. In the warped metric, with $H_{ab}=l^{-1}\nabla_a\nabla_b l$, the base Einstein rows are $h_{ab}\operatorname{tr}_h H-H_{ab}$ and the azimuthal row is $-l^2 R_{rxrx}(h)/\det h$. Both $H$ and the base curvature vanish on the oblate background. Varying these identities uses only rational functions, since $\delta\log l=U_{\phi\phi}/(2g_{\phi\phi})$. The angular stencil weights use the positive contraction of $U_i$ with this full Einstein tensor. It equals the DeWitt contraction with its inverse trace reversal $F=\delta G-\sigma\operatorname{tr}_\sigma(\delta G)/2$.

The two projections solve $\Gamma_6 a_0=(4/\epsilon)e_6$ and $\Gamma_6 a_1=2 f_0$, where $e_6$ denotes the last unit vector and $f_i$ is the normalized curvature covector of the corresponding metric. Ordinary basis changes and radial coframe factors are differentiated at fixed $\epsilon$. Stored Taylor grades use $v^{(j)}(r_0)/j!$. Five successive validated solves determine $a_0$ through grade four. The three stencil matrices then give $f_0$ through grade two. Three more solves give $a_1$ through grade two. The second-derivative stencil vanishes identically on the radial rows for $\lambda,V$, which suffices for their first jets in $f_1$.

## Point decision and replay

With $w_{i\lambda}=r^2 f_{i\lambda}$, $w_{iV}=r^3 f_{iV}$ and $\Delta_i=\beta_Vw_{i\lambda}-\beta_\lambda w_{iV}$, the target is

$$
\Omega=\Delta_0\Delta_1'-\Delta_0'\Delta_1=\beta_V^2 W .
$$

Adding any one constant multiple of the first covector to the second leaves $\Omega$ unchanged. The first residual must lie strictly inside the previously accepted open band $(-5.292,-5.291)$. Partial overlap is inconclusive, and disjointness is a structural contradiction. Either strict Wronskian sign certifies independence. It implies one additional scalar condition on the first compact kernel and codimension two on the full compact constrained configuration space in this sector. A zero-containing enclosure leaves this question open. Later compatibility, nonzero all-orders data, an invariant generator domain, evolution, final Dirac classification and physical degree counts remain open.

The checker accepts `--config CONFIG --output OUTPUT`. The intended terminal file is `outputs/second-condition-certificate.json`. It binds the three helper modules and three reports to commit `8d4b6f8d89f6b4a490697ce5266a9f44aeffb7a2`. The stored evidence begins with the rational coefficients of each differentiated angular integrand in the kernels $x^{2n}(1+\delta_0x^2)^{-k}$, whose integrals are $J_{n,k}$ and every exact 24-term alternating moment enclosure. Each angular integral is rounded outward on the $2^{-128}$ grid. Both grade-zero midpoint inverse products, the strict Neumann bound, eight solve records, curvature jets and both physical residual jets support exact arithmetic replay. Derivation of the angular inputs belongs to the frozen geometry code. The eight control groups compare the coframe jets, full covariant Einstein fixtures, Gauss–Codazzi rows, inverse trace reversal, Taylor product rules, validated solves, constant-shift invariance and exact moment/rounding/serialization conventions.

The phases are `input_verification`, `gram_jets`, `einstein_stencils`, `manufactured_controls`, `moment_enclosures`, `first_projection`, `first_curvature`, `second_projection`, `wronskian` and `final_export`. A clean unresolved outcome preserves the completed evidence prefix and has zero acceptance. Structural errors terminate before publication. The supervisor owns terminal acceptance.
