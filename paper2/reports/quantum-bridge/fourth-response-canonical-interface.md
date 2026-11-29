# Canonical input contract for the independent fourth response

Status: analytic interface preparation, not a numerical result. The live
third-response calculation is unchanged. This note refines the canonical
step of the [unreduced reference design](unreduced-sixth-order-reference.md)
and the units documented in
[`sixth_canonical_terms.py`](../../verification/quantum_bridge/sixth_canonical_terms.py).
The independent route must recompute the spatial pairings below; the exact
production coefficients are held-out comparison targets only.

The conventions were inspected in source `6d0b850bc8094120d1a698470d62e504675db831`.
An independent read-only audit checked the contractions, normalization and
error-transfer formulas, including the quadratic cross-error term. No
constructor, quadrature, inverse or control function was executed for this note.

The later [source-preparation checkpoint](spatial-canonical-preparation.md)
implements the exact catalogue and records its static review. The
[radial integration design](spatial-canonical-radial-design.md) remains
prospective; neither checkpoint supplies a numerical canonical tensor.

## Physical basis and source construction

Use all ten raw tensor fields e_alpha, ordered E0 through E4, then B0 through
B4, each including its exp(-r^2/2) envelope. S remains the physical dual-Gram
momentum field. Define the full physical Gram matrix

$$G_{\alpha\beta}=\int e_\alpha:e_\beta\,d^3x.$$

Verify its exact normalized Gaussian moments from these supplied polynomials;
do not assume a diagonal matrix or change to an oscillator basis. The same
anchored geometry through first order suffices to construct the ten localized
vector sources b1(Q,e_alpha), without ten new York solves or ten geometry
reconstructions. One independent construction is the first coefficient of
the covariant divergence of the raw momentum tangent. Writing
E1_alpha=(Q e_alpha+e_alpha Q)/2, it is

$$
b_{1,i}(Q,e_\alpha)=\partial_j(E_{1,\alpha})_{ij}
 -Q_{ja}\partial_a(e_\alpha)_{ij}
 -\Gamma_{1,ji}^{k}(e_\alpha)_{kj}
 -\Gamma_{1,jj}^{k}(e_\alpha)_{ik}.
$$

Derivatives act on the complete Gaussian fields. These source polynomials
carry rate beta=1. Retaining both connection contractions before simplifying
keeps the construction tied to the supplied metric/inverse/Gamma convention.
Compare the reconstructed source with the separately anchored compact b1
identity; do not use that identity as both implementation and expected value.

Recompute, with the independently obtained W1,

$$g_\alpha=-\frac1{12}\int\operatorname{tr}([Q,e_\alpha][Q,S])\,d^3x
              +2\int b_1(Q,e_\alpha)\cdot W_1\,d^3x.$$

The first integrand has Gaussian rate 2; the second has a localized Gaussian
source times the computed W1 continuation. Preserve its complete exterior
Laurent part and Gaussian remainder in tail quadrature. All ten component
records, including components expected to vanish, remain in the result.
Record raw and York contributions separately to expose cancellation. Radial,
angular, matching-radius and first-field refinements remain distinct evidence.

## No extra normalization in the spatial path

The spatial integrals above already give physical g. Solve

$$\kappa=G^{-1}g,\qquad E_c(x)=\sum_\alpha \kappa_\alpha e_\alpha(x),\qquad
I_{\rm Gram}=g^TG^{-1}g.$$

The coefficients kappa correspond to the archived `Ec_value` field, not
`c_value` or `c_bar`. Those latter keys name the distinct scalar-pairing
vector with components <S:e_alpha,C(14*s2-6*R2)>. They are not inputs to the
independent E_c construction.

Supply this physical E_c to `fourth_point`. Its momentum correction subtracts
E_c; individual coefficients need not be positive. Add I_Gram exactly once
after the nine spatial energy families are integrated. The unreduced route
adds no separate production c-vector contraction: its canonical dependence
already enters B4 and the explicitly solved u4.

For comparisons only, the archived convention is

$$G=\pi^{3/2}\bar G,\qquad
g=\frac{\pi^{3/2}}{\sqrt2}\bar g,\qquad
\kappa=\frac1{\sqrt2}\bar G^{-1}\bar g.$$

Consequently I_Gram is pi^(3/2)/2 times
bar(g)^T bar(G)^(-1) bar(g). These factors convert archived normalized
coefficients; they must not multiply an already physical spatial result.

## Conditional transfer of canonical integration errors

Hold the other computed fields fixed. If componentwise bounds e_g satisfy
abs(delta g)<=e_g and G is exact, then

$$|\delta\kappa|\le |G^{-1}|e_g,$$
$$|\delta I_{\rm Gram}|
 \le 2\,|G^{-1}\widehat g|^T e_g
       +e_g^T|G^{-1}|e_g.$$

Here the central coefficient map is evaluated exactly; finite-precision
matrix solves and summation require their own arithmetic allowance. These
inequalities propagate actual bounds, not refinement differences promoted
to certified errors. The linear E_c transfer can keep separate ledgers.
For the quadratic Gram term, use their total e_g or explicitly retain cross
terms: splitting e_g=e_a+e_b introduces 2*e_a^T*abs(G^(-1))*e_b in addition
to the two individual quadratic terms. Adding separate Gram bounds computed
at the same central g would omit that contribution. If any included ledger
is only an FD/refinement indicator, the combined quantity remains diagnostic.

The local recursion gives, without eliminating the central fourth response,

$$\delta s_4=-2S:\delta E_c,\qquad
\delta F_4=-2S:\delta E_c,\qquad
\delta u_4=\mathcal C\delta F_4.$$

Let E_Ec(x) bound the absolute tensor error in E_c, and let
v_plus=C b_plus for a positive scalar majorant b_plus>=abs(B2). Positivity
of C and its adjoint identity give the conditional physical-energy bound

$$|\delta H_6|\le |\delta I_{\rm Gram}|
 +\int (14|u|+2v_{\rm plus})\,|S|:E_{E_c}\,d^3x.$$

The central reference still solves u4 and integrates -B2*u4 explicitly;
the adjoint identity here is only for error transfer. Origin, core FD and
first-field errors not covered by e_g remain separate. No whole-field or
full H6 certificate follows from the present sampled first-response checks.

## Required integration boundary

Before accepting a fourth-response or full-energy result, retain the ten
computed g values, Gram solve residuals, physical E_c coefficients, separate
quadrature/tail/refinement evidence and comparison with archived quartic
derivatives. The exact symmetries g(Q,-S)=-g(Q,S), g(-Q,S)=g(Q,S) and cubic
joint scaling supply additional wiring checks. At Q=0, g and E_c vanish;
the pure-momentum 77 reduction remains a check only after the independent
solves and integrations are performed.

This input contract does not resolve u3/W2 convergence, F4 angular closure,
its bare T:T exterior, the full mixed-functional comparison, the four-point
loop or the relation to Paper I's distinct regulator. It supplies neither a
new scientific invocation nor a gravitational corner-state count.
