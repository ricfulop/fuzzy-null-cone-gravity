# Exact off-curve graph checker preparation

**Paused work in progress; no scientific invocation authorized or performed.**
This package prepares one exact rejection test for the candidate compact
graph in the [accepted field method](../oblate-compact-graph-identity-preparation-2026-11-28/README.md).
The setting remains the original static, linearized real odd polar
$N=3$, $m=0$, $\ell=1$ sector at $\epsilon=1/100$. The test evaluates a
formal pair $(\widehat r,\widehat\tau)=(3/2,1/2)$; it does not evaluate
the physical function $\tau(r)=10r\arctan(1/(10r))$ at that radius.

## Scientific question and decision

Write $\mathcal P$ for the compact two-profile parametrization,
$\mathcal E_f=\mathcal P^{-1}K_cH\mathcal P$, and
$\mathscr T X=(d_gX)'-e_gX$. The candidate defect is
$$
 \mathscr D=(1,-\mathscr T)\,\mathcal E_f\binom{\mathscr T}{1}
          =\sum_{j=0}^{11} A_j(r,\tau)\partial_r^j.
$$
The upper order bound retains zero slots. The exact-field method proves that
one regular nonzero value of a coefficient in $\mathbb Q(r,\tau)$ rules
out this graph identity on every physical open interval where the coefficient
is defined. This implication uses the transcendence argument in the method
note; an artificial value supplies no physical point value, sign or bound.

| Complete evidence | Outcome |
|---|---|
| All twelve coefficients computed, with at least one nonzero | Graph nonidentity certified; record the lowest nonzero index and its exact value. |
| All twelve coefficients computed and zero | Unresolved: one formal pair does not prove an identity. |
| First required division or pivoted matrix inversion is singular | Unresolved at this formal pair; the exact deciding operand must replay. |
| Failed control, unsupported weight, insufficient precision, malformed evidence, arithmetic disagreement or resource limit | Structural or operational nonacceptance. |

This checker has no accepting graph-identity branch. In particular, a negative
graph result would neither prove $E_\infty=\{0\}$ nor exclude a different
all-orders construction. A formal singularity has no implication for the
accepted physical shell inverses.

## Variable-radius inputs and physical operators

There are 133 primitive angular weights: 21 upper-triangle six-column Gram
entries, 108 full Einstein-stencil entries (three radial derivative orders,
six test columns and six input columns), and the four physical scalar-row
coefficients $a,\beta_\lambda,\beta_X,\beta_V$. Every completed weight must
be reconstructed at variable $r$ as a finite sum of
$c_{n,k}(r)x^{2n}(1+x^2/(100r^2))^{-k}$ before specializing.

The source owns the tensor-to-weight derivation, including fixed-$\epsilon$
coframe restoration, full Einstein variation, angular density, parity,
symmetry and the vanishing radial second-derivative rows. The independent
stdlib replay proves exact cross-multiplied equality between each exported
sparse bivariate rational expression and its moment terms. It does not repeat
the geometric derivation. Raw denominators are monic and nonzero, but the
replay makes no claim of multivariate coprimality. The univariate coefficient
fractions that are actually divided are reduced, coprime and monic.

The physical operator assembly retains the shift derivative columns and takes
formal adjoints with the radial pairing $dr$:
$$
 K=2W^{-1}-J_RA_R^{-1}J_R^*,\qquad
 K_c=K-K\mathscr C^*P^{-1}\mathscr CK.
$$
It uses all three curvature covector rows, with physical factors
$(r^2f_\lambda,f_X,r^3f_V)$. The $X$ residual includes both
$\beta_X$ and $-a(w_V/\beta_V)'$. The
[local projection](../oblate-local-constraint-projection-2026-11-28/README.md)
identifies $K_cH$ with the full Dirichlet acceleration on $E_1$;
the full operator on arbitrary compact data also has its rank-one correction.
This test uses only the local expression in the graph criterion.

## Exact jets and coefficient extraction

All arithmetic is rational, without rounding. The artificial $\tau$ jet
obeys the same derivation as the field:
$$
 r\tau'=\tau-(1+\delta)^{-1},\qquad
 \delta=1/(100r^2),\qquad \tau(3/2)=1/2.
$$
Holding $\tau=1/2$ fixed while differentiating would compute a different
operator. The accepted moment recurrences generate the required angular jets.
Matrix series use exact pivoted grade-zero inverses and the triangular
coefficient recurrence. Both inverse products are checked.

Normalized Taylor coefficients through grade 16 suffice. The first projected
witness has amplitudes through 16 and Einstein pairings through 14. The second
projected witness has amplitudes through 14 and pairings through 12. Thus the
first residual components are known through 12, the second components through
11, and $d_g,e_g$ through 11.

For each $j=0,\ldots,11$, apply the entire operator to the exact polynomial
$X_j=(r-\widehat r)^j/j!$. Its derivatives at the center obey
$\partial_r^kX_j(\widehat r)=\delta_{kj}$, so the output is exactly
$A_j(\widehat r,\widehat\tau)$, with no additional factorial.

| Stage of a probe | Certified Taylor grade |
|---|---:|
| $(\mathscr T X_j,X_j)$ | 10 |
| $q=\mathcal P(\mathscr T X_j,X_j)$ | 9 |
| $Hq$ | 7 |
| $KHq$ | 5 |
| $\mathscr CKHq$ | 4 |
| $\mathscr C^*P^{-1}\mathscr CKHq$ | 3 |
| Two free profiles of $K_cHq$ | 1 |
| Final graph defect | 0 |

Every derivative consumes an available grade. Unknown tails cannot be padded
with zeros, and an accidentally zero leading jet cannot lower the dense
operator order. The exact polynomial probes alone have known zero tails.

## Evidence, validation and authorization

The certificate stores seven ordered evidence blocks: variable-radius specs,
field jets, matrices, two witnesses, graph coefficients, all twelve probe
paths, and the dense defect vector. A decision record outside those blocks
identifies the first singular operand when a stage cannot complete. The replay
reconstructs that stage from its completed predecessors; later blocks stay
null. No certificate-supplied assembly program is executed.

Eight manufactured scientific control groups are specified but remain
unexecuted. The assembled point operators must also pass coefficient checks
for $H=H^*$, $K=K^*$, $\mathscr C\mathcal P=0$,
$\mathscr CK\mathscr C^*=P$, $\mathscr CK_c=0$ and
$K_c\mathscr C^*=0$. A disagreement with these identities is a structural
failure, never evidence against the graph.

Both supported entry points require trusted authorization before importing
scientific modules or dispatching a child. The preparation config has
`launch_authorization: null`. No earlier run window is inherited. The
prospective local budget is one 300-second monotonic envelope starting before
preflight: child deadline at 165 seconds, replay at most 120 seconds and ending
by 285 seconds, and cleanup/publication by 300 seconds. Earlier cleanup uses
the same budget. Aggregate sampled RSS is limited to 2 GiB and scientific
execution to one thread. Sampling is not a hard operating-system memory cap.
Runtime and feasibility within these limits are unmeasured.

Parsing, rational arithmetic, generated polynomials, certificate size and logs
have explicit caps. Exceeding one is operational nonacceptance and cannot
trigger an automatic relaxation. On a clean outcome, the supervisor verifies
the exact archived phase prefix, final raw certificate digest, stable source
snapshots, drained relay and process-group cleanup before publishing terminal
evidence and any acceptance headline.

The [author's saved validation transcript](runner-validation.json) records
44 passing synthetic stdlib tests on the final infrastructure bytes, with an
earlier 38-test transcript preserved. These use artificial fixtures and mocked
dispatch. Independent source reviews and package acceptance are unfinished;
there is no root test rerun. The [pause record](PAUSED.md) identifies the resume
point and the saved editorial direction. No scientific control, graph
evaluation, experiment launch or manuscript build is recorded by this
preparation. Nonzero all-orders data, finite
stabilization, a common invariant domain, well-posed evolution, final Dirac
classification and physical degree counting remain open.
