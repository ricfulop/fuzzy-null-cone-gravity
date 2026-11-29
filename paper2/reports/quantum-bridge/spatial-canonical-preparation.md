# Independent spatial canonical source preparation

Status: implemented and statically reviewed preparation. No preparation call,
control, field evaluation, integral or inverse was executed for this checkpoint.
The York pairings, physical canonical tensor and independent mixed sixth-order
energy remain unavailable. The active response experiment is unchanged.

## Implemented boundary

The new [source compiler](../../verification/quantum_bridge/spatial_canonical_sources.py)
exports

```python
prepare_spatial_canonical(local, basis, *, budget, caps, progress=None)
catalog_to_json(catalog)
```

It takes supplied exact Q, S, first-order metric geometry and all ten raw
tensor polynomials in E0..E4, B0..B4 order. It copies and checks symmetry,
trace, Gaussian transverse conditions, parity blocks, geometry anchors and
the exact Q/S span. Geometry E0 denotes S; it is distinct from the basis
label E0. The compiler performs no geometry reconstruction or York inverse.

For each basis tensor it constructs b1(Q,e_alpha) from the covariant
divergence, retaining inverse-metric and both connection contributions,
and compares it to a separate compact TT contraction. It retains the
complete Cartesian source polynomials and degree bounds, without claiming
a measured harmonic support. All ten vectors and their zero components
remain present.

The full normalized Gram matrix uses all nine tensor entries. General
positive-definite LDL factorization, ten unit-vector inverse solves and two
Q/S span-coordinate solves, reconstruction and inverse checks replace any
assumption that the supplied basis is orthogonal.
The raw commutator integrands already include -1/12. Their exact rational
Gaussian factors use

$$G=\pi^{3/2}\bar G,\qquad
g^{\rm raw}_\alpha=\frac{\pi^{3/2}}{2\sqrt2}J_\alpha
=\frac{\pi^{3/2}}{\sqrt2}\frac{J_\alpha}{2}.$$

The returned deeply immutable catalogue labels g_York, g_total, kappa,
E_c and the Gram-square energy as unavailable. These fields cannot be
inferred from the raw integrals alone. The [canonical interface](fourth-response-canonical-interface.md)
specifies their physical normalization and uncertainty transfer.

## Resources and validation performed

The caller must declare exactly five positive-integer caps. Their structural
ceilings are 500,000,000 exact-work units, 10,000,000 cumulative stored terms,
100,000 terms per polynomial, degree 64 and coefficient size 16,384 bits.
These are rejection ceilings, not estimates of adequate resources. Pair
and scatter reservations precede the owned loops; the caller's shared
exact-product and stored-value budgets are also charged.

Work units are conservative coefficient-operation reservations. Storage
counts cumulative polynomial entries, moment-cache entries and dense
rational cells; it does not bound Python containers or process memory.
Final freezing reuses already immutable dense tuples, avoiding an
uncharged second copy. The catalogue records these limitations explicitly.

Validation at this checkpoint consists of source inspection, independent
hand checks, AST parsing and import only. The import loads standard-library
dependencies and defines the API; it does not invoke the compiler. Static
review checked the source contractions, Gaussian factors, full Gram solves,
zero retention, cap ordering, lossless serialization and immutability repair.
It supplies no executed-control or numerical-accuracy result.

## Held-out fixture and next controls

The [comparison fixture](../../verification/quantum_bridge/spatial_canonical_reference.json)
retains both directions, all ten canonical components and both full Gram
matrices from the archived sixth-energy result. Its source path, run,
commit, byte count and hash are recorded. Metadata comparisons confirm
exact object equality with the selected parent fields. It is never an
input to the compiler or a source of central integration values.

A tracked control suite remains to be implemented and executed. It should
compare both directions' raw factors and full Gram matrices to the fixture;
exercise a rational nonorthogonal shear within a parity block; reject
float/bool coefficients, dependent bases, inconsistent Gamma and rates;
and check cap boundaries, input preservation and deep immutability.
The nonorthogonal control is needed because the natural basis alone would
not exercise the general Gram path.

With basis columns transformed as e'=e M, the expected exact identities are

$$\bar G'=M^T\bar G M,\quad
(\bar G')^{-1}=M^{-1}\bar G^{-1}M^{-T},\quad
b'_\alpha=\sum_\beta M_{\beta\alpha}b_\beta,\quad
g^{\rm raw\prime}=M^Tg^{\rm raw},\quad
q'=M^{-1}q,\quad s'=M^{-1}s.$$

Physical Q and S and their supplied geometry remain fixed. These identities
are future control targets, not a completed basis-transformation experiment.
One concrete choice is M=I+(1/2)U_01-(1/3)U_78, where U_ab has a single
unit entry in row a, column b. Its inverse reverses both off-diagonal signs.
For the mixed direction Q=E1, S=B3, the transformed coordinates are
q'_0=-1/2, q'_1=1 and s'_7=1/3, s'_8=1, with all others zero.
Compare the full source and raw-integrand polynomials, both raw-integral
normalizations and the unchanged b1(Q,S). Recomputed LDL factors need only
satisfy reconstruction; their entries have no asserted linear transform.

## Integration remains a separate implementation

The [radial design](spatial-canonical-radial-design.md) uses exact modal
contractions and proposes integrating the actual nominal piecewise cubic
representation against enclosed Gaussian moments. Public ODE-generated
higher jets are not generally derivatives of that value interpolant, so
they do not automatically justify midpoint or Simpson error bounds for it.

The exterior integration rule, finite resource contract and numerical
reconstruction checks are still open. Physical FD, origin and matching
errors remain distinct from exact polynomial and arithmetic checks. Neither
this compiler nor the held-out fixture establishes an independently integrated
E_c, u4, independent H6, a finite-N four-graviton amplitude or control of the
physical large-N limit.

The [provenance record](data/spatial-canonical-preparation-provenance.json)
pins the reviewed source, fixture, design and durable copies.
