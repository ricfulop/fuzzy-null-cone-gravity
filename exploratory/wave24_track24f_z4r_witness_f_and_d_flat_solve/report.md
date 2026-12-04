# Wave 24F | Joint F- and D-flatness of the Kappl orbifold witness

**HOLD.** V1 is F-OBSTRUCTED for generic constant couplings in the frozen polynomial. V2 is UNDECIDED. No certified joint vacuum triggered Stage 2.

| Core link | Track status | Scope |
|---|---|---|
| 3 | PARTIAL | V1 is excluded under the frozen coupling model. V2 remains open. The inherited leading-order result combines C2 with strict C4 tier A at the operator level. |
| 1, 2, 4 and bonus | Outside 24F | This track evaluates the heterotic singlet system. |

## Task verdicts

| Task | Severity | Verdict and evidence |
|---|---|---|
| 0 · Design gate | VERIFIED_PASS | Frozen in commit `551730e33abf0c7ef3f49911d7d28cd1e6227e14` before Stage 1. The 57 operators (49 through order four and eight above it) cover all 22 audited linear cores, and two Ward identities reduce 18 F-components to 16 equations. The canonical gauge orbit has dimension 13, leaving 15 matter moduli or 21 including T/U. |
| 0 · Controls and replay | VERIFIED_PASS | The positive control passes strict Krawczyk inclusion on three toy draws. The negative control gives the exact unit ideal, and the residual trap at $5×10^{-13}$ fails certification. The exported witness has exact canonical D=0 and a nonzero trilinear coefficient in $F_{n_1}$. |
| 1 · V1 | VERIFIED_PASS | F-OBSTRUCTED, with an exact normalized monomial contradiction, three rational unit ideals and a separate generic incidence deficit of 6. |
| 1 · V2 | OPEN | UNDECIDED. The certificate subset closes its dimension deficit when six affine moduli are included. No interval-certified root in 39 starts over three frozen draws. |
| 2 · Phenomenology | OPEN | NOT-TRIGGERED. Joint-point C2, mass scales, VEV control, tier B and C3 were not evaluated. |
| 3 · Recommendation | OPEN | HOLD. Strict tier A at the operator level retains its inherited leading-order pass. Tier B and M02 are unassessed at a joint point. |

**Tally** — 0 CRITICAL, 0 MAJOR, 0 MINOR, 3 VERIFIED_PASS, 3 OPEN. C1, physical C2, and C3–C5 have no new pass. The work advances Link 3 by restricting the conditions a supersymmetric continuation of the witness would have to meet.

![Exact counts on the symmetry-preserving stratum](figures/constraint_counts.png)

## Stage 1 evidence

### Certified results

In V1, $F_{\bar\phi_2}$ in the frozen polynomial is a single nonzero chart monomial times coupling W019. Its matter part contains powers of $n_3$, $\phi_{11}$, $\phi_{12}$, $\phi_3$, $\phi_6$, the $x_1\bar x_2$ pairing and the $x_1x_4x_5$ baryon. Canonical D-flatness and the all-nonzero requirement make each factor nonzero. After division, the exact rational draws give coefficients −7, −3 and 2 in units of 1/8, so each saturated ideal is the unit ideal. In V1 the coupling ensemble also excludes zero for W019 by construction. [Exact elimination](solutions/V1_elimination.json)

Independently, for an 11-row subset of F-equations the normalized exponent lattice has rank 5. A different coefficient appears in each row of that subset with a nonzero evaluation and contributes to no other retained row. This gives a coefficient incidence deficit of 6 with T/U frozen. Adding six independent affine T/U directions removes this deficit. The result describes the inspected subset and gives neither an existence proof nor a no-go for V2. [V2 incidence screen](solutions/V2_elimination.json)

There is also a cutoff-independent V1 argument conditional on freely variable coefficients. Each of the 16 retained component equations has a distinct pivot coefficient that appears in no other retained row and multiplies a nonzero chart monomial. For the four independent y-equations the pivot terms are the four low-order brackets involving y₁ or y₂ whose second Ward-dependent equation was omitted. For the isolated scalar and x-equations the pivots are single-row monomials. This still gives codimension 16 on the 15-complex-dimensional matter quotient after any finite polynomial augmentation with independent coefficients. This argument does not require the additional terms to be small. Actual string amplitudes with coefficient relations are outside its scope.

### Numerical diagnostics

The pre-registered search used the exported gauge orbit and twelve seeded nonzero starts per draw. The supremum residual is for the monomial-normalized, row-scaled equations in the search coordinates. Residual magnitudes across independently scaled draws are diagnostics. The Krawczyk intake threshold was $10^{-8}$.

| Variant | Draw 240601 | Draw 240602 | Draw 240603 | Joint certificates |
|---|---:|---:|---:|---:|
| V1 | 0.777778 | 0.558493 | 0.771106 | 0 |
| V2 | 0.169493 | 0.160024 | 0.073103 | 0 |

No VEV minimum was measured over certified joint points, since the certified set was empty. Stage 1 took 11.234 local CPU seconds in the guarded run. The search artifacts preserve every attempt. [V1 starts](solutions/V1_search.json), [V2 starts](solutions/V2_search.json)

**Single next computation on HOLD** — A C1 input preflight, estimated at 4 local core-hours after receipt of the needed string amplitude data. Derive the allowed leading T/U dependence for this stratum, keep S and the blow-up modes explicit, and test the resulting sparse coefficient equations for a joint root in the physical modulus patch. A small first problem is the eight-equation block involving two neutral matter products and six T/U offsets. Check its projected elimination before attempting the remaining equations and the positive Hessian. This is an estimate for the preflight. Computing string amplitudes or establishing complete stabilization has no validated cost here.

## Frozen construction

This track uses the Kappl et al. embedding and spectrum with the E.2 negated weights, physical minus sign for printed hypercharge, and hidden doublet slots ordered z, y. The 24B lift and VEV certificate and the exact X24B spectrum are in [frozen inputs](inputs/PROVENANCE.md). Kappl et al. motivate including T/U-dependent couplings when counting perturbative F-equations and flag loss of control at large VEVs. V2 implements an independent affine holomorphic jet, a part of this track's model specification. [Kappl et al., sections 2–3 and Appendix E](https://www.alphaxiv.org/abs/1012.4574)

### Gauge chart and the moment map

The fixed field components depend on the eigenvalues of both lifts. The calculation reduces the hidden invariant generators to singlet letters, fundamental–dual pairings, SU(3) determinants and SU(2) epsilon brackets. The derivatives are formed from explicit epsilon signs and charge sums. Any purely active W term is excluded by the odd-lift character. At the fixed point W and its derivatives along active fields and neutral T/U moduli vanish. Outside the active fields only a parity-even component with odd-lift phase 1/2 and trivial representation under the unbroken gauge group can have a first derivative.

The SU(3) plane containing x₄ and x₅ is orthogonal to the axis of x₁, x̄₁ and x̄₂. Canonical D-flatness requires the plane block of the positive sum of the two rank-one matrices from x₄ and x₅ to be scalar. Since both vectors are nonzero, the scalar is positive. A 2×2 matrix whose product with its adjoint is scalar is a scaled unitary. Thus x₄ and x₅ are orthogonal and have the same norm. A compact plane rotation and phases give the aligned chart. The fixed rational rotation with entries 3/5 and 4/5 restores the 28 nonzero entries when both aligned columns are nonzero. The full set of relevant SU(3) baryons on this chart includes x₁x₄x₅, which is nonzero when those three aligned fields are nonzero. The hidden SU(2) doublets occupy individual opposite axes.

Write the independent Cartan moment conditions as $\sum_i q_i |x_i|^2+\xi=0$. A strictly positive witness solves $\sum_i a_i q_i=-\xi$. For any all-nonzero chart point $x$, minimize

$$
    \Phi(t)=\sum_i |x_i|^2\exp(q_i\cdot t)+\xi\cdot t.
$$

The function is strictly convex because the $q_i$ span the Cartan directions in the chart. Substituting $\xi=-\sum_i a_i q_i$ expresses it as a sum of one-variable coercive functions of $q_i\cdot t$. It therefore has a unique real critical point. The rescaling $x_i\mapsto x_i\exp(q_i\cdot t/2)$ is a complex gauge transformation and preserves F-flatness. This proves exact canonical D-flatness for a certified nonzero chart root. The gauge representative can be estimated numerically for reporting VEVs using $\sqrt{c n^2/(192\pi^2)}/\eta$.

### Ward identities

Gauge invariance gives $\sum_i (A\phi)_i F_i=0$, including $A=q$ for each abelian charge. Tangents of the joint centralizer point entirely along active directions and contribute zero on the fixed space. Each off-diagonal SU(2)$_y$ generator points along the odd partners of the three doublets on one axis. The two identities can solve for $F_{y_1}$ and $F_{y_2}$ because their corresponding active components are nonzero on the stratum. The other retained equations are kept even when individual coefficients vanish at special modulus values.

### What the obstruction criterion tests

The finite polynomial contains every allowed product through dressing order four and one shortest dressing for each otherwise uncovered allowed linear core. The charge lattice with cyclic torsion describes the complete all-order support. An exactly verified positive neutral relation allows any signed solution in that lattice to be shifted to nonnegative exponents. The finite polynomial keeps the linear cores without assigning an all-order superpotential.

A row can be divided by any nonzero chart monomial. The resulting exponents live in an integral lattice whose rank bounds the dimension of the matter torus seen by that subset of normalized equations. If the coefficient-to-F evaluation has full row rank throughout the nonzero stratum, its incidence variety has codimension equal to the number of rows over every base point. An exponent-rank deficit, allowing the six modulus offsets in V2, forces the projection into coefficient space to be proper. The rank check uses an independent coefficient pivot for each retained row. The rational saturated Gröbner replay separately computes an empty specialization when available. An empty specialization on its own supplies no genericity proof.

## Reproduction

The guard enforces the 1-minute load threshold before launching a serial local job. Python, SciPy, NumPy and SymPy are required. The figure additionally uses Matplotlib and macOS Arial.

```sh
python3 -B job.py freeze_terms.py
python3 -B job.py reproduce.py stage1
python3 -B job.py lean_replay.py
python3 -B job.py figures/plot_counts.py
python3 -B job.py -m pytest -p no:cacheprovider -W error -v
```

Lean 4.36.0 checks 57 individual operator charge sums, the modulus and equation arithmetic, and the rational inequality for the toy interval. Four-dimensional gauge geometry, coefficient incidence, and the genericity interpretation are written arguments supported by the machine-readable input checks. Three live Lean mutations of a charge sum, a count, and the strict inequality fail compilation.

## Honest Open Limits

The perturbative superpotential coefficients, worldsheet instanton functions, possible additional correlator constraints and higher-order Kähler corrections would be needed to promote a surrogate result to a statement about the compactification. The truncation carries no uniform all-order tail bound at the inherited VEV scales. The geometric moduli and blow-up sector, supersymmetry breaking, physical tier B and M02 proton safety, C3 hierarchies and a Link 4 observable remain open.
