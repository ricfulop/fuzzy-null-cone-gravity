# Wave 24F | Joint F- and D-flatness of the Kappl orbifold witness

**Run status** — Design and canonical gauge chart prepared. The solver requires a committed, enumerated design gate.

| Core link | Track status | Scope |
|---|---|---|
| 3 | PARTIAL | C2 and strict C4 tier A at the operator level, leading order, inherited from X24B. Joint F-flatness is the next condition. |
| 1, 2, 4 and bonus | Outside 24F | This track evaluates the heterotic singlet system. |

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

## Honest Open Limits

The perturbative superpotential coefficients, worldsheet instanton functions, possible additional correlator constraints and higher-order Kähler corrections would be needed to promote a surrogate result to a statement about the compactification. The truncation carries no uniform all-order tail bound at the inherited VEV scales. The geometric moduli and blow-up sector, supersymmetry breaking, physical tier B and M02 proton safety, C3 hierarchies and a Link 4 observable remain open.
