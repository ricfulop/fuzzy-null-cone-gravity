# Wave 16 Track 16A: F11 Standard Model over P39 (exact geometry, flux and spectrum)

**Overall verdict: HOLD.**

The P39 base, the explicit smooth fourfold and the QSM flux checks are exact and pass. The track does not deliver the two-sided spectrum target.
- **Integrality.** Three-family flux integrality reduces to one undecided 3-divisibility question; every lattice-theoretic necessary condition passes.
- **Genus-10 curves.** On the three genus-10 curves, no toric root bundle reaches (3,0). Every toric degree-12 bundle has h0 of 4 or 6, exact and two-sided.
- **Genus-82 curves.** The lepton/Higgs and d^c curves are nodal in every F11 instance, with 18 nodes each. Their induced bundles cannot be expressed through toric or Yukawa-locus divisors, so their (h0, h1) is **OPEN**.
- **Adjoints.** Each non-abelian 7-brane stack carries one massless adjoint chiral at the zero-mode level.
- **No KILL.** Nothing here is a certified obstruction of the target, so no KILL is recommended and the P^3 fallback is not triggered.

Everything is computed locally on CPU. Remote spend is $0; nothing was pushed and no PR was opened.

Severity labels used: CRITICAL, MAJOR, MINOR, VERIFIED_PASS, OPEN.

**Certified** means exact rational or integer arithmetic, or a Groebner basis over GF(p) lifted to QQ by a stated argument. **Numerical** means a mod-p value without a matching lower bound. Each claim is tagged.

## Severity tally

| Label | Count | Items |
| --- | --- | --- |
| CRITICAL | 0 | none |
| MAJOR | 3 | M1 nodal genus-82 curves; M2 toric roots miss (3,0) on genus-10 curves; M3 one adjoint chiral per non-abelian stack |
| MINOR | 3 | m1 arXiv:2102.10115 (B.6) text-layer sign typo; m2 dimension-4 operators geometrically allowed; m3 D3-7 states only conditional |
| VERIFIED_PASS | 12 | V1-V12 below |
| OPEN | 7 | O1-O7 in Honest Open Limits |

## Per-task verdicts

| Task | Verdict | One line |
| --- | --- | --- |
| 1 Geometry | PASS (VERIFIED_PASS) | Kbar^3 = 18, explicit smooth integer instance (Groebner certificate), intersection ring, c2(B), chi = 558, Hodge (13,4,76,392), N_D3 = 22, 22 Kahler generators, positive volume point |
| 2 Flux | HOLD | primitivity, masslessness and chirality 3 pass; shifted integrality: necessary conditions pass, toric sufficiency fails (order-3 class), 6G4 3-divisibility OPEN |
| 3 Spectrum | HOLD | genus 10/82 and degree 12/84 re-derived; genus-10: exact h0 of every toric degree-12 bundle is 4 or 6 (target (3,0) not reached by toric roots); genus-82: nodal curves, OPEN |
| 4 No extra light states | HOLD | no chiral exotics (certified); 1 adjoint chiral per non-abelian stack (MAJOR); D3-7 and vector-like curve states OPEN |
| 5 Yukawa | HOLD | loci, counts (18/36/18), transversality and evaluation maps given; generically nonzero; rank 3 OPEN |
| 6 Fallback | NOT TRIGGERED | no certified, scope-stated obstruction of Tasks 2-4 |
| 7 Handoff | PASS | p39_geometry_handoff.json and p39_spectrum_handoff.json, strict JSON |

## Task 1 - Geometry (Verdict: PASS)

Inputs: the Cox grading and SR ideal of arXiv:2102.10115 Eqs. (B.46)-(B.47). The rays are re-derived as the kernel of the grading (decision D01).

**Certified, exact:**
- V1. **Fan.**
  - Ray set: rays v1..v11, with 18 maximal cones, all unimodular. There are 27 two-sided walls and the Euler number of the sphere is 2.
  - Polytope: the polytope is reflexive with vertices v1, v3, v6, v11. The facet-interior rays are 4, 5, 7, 9 and the edge-interior rays are 2, 8, 10.
- V2. **Intersection numbers.**
  - Kbar^3 = 18, and c1.c2(B) = 24, so chi(O_B) = 1.
  - c2.D_i = (9, -2, 9, -4, -4, 4, -4, 8, -4, 8, 4).
  - Kbar^2.D_i = (3, 0, 3, 0, 0, 6, 0, 0, 0, 0, 6).
  - The full nonzero triple-intersection table is in the geometry handoff.
- V3. **Kahler cone.** It has 22 generators, and the Mori cone is dual to 17 wall curves. Positive point: J = sum of the generators = (1, 9, 27, 10, 28, 29, 38, 57) in the basis (D1, D5..D11). This gives J^3 = 319086 and volume 53181, with every wall curve of volume at least 1.
- V4. **Fourfold.**
  - Y4 is an F11 hypersurface in X5 = P39 x P_F11.
  - chi(Y4) = 558 (from Chern classes), so chi/24 = 93/4.
  - int c2^2 = 666 and Todd chi(O_Y) = 2.
  - Hodge numbers (h11, h21, h31, h22) = (13, 4, 76, 392) from the Batyrev/KLRY formulas. They are cross-checked by chi = 48 + 6(h11 - h21 + h31) and by the Lean relations.
- V5. **Explicit instance.**
  - Coefficients: seed 20261203, nonzero integers in [-5, 5] on the 12 points of Delta_M; frozen in data/instance_coefficients.json.
  - Y4 smoothness: the reduced Groebner basis of (F, dF) is {1} on all 126 affine charts over GF(32003) and over GF(1000003).
  - Lift to QQ: the family is projective over Spec Z_(p), so its non-smooth locus is closed with closed image. Since it misses the closed point, the generic fibre over QQ is smooth.
  - The six surfaces V(s_i) and the three genus-10 curves are certified smooth the same way.
  - Method and bound: exact Groebner bases (no tolerance); one good prime suffices.
- V6. **D3 count.** N_D3 = chi/24 - (1/2) G.G = 93/4 - 5/4 = 22, re-derived exactly and also checked in Lean.
- V7. **Vertical-divisor data for E3 analysis** (h^{0,q} of the vertical divisor D-hat, Todd cross-checked):
  - D2, D6, D11: (1,0,0,0) with chi = 1. These are the rigid E3 candidates.
  - D1, D3: (1,0,0,1).
  - D4, D5, D7, D9: (1,1,0,0).
  - D8, D10: (1,0,5,0) with chi = 6.
- V12. **16B cross-check.** Kbar^3, h11(B) = 8, chi, the Hodge numbers and N_D3 all agree with 16B's independent relay (decision D20). Nothing was copied.

## Task 2 - One global flux (Verdict: HOLD)

**Flux.** G4 = (5/6)[e4.(e4+Kbar) + e1.Kbar/2 + Kbar.(e2+2u)/3] + (1/6) Kbar.sigma, with sigma = e4 - v - Kbar + e1/2 + e2/3 + 2u/3 (arXiv:1903.00009 (A2)-(A3)).

**Certified, exact:**
- V8. **Physical conditions.**
  - G4.D_a.D_b = 0 for all base divisors, and G4.D.D_a = 0 for every divisor D and every Cartan D_a. Together these give primitivity, Lorentz invariance and unbroken non-abelian gauge symmetry.
  - G4.sigma.D_a = 0 for all D_a, so there is no Stueckelberg mass and U(1)_Y stays massless.
  - The physical vertical flux space is one-dimensional (computed, decision D08).
- V9. **Spectrum checks.**
  - The chirality is 3 on all five matter curves.
  - All anomaly sums vanish, the Witten doublet number is 12, and there are no chiral exotics; these sums are in Lean.
  - (1/2) G.G = 5/4, G.c2 = -21 and c2.c2 = 666.
- m1 (MINOR). The (B.6) text layer of arXiv:2102.10115 has sign typos and fails verticality (G.Da.Db = 20). The (B.7) cycle A' equals 18 G4 exactly (decision D04).

**Shifted integrality** (exact; scope stated):
- Lattice. L_Z is the image of H^4(X5, Z), i.e. the span over Z of all products D_I D_J of the 18 toric divisors of X5 restricted to Y4. It has rank 33 on Y4 after numerical equivalence. Its Gram matrix has non-unit Smith invariants (2,2,2,2,6,6,30,30,90), so |disc| = 46656000. L_Z contains every matter surface of (B.11).
- Necessary conditions:
  - (G4 + c2/2).l is an integer for every l in L_Z: PASS.
  - The Wu formula x.x = c2.x (mod 2) holds on all D_I D_J.
- Sufficient condition: G4 + c2/2 is **not** in L_Z. It is an element of order 3 in L_Z^*/L_Z; min n with nG4 in L_Z is 6, and A' = 18 G4 lies in L_Z.
- New this round: isotropy and Wu on the overlattice.
  - x = G4 + c2/2 has x.x = 148, an integer, and x.c2 = 312, so x.x - x.c2 = -164 is even.
  - Hence L_Z + Z x is an integral lattice obeying Wu, and no lattice-theoretic obstruction exists.
  - Non-toric cycles. Each K3 stack meets D8 and D10 in 6 fibres c_k (rays interior to an edge with l*(Theta*) = 5). The surfaces c_k x (Cartan fibre curve e2, u or e1) are integral algebraic cycles outside L_Z. x pairs with all of them to 0, since Kbar.c_k = 0. So no obstruction comes from them either (data in the geometry handoff).
- Reduction. x lies in H^4(Y, Z) iff 2 G4 lies in H^4(Y, Z), iff 6 G4 = A'/3 is 3-divisible in H^4(Y, Z). **OPEN (O2).**
- Toric-certified fluxes. lambda G4 + c2/2 lies in L_Z exactly for lambda in {+-3, +-9, +-15} (within |lambda| <= 20). Only lambda = +-3 is tadpole-allowed, with 9 families and N_D3 = 12 (Lean: certified_flux_only_pm3).

**Deligne refinement.**
- Rational level. The Deligne class is the Q-cycle A = A'/18 built from toric subvarieties, with A' integral (B.7). The induced bundle on a matter curve C_R is L_R = K_{C_R}^{1/2} (x) O(pi_*(A.S_R)), of degree (g - 1) + chi.
- Genus-10 curves. This gives deg 12 = 9 + 3, and in Pic(C) (x) Q it is (2/3) Kbar|_C. The toric degree-12 classes form exactly the cube roots 4f + j t of 2 K_C, where t = D6|_C - 2 D1|_C is 3-torsion and nontrivial (certified).
- Abel-Jacobi part (argument, not machine-certified). H^3(Y) (h21 = 4) is carried by the vertical divisors over D4, D5, D7, D9, which have b1 = 2 and do not meet any matter curve since Kbar^2.D_i = 0. Hence the Abel-Jacobi part of the Deligne class does not move the induced bundles. They are fixed by the integral Hodge class, and that class is exactly what O2 leaves undecided.

## Task 3 - Vector-like spectrum on the matter curves (Verdict: HOLD)

**Certified, exact (genus and degree):**

| curve | locus | p_a | nodes | geometric genus | chi | deg L |
| --- | --- | --- | --- | --- | --- | --- |
| (3,2)_1/6 | V(s3, s9) | 10 | 0 | 10 | 3 | 12 |
| (3b,1)_-2/3 | V(s5, s9) | 10 | 0 | 10 | 3 | 12 |
| (1,1)_1 | V(s1, s5) | 10 | 0 | 10 | 3 | 12 |
| (1,2)_-1/2 | V(s3, P_H) | 82 | 18 (at Y4) | 64 | 3 | 84 |
| (3b,1)_1/3 | V(s9, P_R) | 82 | 18 (at Y5) | 64 | 3 | 84 |

The genus formula is 2g - 2 = 18 (d1 + d2 - 1) d1 d2, giving 10 and 82. The induced degree is g - 1 + chi, giving 12 and 84 = g + 2. Both are re-derived in Python and Lean.

**M1 (MAJOR, certified): the two genus-82 curves are never smooth in B.**
- Structure. P_H = s2 s5^2 + s1(s1 s9 - s5 s6) lies in (s1, s5)^2, and P_R = s3 s5^2 + s6(s1 s6 - s2 s5) lies in (s5, s6)^2. So V(s3, P_H) is singular along Y4 = V(s1, s3, s5), and V(s9, P_R) along Y5 = V(s5, s6, s9), for every F11 instance.
- Instance. For our instance the singular scheme has length 18, equals the transverse Yukawa locus as a scheme and misses the toric boundary. So the curves have exactly 18 ordinary nodes, at the lepton and u^c d^c d^c couplings (both primes; data/curve_singularities.json).
- Consequence. "Genus 82" is the arithmetic genus of a nodal curve, and the normalization has genus 64. The brief's "smooth matter curve" for these two representations therefore has to be the normalization or the curve inside Y4; which one carries the zero modes is not settled here.

**Genus-10 curves: method.**
- Ingredients:
  - Twist: D' = L + k Kbar, with toric vanishings checked by the exact Cox-Little-Schenck engine.
  - Evaluation divisor: Z = V(e) for an explicit section e of k Kbar. It lies inside the torus, checked by length(A_Z) = k Kbar.C.
- Formula: h0 = #P_D' - dim W - rank(ev).
- Upper bound: computed over GF(32003) and GF(1000003). Semicontinuity on the flat complete intersection over Z_(p), whose special fibre is certified smooth, bounds the QQ value.
- Lower bound: explicit Cox-monomial sections whose rank modulo the curve ideal is computed mod p. A primitive QQ relation would reduce to a GF(p) relation by flatness, so the GF(p) rank is at most the QQ rank (decision D15).
- Sanity checks: h0(O) = 1, so the curves are connected, and h0(3D6 - Kbar) = 1, since K_C ~ 3a.
- Twist bookkeeping for 2D6: k = 3, #P_D' = 190, h0(C, D') = 57 (equals Riemann-Roch) and length(A_Z) = 54.

**Certified, two-sided exact h0 over QQ** (identical on all three genus-10 curves; f = D1|_C, a = D6|_C, t = a - 2f):

| bundle on C | class | deg | h0 upper (GF(p), both primes) | h0 lower (explicit sections) | h0 = | h1 = |
| --- | --- | --- | --- | --- | --- | --- |
| t = D6 - 2D1 | 3-torsion | 0 | 0 | 0 | 0 | 9 |
| 2D6 | 4f + 2t | 12 | 4 | 4 (x11 x1^i x3^{2-i}, x6^2) | 4 | 1 |
| 2D11 | 4f + t | 12 | 4 | 4 (x6 x1^i x3^{2-i}, x11^2) | 4 | 1 |
| D6 + D11 | 4f | 12 | 6 | 6 (x1^i x3^{4-i}, x6 x11) | 6 | 3 |
| 3D1 | 3f, theta char. | 9 | 4 | 4 | 4 | 4 |
| D6 | 2f + t | 6 | 1 | 1 | 1 | 4 |

**M2 (MAJOR, certified, scope-limited).**
- Result. On each genus-10 curve the toric Picard image restricted to C is Z f + (Z/3) t. Every toric degree-12 bundle (exactly 4f, 4f + t, 4f + 2t) has h0 at least 4. **No toric root reaches the (3,0) target**: each would add at least one vector-like pair of Q, u^c or e^c.
- Why. The curves are trigonal with an unbalanced scroll: h0(3f) = 4 and h0(4f) = 6.
- Scope. This does not decide the spectrum of the actual flux. The induced cube root is non-toric whenever the integral flux class lies outside L_Z, which O2 leaves open.

**Genus-82 curves (OPEN, O1).**
- Every toric restriction to these curves has degree in 9Z (Kbar^2.D_i in {0, 3, 6} times 3). Every full Yukawa locus, and every node-preimage set, has degree in 18Z. Since 84 = 9*9 + 3, the induced bundle has no representative in their span: it is necessarily a genuine root of order divisible by 3.
- Relations on the normalization (exact): div(s5) = Y1 + Y4~, div(s1) = Z12 + Y4~ and div(s9) = Y1 + Y2 on the Higgs curve; the analogous relations hold on the d^c curve. They fix the root torsor but not the root.
- The (h0, h1) = (4,1) target on the lepton/Higgs curve is **not** delivered. A nodal-limit count would give upper bounds only, so it was not used.

## Task 4 - No extra light charged states (Verdict: HOLD)

- VERIFIED_PASS: the only charged codimension-two loci of F11 are the five SM curves (arXiv:1503.02068 Table 1, recomputed transversality). With chirality 3 on each, there are no chiral exotics, and the spectrum is anomaly free (Lean `anomalies_cancel`).
- **M3 (MAJOR, certified at zero-mode level).**
  - Stacks: the SU(3) stack V(s9) and the SU(2) stack V(s3) are smooth K3 surfaces, with h^q(O_S) = (1, 0, 1) from the exact toric Koszul sequence and K_S = O_S.
  - Count: the twisted 7-brane theory therefore gives h^{1,0} + h^{2,0} = 1 adjoint chiral (8,1)_0 and one (1,3)_0. The Cartan flux on the stacks vanishes, so the count is unshifted.
  - Mass: these states are vector-like (real representations). Whether the flux superpotential lifts them is not computed (O5).
- Matter curves: vector-like pairs depend on the actual roots (O1, plus Task 3). The conditional statement "if the genus-10 bundles were toric, at least one extra pair per curve" is certified.
- m3 (MINOR): D3-7 states. With N_D3 = 22 the D3 positions are moduli. Charged D3-7 zero modes appear only for D3-branes on V(s3) or V(s9); stabilization is not computed (O6).

## Task 5 - Yukawa handoff (Verdict: HOLD)

| point | locus | coupling | points (GF(32003), GF(1000003), QQ) | transverse |
| --- | --- | --- | --- | --- |
| Y1 | V(s3,s5,s9) | Q u^c H_u (up) | 18, 18, 18 | yes |
| Y2 | V(s3,s9,s1 s6 - s2 s5) | Q d^c H_d (down) | 36, 36, 36 | yes |
| Y4 | V(s1,s3,s5) | L e^c H_d (lepton) | 18, 18, 18 | yes |
| Y6 | V(s1,s5,s9) | (3b,1)_-2/3 (3b,1)_1/3 (1,1)_1 | 18 | yes |
| Y3 | V(s3,s6,s9) | (3,2)(3,2)(3b,1)_1/3 | 18 | yes |
| Y5 | V(s5,s6,s9) | u^c d^c d^c | 18 | yes |

- Location: all points lie in the torus (boundary check, both primes).
- Evaluation map: Y^R_ij = sum over the points p of psi_i(p) chi_j(p) phi(p), equivalently Tr_{A/Q}(h psi_i chi_j) on A = Q[t]/I_Yk.
- Generic nonvanishing: up, down and lepton are generically nonzero, since each is realised at transverse codimension-three points.
- Rank 3: **OPEN (O4)** for all three. A rank-3 claim needs a nonzero 3x3 determinant from the actual zero modes, and the Higgs-curve sections and the induced roots are not available.
- m2 (MINOR): the couplings Q d^c L (Y2), L L e^c (Y4) and u^c d^c d^c (Y5) are geometrically allowed (dimension-4 operators).

## Task 6 - Matter-parity P^3 fallback (Verdict: NOT TRIGGERED)

The trigger requires Tasks 2-4 to be certified obstructed, with a scope statement. That is not met: integrality (O2) and the induced roots (O1, O3) are undecided, not obstructed. M2 excludes only toric roots. The fallback (arXiv:1807.01320) was therefore not run (decision D19), and there is no KILL recommendation for P39.

## Task 7 - Handoff files (Verdict: PASS)

- `p39_geometry_handoff.json` contains:
  - Base: rays, SR ideal, cones, triple intersections, c2.D_i, Kbar^2.D_i, the Picard basis, kappa_abc, the Mori and Kahler cones, the Kahler point and the volume quadratic forms.
  - Fourfold: chi, Hodge numbers, c2 and Todd.
  - Per-divisor E3 data and the 7-brane stacks with h^q(O_S).
  - Flux: the class, all checks, the integrality record with scope, isotropy and Wu, and N_D3.
  - The explicit instance with its smoothness certificates.
- `p39_spectrum_handoff.json` contains:
  - Per curve: locus, genus, nodes, degree, chi, the toric bundle table with upper and lower bounds and explicit sections, and the status.
  - The light spectrum, including adjoints and D3-7 states.
  - Yukawa points, counts, transversality and the evaluation map.
- Lean (`lean/Track16A.lean`):
  - 28 theorems, pure Init, 0 warnings, 0 sorry, no native_decide.
  - Axioms are a subset of {propext, Classical.choice, Quot.sound}.
  - 7 live mutations, each rejected (data/lean_check.json).
  - Scope: integer and rational bookkeeping only; the geometric inputs are Python literals (decision D21).
- Figures (Arial, 300-dpi PNG + PDF):
  - `figures/fig1_genus10_h0`: exact h0 of the toric bundles on the genus-10 curves.
  - `figures/fig2_flux_tadpole`: N_D3 against family number, with the toric-certified fluxes marked.

VERIFIED_PASS items:
- V1-V9 above.
- V10: Yukawa transversality and counts.
- V11: Lean bookkeeping.
- V12: the 16B cross-check.

Reproduce:
- `python3 reproduce.py` runs the pure-Python stages (seconds).
- `python3 reproduce.py --singular` re-runs the Groebner certificates through uv (about 20 minutes, local CPU).
- Tests: `PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_wave16_track16a.py`.

## Honest Open Limits

- **O1. Lepton/Higgs and d^c curves.**
  - No (h0, h1) is computed, so the (4,1) and (3,0) targets are not delivered.
  - The curves are nodal in B (M1), and the induced bundles are non-toric roots with no representative in the toric/Yukawa-locus span.
  - Which curve model carries the zero modes (nodal curve, normalization of genus 64, or the curve in Y4) is not settled.
- **O2. Three-family integrality.**
  - Whether 6 G4 = A'/3 is 3-divisible in H^4(Y, Z) (equivalently, whether G4 + c2/2 is integral) is undecided.
  - All lattice-theoretic necessary conditions pass, as does the test against the non-toric split-curve Cartan surfaces. Deciding it needs a further integral class outside L_Z, or a topological computation of H^4(Y, Z).
  - L_Z covers only the image of H^4(X5, Z). Lefschetz does not apply, because Kbar_B is big and nef but not ample.
- **O3. Genus-10 curves under the actual flux.**
  - The genus-10 values are exact for toric bundles only.
  - The flux-induced cube root is not determined (it depends on O2), so (3,0) is neither confirmed nor excluded for the physical background.
- **O4. Yukawa rank.** No 3x3 determinant is computed for the up, down or lepton couplings, so rank 3 is OPEN.
- **O5. Adjoint masses.** One adjoint chiral per non-abelian stack survives at the zero-mode level. Its mass from the flux superpotential or non-perturbative effects is not computed.
- **O6. D3 branes.** The positions of the 22 D3-branes (12 for the 9-family certified flux) are not stabilized here, so charged D3-7 states are only conditionally absent.
- **O7. Horizontal and remainder flux.** Flux components outside the vertical lattice are not considered. They would not change chiralities but could change quantization and the tadpole.
- **Scope.**
  - The Abel-Jacobi argument in Task 2 is a standard argument, not a machine certificate.
  - The Lean file checks arithmetic on Python-computed inputs, not the geometry.
  - None of this is a statement about full gravitational consistency, and the regulators of other tracks are not identified with anything here.
