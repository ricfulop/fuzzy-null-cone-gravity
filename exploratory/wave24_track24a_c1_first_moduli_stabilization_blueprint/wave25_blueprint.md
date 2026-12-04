# Wave 25 blueprint: best route against Blocker 1

This is a recommendation, not a decision. Kill, pivot and budget are the orchestrator's calls.

## Recommended route: K3, KKLT plus a sequestered chiral D3 sector

**The target.** A C1 witness candidate that has a concrete path to C2 in the same compactification. It needs:
- **Geometry:** a type IIB orientifold of a Calabi–Yau hypersurface X that is both Δ-favorable and Δ°-favorable. In practice, h¹¹(X) = (number of prime toric rays) − 4, with h¹¹₋ = h²¹₊ = 0.
- **Stabilization:**
  - Complex structure and axio-dilaton: a perturbatively flat flux vacuum (PFV).
  - Kähler moduli: Euclidean D3-branes and so(8) gaugino condensates on h¹¹ − 1 rigid divisors.
  - The blow-up mode of one orientifold-invariant collapsible del Pezzo or orbifold point: fixed at the quiver locus by its D-term.
- **Visible sector:** fractional D3-branes at that point, sequestered from every condensing divisor, giving a three-family quiver.

**Why this route.** This wave's evidence:
- **KKLT is the only family with an explicit vacuum whose Kähler sector is fully computed and positive.**
  - K1x, DKMMR (5,113), is favorable, with a positive Hessian on all 113 moduli.
  - K2, MMNS aule, has a published point with m₃/₂ = 7.89×10¹⁰ GeV inside the M02 window, at g_s = 0.040, with all-orders GV control of the bulk.
- **What KKLT lacks is G5 in the same compactification.**
- **The two cheaper chirality routes are blocked or weak:**
  - Magnetized D7-branes collide with stabilization: every prime toric divisor of K1 and K1x meets at least 2 condensing divisors (report MJ6).
  - Heterotic C1 rests on unproven worldsheet instantons (MJ3), and its m₃/₂ is at least 10¹⁵ GeV with tier A STOPped (MJ4).
- **K1's lesson is a hard filter:** non-favorable geometries can leave Kähler moduli without a superpotential term (MJ1).

## Tier compatibility

| Variant | W₀ | m₃/₂ | M02 tier | Strict tier A |
|---|---|---|---|---|
| K3a, MMNS-type moderate W₀ | about 5×10⁻³ – 0.5 at V_E ∼ 10⁴, g_s ∼ 0.04 (report Task 1 window table) | 10¹⁰ – 10¹² GeV by construction | compatible; soft scale to compute | needs an exact matter parity of the quiver (named computation P5b) |
| K3b, DKMMR-type W₀ ≲ 10⁻²⁰ | ≲ 10⁻²⁰ | ≲ 10⁻¹⁰ GeV | incompatible | as K3a; plus a light gravitino |

**Recommendation: pre-flight K3a only.** In K3a, throat control is the known risk: g_sM ≈ 0.8 in MMNS (MJ5). K3a also needs no anti-D3 for C1, because a SUSY AdS point suffices for C1. That removes the G3 rule-text issue (MJ2) and the throat risk from the C1 question. The uplift stays a separate field.

## Costed CPU pre-flight (local, `$0`)

Light-load rules apply: one process, 2 threads, no job above 30 core-minutes, and back-off while the 1-minute load is above 16. Each step's cost is an estimate scaled from this wave's measured runs: the (5,113) geometry plus Hessian took 103 s, and the (7,51) run 27 s.

| Step | What it computes (exact where possible) | Core-hours |
|---|---|---|
| P0 | Re-verify the public inputs by sha256 (`sources.tsv`); rerun this wave's `reproduce.py --no-download` | 0.1 |
| P1 | Polytope screen: the 4 DKMMR, 2 MMNS (93,5) and 1 MMNS (150,8) polytopes, plus up to 200 Kreuzer–Skarke polytopes with h²¹ ≤ 8 and h¹¹ ≤ 120. Keep those that are Δ- and Δ°-favorable, have a sign-flip orientifold with h¹¹₋ = h²¹₊ = 0, and contain a toric del Pezzo divisor or orbifold point fixed by the involution | 1.8 |
| P2 | Sequestering test: exact triple intersections. The collapsible divisor must meet none of the h¹¹ − 1 condensing divisors (the MJ6 test, inverted). Report the count of condensers met for every candidate point | 0.5 |
| P3 | PFV flux search with W₀ ∈ [5×10⁻³, 0.5] and g_s ≤ 0.1, under exact PFV conditions (det N ≠ 0, p in the mirror Kähler cone, K·p = 0, integrality), keeping N_D3 ≥ the fractional-brane D3 charge of P5 | 2.0 |
| P4 | KKLT point plus the D-term at the quiver locus. Compute the full Kähler Hessian over all h¹¹ moduli (with α′ and GV terms, over B-field sign patterns) and the complex-structure and dilaton Hessian of the PFV, at up to 3 geometries | 1.5 |
| P5 | Local quiver: orientifolded fractional branes at the point. Count families, Higgs pairs and exotics, with exact anomaly cancellation (P5a). Test for an exact matter parity (P5b, strict tier A only) | 0.1 |
| Total | | **6.0** (cap 10) |

**No GPU or Modal.** Every step is integer linear algebra or small dense Hessians, so no GPU spec is justified.

## Stop rule

**STOP the K3 route (scoped NO-GO) at the first of:**
1. **P1 and P2:** no screened geometry has an orientifold-invariant collapsible point that meets zero condensing divisors.
2. **P3:** no PFV in any surviving geometry has W₀ in the window, g_s ≤ 0.1 and N_D3 ≥ the P5 fractional charge.
3. **P4:** every surviving point has a non-positive Kähler or complex-structure Hessian eigenvalue, or a modulus without a superpotential term (the MJ1 check).
4. **P5a:** no orientifolded quiver at a surviving point gives three families with N_H = 1 and no exotics.
5. **Budget:** cumulative pre-flight CPU reaches 10 core-hours.

**GO to a Wave 25 construction track** when one geometry passes P1–P5a with all of:
- G1 PASS;
- G2 at least CONDITIONAL;
- G3 at least CONDITIONAL, with N_D3 ≥ 0 computed and no anti-branes needed for C1;
- G4 at least CONDITIONAL, with the Kähler and complex-structure sectors computed positive;
- G5 CONDITIONAL.

Grades are computed with this wave's frozen `verdict.py`. A second geometry family after a STOP needs the user's authorization (two-strike rule).

## Side checks, if the orchestrator wants them (not the recommended route)

- **H1 reopening test** (about 2 core-hours): compute the worldsheet-instanton Pfaffians on the 22B quotient.
  - A vanishing result kills H1 (MJ3 flip).
  - A non-vanishing result leaves G7 FAIL (MJ4). The test does not move Blocker 1 toward M02.
- **A1 reopening:** a non-rigid DGKT-type geometry whose h²¹ sector is lifted (for example by metric flux), with the spectrum computed. There is no explicit candidate in the record, so this is not costed.
