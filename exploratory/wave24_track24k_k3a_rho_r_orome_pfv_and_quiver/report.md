# Wave 24 Track 24K · PFV fluxes and the orome quiver rank

**Recommend STOP for the frozen orome stencil and HOLD for the seeds.**
The perturbative flux screen found 2,073 orome and 4,277 aule pairs at Q ≤ 50.
All six marked orome phase/ray alternatives fail the compact rank condition
even if the local D-terms attain the full restriction rank.

| Task | Verdict | Evidence |
|---|---|---|
| 0 · design gate | FROZEN | Curvature L = 50 on both seeds. Both orome chambers give h¹¹ = 93 and neutral rank 88 on each frozen alternative. |
| 1 · perturbative enumeration | A2-PFV-FOUND | orome 2,073 at Q ≤ 50 and 2,259 at Q ≤ 52. Aule 4,277 and 4,719 respectively. No residual cone-open row survived the necessary filters. |
| 2 · fractional-brane and D-term gate | QUIVER-OBSTRUCTED | 12,438 orome flux/chamber/ray rows fail the frozen rank gate. All 4,277 aule survivor rows stay INCOMPLETE at the quiver gate because no aule locus was frozen. |
| 3 · recommendation | STOP-FROZEN-STENCIL; HOLD-SEEDS | Flux feasibility advances a prerequisite for Core Link 3 C1. The marked stencil does not supply a stabilized compact vacuum. |

The design froze at `3bfa89470933e6e11de0e459fbc3d3aa4a90e685`.
Stage 1 froze at `42842d21c5807ff8612bc5d1e5ce5c5437837018` before
Stage 2. [Frozen design](design_gate.json) · [Stage 1 rows](pfv_stage1.json) ·
[Stage 2 checks](quiver_stage2.json) · [Machine verdicts](results.json)

## Task 0 · geometry, orientifold and flux conventions

**F01 · VERIFIED_PASS, certified.** The orome toric sign action and phase
certificates are the published orientifold and X24G's AdS and dS fans. The
fixed point/divisor contributions are 34 and 166 on orome and 40 and 160 on
aule, including multiplicities, so (N_O3 + Σχ(O7))/4 = 50 in each chamber.
The oriented charge of a pair is Q = −M·K_pub/2. This is in mobile-D3 units,
with the MMNS covering-flux convention divided by two. The neutral rank replay
uses the published pure-rigid support, the Gram nonzero-ray set for each S,
and the four principal divisor relations. The file records both the original
and retained condenser lists and the phase fan digests.
[Geometry and period record](inputs/period_geometry.json) · [Provenance](sources.tsv) ·
[MMNS §§2.2, 4, 5.4–5.5](https://www.alphaxiv.org/abs/2406.13751) ·
[Trilayer orientifolds](https://www.alphaxiv.org/abs/2305.06363)

The published pure-rigid sets include all three marked rays. The all-three
exclusion in the design gate removes the three from the orome supply before
applying the ray-specific disjointness test. The per-target-only calculation
reproduces X24G's 89, 89 and 90 in both chambers. The tested support uses the
all-three exclusion.

## Task 1 · exact PFV scan

**F02 · VERIFIED_PASS, certified at the inherited control scope.** Both
published pairs reproduce Q = 51 and their rational p. Each is rejected at
L = 50 and accepted at L = 51. On orome the replay gives det N = 179,200,
p = (0, 1, 1, 0, 5)/40, cone margin 1/40 and K′ = 29/10. The separate DKMMR
§6.1 control gives det N = 107,648, Q = 56 of 60, K·p = 0, integral
period shifts and five integral symplectic generating monodromies. Its
full cone grade is OPEN, as in 24G. That control calibrates the polynomial
period calculation. The nonorthogonal K mutation and the orientation-reversed
p both fail. An initial preflight required the DKMMR ambient cone certificate
and stopped before enumeration. The retry restored 24G's documented control
scope. New fluxes still require an exact cone witness.
[DKMMR §6.1](https://www.alphaxiv.org/abs/2107.09064) ·
[PFV lemma](https://www.alphaxiv.org/abs/1912.10047)

**F10 · MINOR.** Aule's reconstructed leading polynomial K′ is 17/6.
MMNS (5.50) prints 17/5. The reconstructed p, Q, and all frozen feasibility
checks replay. The origin of the K′ difference is open and the reported value
for each scanned pair comes from the exact polynomial expression.
[MMNS §§3.1, 5.4](https://www.alphaxiv.org/abs/2406.13751)

**F03 · VERIFIED_PASS, certified on the frozen bounded search.** The first
coordinate is the conifold curve, with p_cf = 0. Construct the four-by-four
bulk N from κ·M, then p_bulk = N⁻¹K_pub,bulk, which is −N⁻¹K when K uses
the problem's minus-sign convention. Evaluate K·p, the polynomial
linear and constant period shifts, and Q from the full vectors. The
bulk contribution is −M·(κ(M)p)/2. The throat offset is
K′ = (κ(M)p)_0 − K_pub,0. Positivity of both is checked over the rationals.
The exact cone screen uses the effective toric complete-intersection rows
and an ambient ample certificate. Near a wall of an ambient presentation
that preserves the CY phase, the sum of rational inward directions verifies
that p is interior on the conifold facet. Cone margins are minimum positive
pairings over the recorded primitive effective and two-face rows, excluding
the conifold ray.

| Seed | Even M inside caps | After c₂ shift | Invertible N | Algebraic pairs at Q ≤ 52 | Certified through Q = 52 | Q ≤ 50 | All-even K at Q ≤ 50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| orome | 12,218,784 | 1,982,216 | 1,975,770 | 33,066,564 | 2,259 | 2,073 | 54 |
| aule | 12,218,784 | 1,982,156 | 1,971,272 | 47,323,275 | 4,719 | 4,277 | 109 |

The C++ enumeration divides the adjugate by its content and solves the
resulting integer quadratic in K₄, with a linear and a flat branch.
It loops over the remaining coordinates in the frozen order. The two cheap
exact filters discard nonpositive effective-curve pairings and nonpositive
bulk or throat contribution before serializing. Python independently solves
Np = K by Cramer's rule on every forwarded pair. The tests compare the kernel
against exhaustive rational inversion on a smaller lattice. The first
production attempt emitted 33,066,564 raw orome algebraic pairs and was stopped
during replay before a survivor result was read. Moving the same exact filters
before serialization kept the domain and grading criteria fixed.

| Seed | Minimum Q | M | K_pub | Exact p | Cone margin | L − Q |
|---|---:|---|---|---|---:|---:|
| orome | 10 | (4, 4, −4, −10, −4) | (−2, 3, 2, 2, −1) | (0, 1/8, −1/16, −1/16, 1/8) | 1/16 | 40 |
| aule | 11 | (4, 2, 2, −16, −4) | (−1, −3, −2, 1, −2) | (0, 1/9, −1/12, 0, −1/12) | 1/36 | 39 |

The lowest Q in the fully even coordinate subset is 24 on each seed.
The all-even orome witness M = (4, 10, −20, −16, −30),
K_pub = (0, −4, 2, −2, 0) leaves 26 units. The all-even aule witness
M = (8, −2, −4, 6, −2), K_pub = (−4, −2, 2, −2, 0) also leaves 26.
These are distinct flux tuples in the published frame. No quotient by duality
or monodromy was taken.

In the polynomial approximation, g_s is free along the flat locus and
W₀ vanishes there. Each row gives K′/(n_cf M₀), so the leading
|z_cf| scales as exp(−2π K′/(n_cf M₀ g_s))/(2π) near the conifold at weak
coupling. The coefficients for the two minimum-Q rows are 1/8 and 5/72.
Small nonzero |W₀| at a stationary point needs the GV-instanton stage.
The bulk exponential scale would be set by the smallest q·p with a
nonvanishing summed GV-weighted amplitude. The polynomial data leave
that action and the stabilization of g_s open.
No instanton scan or small-W₀ calculation was executed here.
[MMNS §§3.1–3.2](https://www.alphaxiv.org/abs/2406.13751)

![Exact PFV counts by flux charge](figures/pfv_charge_histogram.png)

Integer counts from one deterministic bounded scan on each seed. The budget
boundary separates Q ≤ 50 from Q = 51 and 52. [PDF](figures/pfv_charge_histogram.pdf)

## Task 2 · compact rank and the local orientifold

**F04–F05 · MAJOR, certified scoped obstruction.** A local FI system on S
can act on at most r directions. The disjoint condensers act through
their 88-dimensional span in ker(N¹(X) → N¹(S)). Therefore the combined
span has dimension at most 88 + r. This ceiling uses the full possible rank
on S independently of the fractional charge assignment. The result holds
for all Stage 1 survivors on these six marked phase/ray alternatives.

| Ray in both chambers | S | r | Neutral rank required / measured | Combined ceiling / h¹¹ | O7 components meeting S |
|---|---|---:|---:|---:|---|
| 82 | dP₃ | 4 | 89 / 88 | 92 / 93 | 39, 70 |
| 86 | dP₃ | 4 | 89 / 88 | 92 / 93 | 3, 70 |
| 87 | dP₂ | 3 | 90 / 88 | 91 / 93 | 10, 32 |

![Missing Kähler directions by ray](figures/rank_deficit.png)

Exact deficits hold in both chambers even at maximal FI rank.
[PDF](figures/rank_deficit.pdf)

For each marked surface the code computes a numerical K-theory basis and the
covering Mukai vectors (D7, D5, D3), with zero background B as the displayed
frame. In the diagonal blowup intersection lattice the vectors are obtained
from ch(E) times the square root of Td(S)/Td(N_S), with N_S = K_S by
adjunction. They span rank 6 on dP₃ and rank 5 on dP₂. The restriction
ranks exhaust Picard rank on these surfaces. The bulk divisors are even
under the toric involution, so its pullback acts trivially on the surface
numerical divisor space. With physical O3/O7 charge parity (+,−,+), D5 charge
differences carry the odd sector. A B shift changes the charge frame by
conjugation. An invariant fractional-quiver heart consisting of one basis-sized
set of simples, permuted under orientifolding, would have at most three
unitary image pairs on dP₃ or two on dP₂. Each fixed orthogonal or symplectic
node lacks a diagonal FI source. The resulting FI ceilings are 3, 3 and 2,
already below the required 4, 4 and 3. Under these same assumptions the charge
parity traces are −2 and −1, incompatible with the nonnegative trace of an
unsigned node permutation. The basis vectors are charge-lattice checks.
An explicit stable projected gauge group or chiral spectrum for these
intersecting-O7 singularities is open.
[Orientifolded dP₀ example §§2, 3, 4.1](https://www.alphaxiv.org/abs/1706.06128) ·
[Global D3/D7 embedding §§2–3](https://www.alphaxiv.org/abs/1304.0022)

**F07 · OPEN, compact completion.** All selected neutral divisors are
disjoint from S, so their direct charged Ext groups with the S-supported
fractional objects vanish. Both dP types are non-spin, with w₂ represented by
the canonical class mod 2 in the blowup basis. A global B and flux lift
compatible with all E3 and D7 stacks, flavor Ext groups and local anomaly
cancellation require a projected fractional plus flavor assignment.
The provisional nonnegative charge-draw envelope of 0–12 units uses the
orientifolded dP₀ reference 11/2 for scale. It is a planning choice for the
net draw after accounting for modifications to the original D7 curvature
budget. Within that envelope 6,198 orome ray/phase/flux rows and 1,910 aule
flux rows have at least 12 units of margin. The actual signed compact
fractional plus flavor charge is OPEN. The charge screen cannot repair the
rank deficit.

## Task 3 · decision and handoff

The original margin obstruction is removed for flux choices within the
published period frame. The measured rank deficit rules out the frozen
marked stencil and supports keeping the seeds on HOLD. The Gate ii
retirement trigger based on finding zero in-budget PFVs did not fire.
For the next C1 computation, use Track 24L's route-c status to decide
whether to prioritize its compact axion and open-sector check. If route c
cannot supply that step, route b's polytope-level contraction and neutral-rank
screen is the next distinct calculation. Budget about 1 local core-hour
per thousand favorable small-h²¹ polytopes, following X24G's planning
estimate. An orome amendment would require a new freeze specifying
which alternative condensers are retained and a local source of additional
independent FI terms. The conditional GV plan begins only after a compact
charge and rank preflight. [GV specification](gv_spec.md) ·
[Handoff contract](wave24_handoff.json) ·
[CFI §6.2](https://www.alphaxiv.org/abs/hep-th/0506066)

Lean verifies the two curvature sums in both phases, sample signed charges
and K·p identities, restriction Gram ranks using nonzero minors and
fraction-free row-span identities, and the integer FI and compact rank
bounds. It does not formalize the flux enumeration, the ambient cone
geometry, the physical quiver or the stability of any vacuum.
[Lean proof](Certify.lean) · [Verification](lean_status.json) ·
[Reproduction entry point](reproduce.py) · [Compute ledger](compute.tsv)

The initial pytest launch overlapped plot generation for 6.49 seconds.
The attempt was terminated. A shared job lock serializes the final
validation commands. Stage 1 and Stage 2 ran sequentially.

## Honest Open Limits

- **F06 · OPEN.** The source allows mixed parity in the integral period
  frame. The all-even coordinate subset is useful for sensitivity.
  Global orientifold quantum flux quantization, exceptional O3 variants
  and any extra torsion constraints are unresolved.
- **F07 · OPEN.** A physical gauge group, flavor bundle, compact
  Freed–Witten and tadpole completion, and local anomaly cancellation
  were not established. The exact rank obstruction applies to the frozen
  local-FI/disjoint-condenser stencil even if those checks later pass.
- **F08 · OPEN.** Stabilized g_s and W₀, control of the bulk corrections,
  the gauge-quotiented Hessian and C1 remain open. C2, C3, strict tier A,
  M02, C5 and a Link 4 falsifier remain OPEN. A local rank calculation
  earns no C4 credit.
- **F09 · OPEN.** The flux search used a fixed even-M finite window.
  Other period frames, local stabilizers or fluxes beyond it are outside
  the scan. The aule PFVs have no attached frozen collapse mark.
