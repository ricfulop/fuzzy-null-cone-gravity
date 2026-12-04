# Wave 16 Audit X16C · Track 16C one-loop island

**Recommendation: HOLD.** 16C's exact witnesses replay exactly. The audit also finds surrogate-free witnesses at all 13 points it tested. 16C's "certified outside" moment endpoints, however, are artefacts of the J ≤ 600 truncation. They fail once spins 601–700 are added, and an exact witness exists at the ray-0 outside endpoint with every spin up to J = 1200. Even the type-II string tree point is certified inside 16C's finite system, with or without the surrogate. Nothing points to a general full-EFT no-go. The risk runs the other way: the complete-spin capped relaxation's island grows as spins are added, so "inside the island" is a weak condition for C5.

Audited object: Track 16C, commit `0983877386e3b877fdb9db16eba6cb2cad2876e9`, folder `exploratory/wave16_track16c_one_loop_island/`. It was read only through `git show` and `git archive` and was never merged. The six model-generating files are vendored byte-identically under `vendor16c/`, with a sha256 manifest. The audit wrote its own exact checker, `x16c_exact.py`. It does not call 16C's `exact.py` or `reproduce.check` for any verdict.

Labels: **certified** means exact rational arithmetic on the stated finite float model, with every float read as its exact dyadic. **Numerical** means a solver or floating-point result.

## Verdict per task

| Probe | Verdict | Key numbers |
|---|---|---|
| 1 · Spin and tail completeness | VALIDATED_FINITE_ONLY (witnesses); MAJOR (outside certificates refuted) | Complete only to J ≤ 600. 16C's outside separators fail with J ≤ 700, and an exact witness exists at the ray-0 outside endpoint with J ≤ 1200. Every 16C witness uses all of its uncapped Bessel blocks, at 77–139% of the largest B2 row. Surrogate-free exact witnesses exist at 13 of 13 tested points. |
| 1 · Gate 2 16× completeness | VERIFIED_PASS | The 16× system has every J ≤ 192 and no rays above. Re-indexed into the complete J ≤ 600 system (117,912 extra rays), g₀ = 1517/20 = 75.85 stays exactly feasible. |
| 2 · Exact replay (own checker) | VERIFIED_PASS | 15 of 15 primal certificates are exact: Gate 2 1× and 16×, R = 10 8×, and 12 scan points covering every q₀/E² ∈ {2, 16} × R ∈ {8, 10} corner at both q₀ ends. 4 of 4 brackets have exact inside witnesses and positive outside deficits. 5 of 5 mutations are rejected. |
| 3 · Sign convention | VERIFIED_PASS, plus a MINOR erratum | g_15A = −g_phys is confirmed against 15A at 4af19aa. The Wave 15 synthesis's unsigned "g₀ = 75.85" is physically −75.85. |
| 4 · Boundary scope | MAJOR | All 24 brackets sit at the wave-screen crossing (inside/crossing = 0.97997 on every ray). The 2.02% width is the screen plus a 0.98 code multiplier. Moment-outside/inside ratios are 97–652. On main's tree-level Attack 1 system at f₀ = 0, 6 of 6 rays from (16, 1) have exact Farkas outside certificates. Their inside endpoints are numerical only (OPEN), because the float system is rank-deficient on the interior support. |
| 4b · String tree points | MINOR (16C's "undecided" is conservative) | On main's Attack 1 tree system, both tree points stay undecided: they have no exact interior certificate, and τ < 0 is uninformative there. On 16C's finite one-loop system, the type-II point is certified inside: all 16 corners of a 2^−16 box are exact, with and without the Bessel tail. That is not a C5 statement. The heterotic point is undecided because 16C's source has no dilaton pole. |
| 5 · Unitarity | VERIFIED_PASS (an identity) | The 0% shrinkage is the identity {h free : h² ≤ t(1−t)} ↔ 0 ≤ t ≤ 1, proved in Lean. Real-part linkage is a Wave 17 target. |
| 6 · Matching map | OPEN, with MINOR items | Independent T⁶ genus-one finite parts agree with 16C to 2.1e-8, and the d = 0 Zagier control is exact. KK-tower convergence is not addressed: the sum is log-divergent for g₀ and power-divergent for a₃ under Weyl-law degeneracies. g₄ is missing from the coordinates. |
| 7 · Hygiene | VERIFIED_PASS, plus a MINOR scope note | 16C's pytest gives 11 passed. Its Lean gives 554 theorems, 0 warnings and propext only. Those theorems sum Python-precomputed 64-term partial dot products and check Python-computed margins. They do not multiply matrix entries by weights. |

## Severity tally per 16C claim

| 16C claim | 16C's label | Audit severity | Reason |
|---|---|---|---|
| 1 · Complete-spin rebuild and Gate 2 replay | VERIFIED_PASS | VERIFIED_PASS (MINOR naming) | Exact, and complete to its cutoff. "Complete-spin" means J ≤ 600 (J ≤ 192 for Gate 2), not the physical, unbounded spin range. |
| 2 · IR prescription scan (112 points) | VERIFIED_PASS | VERIFIED_PASS, finite only | 12 of 12 replayed exactly. Every witness relies on the uncapped Bessel surrogate. The audit's surrogate-free witnesses exist at the 12 points tested. The reachable g₀ ∈ [−2, 10] at one scan point does not depend on the surrogate. |
| 3 · Missing R = 10 point | VERIFIED_PASS | VERIFIED_PASS | Exact under the audit checker. A surrogate-free exact witness at g₀ = 10 (R = 10, 8×) also exists. |
| 4 · Boundary (24 radial brackets) | MAJOR | MAJOR | The inside endpoints are exact. The moment-outside certificates are J ≤ 600 truncation artefacts, exactly refuted on ray 0 with J ≤ 1200. The screened brackets measure the wave screen, not positivity. Its "type-II undecided" is conservative: the point is certified inside the finite system. |
| 5 · Partial-wave contraction | OPEN | VERIFIED_PASS (identity) / OPEN | The 0% shrinkage is true but trivial. The linked real part is the open content. |
| 6 · Matching map | OPEN | OPEN, plus 2 MINOR | The numbers are verified. KK-tower convergence and g₄ are missing. The scheme conversion is open. |
| 7 · Handoff and formal arithmetic | VERIFIED_PASS | MINOR | The Lean theorems are true but reflect Python totals. The prose "Lean checks moment sums" overstates their independence. |

Tally over the seven claims: **CRITICAL 0 · MAJOR 1 · MINOR 1 · VERIFIED_PASS 3 · OPEN 2.** Claims 5 and 6 count as OPEN, and the secondary MINOR items in claims 1 and 6 are not counted separately. One further MINOR erratum applies to the Wave 15 synthesis, not to 16C: the unsigned g₀ = 75.85.

## Probe 1 · Spin and tail completeness (decisive)

### What "complete spins" covers

16C's 4× system has 73 mass nodes on x = m²/M²_gap ∈ [1, 4000]. At every node it holds every allowed spin up to J = 600:

- scalars: even J < 4 and odd J ≥ 5, giving 300 × 73 = 21,900 rays;
- 2×2 blocks: even J ≥ 4, giving 299 × 73 = 21,827;
- 177 uncapped Bessel blocks.

So "complete" means complete to the cutoff. The physical range is every J ≥ 0 at every mass. The capped relaxation gives each spin a cap c = 2(2J+1)Δx/(πλx⁴), which grows with J, so no spin is negligible on its own.

The relevant scale is the first sign change of the unsmeared reference factor P_J(1 − 2q₀/x). It occurs at J ≈ 1.2024 √(x/q₀) − ½. Values from the exact recurrence:

| q₀ | x = 1 | 4 | 30 | 100 | 1000 | 4000 |
|---|---:|---:|---:|---:|---:|---:|
| 4e-4 | 60 | 120 | 329 | 601 | 1901 | 3802 |
| 2.5e-5 | 240 | 481 | 1317 | 2404 | 7604 | 15209 |

Even the first zero lies inside J ≤ 600 only for:

- x ≤ 30 at q₀ = 4e-4;
- x ≤ 4 at q₀ ≤ 1e-4;
- x ≤ 100 at q₀ = 8e-4.

In impact parameter, J ≤ 600 covers b = 2J/√x ≤ 19 at x = 4000. The Bessel surrogate covers b ∈ [0, 500] with no cap (`results/probe1_spin_extension.json`, stage `jtable`).

### Gate 2 16× completeness (VERIFIED_PASS, certified)

16C's `spin_nodes(16)` is {0, …, 192} ∪ {16, 24, 40, 60, 80, 81}, so its system has every J ≤ 192 and no ray above 192. The audit rebuilt the complete J ≤ 600 system on the same 16× masses, with:

- 86,700 scalar rays and 87,116 blocks;
- 117,912 rays with J > 192.

It mapped 16C's certificate into that system by ray metadata. Every selected row is bit-identical, and the audit checker accepts the certificate exactly with g₀ = 1517/20 fixed (stage `gate2_zero_extension`). Rows above J = 192 only add columns, so feasibility at J ≤ 600 holds by monotonicity, and the audit has checked it directly.

### Bessel-surrogate dependence (MAJOR for interpretation, certified usage numbers)

Every replayed 16C witness puts nonzero weight on every Bessel block (`results/probe1_notail.json`, `tail_usage`):

| Witness | Tail blocks used | Tail share of largest B2 row | Tail trace weight |
|---|---:|---:|---:|
| Gate 2 16× | 705 / 705 | 1.39 | 1,786 |
| R = 10 8× | 353 / 353 | 0.77 | 2,903 |
| boundary centre | 177 / 177 | 0.85 | 2,169 |
| 12 scan picks | 177 / 177 | 0.79–0.85 | 1,883–2,452 |

The blocks are unbounded above, so they act as a relaxation, not a limit of capped states. Above the mass grid, the capped weight physically available in the window b ≤ 500 is

∫ from 4000 to ∞ of b²_max/(2πλx³) dx = 0.057,

far below the ~2,000 the witnesses use. Capped states with 600 < J ≤ 250√x inside the mass grid could in principle supply the weight. Nobody has shown this.

**Surrogate-free witnesses (certified).** The audit removed every Bessel block and searched again on the same model. This left only capped explicit states, with every spin J ≤ J_cap on the declared mass grid. 16C's vendored float search and rational repair were reused, and every result was accepted only by the audit checker. All 13 points have exact witnesses with zero tail blocks, stored in `witnesses/notail_*.json`:

- R = 10 8× at g₀ = 10, giving Wilson (10, −82.73, 157.94, 36.68);
- the 12 scan picks, including q₀/E² = 2 and 16 at R = 8 and 10 for q₀ = 2.5e-5 and 8e-4. They land at g₀ = 24.7–31.7.

Adding spins or masses only adds columns. Each of these witnesses therefore survives any spin completion and any extension of the mass grid beyond 4000 on the declared nodes.

**Does the surrogate change the reachable g₀ (certified at each grid point)?** On the scan case R = 8, q₀ = 2.5e-5, q₀/E² = 2, with 16C's screen, the audit fixed g₀ ∈ {−2, −1, 0, 2, 5, 10}. All six values have exact witnesses both with the Bessel tail and without it (`g0range` stage). 16C's scan witnesses sit at g₀ ∈ [−3.27, 2.39] and the audit's surrogate-free ones near g₀ ≈ 30. Those locations reflect the solver's choice of point, not a surrogate-only region. On this grid the surrogate is not needed to reach negative g₀. It is a numerical observation that the capped relaxation admits g₀ < 0 at finite reference transfer with the one-loop source. Like a feasible point anywhere, it says nothing about whether physical amplitudes do.

### 16C's outside separators under spin extension (MAJOR, certified refutation)

16C's moment-only "outside" certificates for rays 0, 6, 12 and 18 use separators on the f2, b3, cf3 and cf5 rows (rows 9–26, 36 and 37). The audit added the capped explicit rays with 600 < J ≤ J_max on the same 4× masses. It then computed the exact capped support of 16C's own separator and its crossing t* (`support` stage):

| J_max | t*/t_out, ray 0 | ray 6 | ray 12 | ray 18 | still excluded? |
|---:|---:|---:|---:|---:|---|
| 600 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | yes (16C) |
| 700 | 1.072 | 1.068 | 1.047 | 1.049 | no |
| 800 | 1.127 | 1.124 | 1.114 | 1.113 | no |
| 1000 | 1.297 | 1.278 | 1.266 | 1.250 | no |
| 1200 | 1.503 | 1.457 | 1.486 | 1.439 | no |

**Exact refutation.** On ray 0, the audit found an exact primal witness at 16C's own certified-outside endpoint, t = 243069/500, with every spin J ≤ 1200. This is the setting of 16C's certificate: R = 8, 4×, q₀ = 4e-4, Bessel tail kept, screen off. The audit checker accepts it, and it uses spin 1200 (`witnesses/refute_outside_ray00_J1200.json`). The outside endpoint is therefore inside the J ≤ 1200 system.

The mechanism is that cf3 and cf5 are unsmeared reference rows ∝ P_J(z₀)/x^k, which decay only like J^(−1/2) while caps grow like 2J + 1. Any separator with nonzero cf components therefore picks up divergent capped support as J_max → ∞. The same holds for smeared rows whose smearing does not vanish at p_min. Beyond J ≈ 1500, 16C's 24-node Gauss–Legendre p-panels can no longer resolve the smeared rows. The audit makes no quantitative claim above J = 1200; the shaded region in panel a of the figure marks this.

![Audit X16C](figures/x16c_audit.png)

Panels: (a) 16C outside separators against the spin cutoff; (b) what the 2.02% brackets bracket; (c) the Bessel-tail share in 16C's witnesses. [PDF](figures/x16c_audit.pdf)

### Verdict (a)

- **16C's IR-safe witnesses as submitted: VALIDATED_FINITE_ONLY.** They are exact on the finite capped relaxation, but they rely on the uncapped Bessel surrogate, whose tail is open.
- **Existence at the 13 audited points is upgraded to complete spin.** The surrogate-free exact witnesses survive any spin completion on the declared mass grid. The continuum mass-bin quadrature remains open.
- **Claim 4's moment-outside certificates are refuted under spin completion.**

## Probe 2 · Exact certificate replay (VERIFIED_PASS, certified)

`x16c_exact.check_primal` reads each 16C float as its exact dyadic and evaluates every equation, Σ x n + Σ (a E + b O + w M) − C g = source, as one integer sum. It checks:

- scalars against 0 ≤ x ≤ cap;
- blocks against the lower PSD cone and the capped upper cone, c − a ≥ 0, c − b ≥ 0 and (c−a)(c−b) ≥ w²;
- Bessel blocks against the lower cone only;
- the wave screen, when a record carries one.

No row or column is rescaled, so no equilibration or ghost sign can enter. In physical mode C is the `cut_matched` columns; in Gate 2 mode it is −bare, the 15A convention.

| Certificate | Exact | Fixed | Wilson (float view) | Tail blocks |
|---|---|---|---|---:|
| `gate2_1.json` (J ≤ 150) | yes | none | (22.392, 345.381) | 45 |
| `gate2_16.json` (J ≤ 192) | yes | g₀ = 1517/20 | (75.85, 912.696) | 705 |
| `witness8x.json` (R = 10) | yes | g₀ = 10 | (10, 4.882, −37.764, −4.288) | 353 |
| 12 scan picks | 12 / 12 | none | g₀ ∈ [−3.27, 2.39] | 177 each |

Brackets on rays 0, 6, 12 and 18 (`brackets` stage):

- every inside witness is exact and matches its fixed point;
- the outside deficits, recomputed with the audit's own upward-rounded capped support, are positive at 5.8e-7, 2.4e-8, 6.0e-7 and 3.8e-8.

The audit's support differs from 16C's printed `cap_support_upper` only through square-root rounding. Five mutations of the R = 10 8× certificate are all rejected:

- g₀ changed to 10001/1000;
- a weight shifted by 2^−200;
- an off-diagonal pushed outside the PSD cone;
- a scalar id shifted;
- a weight set above its cap.

## Probe 3 · Sign convention (VERIFIED_PASS, plus a MINOR erratum)

15A's Gate 2 joint solver at 4af19aa solves [rays, V] x = rhs, in `exploratory/wave15_track15a_wave14_audit/gate2/g2_joint.py`. There V is the bare contact rows, with the same formula as 16C's `bare_contact_rows`. 16C's Gate 2 mode sets C = −bare, so g_15A = −g_phys.

The physical convention Σ rays = source + C g is confirmed through the cf3 row: at low spins g₀ ≈ Σ w P_J(z₀)/x² − … > 0, the same sign as the string value 2ζ(3) > 0. 15A's printed 16× point (75.85, 1288.7) is therefore physically (−75.85, −1288.7) in 16C's map. 16C fixes g₀ = 75.85 in the 15A convention and finds g₂ ≈ 912.70. Witnesses are not unique, so the different g₂ is not a discrepancy. The Wave 15 synthesis quotes "g₀ = 75.85" without the convention. That is a MINOR erratum to carry forward.

## Probe 4 · Boundary scope

### The (g₂, g₃) slice and the 2.02% width (MAJOR)

On all 24 rays:

- the exact wave-screen crossing lies inside 16C's screened bracket;
- inside/crossing = 0.97997 on every ray, which is `boundary.py`'s 0.98 multiplier;
- the screened-outside endpoint equals the crossing rounded to 2^−16.

The 2.02% width is therefore the screen Σ(WAVE·g)² ≤ 1/16 plus a code multiplier. The screen limits tree contact partial waves; it is not positivity. The positivity information sits in the moment-only outside radii, at 97–652 times the inside radius. Those are the radii that fail under spin completion (probe 1).

A fixed-g₀ (g₂, g₃) slice is a legitimate first object only after the moment boundary is spin-complete. As built, it brackets the screen.

### (g₀, a₃) brackets at f₀ = 0 (main's Attack 1 tree system)

16C's one-loop finite-transfer system has no a₃ or f₀ rows, so the brief's plane exists only on main's tree-level, zero-transfer Attack 1 system:

- MODE_COUPLED at R = 8 with the default grid: 5,543 scalar states, 2,591 2×2 blocks and 57 equations;
- builder sha256 71261fff…, equilibrated by main's own positive row and column norms, so no sign can flip;
- RHS v_pole + g₀ v_g0 + a₃ v_a3 + a₃² v_a3sq, with f₀ = 0.

These are tree-level statements. They are not the one-loop island, and they do not use 16C's regulator.

**Phase-1 map (numerical, `scan` stage).** At f₀ = 0 the region is roughly 0 ≲ g₀ ≲ 32–50 at a₃ = 0, and it narrows as |a₃| grows.

**Rays from the centre (g₀, a₃) = (16, 1) (`brackets` stage).** Each ray was bisected numerically on the phase-1 distance (feasible below 1e-7). An exact Farkas functional y was then verified at 17/16 of the first infeasible radius: every scalar pairing ≥ 0, every block 4AB ≥ C², and b·y < 0, all in exact rationals.

| Direction (g₀, a₃) | Numerical boundary t | Boundary point | Certified-outside t | Certified-outside point |
|---|---|---|---|---|
| (1, 0) | 19.8125–19.8438 | g₀ ≈ 35.8 | 10795/512 | (37.08, 1) |
| (−1, 0) | 14.5469–14.5625 | g₀ ≈ 1.45 | 3961/256 | (0.527, 1) |
| (0, 1) | 1.5586–1.5605 | a₃ ≈ 2.559 | 13583/8192 | (16, 2.658) |
| (0, −1) | 3.5547–3.5586 | a₃ ≈ −2.556 | 15487/4096 | (16, −2.781) |
| (1, 1) | 1.6289–1.6309 | (17.63, 2.63) | 14195/8192 | (17.73, 2.73) |
| (1, −1) | 3.7109–3.7148 | (19.71, −2.71) | 16167/4096 | (19.95, −2.95) |

All 6 outside points are certified. **No inside endpoint could be certified, so 0 of the 6 brackets is exact. The inside side is OPEN** (`diagnose` stage):

- The uniform max-margin is negative even at clearly interior points, τ ≈ −5.4e-4 at (16, 1), (8, ½) and (30, 0). A negative τ therefore carries no boundary information on this system.
- On the support of the phase-1 point, the room-weighted normal matrix E diag(room²) Eᵀ has two near-null eigenvalues, about 5e-13 against 3.5e5. The null direction lies on rows 45–52 and 56.
- The phase-1 residual along it, 3.2e-5, cannot be absorbed by entries that have room. An exact pivot correction would need 291 to 882 times the available room.

An exact interior certificate on this float system therefore needs facial reduction or a higher-precision rebuild of rows 45–56. That is a Wave 17 item.

### String tree points

**On main's tree-level Attack 1 R = 8 system (numerical).** Both string tree points are boundary-degenerate (`tree` stage):

| Tree point | g₀ | a₃ | Phase-1 relative distance | Uniform max-margin τ |
|---|---:|---:|---:|---:|
| type II | 2ζ(3) = 2.4041 | 0 | 3.1e-8 | −5.48e-4 |
| heterotic | 2ζ(3) + 1, with main's massless-dilaton vector | 0 | 4.9e-9 | −5.50e-4 |

A zero distance with a negative margin is the same degenerate signature that Wave 15 found. Neither point has an exact interior certificate, so both are **undecided**, not inside.

**On 16C's one-loop finite system (certified).** The setting is R = 8, 4×, q₀ = 4e-4, J ≤ 600, with no screen; the screen is not positivity.

The type-II point (g₀, g₂, g₃, g₄) = (2ζ(3), ζ(5), 2ζ(3)², ζ(7)/2) is irrational, so it is boxed:

- rational centre within 2^−40 of the point, half-width 2^−16;
- every corner needs an exact witness accepted by the audit checker;
- convexity of the feasible Wilson set then contains the point (`probe4_tree.py`).

| Model | (g₀, g₂, g₃) box, g₄ free | Full (g₀, g₂, g₃, g₄) box |
|---|---|---|
| 16C model (Bessel tail kept) | 8 / 8 exact | 16 / 16 exact |
| surrogate-free (capped states only) | 8 / 8 exact | 16 / 16 exact |

So the type-II tree point is **certified inside 16C's finite capped relaxation**, even without the surrogate and therefore for any spin completion of that mass grid. 16C's "undecided" is conservative for its own finite system.

**This is not a C5 statement.** The tree point carries no compactified matching, so promoting it would be CRITICAL. The capped relaxation's island grows with spin, so membership is weak evidence. Partial-wave unitarity is not imposed.

The heterotic point stays **undecided**. 16C's one-loop MHV source has no massless dilaton exchange, so the heterotic control cannot be posed on this system without extending the source.

## Probe 5 · Unitarity (VERIFIED_PASS as an identity; linkage OPEN)

For a partial wave a = h + it, |1 + 2ia|² ≤ 1 ⟺ h² ≤ t(1−t). With h free, the projection on t is exactly 0 ≤ t ≤ 1, the linear cap, and h = 0 is a completion. The Lean file proves `contraction_iff`, `cell_forward`, `cell_backward` and `cell_sharp` over ℚ for all h and t. 16C's "0% shrinkage" is therefore true by construction and carries no information.

**Wave 17 linkage sketch.** Make Re a_J(s_k) an affine functional of the Wilson vector g and the spectral measure ρ. Do this by partial-wave projecting the fixed-t dispersion relation, in the style of the Roy equations, on the same finite reference contour. Then impose the SOC disk h² + (t − ½)² ≤ ¼ at sample energies s_k for J ≤ J*. The problem stays a convex SOCP in (g, ρ), and only then can the island shrink. References:

- Guerrieri–Penedones–Vieira, [arXiv:2212.00151](https://arxiv.org/abs/2212.00151);
- Häring–Zhiboedov, [arXiv:2202.08280](https://arxiv.org/abs/2202.08280);
- Caron-Huot–Mazáč–Rastelli–Simmons-Duffin, [arXiv:2102.08951](https://arxiv.org/abs/2102.08951);
- Caron-Huot–Li–Parra-Martinez–Simmons-Duffin, [arXiv:2201.06602](https://arxiv.org/abs/2201.06602);
- Bern–Kosmopoulos–Zhiboedov, [arXiv:2103.12728](https://arxiv.org/abs/2103.12728).

## Probe 6 · Matching map (OPEN, with MINOR items; numerical)

`probe6_matching.py` re-derives the map independently:

- **Powers.** Dimensional analysis gives 6, 10 and 12 for g₀, g₂ and g₃, matching 16C.
- **Type-II tree.** g₀ = 2ζ(3)r⁶ gives 2.4041e-6 at r = 0.1 and 0.0375643 at r = 0.5.
- **Synthetic tower and supertraces.** The synthetic tower gives 2 + 3/64. The N = 8 supertrace is 0, and the Standard Model plus graviton gives −60.

T⁶ genus-one control:

- The audit uses its own Eisenstein Fourier expansion, checked against lattice sums. Its circle Hamiltonian and Lagrangian forms agree to 2e-16, and Γ₆,₆ is S- and T-invariant to rounding.
- The d = 0 control reproduces Zagier's renormalised integrals. It gives 2π²/3 = 6.5797362674 for B = 1, 0 for E₂ (9.8e-15) and 2π²ζ(3)/9 = 2.6364058004.
- The d = 6 finite parts at L = 9 are (0.94134952761, 0.12764204533, 1.82569164677). 16C has (0.94134952785, 0.12764204983, 1.82569166782): a largest difference of 2.1e-8 against an L = 7 to L = 9 spread of 4.3e-6.
- The B coefficients E₂ and (5E₃ + ζ(3))/3 match the Green–Russo–Vanhove and D'Hoker–Green–Vanhove structure.

MINOR items:

- **KK-tower convergence is not addressed.** With six compact dimensions, Weyl-law degeneracies d_n ∝ n⁵ make the constant-residue sum Σ d_n (M_gap/m_n)^p converge only for p > 6. g₀ (p = 6) is log-divergent and a₃ (p = 4) is power-divergent unless the residues decay. 16C's unwarped orthogonality argument removes the tree tower for pure Einstein gravity, but not for warped P39.
- **g₄ is missing** from the matching coordinates. Its type-II value is ζ(7)/2, with power 14.

OPEN: the modular finite part, a cusp-cutoff "finite part" of ∫_F, is a different scheme from the finite-transfer dispersive subtraction. Converting needs the D'Hoker–Green–Vanhove analytic/non-analytic split at a cusp cutoff L. The non-analytic part must then be matched to the massless loop (BKZ plus matter) at μ = E before any P39 point can be tested.

## Probe 7 · Hygiene

- **16C's own suite.** Run from a clean `git archive` of 0983877 in a scratch directory, it gives 11 passed with -W error. Its git-ancestry test passes vacuously outside a checkout; the audit's own test checks ancestry.
- **16C's `Certificate.lean`.** It compiles with exit 0, 0 warnings and propext only, and has 554 theorems: 46 R = 10 moment rows (116 chunks), 38 ray-0 inside moment rows (67 chunks), 1 outside-support budget (29 chunks), 2 cone-sign sweeps (158 and 85 chunks), 6 explicit block `feasible` checks, `radial_order` and `screen_exclusion` (2 each, with their chunk lemmas), and 2 list lemmas. The selected witness (R = 10 8×) and the selected bracket (ray 0) are covered. Each list entry, however, is a Python-computed 64-term partial dot product, `exact_dot(row[i:i+64], q[i:i+64])`, or a Python-computed margin. Lean only sums them or checks their sign, so the matrix-times-weight arithmetic is not checked in Lean. MINOR.
- **The audit's Lean** recomputes the dot products from exported integer rows and weights (below).
- **Ancestry.** 16C is based on 35f67a9, and c3c4dca, a0a5f68 and 417c8be are not its ancestors.

## Lean (audit)

`lean/X16CAudit.lean` is pure `import Init`, generated by `lean_build.py` and compiled with Lean 4.36.0 (`results/lean_status.json`). Results:

- exit 0, 0 warnings, 0 errors, 0 `sorry`, no `native_decide`;
- 352 theorems;
- the printed dependency closure is {propext, Classical.choice, Quot.sound}, and the L2 and L3 theorems use propext only;
- a 6.1 MB file that takes about 6.5 minutes per compile.

What it covers:

- **L1, the unitarity cell (5 theorems, over ℚ for all h and t).** `contraction_iff`: (1−2t)² + 4h² ≤ 1 ↔ h² ≤ t(1−t). `cell_forward`: this implies 0 ≤ t ≤ 1. `cell_backward`: h = 0 completes every t in [0, 1]. `cell_sharp`: t = 101/100 admits no h.
- **L2, the spin extension (9 theorems).** Lean computes the exact integer pairings of 16C's own ray-0 separator y with the eight costliest capped explicit rays at 600 < J ≤ 700. These are all opposite-helicity rays at x = 1 with J ∈ {617, 637, 639, 641, 643, 659, 661, 663}. Their capped cost, 5.95e-4, is added to an exact lower bound on 16C's own J ≤ 600 support. `separator_fails_with_J700` proves that the total exceeds y·rhs at 16C's outside endpoint, whose margin over 16C's support was only 5.78e-7.
- **L3, the surrogate-free witness `witnesses/notail_scan_8_0.0008_2.json` (338 theorems).** It has 11,100 scalars, 11,063 blocks, 44,293 weights and no Bessel blocks. Lean holds every weight as segment chunks (scalars, block a, b, w, free Wilson), and the same lists feed every check:
  - `box*_ok`: 0 ≤ q ≤ cap for every scalar, in 56 chunks;
  - `blk*_ok`: a, b ≥ 0, ab ≥ w², and the capped upper cone, for every block, in 56 chunks;
  - `r36*_dot`: every partial dot product of the cf3 moment row (row 36) with those lists, 225 in all;
  - `moment_row36`: the exact row equation, closed by one integer identity with exported multipliers.

Lean does not formalise the float-to-dyadic export, the quadrature, the remaining 37 moment rows or any physics. Four mutations each make the file fail to compile:

- `cell_forward` tightened to t ≤ ½;
- one entry of an extra ray changed by 1;
- one weight changed by 1;
- the outside-endpoint pairing scaled by 2⁴⁰.

16C's own Lean reflects Python-computed partial sums (probe 7). Here, by contrast, Lean multiplies every row entry by every weight itself.

## Certified versus numerical

Certified, as exact rational arithmetic on the stated float model:

- the 15 replayed 16C primal certificates;
- the Gate 2 16× zero-extension to J ≤ 600;
- the 13 surrogate-free witnesses;
- the J ≤ 1200 witness at 16C's ray-0 outside endpoint;
- the separator support increments for 600 < J ≤ 1200;
- the bracket deficits;
- the screen-crossing locations, which are exact quadratics evaluated in float;
- the 6 Attack 1 outside points;
- the 48 corner witnesses of the type-II tree-point boxes on 16C's system;
- the 12 g₀-grid witnesses, with and without the tail;
- the Lean theorems.

Numerical:

- the J > 1200 support increments, which are quadrature-limited above J ≈ 1500;
- the large-J power fits;
- every phase-1 distance and failed search, including the Attack 1 boundary bisections and the rank-deficiency diagnosis;
- the matching-map numbers;
- the Weyl-law convergence statement, which is analytic and order-of-magnitude.

## Definition-of-Done gates

- **Gate 3 (C5 interface) does not move forward.** Existence of capped witnesses is now robust to spin completion at 13 points, which strengthens the withdrawal of the Gate 2 no-go. The island boundary that C5 would test against is not established, because the outside certificates fail under spin completion.
- **The tree Wilson point.** Promoting it to C5 without compactified matching would be CRITICAL. 16C did not do so, and the audit agrees it must not.
- **No gate moves backwards.** Nothing indicates a general full-EFT no-go.

## Wave 17 targets for C5

1. **A tail bound.**
   - Separators restricted to a tail-summable class: no cf3 or cf5 rows, and smearing that vanishes at p_min. Equivalently, a uniform J₀/J₄ impact-parameter representation with analytic large-J constants, which gives a rigorous Σ_{J > J_max} bound.
   - A finer p-quadrature for J > 1500.
   - A rigorous accounting of what the Bessel blocks stand for, or their removal (the audit's surrogate-free witnesses show they are not needed for existence).
2. **The (g₀, a₃, f₀) boundary on the one-loop finite-transfer system.** This needs finite-transfer all-plus and one-minus rows with IR-matched non-Einstein loop sources. Brackets then need spin-complete outside certificates from target 1. The tree-level Attack 1 brackets here are the zero-transfer reference only.
3. **Real-part linkage.** Use the Roy-like dispersive reconstruction and SOC disk of probe 5.
4. **Scheme conversion.** Convert the modular genus-one finite part to the finite-transfer dispersive scheme with the D'Hoker–Green–Vanhove split at cusp cutoff L, and match the non-analytic part to BKZ plus matter loops at μ = E. Add a KK-tower convergence treatment for warped P39 with Weyl-law degeneracies, and add g₄.
5. **The continuum mass quadrature.** Show that the mass-node discretisation, with caps ∝ Δx, converges, or bound it.
6. **Exact interior certificates on main's Attack 1 system.** Use facial reduction, or rebuild rows 45–56 at higher precision, so that the six certified-outside rays become exact brackets.

## Reproduction

Set the binding environment first:

```
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
```

Then run `python3 reproduce.py` from this folder. It runs the stages one process at a time. The main Attack 1 builder output is cached in X16C_CACHE, outside the repository. Tests: `pytest -p no:cacheprovider -W error -v` gives 16 passed, 0 failed, 0 skipped and 0 warnings. They include live exact replays and mutation tests.

Handoff files:

- `results/*.json`;
- `witnesses/*.json`, the exact audit witnesses;
- `lean/X16CAudit.lean` and `results/lean_status.json`;
- `figures/x16c_audit.png` and `.pdf`;
- `decisions.tsv`.

## Honest Open Limits

- **Finite objects only.** Every certified statement is about the finite float model: 16C's quadrature, the stated mass nodes and the stated spin cutoff. None is a statement about the continuum or about unitarity of a physical amplitude.
- **Surrogate-free witnesses.** They cover 13 of the 112 scan points, and they use 16C's mass grid and cap convention.
- **The refutation.** It is certified on one ray (ray 0) at J ≤ 1200. The other three tested rays fail numerically through the separator support, and the remaining 20 rays were not tested.
- **The island's true extent.** Whether the complete-spin capped island is bounded at all is not settled. The audit shows only that 16C's separators fail and that the island grows past 16C's endpoints.
- **Large-J asymptotics.** The fits above J ≈ 1500 are quadrature-limited.
- **The Attack 1 brackets.** They are tree-level, zero-transfer statements on main's system. They do not use 16C's diamond-free finite-transfer regulator, and they must not be equated with it or with Paper I's regulator.
- **The matching checks.** They verify numbers and structure, not the scheme conversion. KK convergence for a warped compactification is stated only at the level of Weyl-law counting.
- **The audit's Lean.** It does not formalise the float-to-dyadic export, the quadrature or any physics.
- **Scope.** None of this is a proof of full gravitational consistency.
