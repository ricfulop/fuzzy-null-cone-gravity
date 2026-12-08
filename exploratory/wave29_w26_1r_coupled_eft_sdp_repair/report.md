# W26-1R: repair of the coupled multi-channel EFT positivity SDP, its finite-IR prescription and the Link-3 UV gate

- **Track:** W26-1R (Wave 29), lane `exploratory/wave29_w26_1r_coupled_eft_sdp_repair/`.
- **Branch:** `research/wave29-w26-1r-coupled-eft-sdp-repair-2026-12-06`, created from `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. None of the three quarantined commits is an ancestor.
- **Freeze commit:** `3807f3d8c7ffe8664ef6215c6ecb236c96a4a6e3`. It holds `design_gate.json` and `verdict.py`, committed before any solver run and unchanged since.
- **Predecessor:** the W26-1 lane at commit `ab0ae252`, which the X26-1 audit (commit `e2d770bd`) refuted. Its files enter only as SHA-256-pinned inputs to be repaired. It is not cited here as a valid result.
- **Compute:** local CPU only, single-threaded, \$0 remote spend. No GPU, Modal or Hugging Face job was launched.

## Verdict: SCOPED_OBSTRUCTION

The frozen `verdict.py` computes this verdict from `results/verdict_inputs.json`. Its output is in `results/verdict.json`.

| Finding | Severity | Outcome |
|---|---|---|
| C1 Compton residue weight | critical | REPAIRED |
| C2 finite-IR prescription | critical | SCOPED |
| M1 UV gate numerics | major | REPAIRED |
| M2 seams b versus B | major | REPAIRED |
| m1 outward decimal and labels | minor | REPAIRED |
| m2 HMRV citation | minor | REPAIRED |
| REG audit scripts adapted | regression | REPAIRED |

Every deliverable and scope invariant is true. The verdict is SCOPED_OBSTRUCTION rather than PASS because of one pre-registered check, C2.unconditional_all_J_positivity, which is **false**. The reason is a theorem, not a gap: no finite-IR prescription with a finite graviton-pole term keeps every spin positive (`c2_nogo_theorem.md`). The obstruction is known in D = 4 (see "Literature"). The repair instead certifies positivity on an explicit corridor B = (2J+1) sqrt(x) <= B*(eps), and exhibits exact negative entries beyond it.

## The repairs

### C1: Compton residue weight (REPAIRED)

**The repaired coefficient.**
- The heavy-side residue weight is a(p) = (3/4)(1 - p^2), not a constant.
- For phi_univ = (1-p)^6 (23 p + 30 p^2 + 395 p^3), the moments are mu0 = 1 and mu2 = 221/1980.
- The beta^2 coefficient per unit h-gamma weight is therefore 4 (3/4)(mu0 - mu2) = **1759/660**, not 3.
- The single-channel h-gamma log coefficient becomes 23 / (1759/660) = 15180/1759.

**The constant-a failure, reproduced exactly.** At J = 3 and x = 1, the constant-a diagonal is 137/990. That is below the envelope value 1759/7920 (`results/c1_exact.json`, key `J3_x1`). The low-spin diagonals (d1 for J = 1 to 12, d3 for J = 3 to 14) are exactly positive on [0, 1].

**Weight resolution.** Every gamma-gamma functional and every non-h-gamma weight keeps its pinned value. w_hg follows the frozen rule:
- keep the pinned value if net = gamma_gg - (1759/660) w_hg <= 0;
- otherwise, take the least multiple of 1/10000 with net <= 0.

No other tuning was done.

| Witness | Block | w_hg pinned -> resolved | net beta^2 | c1_tot | Zero-cutoff cells |
|---|---|---|---|---|---|
| pure_g2 | 2x2 | 1/4 -> 2753/10000 | -5218553/72072000000 | 4321119/200000 = 21.605595 | 1358, all certified |
| rn_wgc_2x2 | 2x2 | 23/100 -> 1261/5000 | -1548803/64864800000 | 1379421/20000 = 68.97105 | 1358, all certified |
| rn_wgc_4x4 | 4x4 | 7/25 (kept) | -4807460459/64864800000 | 1447409/20000 = 72.37045 | 1358, all certified |
| rn_wgc_5x5 | 5x5 | 7/25 (kept) | -4807460459/64864800000 | 1484209/20000 = 74.21045 | 1358, all certified |

**What each witness passes.**
- Every block of every witness is certified positive definite at every spin, in exact or outward-rounded Arb arithmetic (`results/w2r_engine.json`).
- An independent floating-point sampler finds every sampled block positive. It uses a separate Gauss-Legendre quadrature and LDL over all sign patterns, at 391 points per witness. The largest quadrature relative error is 5.2e-10 (`results/sample_blocks.json`).
- Lean checks the moments, the weight rule, net beta^2 and c1_tot exactly.

### C2: finite-IR prescription (SCOPED)

**Prescription: MPS(3, 2).**
- phi_eps(p) = phi(p) 1[p >= eps] + sum_{k<3} eta_k s^k (1 - s)^2 on [eps, 2 eps], with s = (p - eps)/eps.
- eta solves exactly int (phi_eps - phi) p^(2m) dp = 0 for m = 0, 1, 2.
- Only functions that carry the graviton pole are smeared: phi_univ, and phi_g of each gamma-gamma functional. psi_4, psi_5 and the other gamma-gamma pieces vanish at p = 0 and stay unchanged.
- Every Wilson-coefficient normalisation, zero condition and duality boundary holds exactly at each named scale (`results/c2_finite_ir.json`, key `prescription_checks`).

**Sum rule.** The graviton-pole term is int phi_eps / p^2 = c1 log(1/eps) + c0(eps), with c0(eps) = A(eps) + Bq(eps) log 2 for exact rationals A and Bq. At the named scales 1/100, 1e-3, 1e-6 and 1e-10, the closed form agrees with direct high-precision integration to within 3e-46. At H0/m_e only the closed form is evaluated.

**Error bound, uniform in J and x.**
- The kernel's y^k coefficient is bounded by omega^(2k)/(k!)^2, with omega = n + (beta + 1)/2. The proof is AM-GM on (n - j)(n + beta + 1 + j).
- This gives |int (phi_eps - phi) k| <= ||D||_1 (y_max/t0)^3 M(t0), with M(t) <= I_0(2 omega sqrt t).
- The coefficient bound was also checked exactly in 17,784 cases.

**Explicit spins J = 200, 201, 202, 500 and 1000.** These cover the named scales 1/100, 1e-3 and 1e-6, plus J = 200 and 1000 at 1e-10.
- The exact smeared-minus-unsmeared difference lies inside the bound in all 420 bounded entries.
- All 256 entries inside the corridor are positive.
- Of the 288 entries outside it, 99 are negative at finite eps. The theorem below forces such negatives.

**The tail.** For J >= 201, the cells T3_C1 (B <= 20), T3_C2 (20 <= B <= b_tail), T3_C3 (B >= b_tail) and T2 (x >= 1/10) cover every (J, x). The corridor certification runs over all of them, and the tail cells bind first at small eps.

**The X26-1 point.** At J = 201, x = 1/2 and eps = 1/1000, the sharp cut gives -4.18219e-6 with a(p) and -4.18199e-6 with constant a, both below the audit's upper bound. MPS(3, 2) gives +2.91048e-6 with a(p).

**No-go and corridor.** See the next section. For C2 this yields every pre-registered check true except C2.unconditional_all_J_positivity, which is false: outcome SCOPED.

### M1: UV gate numerics (REPAIRED)

`uv_eft_gate.py` (stdlib only) works as follows.
- Every input is parsed to an exact Fraction. A float is read as its shortest round-trip decimal.
- log(1/eps) is bracketed with correctly rounded Decimal logarithms of the numerator and denominator. A subnormal m_IR/M = 5e-324 therefore gives the finite log 744.4281 and never an infinite margin.
- Each margin sign is decided exactly, or else listed as undecided and treated as a failure.
- Guards reject inputs above 1e150, integers above 600 bits, strings over 64 characters, decimal exponents over 1000, and any product term at or above 1e300.
- Every response discloses the certified finite-IR corridor.

**Test results.**
- **The 21 X26-1 cases:** the repaired gate gives 21/21. The pinned refuted gate gives 18/21; it fails `float_conversion_overflow`, `ratio_overflow_false_admission` and `product_overflow`.
- **Fuzzing (seed 2912061):** 20,000 in-process cases with 0 mismatches and 0 exceptions, 1,155 of them near a threshold. Another 600 cases ran in isolated `python3 -I -B` children, also with 0 mismatches.
- **The fuzz oracle:** an independent exact-rational re-implementation of every margin. It detects all three deliberate gate mutations (`results/m1_gate.json`).

### M2: seams between b = (2J+1) arcsin sqrt(x) and B = (2J+1) sqrt(x) (REPAIRED)

- **kappa enclosures (Arb).** kappa0 = arcsin(sqrt(1/10))/sqrt(1/10) = 1.01746459 < 1.0175, and kappa20 = arcsin(20/403)/(20/403) = 1.00041094 < 1.0005. A positive Taylor series makes kappa increasing.
- **No angular gap.** The angular image of T3_C1 satisfies b <= 20 kappa20 < 130 <= b_tail. So T3_C1 never reaches either b_tail (130 for pure_g2, 165 for the RN witnesses), and no angular gap remains.
- **Native coordinates.** The native factor 2(J - j_off) + a + b + 1 equals 2J + 1 for every kernel except P3 and u45 (2J + 4). The h-psi native value on T3_C1 is at most 20 + 3 (20/403) < 21.
- **Cover proof.** For J <= 200, the x-bins tile [0, 1] exactly. For J >= 201, every (J, x) lies in T2, T3_C1, T3_C2 or T3_C3, checked in exact arithmetic. A replay of all 4 x 1358 cells reproduces the engine.
- **Direct seam points.** At 127 exact points, every block of every witness is positive (512-bit Arb, Figure 2). The points straddle J = 200/201, B = 20, 130 and 165, and x = 1/10. They include 21 points inside the former angular gap, where B < 20 < b.

### m1: outward decimal and labels (REPAIRED)

The J = 200 witness of the refuted lane has the enclosure [-2.70129678676e-21 +/- 3.3e-41] (`results/exact_checks.json`).
- The valid outward upper decimal is **-2.70129e-21**.
- The value -2.7013e-21 reported by the refuted lane is not an upper bound.
- The phi30 negative control at J = 5, z = 1 has the exact labels **I_3 = -43/77** and **K_3 = -61/572**. Both sympy and Lean confirm them.

### m2: HMRV citation (REPAIRED)

HMRV is Henriksson, McPeak, Russo and Vichi, arXiv:2203.08164v2, "Bounding Violations of the Weak Gravity Conjecture". Their Eq. (1.12) states the bound with c1 < 24.2571; the values c1 = 24.257 and c0 = 33.328 are on p. 21, Eq. (3.1). The refuted lane expanded the acronym with incorrect author names. Every value here was read from the PDF (`m2_literature.py`).

### REG: adapted audit scripts (REPAIRED)

The X26-1 audit's three scripts were adapted to the repaired lane. All three pass.
- `exact_checks.py`: provenance, an exact recomputation of every bound, the m1 witness, and the sharp-cut counterexample.
- `sample_blocks.py`: the independent float sampler.
- `probe_gate.py`: the 21-case gate probe.

## The finite-IR obstruction and the certified corridor

**Theorem** (`c2_nogo_theorem.md`, lines 21-55). Let phi_eps be real, integrable on [0, 1] and not almost everywhere zero, with int |phi_eps| / p^2 < oo. Then F(b) = int phi_eps(p) J_0(b p) dp < 0 for some b > 0.

**Proof sketch.**
- Lift phi_eps to the radial L^1 function phi_eps(|x|)/(2 pi |x|) on R^2.
- Apply a Gaussian approximate identity, with dominated convergence on the right and monotone convergence on the left.
- Then use uniqueness of the Fourier transform.

**Consequence at finite spin.** By Mehler-Heine, each smeared diagonal entry at fixed B tends to F(B) as J -> oo. A negative F(b0) therefore makes the entries at x = (b0/(2J+1))^2 negative for all large J. So no finite-IR prescription keeps every spin positive. The zero-cutoff functional escapes the theorem only because its graviton-pole term diverges.

**What is certified instead.** For each eps <= eps_max in a 268-row table (eps from 1/100 down to 2^-140), every coupled block of every witness is positive definite at every (J, x) with B <= B*(eps). That includes every spin J <= (B* - 1)/2 at every x (`results/c2_corridor_table.json`).

| m_IR/M | B* (min over witnesses) | Spins fully covered |
|---|---|---|
| 1/100 | 19.03 | J <= 9 |
| 1e-3 | 122.57 (pure_g2); 304.44 (RN) | J <= 60 |
| 1e-6 | 1.6277e5 | J <= 81,385 |
| 1e-10 | 5.8546e8 | J <= 292,730,939 |
| H0/m_e | 1.4063e34 | J <= 7.03e33 |

**Scaling.** B* grows like eps^(-8/9) at small eps. The log-log slope is 0.889 between 1e-10 and H0/m_e, and 1.04 between 1e-3 and 1e-6, which is still pre-asymptotic.

**Beyond the corridor.** Eight exact witnesses have a negative smeared entry where the zero-cutoff entry is positive. Each lies at B between 355 and 4001, beyond every witness's corridor (`results/c2_finite_ir.json`, key `nogo_witnesses`):
- at eps = 1/100: the d1 and d3 diagonals at J = 201, 500 and 1000;
- at eps = 1/1000: the d1 and d3 diagonals at J = 2000.

![Certified finite-IR corridor](figures/c2_corridor.png)

*Figure 1. Certified corridor B*(eps), the minimum over the four witnesses.*
- **a:** the full range of M/m_IR, with a slope-8/9 guide through the H0/m_e point.
- **b:** the small-M/m_IR range. Crosses are exact negative smeared entries at J = 201 to 2000, all above the corridor.
- **Steps and open circles:** the staircase uses only the dyadic table rows, so it lies at or below the named scales (open circles), which were certified at their exact eps.
- Exact and interval arithmetic; no random seeds.

**Units.** B = (2J+1) sqrt(x), with x = M^2/m^2, approximates the impact parameter b = 2J/m in units of 1/M. Positivity therefore holds for impact parameters up to B*(eps)/M, a scale set by the IR cutoff. This is the role b_max plays in the literature.

![Direct seam points](figures/m2_seam_points.png)

*Figure 2. Smallest LDL pivot at each of the 127 exact seam points, one marker per witness (Arb midpoints; every pivot is certified > 0).*
- Dashed lines mark the B seams at 20, 130 and 165.
- Exact interval evaluation at 512 bits; no random seeds.

## Lean certificate

`lean/W26_1R_Certificate.lean` is generated by `make_lean.py`. It uses Lean 4.36.0 and pure Init, with no imports.

**Results.**
- 53 theorems, each closed by `decide +kernel`.
- `lean -j1` build: exit 0, 0 warnings, 0 errors.
- Source scan: no sorry, admit, native_decide, ofReduceBool, implemented_by, extern, unsafe or axiom declaration.
- `#print axioms`: 46 theorems depend on no axioms and 7 on `propext` only.
- 25 of 25 mutants are rejected, including mutants of the rational kernel itself (`results/lean_verify.json`).

**Why the certificate uses its own rational type.**
- Lean's core `Rat` carries proofs whose axioms include Classical.choice. Even `(1 : Rat) + 1 = 2` reports it.
- The certificate therefore uses a proof-free structure Q with an integer numerator and denominator, and gcd-normalised textbook operations.
- Every comparison also requires positive denominators, so a malformed value can only make a theorem fail.

**What Lean checks.**
- The C1 moments, 1759/660, the constant-a value 3, and the J = 3 threshold.
- Both gamma-gamma normalisations and gamma values.
- Each witness's weight rule, net beta^2, c1_tot and gate coefficients.
- The MPS(3, 2) moments at eps = 1/100, plus a fourth moment that is not preserved, and the eta polynomial identity.
- The rational seam facts.
- The m1 outward decimal and labels.

**What Lean does not check:** the Arb interval computations that produced the certified inputs.

## Literature

All papers were read from the arXiv PDFs.

- Henriksson, McPeak, Russo and Vichi, arXiv:2203.08164v2.
  - Eq. (1.12), c1 < 24.2571.
  - Sec. 3.1.4: positivity is incompatible with a finite graviton pole in D = 4 (around Eq. (3.32)). A small negativity at large impact parameter is accepted, with b_max set by (M/m_IR)^(4/5) (Eq. (3.36)).
- arXiv:2102.08951, "Sharp Boundaries for the Swampland" (Caron-Huot, Mazáč, Rastelli and Simmons-Duffin), Sec. 3.7 and Eq. (3.34). In D = 4 the forward limit is the integral of the impact-parameter transform, so positivity is imposed only for b < b_max.
- arXiv:2201.06602, "Causality constraints on corrections to Einstein gravity" (Caron-Huot, Li, Parra-Martinez and Simmons-Duffin), Secs. 3.1-3.2 and Eq. (3.6). The paper describes the same tension, with the negativity near b ~ m_IR^(-2/3) in cutoff units.
- **Attribution correction.** "Gravitational Regge bounds", arXiv:2202.08280, is by Kelian Häring and Alexander Zhiboedov. The task brief grouped that arXiv number with the Caron-Huot et al. papers. This lane cites it only for the twice-subtracted dispersion relations it justifies, and uses nothing else from it.

The exponents above are not comparable with the corridor's eps^(-8/9): the functionals, channels and prescriptions all differ.

## Comparators (reporting only)

These values are listed for orientation only. None is a like-for-like comparison. The coefficient c1 here belongs to this lane's coupled functionals and normalisation, and no improvement on any of them is claimed.

| Source | c1 |
|---|---|
| HMRV Eq. (1.12) (Henriksson, McPeak, Russo and Vichi) | < 24.2571 |
| Wave 25 A5, pure g2 | 28.01 |
| Wave 25 A1c, pure g2 | 25.944 |
| Wave 25 A1c, rn_wgc 2x2 | 76.764 |
| Wave 25 A5 Cartesian, rn_wgc | 103.646 |
| This lane, single-channel h-gamma | 15180/1759 = 8.630 |
| This lane, coupled pure_g2 / rn_wgc_2x2 / 4x4 / 5x5 | 21.606 / 68.971 / 72.370 / 74.210 |

## Reproduction

All commands run single-threaded on local CPU, using `uv run --offline --no-project --with python-flint --with sympy --with mpmath --with numpy --with scipy --with matplotlib --with pytest`.

**Fast check.** `python3 -B reproduce.py --check` takes about a minute. It confirms:
- the frozen gate bytes against the freeze commit;
- the regenerated code, the Lean file, the gate constants and the figures;
- a recomputation of the C1 layer and the m2 citation checks;
- the SHA-256 manifest of every result;
- the verdict, recomputed with the frozen `verdict.py`.

**Full rerun.** `python3 -B reproduce.py --full` reruns every stage in about 35 CPU-minutes and compares every output with its committed copy byte for byte. Only the three records that hold timings (`sample_blocks.json`, `m1_gate.json`, `m2_seams.json`) are compared with those fields removed. The four records whose SHA-256 `gate_bounds.json` pins hold no timings.

**Tests.** `python3 -m pytest -W error -p no:cacheprovider tests` runs the suite (with PYTHONDONTWRITEBYTECODE=1).

**Lean.** `python3 -B lean_verify.py` replays the build, the axiom audit and the 25 mutations.

**Deliverables.** `python3 -B finalize.py --mirror DIR` reruns the Lean audit, the figure check, `reproduce.py --check`, the test suite and the hygiene scans. It records each outcome in `results/deliverables.json`, re-evaluates the verdict and copies the lane byte for byte to DIR, whose folder name must equal the gate's `mirror_slug`.

## Honest Open Limits

- **No all-spin finite-IR positivity.** No unconditional all-spin positivity holds at finite IR cutoff, for these functionals or any others with a finite graviton-pole term. This is a theorem.
  - The repair is positivity on the corridor B <= B*(eps).
  - Outside the corridor, negative smeared entries exist and are exhibited exactly.
  - The gate discloses the corridor in every response. A user who needs higher impact parameters needs a different construction, not a larger table.
- **Upper bounds only.** The certificates hold for four fixed witnesses and fixed functionals. The c1 values are upper bounds conditional on those functionals, not optimal constants. A better functional could lower them; none was searched for here.
- **What the certificates rest on.**
  - The zero-cutoff all-spin certificates and the corridor rest on outward-rounded Arb arithmetic in Python (python-flint 0.9.0), not on a formal proof.
  - The tail bounds and the uniform error bound use analytic majorants: AM-GM on Jacobi coefficients, and the I_0 bound. These were spot-checked exactly, not formalised.
  - Lean checks only the rational identities and inequalities listed above.
- **Grid steps.** The corridor table is a dyadic grid in eps. Between rows, the certified B* is the lower step. The named scales were certified separately at their exact values.
- **Fuzzing.** The gate fuzzing is seeded and randomised, not exhaustive. The 21 audit cases, the guards and the subnormal rows are deterministic.
- **Scope.** This is a statement about the smeared positivity functionals of this lane's coupled system. It is not a proof of full gravitational consistency.
- **Regulators.** MPS(3, 2) smears positivity functionals and is not either paper's nonlinear regulator. The Paper I and Paper II regulators are not equated here or anywhere in this lane.
- **Pinned inputs.** The refuted lane's code and data enter only as SHA-256-pinned inputs to be repaired. Nothing in this report relies on its conclusions.

## File map

| File | Lines | Role |
|---|---|---|
| design_gate.json | 1-346 | frozen pre-registration (freeze commit) |
| verdict.py | 1-320 | frozen verdict rules; evaluate at lines 174-207 |
| make_core.py | 1-164 | generates w2r_core.py from the pinned refuted code; `--check` |
| w2r_core.py | 1-3169 | generated shared kernels and constants |
| w2r_engine.py | 1-344 | zero-cutoff cells and seam ledger; rlow_cells 75-109, tail_cells 110-166, seam_ledger 167-215 |
| compose.py | 1-203 | cell composition and LDL pivots; compose_cell 105-203 |
| cert_utils.py | 1-130 | Arb helpers |
| mps.py | 1-409 | MPS(K, kappa) smearing, sum rule and error bounds; eta 73-79, gravity_constant 109-121 |
| c1_exact.py | 1-207 | C1 exact layer in sympy; build 91-191 |
| c2_finite_ir.py | 1-700 | C2: prescription 89-129, sum rule 140-182, majorants 183-202, explicit spins 211-270, Corridor 326-529, no-go witnesses 547-564 |
| c2_nogo_theorem.md | 1-107 | no-go theorem (21-55) and remarks with literature (57-107) |
| gate_bounds.py | 1-291 | exact gate constants; build 109-276; `--check` |
| uv_eft_gate.py | 1-474 | repaired gate; parse_exact 105-147, _decide 184-213, evaluate_uv_vacuum 332-469 |
| probe_gate.py | 1-123 | adapted 21-case probe |
| m1_gate_checks.py | 1-675 | M1: Oracle 104-272, run_fuzz 414-469, run_isolated 505-535, guards 536-580, subnormal 581-599 |
| m2_seams.py | 1-579 | M2: integrate 184-224, witness_at_point 270-328, seam_points 387-423, kappa_checks 424-455, cover_proof 468-508 |
| exact_checks.py | 1-300 | adapted audit checks; provenance 66-90, m1_checks 205-241 |
| sample_blocks.py | 1-263 | adapted independent float sampler |
| m2_literature.py | 1-108 | literature facts and citation checks |
| make_lean.py | 1-364 | Lean generator; `--check` |
| lean/W26_1R_Certificate.lean | 1-259 | Lean certificate: rational kernel 27-81, C1 156-227, C2 229-238, M2 240-248, m1 250-257 |
| lean_verify.py | 1-150 | Lean build, axiom audit and mutations |
| make_figures.py | 1-318 | figures and figure audit |
| build_verdict_inputs.py | 1-167 | verdict record from the results |
| reproduce.py | 1-235 | `--check` and `--full` replay |
| tests/test_w26_1r.py | 1-401 | pytest suite |
| decisions.tsv | 1-17 | decision log |
| hygiene.py | 1-111 | banned-token, host-path, internal-name, bytecode and remote-import scans |
| finalize.py | 1-142 | records the deliverables, evaluates the verdict and mirrors the lane |
