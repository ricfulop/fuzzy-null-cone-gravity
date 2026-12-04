# Wave 16 Track 16D: IKKT method-validation pre-flight on the massive sign-free D = 4 type-I model

**Verdict: HOLD (method).** P1 and P2 pass. P3 passes under the declared level convention (certified width 0.317%) but not under the strict reading (2.72%). P4 is not met: the best certified SU(3) bracket is 242% wide against the 5% target, although the Monte Carlo half of P4 (ESS ≥ 1e5) is met. Because P1–P4 are not all met, no GPU job spec is written, and the method is **not eligible** for a Wave 17 GPU decision. Remote spend: $0.

Model: Martina arXiv:2507.17813 Sec. 6.1, type I, weight Pf M(X) e^{−S₄ − Ω²R²} with S₄ = −¼ Σ Tr[X_I, X_J]² and R² = Σ Tr X_I². Observable: ⟨Tr X₁²/N⟩ at Ω = 1, fixed before any bootstrap ran (decisions.tsv D03).

## 1. Verdict per task

| Task | Criterion | Measured | Verdict |
|---|---|---|---|
| P1 sign | Phase spread < 1e-9 rad on ≥ 1000 configs at SU(2), SU(3), SU(4); no zero crossings; analytic argument with citation | 1200 configs per group (240 near-commuting). Spread 1.2e-15, 3.6e-15, 4.8e-15 rad. 0 configs with Re Pf < 0. min log(\|Pf\|/(2Ω)^{2F}) = 0.0017, 0.0086, 0.076 > 0. Imaginary-mass control detects sign changes at SU(2) and SU(3). Exact Gaussian-integer Pfaffians at 4 integer points match the closed form | **PASS** (numerical + analytic) |
| P2 | SU(2) ⟨Tr X₁²/N⟩ by own quadrature at two resolutions, agreement ≤ 1e-8 | 0.43699099497108457 at (128,128) and 0.4369909949710769 at (64,64): \|Δ\| = 7.7e-15. Independent tensor rule differs by 2.0e-14 | **PASS** (numerical; agreement arithmetic checked in Lean) |
| P3 | CPU SDP with loop equations, positivity and the fermion-insertion hierarchy, SU(2), L_max ≤ 8; brackets P2 with relative width ≤ 1% in ≤ 1 CPU-hour | Certified [0.4360684029, 0.4374547246] at L = 8, n_extra = 1: width 0.3172%, contains P2, 0.12 CPU-s. Strict reading n_extra = 0: certified [0.4311086080, 0.4430119421], width 2.72% | **PASS under the declared convention (certified); HOLD under the strict reading** |
| P4 SU(3) | CPU bracket of width ≤ 5% containing a positive-weight CPU MC estimate with ESS ≥ 1e5; report ESS, R-hat, autocorrelation | MC 0.689467 ± 0.000818 with ESS 251,558, τ_int 1.018, split R̂ 1.00049. Best certified bracket [0.19642, 1.86833] contains it, width 242% of the mean | **HOLD** (gap: 242% vs 5%, about 48×) |
| Scaling forecast | Cost and width at N = 8, 16, 32, 64; GPU spec only if P1–P4 pass | Forecast in Sec. 5. GPU spec withheld | Delivered (forecast only) |
| Localization survey | Exact N = 2–4 targets with page citations, to be reproduced to 1%; N = 2 attempt optional | Table in localization_survey.md. 5 of 5 N = 2 targets reproduced, max deviation 5.5e-4 | Delivered; N = 2 **VERIFIED_PASS** |
| Bridge note | ≤ 1 page, implications for 10D, X15E quote | bridge_note.md | Delivered |

## 2. Findings

Tally: **CRITICAL 0 · MAJOR 2 · MINOR 4 · OPEN 4 · VERIFIED_PASS 7.**

| ID | Label | Finding |
|---|---|---|
| F1 | VERIFIED_PASS | P1. Pfaffian phase is constant (≤ 4.8e-15 rad) and every Pfaffian clears the uniform floor (2Ω)^{2F}, at SU(2)–SU(4). The test has power: the imaginary-mass control flips sign. |
| F2 | VERIFIED_PASS | P2. Two-resolution agreement is 7.7e-15, and the limit checks hold. 2Ω²⟨Tr X₁²⟩ goes to 0.99986 at Ω = 0.02 (expected N − 1 = 1) and to 2.99996 at Ω = 20 (expected F = 3), at both resolutions. |
| F3 | VERIFIED_PASS | P3 headline certified. Both endpoints are exact rationals. Dual equalities hold exactly, and all 9 dual blocks are positive definite by Bareiss leading minors. The smallest float eigenvalue after the exact projection is ≥ 3.5e-12; positive definiteness itself is decided exactly. |
| F4 | **MAJOR** | P3 depends on the convention. The strict reading of L_max ≤ 8 (every moment of x-degree ≤ 8) gives 2.72%. The pass needs insertion numerators of x-degree 10 (n_extra = 1, net scaling dimension 4 because Pf has x-degree 6). This convention was declared during the work, not pre-registered. Auditors should treat P3 as passing only under that declared reading. |
| F5 | **MAJOR** | P4 gap. The SU(2) method uses an SU(2)-only closure: a 3-dimensional orbit space with Pf of degree 3 in the Gram eigenvalues. At SU(3) the orbit space is 18-dimensional and Pf has degree 8 in the colour Gram data, so the insertion functional is no longer a low-dimensional bosonic measure. The general-N invariant relaxation (r, s, u, τ = tr K, σ) certifies only [0.19642, 1.86833]. The gap is structural, not a compute shortfall. |
| F6 | VERIFIED_PASS | P4 Monte Carlo half. SU(3) HMC: 256 chains × 2000 trajectories, acceptance 0.932, ⟨e^{−ΔH}⟩ = 0.99994, ESS 251,558 ≥ 1e5. The ESS-based error 8.18e-4 matches the chain-batch error 8.11e-4. The same code at SU(2) agrees with P2 to 0.67σ (X₁ observable) and 0.11σ (SO(4)-symmetrized observable). |
| F7 | MINOR | Ω sensitivity of P3 (L = 8, n_extra = 1, all certified, all contain the exact value). Widths: 3.30% at Ω² = 1/4, 1.44% at 1/2, 0.317% at 1, 0.032% at 2, 0.00104% at 4. The 1% criterion holds only for Ω² ≳ 0.6. Ω = 1 was fixed in advance, but the pass does not extend to strong coupling. |
| F8 | MINOR | Numerical-only SDP values in the invariant relaxation are unreliable. The D = 16 SU(3) rows end AlmostSolved and their certificates fail (PrimalInfeasible, MaxIterations, InsufficientProgress). Earlier exploratory numerical brackets excluded the truth: SU(2) D = 20 gave [0.354, 0.393] against 0.4370, and an SU(3) D = 16 variant gave [0.508, 0.550] against 0.6895. Only certified rows are used. |
| F9 | MINOR | The SU(4) HMC is a timing run (128 chains × 600 trajectories, ESS 37,967). It is used only for the forecast, never for a criterion. |
| F10 | MINOR | KMPVZ-II Fig. 2 plots log Z on a 35–45 axis, but Eq. (4.2) gives log Z_SU(2) = 29.36 at the minimum. Our argmin (4.204650) matches the caption's 4.2046(5), so the issue is only the figure's additive constant. |
| F11 | VERIFIED_PASS | Polarized-IKKT N = 2 reproduction: 5 of 5 targets met. These are Eq. (4.2) = (4.3), argmin log Z, the exact Ω → 0 residues equal to Z_IKKT(2), and the large- and small-Ω ⟨Tr φ²⟩ limits. |
| F12 | VERIFIED_PASS | Lean: 13 theorems, 0 warnings, no sorry, no native_decide. Axioms are within {propext, Classical.choice, Quot.sound}. All 6 mutations fail to compile. |
| F13 | OPEN | Per-saddle values in polarized IKKT depend on the scheme. Hartnoll–Liu (2409.18706, Eq. (111)) put 1/32 of Z_IKKT on the fuzzy sphere at Ω → 0; KMPVZ-II put 25/32 on the irrep. Only totals and protected correlators are invariant targets. |
| F14 | OPEN | A general-N fermion-insertion hierarchy is the missing ingredient for P4. This means a matrix-level K = (H†H + 4Ω²)⁻¹ hierarchy, or bosonic moments of degree ≥ 16 in the colour data. It is not built here. |
| F15 | OPEN | The Lean file covers arithmetic only (Sec. 6). PSD certificate checks are exact but run in Python. |
| F16 | OPEN | GPU job spec withheld by rule. The forecast in Sec. 5 is CPU-based and extrapolated from three N values. |

## 3. Task details

### P1: constant Pfaffian phase (`p1_sign.py`, `results/p1_sign.json`, Fig. 1)

The own Majorana matrix is M = −(CΓ^I) ⊗ X_I + 2ΩC ⊗ 1, of size 4F × 4F with F = N² − 1. Here (X_I)_{AB} = f_{ABC} x_I^C, and Γ and C follow Martina App. D (D.12–D.16). Pf is computed by Parlett–Reid with pivoting. For every configuration, |Pf|² = det(H†H + 4Ω²) to 7e-13 in the log (Martina Eq. (B.6)).

**Analytic argument.**
- Martina App. B, pp. 32–33, Eqs. (B.5)–(B.9), extending the massless proof of Ambjørn et al., hep-th/0003208 (positivity conjectured by Krauth–Nicolai–Staudacher, hep-th/9803117), gives Pf(M)² = det(H†H + 4Ω² 1_{2F}) = Π_k(λ_k + 4Ω²) with λ_k ≥ 0.
- For real Ω ≠ 0 this is ≥ (4Ω²)^{2F} > 0, so Pf never vanishes.
- Pf is a polynomial on the connected space ℝ^{4F}, so its phase is constant.
- At X = 0 our Pf is positive. Hence Pf > 0 everywhere, with the uniform floor |Pf| ≥ (2|Ω|)^{2F}.
- Kramers pairing (Θ = iσ₂K with ΘHΘ⁻¹ = −H and Θ² = −1) also gives λ_max(H†H) ≤ ½ tr H†H = 2N Σ Tr X_I². This is used in P4.

For SU(2), the closed form is Pf = 16Ω²(e₁ + 2Ω²)² + 32e₃ in the colour-Gram invariants. It is checked exactly at 4 integer points, where Pfaffians computed by Gaussian-integer expansion equal 8556, 9288, 9196 and 16232. Lean re-evaluates the closed form at those points and proves the floor 64w³ ≤ 16w(e₁ + 2w)² + 32e₃.

### P2: SU(2) spectral quadrature (`su2_reduction.py`, `results/p2_anchor.json`)

The reduction runs over the colour-Gram eigenvalues g with measure |Δ(g)| dg (SVD Jacobian with exponent (m − n − 1)/2 = 0), and ⟨Tr X₁²/N⟩ = ⟨e₁⟩/8. The valley-adapted nested Gauss–Laguerre rules give 0.43699099497108457 at (128,128) and 0.4369909949710769 at (64,64). An independent 128-point tensor rule gives 0.43699099497110444.

### P3: certified bootstrap (`su2_bootstrap.py`, `certify.py`, `p3_certified.py`, `results/p3_bootstrap.json`, Fig. 2)

**Unknowns.** m_a = ⟨g^a⟩ under the physical functional ρ, and n_a = ⟨g^a/Pf⟩ under the fermion-insertion functional ν = ρ/Pf = |Δ|e^{−W} dg.

**Equations.**
- Loop equations from equivariant vector fields v = g^{k+1}b and e₃ g^k b. The fermion term is ⟨v·∇Pf/Pf⟩, the Pfaffian-cofactor (two-fermion) insertion.
- Loop equations of ν.
- Cofactor identities Σ_b p_b n_{a+b} = m_a.

**Positivity.**
- Moment and localizing matrices (g₁, g₁g₂, g₁g₂g₃) for both functionals.
- The cap (1/64Ω⁶) m − n ⪰ 0, from the P1 floor.

**Size at L = 8, n_extra = 1.** 27 unknowns, 8 + 17 loop equations, 4 cofactor equations and 9 PSD blocks of sizes 10, 4, 4, 1, 10, 10, 4, 4, 10.

**Certification.** An interior dual is rounded to dyadics and projected exactly onto the dual equalities; positive definiteness is then checked by exact Bareiss leading minors (decisions D11, D12).

**Certified results** (Ω = 1, P2 = 0.43699099497):

| L | n_extra | Certified bracket | Relative width | CPU (s) |
|---|---|---|---|---|
| 4 | 0, 1 | not certifiable (trivial bounds) | — | < 0.3 |
| 6 | 0 | not certifiable | — | 0.1 |
| 6 | 1 | [0.4311086080, 0.4430119421] | 2.72% | 0.1 |
| 8 | 0 (strict) | [0.4311086080, 0.4430119421] | 2.72% | 0.1 |
| **8** | **1 (headline)** | **[0.4360684029, 0.4374547246]** | **0.317%** | **0.12** |
| 8 | 2 | [0.4367771796, 0.4372048304] | 0.098% | 0.5 |

**Ablations** (numerical, L = 8, n_extra = 1):
- Dropping the loop equations of ν widens the bracket to 23.1%. The fermion-insertion hierarchy is what makes the bracket narrow.
- Dropping the product localizers gives 0.42%.

The P3 CPU time, 0.12 CPU-s against a budget of 3600 s, is measured as process time with OMP/OPENBLAS/MKL = 2.

### P4: SU(3) (`mc_hmc.py`, `sun_invariant_bootstrap.py`, `results/mc_su3.json`, `results/p4_bracket.json`, Fig. 3a)

| Quantity | SU(2) (validation) | SU(3) (P4) | SU(4) (timing) |
|---|---|---|---|
| Chains × trajectories (+ thermalization) | 256 × 2000 (+200) | 256 × 2000 (+200) | 128 × 600 (+200) |
| ⟨Tr X₁²/N⟩ | 0.436437 ± 0.000826 | **0.689467 ± 0.000818** | 0.888161 ± 0.002045 |
| Chain-batch error | 0.000868 | 0.000811 | 0.002150 |
| ESS | 245,385 | **251,558** | 37,967 |
| τ_int (Sokal, c = 6) / window | 1.043 / 7 | 1.018 / 7 | 1.011 / 7 |
| Split R̂ | 1.00064 | 1.00049 | 1.00168 |
| Acceptance / ⟨e^{−ΔH}⟩ | 0.947 / 0.99998 | 0.932 / 0.99994 | 0.927 / 1.00059 |
| CPU (s) | 12.6 | 160.1 | 186.7 |

**Bracket.**
- Certified (both endpoints exact): radial invariant family at D = 12, giving [0.196419, 1.868329]. It contains the MC estimate, with width 1.672, i.e. 242% of the mean.
- Uncertified, not counted: radial D = 16 [0.324, 0.897] (83%) and with the gradient family [0.496, 0.839] (50%). Both certificates fail.
- Even the uncertified numbers are 10–17× above the 5% target.

The relaxation uses only provable pointwise bounds:
- Refined Böttcher–Wenzel s ≤ 3r²/8.
- Cauchy–Schwarz ur ≥ 16s².
- The Kramers-based Jensen and chord bounds on τ = tr K.
- The σ Cauchy–Schwarz block.

The exact identities (x·∇log Pf = 2F − cτ, tr H†H = 4Nr, ΔS₄ = 6Nr) were checked to ≤ 6e-10. The failure is in tightness, not correctness.

### Scaling forecast (`scaling_forecast.py`, `results/scaling_forecast.json`, Fig. 3b)

**Measured CPU per HMC gradient** (2 threads, dense 2F × 2F Cholesky and inverse): 3.7e-6 s at SU(2), 3.8e-5 s at SU(3), 2.0e-4 s at SU(4). The local exponent in F between SU(3) and SU(4) is 2.67; the dense asymptote is 3.

**Assumptions** (D20): leapfrog steps scale as (F/15)^{1/4}, τ_int = 1, and ESS = 1e5 needs 2e5 chain-trajectories.

| N | F | 2F | K per chain | s/gradient (2.67 / 3) | CPU-hours for ESS 1e5 (2.67 / 3) | MC error at ESS 1e5 | Bracket width forecast |
|---|---|---|---|---|---|---|---|
| 8 | 63 | 126 | 0.25 MB | 0.0093 / 0.015 | 6.7 / 10.7 | 0.0013 | none (no method) |
| 16 | 255 | 510 | 4.2 MB | 0.39 / 0.99 | 393 / 1,010 | 0.0013 | none |
| 32 | 1023 | 2046 | 67 MB | 15.7 / 64.2 | 22,576 / 92,314 | 0.0013 | none |
| 64 | 4095 | 8190 | 1.07 GB | 635 / 4,121 | 1.29e6 / 8.38e6 | 0.0013 | none |

**Width.**
- The SU(2) closure bootstrap does not exist beyond N = 2.
- The general-N relaxation is already at 242% at SU(3), so no forecast of a ≤ 5% bracket is possible at any N ≥ 3.
- The MC error stays at about 0.15–0.3% relative, provided τ_int stays near 1. That is an assumption; critical slowing in the flat valleys at large N is untested.

**GPU job spec:** withheld (P4 HOLD).

### Polarized-IKKT survey and bridge note

See `localization_survey.md`: the exact N = 2–4 targets with printed page numbers, plus our N = 2 reproduction. See `bridge_note.md` for 10D implications; it quotes X15E's citation of Martina p. 4, "once mass-deformed, pure SYM matrix models cannot be recovered".

## 4. Certified versus numerical

| Certified (exact rational, exact checks) | Numerical only |
|---|---|
| P3 brackets at L = 6 (n_extra = 1) and at L = 8 (n_extra = 0, 1, 2) | P2 quadrature values (two-resolution agreement only; the agreement arithmetic is in Lean) |
| P3 Ω-sensitivity brackets at Ω² = 1/4, 1/2, 2, 4 | All HMC estimates and their errors |
| SU(3) radial D = 12 bracket [0.196419, 1.868329] | Invariant-relaxation rows at D = 16 and the SU(2) D = 12 row (certificates failed) |
| SU(2) Pfaffian closed form at 4 integer points (Gaussian-integer arithmetic) | P1 phase spreads and floors at 3600 random configurations |
| Lean: P2 agreement, P3 containment and width, strict-reading failure, P4 gap, SU(2) floor | Scaling forecast (extrapolation) |
| Polarized N = 2 Ω → 0 residues (sympy, exact) | Polarized N = 2 targets T1, T2, T4, T5 (40-digit mpmath) |

## 5. Lean (`lean/D4Preflight.lean`, generated by `gen_lean.py`)

Lean 4.36.0, pure Init. 13 theorems, 0 warnings, no `sorry`, no `native_decide`.

**Axioms.**
- 8 arithmetic theorems use no axioms.
- The 4 witness theorems use [propext].
- `pf_su2_floor` uses [propext, Classical.choice, Quot.sound].

**Covered.**
1. P2 two-resolution agreement ≤ 1e-8.
2. The P3 headline bracket contains [q_lo − 1e-8, q_hi + 1e-8].
3. P3 width ≤ 1% of the lower endpoint, pinned between 0.3% and 0.4%.
4. The strict-reading bracket's width exceeds 1% of its upper endpoint.
5. The SU(3) bracket's width exceeds 5% of its upper endpoint, and it contains the 10-digit truncated MC mean.
6. The SU(2) Pfaffian floor over ℚ, with sharpness.
7. The closed form at the 4 integer witnesses.

**Not covered.** Real numbers, the positive definiteness of the SDP duals, quadrature convergence and MC statistics.

**Mutations.** Six mutations, all live (each fails to compile): P2 tolerance 1e-8 → 5e-15, width bound 0.4% → 0.3%, claiming ≤ 1% for the strict reading, claiming ≤ 5% for SU(3), floor 64 → 65, and a witness off by 4.

## 6. Reproduction and hygiene

- **Commands.** `python3 reproduce.py` regenerates p1 p2 p3 p4 pikkt scaling figures (about 2 CPU-minutes). `python3 reproduce.py mc` also reruns the three HMC runs (about 6 CPU-minutes, one at a time).
- **Tests.** `pytest -p no:cacheprovider -W error -v test_wave16_track16d.py` checks the hygiene items, headline numbers, the Lean build and its mutations, and Python mutation tests.
- **Environment.** OMP/OPENBLAS/MKL = 2, TORCH = 4, ELAN_OFFLINE = 1, PYTHONDONTWRITEBYTECODE = 1.
- **Remote resources.** No remote compute and no downloads. The papers were read as text through the alphaXiv tool (D22).
- **Excluded methods.** No Complex Langevin or linear-contour IKKT method is used.
- **Base and quarantine.** The branch is based on main 35f67a9, and `git merge-base --is-ancestor c3c4dca HEAD` exits 1. No quarantined code was read, copied or executed.

**Errata and scope.** This track touches none of the a₃, 1-loop, Gate 3, heterotic, cosmology, F-theory, provenance or regulator items, and regresses none of them. It makes no statement relating Paper II's diamond projector to Paper I's nonlinear regulator. It is a numerical-method check on a toy matrix integral, not a proof of gravitational consistency.

## Honest Open Limits

1. **P3 rests on a convention chosen during the work.** At the literal L_max ≤ 8 (every moment of x-degree ≤ 8) the certified width is 2.72%, so P3 is HOLD. The 0.317% headline needs insertion numerators of x-degree 10.
2. **P4 is far from the target, for structural reasons.** No certified SU(3) bracket narrower than 242% exists here, and even uncertified numbers stop at 50%. Closing a 48× gap needs a new general-N fermion-insertion hierarchy, not more CPU or a GPU.
3. **The P3 pass is local in coupling.** It holds for Ω² ≳ 0.6. At Ω² = 1/4 the certified width is 3.3%.
4. **MC statistics are numerical.** τ_int ≈ 1 is measured only at N ≤ 4, so large-N slowing in the commuting-matrix valleys is untested. The SU(4) run is short (ESS 3.8e4).
5. **The scaling forecast rests on three points.** It extrapolates from SU(2)–SU(4) on 2 CPU threads with dense linear algebra. Pseudofermion or RHMC algorithms, sparse matvecs and GPU throughput are not modelled. The forecast is an order-of-magnitude guide, not a budget.
6. **Lean covers arithmetic only.** The positive definiteness of the dual certificates is exact but runs in Python with Fractions and Bareiss minors, not in Lean. The Pfaffians at the integer witnesses are computed in Python.
7. **The polarized N = 2 reproduction is limited.** It validates our quadrature and transcription of the KMPVZ-II formulas. It does not test the D = 4 method, and nothing at N = 3, 4 was reproduced numerically. Those targets are exact closed forms or integrals with page citations.
8. **The D = 4 results do not transfer to 10D.** As the bridge note states, the D = 4 positivity, the cap and the MC weight all fail in D = 10 (sign-changing Pfaffian). The massive models also do not reduce to the massless ones as Ω → 0.
