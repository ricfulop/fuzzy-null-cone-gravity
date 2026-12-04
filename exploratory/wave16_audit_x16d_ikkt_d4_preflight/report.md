# Wave 16 X16D audit of the massive D = 4 pre-flight

**HOLD · NOT_ELIGIBLE.** P1 and P2 pass. P3 misses the fixed degree-8 gate. P4 fails the SU(3) bracket gate. The CPU sampling control passes. No GPU work was specified or launched. Remote spend was zero.

| Probe | Verdict | Independent result |
|---|---|---|
| P1 | PASS | Weyl-block phase spreads 7.75e−16, 1.59e−15 and 2.94e−15 rad on 1,200 configurations each at SU(2), SU(3), SU(4). The sign and floor also follow analytically. |
| P2 | PASS | 0.43699099497109223 and 0.43699099497109256. Absolute difference 3.33e−16. |
| P3 | HOLD | Raw-degree-8 certified interval [0.4311086080, 0.4430119421], width 2.724%. Exact primal points force this relaxation to have width at least 2.288%. The degree-10 interval [0.4360684029, 0.4374547246] has width 0.3172%. |
| P4 | FAIL | SU(3) exact interval [0.1964188010, 1.8683287856], width 242.32% of the independent mean. HMC gives 0.68995337 ± 0.00095500, ESS 183,767, split rank/folded R̂ 1.000231 and τ_int 0.871 trajectories. |
| Localization | PASS | Five polarized SU(2) targets independently checked. The minimum is at Ω = 4.204650425 from the protected-correlator zero, with log Z = 29.364258086. |
| Package hygiene | PASS with a test-coverage finding | 20 baseline pytest passes, 13 Lean declarations, 6 live Lean mutations rejected. Three changed JSONs caught and two consequential changes accepted. Ancestry and the archived figures check out. |

## Certified versus numerical

The determinant identity and mass floor, exact SU(2) diagonal Pfaffian expansion, rational SDP inequalities, strict primal witnesses and SU(2) contour residue arithmetic are exact. The anchor convergence, HMC, finite-mass localization integrals and timings are numerical. The uniform positivity identity applies at real Ω ≠ 0 with the source ordering and normalization. SDP bounds concern the displayed finite relaxations. Lean checks selected arithmetic only.

### P1 and P2

I built the skew matrix from Eq. (6.6) in Weyl order, with independently generated orthonormal traceless generators and adjoint commutators. Pivoted skew elimination evaluates the Pfaffian. The determinant cross-check has maximum absolute log residual 5.69e−14 and the smallest log ratios above the floor are 0.128, 0.480, 2.086. All origin Pfaffians equal the respective floors. A separate imaginary-mass run detects both signs at all three sizes. [Martina v3, Eq. (6.6), printed p. 15](https://www.alphaxiv.org/pdf/2507.17813v3?page=16).

From (B.6)–(B.10), the Pfaffian square is det(H†H + 4Ω² I), a positive real number bounded below by (4Ω²)^(2F) for F = N² − 1. A complex number with strictly positive real square is real and nonzero. Continuity on the connected real coordinate space gives a fixed sign, determined by the block-diagonal mass matrix at the origin. This gives Pf ≥ (2|Ω|)^(2F). The explicit real-square step is required for the continuity argument. The massless determinant proof pairs conjugate eigenvalues by an antiunitary symmetry and gives nonnegativity. The massive lower bound follows directly from the shifted determinant. In v2 and v3, Track 16D's cited equations occupy printed pp. 33–34, PDF pp. 34–35. [Martina v3, B.5–B.10](https://www.alphaxiv.org/pdf/2507.17813v3?page=35) · [Ambjørn et al., Appendix A, printed p. 24](https://arxiv.org/pdf/hep-th/0003208#page=25).

For SU(2), space rotations and color conjugations put the four-by-three coordinate array into singular-value form. Its Gram eigenvalues g have Vandermonde density with zero power of det Gram. I verified the Pfaffian polynomial symbolically in this diagonal frame by direct skew pairings. With w = Ω², it is 16w(e₁ + 2w)² + 32e₃. The quartic is e₂, the bosonic mass is w e₁, and the observable is e₁/8. I ordered the Gram eigenvalues as (a, a+b, a+b+c), integrated c exactly via Gamma integrals and used compactified tensor Gauss–Legendre rules of orders 64 and 128 for (a,b). This gives a separate integration algorithm and matches Track 16D's anchor at roughly 8e−15 absolute. The two-resolution test is a convergence diagnostic.

### P3 cutoff and exact replay

The frozen X15E §a gate explicitly tests 15E's hierarchy. 15E §A describes polynomial coordinate insertions, labels homogeneous insertions by raw coordinate degree, and implements fermion terms as deleted-index Pfaffians in the integral with the bosonic weight. It never defines a shifted or rational-observable grading. In 16D the new objects are averages of gᵃ/Pf under the physical measure. The corresponding polynomial moments of the insertion functional use gᵃ under the bosonic weight. Their raw x-degree is therefore 2|a|. Even though a simultaneous scaling of x and Ω can give a homogeneous Pfaffian, at the fixed mass the Pfaffian has degrees 0, 2, 4 and 6. Subtracting its top degree from the insertion numerator replaces the grading after the gate was frozen. I apply degree 8 to each moment used by the relaxation.

The archived JSON included exact endpoints and check flags without dual Gram matrices. I recovered the matrices by running pinned code in an isolated archive and exposing its diagonal coordinate scaling. The export adapter leaves assembly, optimization and rounding unchanged. The audit regenerates the SU(2) equations and localizers using symbolic differentiation, remaps the moment labels, checks exact equality of equality-row spaces and positivity blocks, and verifies the exported dual by rational Schur complements and cancellation of every free-direction coefficient. Weak duality then certifies each endpoint. All seven reported pairs reproduced the archived rational bytes exactly, including four mass points and the SU(3) radial interval. The degree-10 min and max certificate replays took about 0.1 CPU seconds combined. The audit also gives two exact primal feasible points of the degree-8 SDP at 0.432 and 0.442. Their separation alone exceeds the target width. This obstruction is specific to the displayed constraints.

The relaxed-convention widths at Ω² = 1/4, 1/2, 1, 2 and 4 are 3.304%, 1.439%, 0.3172%, 0.0321% and 0.00104%. The scan places a change from above to below 1% between 1/2 and 1. It does not locate a sharp threshold or prove monotonicity. Ω = 1 was fixed in advance, so mass sensitivity would not disqualify a fixed-mass validation by itself. The missing-insertion-equations run gave roughly 23% width, a numerical ablation in the degree-10 formulation rather than a certificate.

### P4 sampling and the proposed obstruction

The independent HMC integrates the derivative of S₄ + Ω²R² − ½ log det(H†H + 4Ω²I) and uses the full potential in every Metropolis accept/reject step. At SU(3), 64 chains contribute 320,000 post-warmup draws, acceptance 95.05% and the chain-based standard error 0.001142. The independent mean differs from 16D by 0.000486, approximately 0.39 pooled reported standard errors using the ESS errors. A separate SU(2) HMC control agrees with quadrature within 0.26 ESS-based standard errors. ESS here uses Geyer's initial monotone pairs on split chains. The integrated autocorrelation convention τ_int = ½ + Σ ρ(t) matches 16D, with somewhat different truncation. The two R̂ estimates use different normalizations.

I verified the SU(3) radial exact dual and checked its scope. For example, the Böttcher–Wenzel commutator bound gives S₄ ≤ Σ_(i<j) ||X_i||²||X_j||² ≤ 3r²/8. The Kramers degeneracy bound on the largest eigenvalue gives the chord bound for tr K. The radial constraints use these inequalities and the dilation identity. They retain too little of the angular and fermionic dependence to yield a tight bracket at the tested truncation. The exact endpoints contain the independent HMC mean and miss the width target by a factor of 48.5. The reported higher-order exploratory solves were uncertified.

The structural claim is justified for 16D's particular low-dimensional SU(2) reduction. It is too strong if applied to the existence of a general finite-N hierarchy. Let B be the normalized positive functional ∫ e^(−S_b) times a polynomial, with normalization chosen so B(P)=1 for P=Pf M. Then m(f)=B(P f). All even fermion insertions are B of f times the corresponding complementary Pfaffian, with the Berezin ordering sign. Bosonic integration by parts becomes B(div v − v·∇S_b)=0, and localizers can be built for B, B(P·), and B((P−floor)·). This is an exact polynomial hierarchy at every finite N. It still needs degree ≥16 to link even B(P) at SU(3), with degree 18 for the quadratic target. A dense Gram basis through degree 9 in 32 coordinates would already contain more than 350 million monomials. Symmetry reduction is essential.

A practical symbolic representation uses G=H†H and J=iσ₂ times complex conjugation. J H J⁻¹=−H, so the eigenspaces of G have even dimension. The Pfaffian is the characteristic product over one eigenvalue per Kramers pair, evaluated at 4Ω². Newton identities generate its coefficients from tr(Gᵏ)/2 for k≤F. This constructs the insertion polynomial without listing all raw coordinate monomials. It supplies identities for a symmetry-reduced hierarchy and gives no numerical tightness estimate.

Lin identifies positive fermion-integrated weight as the requisite condition and leaves fermionic IKKT open. Kazakov–Zheng and Han–Hartnoll–Kruthoff give multi-matrix methods in bosonic or planar settings. Li–Su explicitly omit the fermions in the reduced Yang–Mills bootstrap. The 2026 finite-N results establish concrete trace-relation techniques in a one-matrix quartic model and a tensor model. The supersymmetric matrix quantum mechanics work uses Hilbert-space positivity and supercharges in the Marinari–Parisi model. Komatsu et al. compute protected integrals by localization. The recent 4D type-I strong-coupling study uses HMC and large-N asymptotic analysis. The surveyed results supply building blocks, with no demonstration of a ≤5% finite-SU(3) type-I SYM certificate in a CPU budget. [Lin, §6](https://www.alphaxiv.org/pdf/2002.08387?page=20) · [Kazakov–Zheng, §§3–4](https://www.alphaxiv.org/pdf/2108.04830) · [Han–Hartnoll–Kruthoff, pp. 2–3](https://www.alphaxiv.org/pdf/2004.10212?page=2) · [Li–Su, p. 3](https://www.alphaxiv.org/pdf/2510.06704?page=3) · [Laliberte–Toriumi, finite-N bootstrap](https://www.alphaxiv.org/pdf/2603.17364) · [Supersymmetric matrix quantum mechanics, §3](https://www.alphaxiv.org/pdf/2510.01356) · [Strong-coupling study, §§2.1, 5.1](https://www.alphaxiv.org/pdf/2607.21593).

### Localization and the 10D bridge

The independent quadrature of (4.2) agrees with a Gaussian partial-fraction evaluation of (4.3) to 4e−16 relative at Ω = 0.3, 1, 2, 4.2, 8. Fig. 2's minimum agrees with our minimum. The lower axis is unlabeled below the first labeled tick at 35, and the curve reaches roughly 29 at the minimum. Consequently there is no visual discrepancy requiring an additive constant. From (4.2) and (4.5) at k=1, differentiating each Gaussian-moduli or irreducible contribution gives d log Z/dΩ = (3Ω/32)⟨Tr φ²⟩. This identity accounts for the coincidence of the minimum with the zero of the correlator at 4.204650425067. [Komatsu et al. v2, printed pp. 19–20](https://www.alphaxiv.org/pdf/2411.18678v2?page=20) · [Fig. 2 and Eq. (4.5), PDF p. 21](https://www.alphaxiv.org/pdf/2411.18678v2?page=21).

The small- and large-Ω checks at Ω=0.05 and 8 give −8532.374 and 4.497518612 against leading terms −8533.333 and 4.5. The regulated SU(2) total residue is exactly 40960 π^(31/2), from a constant-subtracted rational integral (8960 π^(31/2)) plus the irreducible term. This implements the source's residue prescription on the localized formula. The N=3 regulated identity is proved there and the N=4 extension remains a conjecture. The survey correctly distinguishes them. The separate Hartnoll–Liu saddle fraction depends on the localization prescription, so the total and protected correlation functions provide cleaner benchmarks. [Komatsu et al. v2, Eqs. (3.67), (4.29)](https://www.alphaxiv.org/pdf/2411.18678v2?page=19) · [Eqs. (4.42)–(4.49), PDF pp. 27–28](https://www.alphaxiv.org/pdf/2411.18678v2?page=27) · [Hartnoll–Liu, Eq. (111), PDF p. 28](https://www.alphaxiv.org/pdf/2409.18706?page=28).

The sign-free D=4 control validates the implementation on a positive measure. The 10D finite-N phase problem requires separate evidence. The ordinary zero-mass limit of the polarized real-axis integral diverges. The prescription for a regulated localized residue has narrower scope and does not justify a full-phase method or a gravitational limit. In the 16D bridge note the SU(2) Pfaffian degree in Gram eigenvalues is a typo. The degree is 3 in those variables and 6 in x. [Martina, Introduction and Appendix B](https://www.alphaxiv.org/pdf/2507.17813v3?page=4) · [Komatsu et al. v2, §§4.2 and 4.4](https://www.alphaxiv.org/pdf/2411.18678v2?page=22).

### Hygiene, provenance and forecast

The clean git archive matches the audited mirror byte-for-byte aside from five untracked logs. Those logs confirm reported P3 and P4 intervals and contain HMC progress snapshots. The final archived summaries supply HMC diagnostics. Both audit and target descend from the specified base, and the pinned target, base, 15E and X15E fail the quarantined-ancestor test. The three archived PNGs were visually inspected and the tests check Arial PDF fonts and 300 dpi. The archive's pytest runs the author's archive-mode path check. A separate Git check verifies real history.

Archive pytest passed 20/20 with zero failures, skips and warnings. Lean 4.36.0, pure Init, compiled 13 declarations with zero warnings or sorry. Eight declarations have no axioms, four use propext and one uses propext, Classical.choice and Quot.sound. Six live source mutations failed compilation. The audit includes four additional axiom-free integer checks with four live mutations. Exact matrix certificates are checked in Python, outside both Lean packages.

Five independent edits across four archived JSONs tested artifact integrity. The suite rejected a P1 phase spread of 0.01, a P2 anchor shift to 0.537 and a SU(3) ESS of 99,999. It accepted changing the SU(3) MC mean to 9.0 and also accepted replacing the claimed best bracket with [2,3]. The P4 test trusts the duplicate contains/width fields without binding the independent MC mean to the bracket or checking the best-summary endpoints against the certified row.

The measured dense HMC timing model and CPU-hours columns are conditional arithmetic. Larger-N forecasts assume the SU(4) calibration, local or cubic scaling in N²−1, a quarter-power leapfrog-count correction and roughly constant autocorrelation. The reported memory is for a single K matrix. It is not the sampler's total working set. The timing results give no bracket convergence forecast.

## Finding tally

**0 CRITICAL · 3 MAJOR · 4 MINOR · 3 OPEN · 9 VERIFIED_PASS.**

| 16D claim | Severity | Audit result |
|---|---|---|
| F1 P1 | VERIFIED_PASS | Independent phase, floor, imaginary-mass control and analytic proof. |
| F2 P2 | VERIFIED_PASS | Independent 64/128 quadrature. |
| F3 P3 certificates | VERIFIED_PASS | Exact dual replay, independent symbolic model and independent exact checker. |
| F4 P3 convention | MAJOR | The relaxed cutoff exceeds the frozen degree limit. Strict primal witnesses rule out 1% for this SDP. |
| F5 P4 structural gap | MAJOR | The reported width is real. A general polynomial insertion hierarchy exists, with unknown tightness. |
| F6 P4 MC | VERIFIED_PASS | Independent HMC clears ESS and agrees with 16D. |
| F7 mass dependence | MINOR | Reproduced at four additional masses. A continuous crossover was not certified. |
| F8 uncertified numerics | VERIFIED_PASS | D=16 exploratory values are excluded from the gate. Exact replay verifies D=12. |
| F9 SU(4) timing and scale-up | MINOR | Timing control only. Costs and memory assumptions extrapolate beyond measured sizes. |
| F10 Fig. 2 ordinate | MINOR | The primary image shows an unlabeled lower range below 35, consistent with the computed minimum. |
| F11 localization targets | VERIFIED_PASS | Five independent N=2 checks, including the regulated residue and the correlator minimum identity. |
| F12 Lean hygiene | VERIFIED_PASS | 13 declarations and 6 live mutation failures, with approved axioms. |
| F13 saddle split | OPEN | Per-saddle prescription dependence limits cross-scheme comparisons. |
| F14 useful general-N closure | OPEN | Exact identities are available. A tight CPU hierarchy remains a research task. |
| F15 certification scope | VERIFIED_PASS | Lean checks numbers and a floor, and rational Python checks the duals. |
| F16 higher-N GPU and CPU projections | OPEN | Scaling remains model-based. GPU eligibility is closed. |
| New, JSON integrity | MAJOR | P4's persisted mean or bracket endpoints can change while all 20 tests stay green. |
| New, bridge degree | MINOR | Correct the coordinate versus Gram polynomial degree and the phase statement's scope. |
| New, ancestry and figure package | VERIFIED_PASS | Base, quarantine, mirror and figure checks verified. |

## Wave 17 handoff and Definition of Done

Keep Gate 5b at **HOLD** and retire the ordinary positivity-SDP route as a path to GPU eligibility for full-phase IKKT on the present evidence. Retain the D=4 results as CPU controls. A direct SU(3) fix could build the polynomial base-measure hierarchy with cofactor constraints from Newton traces and finite-N identities, but my planning estimate for a single bounded CPU attempt reaching 5% is below 10%. That is a judgment based on the factor-48 certified gap, the factor-10 gap even in the uncertified higher-order run, and the degree-18 moment coupling. It is not a measured probability or a no-go theorem.

Pivot the non-perturbative CPU track to the polarized D=10 localized integrals. A finite next milestone is to integrate every partition sector at N=3 and N=4 after analytically removing the Gaussian center of mass, at fixed Ω ∈ {2, 4.2, 8}. Compare two independent real-moduli quadratures for the total Z and protected ⟨Tr φ²⟩. Require agreement within 1% and reproduce the irreducible closed form, the five N=2 anchors and the published N=3 regulated total. Allocate a two CPU-hour ceiling and stop if the two quadratures cannot meet the tolerance. Keep the N=4 contour-residue identity a separate test of the conjecture. This moves the localization benchmark prerequisite and leaves the 10D unprotected and full-phase gates open. [Komatsu et al., Eqs. (3.60)–(3.67), (4.36) and §4.4](https://www.alphaxiv.org/pdf/2411.18678v2?page=18).

Handoff files are [physics datasets](physics.json), [SU(3) HMC](mc.json), [rational SDP verification](sdp.json), [full exported duals](replayed_duals.json), [archive test evidence](archive.json), and [reproduction](README.md).

## Honest Open Limits

No certified strict improvement beyond the tested SDP, SU(3) bracket within 5%, validated large-N scaling or full-phase method is demonstrated. The exact primal spread constrains the tested truncation, so a stronger degree-8 system could yield different bounds. The SU(2) anchor agreement is a numerical convergence check. Localization tests concern protected observables at finite N and a specific residue prescription. The audit ran locally and made no GPU job specification, launch, push or pull request.
