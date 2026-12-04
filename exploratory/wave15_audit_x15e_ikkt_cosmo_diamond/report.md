# Wave 15 Audit X15E · Track 15E cross-family audit

Audited commit `312f661446aa0a8f4d83b17aea96fe483f47006e` through its [mirror](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15e-ikkt-bootstrap-cosmo-2026-12-02/report.md). Branch `research/wave15-audit-x15e-ikkt-cosmo-diamond-2026-12-02` from `main` at `35f67a9`. Local CPU only, with \$0 remote GPU. Every check below uses code written for this audit. Track 15E and Wave 14 outputs were read as JSON data only. The only external code executed was main's Attack 1 builder `exact_sum_rules_4d.py`, the Gate 0 SHA-256 loader and Gate 6's Teukolsky exterior at `90ccf20`, each used as a sanctioned black box. [Results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15e-ikkt-cosmo-diamond-2026-12-02/audit_results.json) · [Decisions](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15e-ikkt-cosmo-diamond-2026-12-02/decisions.tsv) · [Lean certificates](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15e-ikkt-cosmo-diamond-2026-12-02/X15EAudit.lean)

## Executive verdict

| # | Item | Verdict | Evidence (own script) |
|---|---|---|---|
| a1 | N=2 Lorentzian ⟨Tr X0²/N⟩ = 0.0538362971 − 0.0401134223i | VERIFIED_PASS | `ikkt_audit.py`. The difference from Gate 5a is 8.4e-10, two resolutions agree to 1.5e-13, and Im is 74.5× the 1% width |
| a2 | Exact SU(3) opposite-sign Pfaffian pair (90 and 91 digits) | VERIFIED_PASS | `ikkt_audit.py`, Lean `residues*_ok`, `unique*`, `su3_opposite_signs` |
| a3 | SU(4) phase witness (residue 29974 mod 65537, relative phase −1.894 rad) | VERIFIED_PASS | `ikkt_audit.py`, Lean `su4_relative_phase_nonreal`, `su4_mod_image` |
| a4 | Ward interval [81/2300, 27/20] | VERIFIED_PASS | `ikkt_audit.py` (Fractions), Lean `ward_interval` / `ward_extent` over Rat, plus satisfiable and sharp witnesses |
| a5 | Positivity no-go (claim 4) | VERIFIED_PASS as scoped; MINOR on presentation | The observable half is immediate. The measure half is a correct proof sketch, not a formal proof, and is not covered by 15E's Lean theorem 6, which is vacuous |
| a6 | SU(3) radial-contour "test" | MINOR | Agreement between rays in the convergence sector follows from Cauchy's theorem (`radial_cauchy_demo`: 9.5e-17). It cannot probe the angular cancellation, as 15E itself concedes |
| a7 | HOLD Gate 5b | VERIFIED_PASS (correct) | No route clears 15E's prerequisite gates; no phase-free formulation of the 10D target exists at finite N ≥ 3 |
| a8 | Wave 16 IKKT pre-flight | Recommend one CPU pre-flight; no GPU unlock | The sign-free massive D=4 SYM bootstrap, plus a polarized-IKKT localization benchmark gate (see §a) |
| b1 | Δχ² table: ΛCDM, thawing, nonphantom CPL, CPL and freezing (ODE), both SN samples | VERIFIED_PASS | `cosmo_core.py`, `cosmo_audit.py`. All ten Δχ² values and all absolute χ² values agree with 15E to < 1e-5 |
| b2 | Freezing priors | VERIFIED_PASS | The best fit sits on the w_a = 0 freezing boundary inside the box. Widening the box to f0 ≤ 0.95 and Γ/H∞ ≤ 60 changes nothing |
| b3 | Phantom significance | MAJOR (interpretation) | DES-SN5YR: 3.27σ (face law), 2.82σ (least-favourable vertex), 2.59σ (χ²₂), and 2.3σ from the own vertex simulation (3/400). Pantheon+: 2.37σ, 1.84σ, 1.55σ, and 1.6σ (19/400). Removing the 3-number compressed CMB block collapses the ratio to 1.64 and 0.07 (`cosmo_audit.py`, `cosmo_null.py`) |
| b4 | Evidence above 3σ / freezing falsifier | Not met | Only one SN sample exceeds 3σ, and only under the most aggressive law. The relaxation falsifier is not triggered |
| b5 | DESI/SDSS overlap, compressed Planck, SN intercept | MINOR | Removing fσ8 moves the ratio by +0.20 and +0.14. The intercept is profiled analytically. The compressed CMB is the load-bearing block (b3) |
| c1 | Exact Farkas exclusions: physical b_D = 40, inverted b_D = 45 | VERIFIED_PASS | `diamond_r8_audit.py`: own dual search plus exact integer verification on the raw binary64 rows |
| c2 | Phase-1 feasibility at b_D = 42 | VERIFIED_PASS | 2.34e-8 here versus 15E's 3.23e-8, both well below the 1e-6 feasibility line |
| c3 | b_D* bracket | MINOR (sharpened) | (40.96015, 40.96154] on the sampled cone. The edge sits on a b-grid tail row, so the bracket is a sampling artefact |
| c4 | Inverted-sign exclusion "at 45" | MINOR | The inverted sign is excluded on the full unmasked cone (exact certificate), so the b_D = 45 statement carries no threshold information |
| c5 | Boost test and comparator | VERIFIED_PASS on numbers; MINOR on fairness | The pullback weights match to 1e-12, and 21321 R=8 rows show 0 mask changes. A Casimir cutoff is invariant by construction, and a J_z cutoff also survives a z-boost |
| c6 | KMS fixes ratios only; Kerr wall replay | VERIFIED_PASS | Three spectra share the KMS ratio 0.02015 but have |R| = 0.977, 0.992, 0.987. Gate 6 exterior replay: 34.395412801873384 and 34.231090213624476, an exact match; linearity 2.000 |
| d | Promotion blockers | None CRITICAL. One MAJOR caveat (b3) must travel with any phantom or freezing statement | See §d |
| L | Track 15E Lean (15 theorems) | Compiles cleanly; MINOR | #6 is vacuous and #15 degenerate (both proved here). #8 is over Int, where the hypotheses already force s ≥ 1, so the live mutation 81 → 82 is *accepted*. No theorem checks a Pfaffian value or sign |

## a · IKKT

**Reproduced.** I built my own integer Weyl matrices from octonion left multiplication (Clifford defect 0). They reproduce both SU(3) Pfaffians at 15E's integer points exactly:

- P1 = 99212848644731781471484658120594454362765228316490652709351982402805814343670106886766592 > 0.
- P2 = −2950664651748423632230011568686525793666887811058212999489828826200309069436526331881848832 < 0.

Each is reconstructed by CRT over 11 primes below 2^31, with modulus exceeding twice a Hadamard bound. The SU(4) Gaussian-integer Pfaffians give Im(Pf1·conj Pf2) ≠ 0, residue 29974 modulo 65537 (equal to 15E's) and relative phase −1.894 rad.

The SU(2) identities also hold:

- Pf_E ∝ det(xᵀx)⁴ (relative spread 3.6e-15).
- Pf_L ∝ det(G_s − x0x0ᵀ)⁴, which is real and non-negative in every sample. The N=2 Lorentzian phase therefore comes entirely from the complex bosonic weight.

My own Wishart and cumulant spectral quadrature gives ⟨Tr X0²/N⟩ = 0.0538362971133 − 0.0401134222984i. The Euclidean SU(2) unit-mass extent is 0.223627757615, and both Ward residuals are below 2e-13.

**Claim 4 (no ordinary positivity).** The observable-level argument is correct and immediate: Hermitian positivity forces ⟨Tr X0†X0⟩ ≥ 0, and the target has Im ≈ −0.0401.

The measure-level argument is the right one and is not overreaching as scoped. Gaussian damping makes polynomials dense in L²(|μ|); Haar averaging restricts to invariants; and |p|² concentrated on a negative or nonreal patch contradicts positivity.

It remains a proof sketch: the patch must have positive |μ|-measure after Haar averaging, which the exact witnesses support. 15E's own caveat, "does not rule out alternative formulations with different observables or positivity on a smaller, rigorously matched subalgebra", is the correct limit. 15E's Lean theorem `real_moment_obstruction` has contradictory hypotheses and formalizes none of this (`moment_obstruction_vacuous` here).

**Route survey for a Wave 16 CPU pre-flight.** My own scan over D = 3, 4, 6, 10 (`pfaffian_dimension_scan.py`, 40 random configurations per case) finds:

- The Pfaffian phase is constant only in D = 4 (spread ≤ 4.5e-15 at SU(2), SU(3), SU(4)).
- In D = 6 it varies at SU(3) and SU(4) (spread 2.82 and 2.91 rad).
- In D = 10 SU(3) the Pfaffian is real with sign flips, and in D = 10 SU(4) it is complex.
- In D = 3 the sign alternates.

The brief's "D = 4/6" pairing therefore splits: D = 6 is not a positive-measure route. This agrees with the literature. Krauth–Nicolai–Staudacher conjectured the D = 4 positivity, and it was later proven ([2507.17813, p. 5](https://www.alphaxiv.org/pdf/2507.17813?page=5)). The same source finds that "PfM(X) has alternating sign in the cases D = 3, 6, 10" ([p. 5](https://www.alphaxiv.org/pdf/2507.17813?page=5)).

| Route | Positive measure? | Finite moments? | Exact benchmark? | Grade |
|---|---|---|---|---|
| 15E block-PSD phase relaxation (μ = e^{iθ}ν) | Only for the block | Yes (m² > 0) | N=2 quadrature here | C: no lower bound on \|μ(1)\|, so ratio bounds are vacuous unless the average phase is supplied. Cheap negative control only |
| Bosonic D=10 IKKT positivity bootstrap | Yes | Yes | Li–Su islands | B for methods; it drops the Pfaffian, so it says nothing about the supersymmetric target |
| Massless D=4 SYM | Yes (Pf ≥ 0) | No: SU(2) moments ⟨Tr X1^{2p}⟩ "all diverge in D = 3, 4" ([2507.17813, p. 7](https://www.alphaxiv.org/pdf/2507.17813?page=7)) | — | Not admissible as a moment problem |
| Massive sign-free D=4 SYM (type I, SO(4)) | Yes ([2507.17813, p. 4](https://www.alphaxiv.org/pdf/2507.17813?page=4)) | Yes (mass) | Exact SU(2) quadrature buildable on CPU | **A−: recommended pre-flight** |
| D=6 SYM | No (own scan) | — | — | Reject |
| Polarized IKKT (D=10 mass deformation) | No, before localization | Yes | Exact localization sums to N = 40 on a laptop ([2504.06481](https://www.alphaxiv.org/pdf/2504.06481)) | A as a benchmark gate for any D=10 phase method; not itself positive |
| Analytic trajectory bootstrap | Not needed | Large-N only | MC agreement < 0.2% for bosonic D ≥ 6 ([2611.38886, p. 1](https://www.alphaxiv.org/pdf/2611.38886?page=1)) | B−: no rigorous bounds, large-N only, and power-law tails break the ansatz for SYM ([2510.06704, p. 41](https://www.alphaxiv.org/pdf/2510.06704?page=41)) |
| N=2 bosonic Lorentzian thimble | Per thimble | — | N=2 Lorentzian vs Euclidean inequivalence ([2501.17798, p. 1](https://www.alphaxiv.org/pdf/2501.17798?page=1)) | B− as a cross-check of our N=2 quadrature; does not scale on CPU and is a contour method |

The literature states the obstruction directly. Li and Su write that "As the positivity condition for the supersymmetric IKKT model is obscured, the bootstrap study of the supersymmetric matrix integral cannot rely on positivity" ([2510.06704, p. 3](https://www.alphaxiv.org/pdf/2510.06704?page=3)). The massive-deformation classification adds: "The D = 4 models stand out as especially promising toy models. As indicated in the last column, these are the only models that do not suffer from the sign problem. Therefore, standard Monte Carlo or bootstrap methods should be applicable." ([2507.17813, p. 4](https://www.alphaxiv.org/pdf/2507.17813?page=4)). It also warns that "once mass-deformed, pure SYM matrix models cannot be recovered" ([p. 4](https://www.alphaxiv.org/pdf/2507.17813?page=4)).

**Recommendation (a).** HOLD Gate 5b is correct. One Wave 16 CPU pre-flight is worth running: a Pfaffian-cofactor loop-equation positivity bootstrap of the massive sign-free D = 4 type-I SYM matrix model. It tests the very fermion-insertion hierarchy 15E wrote down, on a measure where positivity is legitimate. Numerical pass criteria:

1. **P1, sign.** An own fermion matrix for the type-I mass deformation has constant Pfaffian phase (spread < 1e-9 rad) on ≥ 1000 random configurations at SU(2), SU(3) and SU(4), with no zero crossings.
2. **P2, exact anchor.** SU(2) ⟨Tr X1²/N⟩ from an own spectral quadrature at two resolutions agrees to ≤ 1e-8.
3. **P3, bootstrap.** At SU(2), the CPU SDP at L_max ≤ 8 brackets P2's value with relative width ≤ 1%, using ≤ 1 CPU-hour.
4. **P4, SU(3).** A CPU bracket of width ≤ 5% contains a positive-weight CPU Monte Carlo estimate (no reweighting is needed since Pf ≥ 0), with ≥ 10⁵ effective samples.

Any D = 10 phase method (block-PSD or thimble) must separately reproduce a polarized-IKKT localization value at N = 2–4 to 1% before it is considered.

Passing P1–P4 validates methods only. It does not unlock GPU spend for IKKT physics. No route here justifies GPU spend in Wave 16, and Complex Langevin and linear-contour IKKT remain excluded.

## b · Cosmology

The likelihood is an own implementation of the Gate 6 specification:

- Flat background with massive neutrino ω_ν = 0.06/93.14.
- Aubourg Eq. 16 r_d and Hu–Sugiyama z*.
- Chen–Huang–Wang compressed Planck (R, l_A, ω_b).
- DESI DR2 BAO and the marginal SDSS DR12 fσ8 block.
- Profiled SN intercept.
- Mészáros-IC growth.
- Freezing relaxation through its own DOP853 ODE.

All 27 data files were SHA-256-verified through the Gate 0 loader.

| χ² − χ²(ΛCDM) | freezing | thawing | nonphantom CPL | CPL | nested phantom ratio |
|---|---|---|---|---|---|
| DES-SN5YR (audit) | −6.148 | −10.621 | −7.249 | −17.943 | 10.694 |
| DES-SN5YR (15E) | −6.148 | −10.621 | −7.249 | −17.943 | 10.694 |
| Pantheon+ (audit) | −1.538 | −3.059 | −1.896 | −7.503 | 5.607 |
| Pantheon+ (15E) | −1.538 | −3.059 | −1.896 | −7.503 | 5.607 |

The largest absolute difference across all ten entries is 9.5e-6.

The nonphantom optimum lies on the face w0 + wa = −1, at (w0, wa) = (−0.918, −0.082) for DES-SN5YR and (−0.956, −0.044) for Pantheon+. The freezing optimum lies on its definitional boundary w_a = 0, with margin < 2e-16 (f0 = 0.260, Γ/H∞ = 1.008 for DES-SN5YR).

Dropping the w_a ≥ 0 condition lets the relaxation run to the box edge f0 = 0.5. It gains only 0.545 there, and 0.865 in a much wider box at f0 = 0.95. In both cases it drifts into the thawing direction: (w0, wa) = (−0.925, −0.040) in the wide box. The priors are not binding. The freezing deficit (Δχ² = 4.47 for DES-SN5YR and 1.52 for Pantheon+ against thawing; 11.80 and 5.97 against CPL) is a data preference for w_a < 0.

**Significance.** The composite null "nonphantom CPL" is a convex cone in (w0, wa). Its LR law at the ΛCDM vertex is the least-favourable chi-bar-squared with weights (α/2π, ½, (π−α)/2π). The cone angle in the Fisher-whitened plane is α = 0.649 rad for DES-SN5YR, giving weights (0.103, 0.5, 0.397).

| Case | Δχ² | p, face ½χ²(0)+½χ²(1) | p, vertex (least favourable) | p, χ²(2) | one-sided σ |
|---|---|---|---|---|---|
| DES-SN5YR | 10.694 | 5.4e-4 | 2.4e-3 | 4.8e-3 | 3.27 / 2.82 / 2.59 |
| Pantheon+ | 5.607 | 8.9e-3 | 3.3e-2 | 6.1e-2 | 2.37 / 1.84 / 1.55 |
| DES-SN5YR, no CMB | 1.640 | 0.10 | — | — | ≈ 1.3 |
| Pantheon+, no CMB | 0.068 | 0.40 | — | — | ≈ 0.3 |

15E's own 384 plug-in replicates match the face law: the positive part has KS p = 0.17 against χ²(1) and p < 1e-6 against χ²(2), and the zero fraction is 0.40. A 0/384 count therefore only bounds p < 0.0096, which is 2.3σ. The face-law p-value is anti-conservative for a composite null; the vertex law is the honest frequentist calibration.

**Own null simulation** (`cosmo_null.py`). There are 400 replicates per null point and case. Each replicate redraws BAO, fσ8, SN and compressed-CMB data from the full covariances and refits from multiple starts. All 1600 refit pairs converged, and no raw ratio was negative.

| Case, null point | at or above observed | p₊₁ (Clopper–Pearson 95%) | zero fraction (expected) | KS p, positive part |
|---|---|---|---|---|
| DES-SN5YR, plug-in face | 0/400 | 0.0025 (< 0.0092) | 0.465 (0.5) | 0.84 vs face law |
| DES-SN5YR, ΛCDM vertex | 3/400 | 0.010 (0.0015–0.022) | 0.105 (0.103) | 0.61 vs vertex law |
| Pantheon+, plug-in face | 4/400 | 0.012 (0.0027–0.025) | 0.30 (0.5) | 0.14 vs face law |
| Pantheon+, ΛCDM vertex | 19/400 | 0.050 (0.029–0.073) | 0.095 (0.108) | 0.83 vs vertex law |

The simulated distributions have the predicted shape at each null point. At the least-favourable vertex the simulated tail is, if anything, heavier than asymptotic. For DES-SN5YR the vertex simulation gives 2.3σ (Clopper–Pearson range 2.0–3.0σ), against 2.8σ asymptotically. The honest composite-null significance of the phantom preference is therefore about 2.3–2.8σ for DES-SN5YR and about 1.6–1.8σ for Pantheon+.

![Phantom likelihood-ratio calibration and data-block dependence](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15e-ikkt-cosmo-diamond-2026-12-02/figures/phantom_lr_audit.svg)

**Falsifier consequence (b).** The relaxation ansatz has 1 + w ≥ 0 by construction, so a verified phantom epoch of a non-interacting component would falsify it. The evidence does not reach that bar:

- DES-SN5YR gives 2.8σ under the least-favourable asymptotic law and 2.3σ in simulation (3.3σ only under the face law).
- Pantheon+ gives 1.8σ, and 15E's Bayesian comparison favours ΛCDM over unrestricted CPL (evidence not re-derived here).
- Without the compressed Planck block the phantom preference is gone in both samples.
- Unrestricted CPL beats ΛCDM at 3.8σ for DES-SN5YR, but that comparison is not phantom-specific.
- Freezing is disfavoured relative to thawing but not excluded.

The freezing/thawing discriminator remains open and is CMB-compression-conditional.

## c · Diamond, boost and Kerr

**Farkas exclusions.** On main's R = 8 cone (5543 scalar rows and 2591 2×2 blocks, built at the branch base with builder SHA-256 `71261fff…`), I searched max-margin dual certificates with my own Clarabel model. I then verified every certificate condition in exact integer arithmetic on the raw binary64 rows: f0 ⟂, y·c ≥ 0, 4AB ≥ C², g0 ≤ 0, a3² ≤ 0, t ≥ 0, the Schur condition, and pole + t < 0.

The following are all exactly verified:

- Physical b_D = 40 (box 100, after the 1e4 box failed numerically).
- Inverted b_D = 45.
- Inverted full cone.
- Physical at label 40.96015456.

Normalized margins are 1e-10–1e-8, against a binary64 rounding scale of 1.7e-15.

**Phase-1 and threshold.** The physical-sign distance is 0.339 at b_D = 35 and 0.0145 at 40. It falls to 7.9e-9, 2.3e-8, 3.8e-9 and 4.3e-9 at b_D = 41, 42, 45 and 50, and is 9.5e-9 on the full cone. The 2√(J(J+1))/m labels give the same verdicts.

Bisection over the 70 distinct labels in the window gives b_D* ∈ (40.96015, 40.96154]. The upper edge is the large-spin tail rows (b_0−, b_4−, b_2x2) whose impact-parameter value 40.9615 is a node of the builder's b grid. The bracket therefore reflects grid sampling, not a continuum threshold.

The inverted sign has distance 0.989 at every b_D and on the full cone. Its exclusion is b-independent, so "inverted excluded at 45" brackets nothing. At b_D = 45 the Schur upper candidate is a3² ≈ 8.937, a numerical value.

![R=8 cone feasibility under the diamond mask](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15e-ikkt-cosmo-diamond-2026-12-02/figures/diamond_threshold_audit.svg)

**Boost.** The lab-frame ℓ ≤ 2 weights 0.988539819, 0.584219386 and 0.258325741 at η = 0.5, 1.5 and 3 match 15E to ≤ 1.2e-12. Random boosts on all 21321 discrete R = 8 rows change no mask entry (label drift 7.5e-14).

This only confirms that a Poincaré-Casimir cutoff is invariant, which is true by construction. The noncovariant comparator is illustrative rather than a fair stress test: a J_z cutoff also keeps weight 1 under a z-boost. A meaningful comparator would cut on a frame-dependent spectral quantity of the physical amplitudes, such as lab energy or the impact parameter at fixed lab energy.

**KMS and Kerr.** I built three positive spectral densities with stable Bose factors. Each obeys G< = e^{−βω̃}G> to 4e-16 and has the same ratio 0.020149 at ω̃0, yet the reflectivities |R| = |(iω̃+Z)/(iω̃−Z)| are 0.977, 0.992 and 0.987. KMS fixes only the ratio.

Injecting one-pole wall responses into Gate 6's exterior at `90ccf20` reproduces 15E's segment norms exactly: 34.395412801873384 (peak 112 M) and 34.231090213624476 (peak 117 M). This used my own FFI and taper, which follow the Gate 6 recipe, at spin 0.69, κ_H = 0.20994 and T_H = 0.033414. Doubling the gain doubles the norm (ratio 2.000).

**Missing input for R(ω).** Fixing R(ω) needs the absolutely normalized retarded boundary Green's function G_R(ω̃) of the wall degrees of freedom. That means the spectral density ρ(ω̃) = G> − G< with its coupling normalization and its Kramers–Kronig dispersive part, plus the s = −2, (ℓ, m) channel coupling and the matching surface r*_wall. Equivalently, it needs a boundary Hamiltonian or a dissipative equation. KMS, T_H and the diamond projector supply none of these.

## d · Promotion

Nothing found is CRITICAL. Track 15E's numbers reproduce. Its HOLD disposition is correct, and its limits sections are mostly honest.

Promotion should carry these items:

1. **MAJOR.** Any statement about a phantom epoch, or about freezing versus thawing, must state that the preference is driven by the 3-number compressed CMB block. It reaches 3σ only for DES-SN5YR under the face law.
2. **MINOR.** 15E's Lean file contains one vacuous theorem (#6) and one degenerate theorem (#15). Its Ward theorem (#8) is over Int and survives the mutation 81 → 82, so it does not certify the stated interval. The Lean coverage claims should say so, and #8 should be restated over Rat.
3. **MINOR.** The b_D* bracket and the inverted-sign statement should be restated as in §c.
4. **MINOR.** The SU(3) radial test should be described as a Cauchy consistency check.

Nothing here equates Paper I's nonlinear regulator with Paper II's causal-diamond projector, and nothing here is a proof of full gravitational consistency.

## Lean

`X15EAudit.lean` is pure Init on Lean 4.36.0. It compiles in about 2 s with `warningAsError`, has 24 theorems, 0 sorry and no native_decide, and every axiom set lies within {propext, Classical.choice, Quot.sound}. It certifies:

- The Ward interval over Rat, with a satisfiable witness and a sharp lower witness.
- The colour-Gram bound.
- For both SU(3) Pfaffians: CRT residues, modulus, Hadamard cover, uniqueness of the symmetric representative, and the opposite signs.
- The SU(4) nonreal relative phase and its residue.
- `pl_boost_degenerate` (over Int, ch² − sh² = 1 forces sh = 0).
- `moment_obstruction_vacuous`.
- `int_ward_collapses` (over Int the Track 15E hypotheses give 115 ≤ 115·s) and `int_ward_s1_feasible` (s = 1, q = 13, s2 = 20, qs = 4 satisfies them).

The pytest suite compiles the file live and rejects six mutations. It also compiles a temporary copy of 15E's file (15 theorems, standard axioms) and runs my own mutation on it.

The mutation `81 ≤ 115*s → 82 ≤ 115*s` is **accepted**: over Int the theorem is equivalent to s ≥ 1, so it never tests the rational constant 81/115. The genuinely false `116 ≤ 115*s` is rejected by `omega`. My Rat version rejects `82/115` because the 81/115 end is attained (`ward_lower_sharp`).

## Reproduction

From this folder, with the thread caps OMP/OPENBLAS/MKL = 2, ELAN_OFFLINE = 1 and PYTHONDONTWRITEBYTECODE = 1:

```sh
python3 ikkt_audit.py && python3 pfaffian_dimension_scan.py
python3 diamond_r8_audit.py && python3 boost_kerr_audit.py
python3 cosmo_audit.py && python3 cosmo_null.py --replicates 400 --workers 8
python3 make_lean.py && python3 make_figures.py
python3 -m pytest -p no:cacheprovider -W error -v test_wave15_audit_x15e.py
```

Runtimes: about 11 + 13 min (cosmology), about 22 min on 8 workers (null simulation), about 6 min (diamond), and under 2 min each for the rest. `_cache/` (the R = 8 cone arrays) is rebuilt from main's builder and is not committed.

## Honest Open Limits

- The IKKT verification is finite-N and unit-mass. Nothing here bounds Lorentzian extents at N ≥ 3, the large-N limit or the joint damping/mass limit. The recommended D = 4 pre-flight validates methods on a different, sign-free model and cannot by itself say anything about the 10D target.
- The positivity no-go is a sound proof sketch, not a formal proof. Neither 15E's Lean file nor mine formalizes it.
- The cosmology replay shares Gate 6's likelihood choices: compressed Planck, marginal fσ8 with no DESI–BOSS cross-covariance, smooth-DE growth and the early-DE cap. It is a reproduction, not an independent likelihood. The no-CMB and no-fσ8 refits are one-block deletions, not a full Planck spectral analysis.
- The null simulation draws from the same Gaussian block model. With 400 replicates per null, it checks the shape of the asymptotic law but cannot resolve p below about 2.5e-3 directly.
- The R = 8 exclusions are exact statements about the sampled binary64 cone. Feasibility at b_D ≥ 40.9615 is numerical (phase-1 < 1e-7), and the continuum b_D* is not certified.
- The Kerr check is a one-pass linear replay through a sanctioned black-box exterior at coarse resolution. No reflectivity, feedback stability or echo amplitude is claimed.
- Paper I's nonlinear regulator and Paper II's causal-diamond projector are distinct objects. This audit does not relate them, and it is not a proof of full gravitational consistency.
