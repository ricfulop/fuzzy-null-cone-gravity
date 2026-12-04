# Wave 24 Track 24L: the CFI §6.2 metric-flux SUSY AdS minimum as a C1 witness (route c)

**One-line verdict.** The verdict is AXION-UNLIFTED, with CONTROL-FAIL and CONSISTENCY-FAIL also triggered, and the chirality grade is FAIL (scoped). The literal Cámara–Font–Ibáñez §6.2 minimum (hep-th/0506066v3) keeps one exactly massless RR axion, z0 ∝ (Im S, Im U1, Im U2, Im U3) = (1, −4, −4, −4). Across its whole flux family there is no KK/AdS separation: the lightest spin-2 KK mode has m_KK²L² ≤ 4. Its D6 stacks a, h1 and h2 do not close on the compact S³×S³. **Recommendation: RECOMMEND-NOT-PRIMARY**, with a scoped KILL of route c at leading order. Gate ii is the user's decision.

This is a parallel pilot, not the primary C1 branch. Every grade below is computed by `verdict.py` from the measured record that `checks.py` produces, using the thresholds of the frozen `design_gate.json` (commit `32fd56f`, frozen before any minimum was solved). C2–C5 and M02 stay OPEN, and the de Sitter uplift is OPEN.

**Core Link (erratum 36).** Core Link 3, C1 (Blocker 1). The movement is a scoped negative: route c, meaning the literal §6.2 model and its (λ0, κ) family on S³×S³, is not a C1 witness at leading order. Three mechanisms establish this:
- an exact shift symmetry along ker A;
- a flux-independent KK bound;
- D6 stacks that are not closed.

No Definition-of-Done gate moves to PASS. Gate ii receives a recommendation.

## Per-task verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| 0. Design gate | VERIFIED_PASS (frozen at `32fd56f`, unchanged since) | 21 checks, 5 verdict classes, 6 controls |
| 1. Exact rederivation and spectrum | VERIFIED_PASS for the closed sector; the D6 sector fails closure (G11) | All 14 real F-terms vanish identically modulo the cubic and t² relation (symbolic h). At h = 8, λ = 0.33097013421276643487, V0 = −0.56880195342999579881 = CFI cosmo2. The 14 values of m²L² are listed below. Exactly one zero mode; min m²L² = −2 > −9/4 |
| 2. Axion and control | The X24A axion is CONFIRMED massless at leading order. Lifting is OPEN (M1–M3). No scale separation | m_KK L = 1.984 at h = 8, with supremum 2 over the family. g_s = 0.528 and α′R6/6 = 0.615 at h = 8; both pass only for h ≥ 96 (g_s ∝ h^−1/2). There is a parametric family in g_s and volume, but not in m_KK L |
| 3. Verdict and next step | **AXION-UNLIFTED** (classes AXION-UNLIFTED, CONTROL-FAIL, CONSISTENCY-FAIL). Chirality FAIL (scoped). **RECOMMEND-NOT-PRIMARY** | Next: an exact C1 screen of the nilpotent and solvable Jacobi branches, at most 1 core-hour and `$0` |

**Severity tally.** CRITICAL 3, MAJOR 4, MINOR 3, VERIFIED_PASS 2, OPEN 1.

## Findings

### CRITICAL

- **F01: the X24A axion is exactly massless at leading order (certified).**
  - The certificate is W(S + iε, U_k − 4iε, T) − W ≡ 0, and K does not depend on the axions. So z0 = (1, −4, −4, −4), which is ker A, is a flat direction of V for every h.
  - The reason is structural: row 0 of the matrix A is (h/4) times the sum of rows 1–3, so rank A = 3. A massless axion is therefore unavoidable for every h0 = −12h fine-tuning (CFI eq. finetune).
  - No named leading-order term lifts z0, so G15 count = 1 and G17 FAILs.
    - The b, c and o stacks have c = 0.
    - The a, h1 and h2 gaugings have A c′ ≠ 0 and their span does not contain z0.
- **F02: no KK/AdS separation on the whole family (certified formula; numerical grid).**
  - m_KK²L² = 6 (μ1²/R6)(|V_R|/|V0|), where μ1²/R6 = 3/10 exactly and V_R/V0 = (100/3) λ/(16λ + λ0 − 1). This gives m_KK²L² = 60 λ/(16λ + λ0 − 1).
  - Over the allowed domain the supremum is 4. It is approached only at the t → 0 boundary and never attained.
  - A scan of 13,725 cubic roots over (λ0, κ) gives a maximum of 3.9999919.
  - At h = 8 the value is 3.9358 (m_KK L = 1.984).
  - The bound does not depend on the fluxes, so G18 FAILs against the frozen threshold of 100.
- **F03: the literal D6 sector is inconsistent off shell (certified).**
  - Stacks a, h1 and h2 and their mirrors span planes that are not Lie subalgebras of so(4). Their chains are not closed, and A c′ = (0, 0, 24, −24), (0, 16, 0, −16) and (0, 16, −16, 0) are all nonzero. This violates the Villadoro–Zwirner off-shell Freed–Witten condition.
  - CFI's on-shell check, ∫(H + dJ_c) = 0 at the vacuum (G10), passes for every stack, so CFI's reading cannot see this failure. G11 FAILs.

### MAJOR

- **F04.** CFI write that "only 12 Im S + Σ Im U_k is fixed". That holds only in the isotropic truncation. In the 7-field model, three of the four (S, U) axions get flux masses through the S3 doublet sectors; only z0 is flat (certified: rank A = 3).
- **F05.** Suppose CFI's on-shell gaugings of a, h1 and h2 are accepted. Their shift vectors (0,0,−3,3), (0,−2,0,2) and (0,−2,2,0) have rank 2 and a zero Im S component, so z0 is not eaten under either reading (certified).
- **F06.**
  - The metric-flux algebra is so(4): the Killing form is diag(−64, −64, −64, −256, −256, −256). The explicit su(2)⊕su(2) basis X_i = Z_i/8 + Z_{i+3}/16, Y_i = Z_i/8 − Z_{i+3}/16 has 0 bracket failures.
  - The cover is S³×S³, with the nearly-Kähler metric (t/τ)Σ(η^i)² + tτΣ(η^{i+3})² and τ² = u/s = 12.
  - H is exact: H = dB with B = −(h/4)Σω_i, so its periods over all closed S³ orbits are 0.
  - The shift T_i → T_i − ih/4 maps the family to H = 0, q′ = −2, e_i′ = h(h − 4)/4 and e0′ = h²(h − 3)/8. Large h is large F4 and F6, and of those only F6 (with F0) is topological on S³×S³.
- **F07: chirality (scoped).**
  - Every 3-dimensional subalgebra of su(2)⊕su(2) is su(2)_1, su(2)_2 or the graph of an inner automorphism. Closed left-invariant 3-cycles therefore have classes ±(1,0), ±(0,1) or ±(1,1) in H3(S³×S³), and |I| ≤ 1 for any pair, mirrors included.
  - An exhaustive scan of 110,592 factorizable planes with |n|, |m| ≤ 3 finds 880 closed planes, exactly those 6 classes, and max |I| = 1.
  - Three families cannot come from one intersection of such cycles. The toroidal Table spec numbers (3, 3, 1, 5, 5, 1, 2, 2, 4) are reproduced by CFI's formula but do not carry over to the compact space.

### MINOR

- **F08.** §6.2 satisfies Q-even but not Q-8 (m = 4, b_ij = ±4). X24A's "units of 8" is the §6.1 rule.
- **F09.** g_s ≤ 0.3 and α′R6/6 ≤ 0.1 hold together only for h ≥ 96 on the grid. At h = 96, g_s = 0.250 and α′R6/6 = 0.037, so G19 PASSes. At the primary h = 8, g_s = 0.528 and α′R6/6 = 0.615.
- **F10.** The b–c Higgs entry of Table spec is non-chiral: b and c are parallel on the first T² (I = 0). Every chiral entry is reproduced.

### VERIFIED_PASS

- **F11: closed sector.**
  - Jacobi: all 12 CFI constraints and the full identity hold (worst Jacobiator 0), and the algebra is unimodular. dH = 0.
  - All four tadpoles cancel at every grid h. Brane sums are (64, −4, −4, −4), the smeared 3-form Bianchi residual is 0, and the source current is closed.
  - Every stack and mirror is D-term calibrated at τ = 2√3.
  - All 14 real F-terms vanish exactly (G07). Numerical F-terms are at most 5.1e−125 at 130 digits.
  - V0 matches CFI eq. cosmo2 to 1e−128.
  - BF: min m²L² = −2 at every h.
  - The two mass routes agree to at worst 2.0e−59 (frozen tolerance 1e−30).
  - The curvature calibration is V_ω/(e^{2φ4}R̂6) = −1/16 over 40 random moduli and Jacobi-satisfying fluxes, with spread 4e−51.
- **F12: controls.**
  - **P1** (rigid DGKT T⁶/Z3²) gives {88, 70} and {18, 10}×3 to 2.6e−63, with no zero mode. The scaling is vol ∝ n^1.5 and e^−φ ∝ n^0.75, and the closed grade is PASS.
  - **P2** (FHI Example 2) gives (47 ± √159)/3, 4 ± √6, −2 and 0 to 4.1e−63. The S3-singlet sector of the full 7-field model at λ0 = 1 reproduces it to 2.5e−129.
  - **P3:** the round S³ has R = 6/r² and spectrum l(l+2)/r², and the flat T⁶ has R6 = 0.
  - **N1** (b12 = 8) fails G01 and is graded CONSISTENCY-FAIL.
  - **N2** (q = h − 4) fails G04 and is graded CONSISTENCY-FAIL.
  - **N3** (DGKT on T⁶ with h21 = 3) gives {0, −2}×3 with 3 exact shift symmetries and is graded AXION-UNLIFTED.

### OPEN

- **F13.**
  - The lifting mechanisms M1–M3 below.
  - The uplift (G21).
  - Chirality from cycles that are not left-invariant.
  - Quotients of S³×S³ beyond the Z2×Z2 rotations.
  - C2–C5 and M02.

## Task 1: the exact minimum and the full spectrum

**Certified (exact, sympy).** Substitute the isotropic CFI solution: eqs. newv, fixres, fixsu and flatsu with Im U = 0, and h0 = −12h, q = h − 2, λ0 = (h − 2)/h. Every one of the 14 real F-terms D_Φ W of the anisotropic 7-field W then reduces to zero in the ideal generated by:
- t² − (15/16)h²λ(λ + λ0 − 1);
- the cubic 160λ³ + 186(λ0 − 1)λ² + 27(λ0 − 1)²λ + λ0²(λ0 − 3).

This holds as an identity in h (`minimum.json` → `exact_certificate`). For every grid h ∈ {4, …, 192}, the cubic has exactly one admissible real root.

**Numerical (130 digits; direct Hessian step 10^−32), primary h = 8.**

The point is λ = 0.330970134212766434868 and t = 1.26803855274889, with:
- s = 0.41968288999026, σ = 0.69414703594781;
- u = 5.03619467988315, μ = 0;
- v = −2.16194026842553;
- g_s = 0.5277.

The masses m²L² are:

−2, −0.24657953447758, 0, 2.93473340564588 (×2), 3.58426519141074, 8.48873534049215 (×2), 10.3189652411827, 18.4095125377411, 19.6057352619658 (×2), 29.9557588473833 (×2)

They are organized by the Takagi values μ = 1, 1.91542, 4.04527 (S3 singlets) and 2.77700, 5.17501 (doublets), with m²L² = μ² ± μ − 2. The mass matrix, the eigenvalues at every h and the massless direction are in `spectrum.json`. The zero mode is the μ = 1 multiplet: the axion z0 and its partner at m²L² = −2. Below, `fig_spectrum.png` shows all 14 modes at every h.

![Spectrum](fig_spectrum.png)

**Closed-plus-open sector.**
- The literal Stückelberg gaugings (a, h1, h2) are inconsistent (G14), and their span misses z0.
- b, c and o have c = 0, so they have no Stückelberg coupling.
- Closed stacks wrap rigid S³s (b1 = 0), so they have no Wilson-line or deformation moduli.
- Adjoint masses of the non-closed stacks are not defined (OPEN).

## Task 2: the axion, lifting mechanisms, control

**Why the axion is massless.**
- W depends on (S, U) only through Ũ·(A^T T̃).
- Rows 1–3 of A have determinant 256. Row 0 = (12h, h, h, h) = (h/4)·Σ rows 1–3. This is forced by the tadpole fine-tuning h0 = −12h (CFI finetune).
- ker A is therefore one-dimensional, spanned by z0 = (1, −4, −4, −4).

**Candidate lifting mechanisms (all OPEN under the frozen lifted-axion rule; none is in the literal configuration).**
- **M1. Stückelberg gauging by a calibrated D6 stack on the closed orbit S³_1 = (2,1)³ with its image S³_2 = (2,−1)³.**
  - c′ = ±z0 lies in ker A, so this gauging is consistent and eats z0.
  - Scale: the U(1) Stückelberg mass, of order g_YM f_axion (not computed).
  - Cost: each stack adds N(8, 2, 2, 2) to the brane sums, so the fluxes must be re-solved.
  - It cannot rescue C1 on this background, because F02 is flux-independent.
- **M2. An E2/D2 instanton on S³_1 or S³_2**, which is calibrated with θ = π (orientation reversed).
  - S_E2 = 4π³r³/g_s, where the orbit radius is r = √(t(1/τ + τ/4))/4 in units of ℓ.
  - At h = 8: r = 1.90 √α′ and S_E2 = 6.51, so e^−S ≈ 1.5e−3 (not a small parameter).
  - At h = 96: S_E2 = 935.
- **M3. Gaugino condensation on a hidden closed stack.** There is none in the literal configuration. Its scale would be exp(−8π²/(N g²)) (not computed).

**KK versus AdS (certified ratio formula plus exact geometry).**
- The calibrated formula is m_KK² = 2μ1²|V_R|/R6, where V_R is the zero-axion ω² part of the N = 1 potential. The proportionality V_R ∝ e^{2φ4}R6 is verified with ratio −1/16 before use (decision D18).
- Peter–Weyl on the S³×S³ cover gives the eigenvalues (128/(tτ))[C1 + C2 + J(J+1)] for every (j1, j2) block with j1 + j2 ≤ 2.
  - The lowest is 3/2, shared by (½, 0), (0, ½) and (½, ½) with J = 0.
  - Milnor's formula gives R̂6 tτ = 640, so μ1²/R6 = 192/640 = 3/10.
- The lowest mode includes f = tr(g1 g2^−1), which is σ-even (σ swaps the two factors) and invariant under the Z2×Z2 rotations. So the bound also holds on those quotients.
- The supremum is 4 at λ → 1 − λ0. At λ0 = 1 the value is 15/4. `fig_control.png` below shows m_KK²L² with g_s and α′R6/6 against h.

![Control](fig_control.png)

**g_s and volumes (frozen CFI normalization).**

| h | t | g_s | α′R6/6 | S3 radius (√α′) | m_KK²L² |
|---|---|---|---|---|---|
| 8 | 1.268 | 0.528 | 0.615 | 1.90 | 3.936 |
| 48 | 10.33 | 0.340 | 0.0755 | — | 3.790 |
| 96 | 21.12 | 0.250 | 0.0369 | — | 3.771 |
| 192 | 42.70 | 0.180 | 0.0182 | — | 3.760 |

**DGKT-type family.** h is a parametric family with g_s ∝ h^−1/2, t ∝ h and α′R6 ∝ 1/h. It is DGKT-like in the H = 0 frame (F4 ∝ h², F6 ∝ h³). But m_KK L stays below 2 for every flux choice, so there is no DGKT-type scale separation on this metric-flux background. This agrees with Font–Herráez–Ibáñez (1912.03317).

## Task 3: verdict, recommendation, next step

**Grades.**
- closed: FAIL-AXION (G15 = 1, G17 FAIL; G01, G03, G07, G08, G13 and G16 PASS);
- control: FAIL (G18 FAIL, G19 PASS);
- d6: FAIL (G11 FAIL; G04 and G09 PASS);
- chirality: FAIL (scoped to left-invariant cycles).

The frozen rule gives the triggered classes [AXION-UNLIFTED, CONTROL-FAIL, CONSISTENCY-FAIL]. The primary verdict is AXION-UNLIFTED.

**Grade-flip test (erratum 51).** It runs in pytest and changes one grade at a time:
- closed → PASS changes the primary verdict to CONTROL-FAIL;
- then control → PASS changes it to CONSISTENCY-FAIL;
- then d6 → PASS changes it to C1-CANDIDATE.

**Recommendation: RECOMMEND-NOT-PRIMARY**, with a scoped KILL. The control FAIL comes from a flux-independent KK bound, so no flux choice of this model can pass C1. The scope is the literal CFI §6.2 minimum and its whole (λ0, κ) family on the S³×S³ cover, at leading order. The user decides under Gate ii.

**Single next computation.** An exact C1 screen of the same CFI Z2×Z2 metric-flux ansatz on its nilpotent and solvable Jacobi branches.
- This includes the Iwasawa class of Cribiori–Junghans–Van Hemelryck–Van Riet–Wrase (2107.00019, verified through alphaXiv), the double T-dual of DGKT, which has L_KK²/L_H² ∼ n^−b.
- Compute the F-term solution, ker A (the massless axions), BF and the m_KK L scaling with this folder's calibrated code.
- Cost: at most 1 CPU core-hour, `$0` remote.

## Certified versus numerical

- **Certified (exact integer, rational or symbolic):**
  - Jacobi, unimodularity, the Killing form and the su(2)⊕su(2) basis;
  - dH = 0, H = dB and the field redefinition;
  - the tadpoles and the 3-form Bianchi identity at every h;
  - quantization;
  - all 14 F-terms (symbolic h);
  - the zero-mode shift symmetry, ker A and rank A;
  - the closure and off-shell Freed–Witten failures;
  - the Stückelberg span;
  - the Laplacian blocks, R̂6, μ1²/R6 = 3/10 and the KK formula with its supremum 4;
  - the chirality lemma and scan.

  The Lean file `Track24L.lean` re-checks the integer core: 26 theorems, 0 warnings, 0 sorry, axioms within {propext, Classical.choice, Quot.sound}, and 6 live mutations.
- **Numerical:**
  - the 14 masses at each h (two independent routes, 59-digit agreement);
  - V0 against cosmo2;
  - the curvature calibration ratio (spread 4e−51);
  - the g_s and α′R6 grid;
  - the 13,725-point KK scan;
  - the controls P1, P2 and N3.

## Budget and reproduction

`python3 reproduce.py` runs every job in one process with at most 2 threads and checks the 1-minute load before each job; `compute.tsv` logs each job. `python3 figures.py` and `python3 lean_check.py` produce the figures and `lean_status.json`.

Total CPU is under 30 seconds per full run. The whole track, counting development, used well under 0.5 core-hours of the 3-hour cap. Remote spend was `$0`.

## Honest Open Limits

- **Leading order only.** The lifted-axion rule counts only the frozen leading-order potential. M1–M3 are named, not computed: neither the Stückelberg mass of M1 nor a prefactor or zero-mode count for M2.
- **Compact space.**
  - KK and chirality use the simply connected cover S³×S³, plus the sensitivity check that the lowest mode survives σ and the Z2×Z2 rotations.
  - A general lattice quotient Γ\G, the true compactification CFI's integral basis implies, is not constructed.
  - The η-volume of S³×S³ in CFI units is π⁴/1024, so the frozen CFI-convention g_s and the flux periods would change under a consistent normalization. G19 is a convention-dependent grade.
  - The KK grade is a scale-free ratio and is unaffected.
- **Lightest KK mass.** The spin-2 tower gives an upper bound on the lightest KK mass. A certified lower bound covering all KK fields is not computed; it is not needed for a FAIL, but it would be needed for a PASS.
- **Smeared sources.** The O6/D6 sources are smeared, as in CFI and FHI. Backreaction is not computed.
- **Chirality.** The no-three-families statement covers left-invariant cycles only. Special Lagrangian cycles that are not group orbits, and multiply wrapped or torsional classes, are not excluded.
- **Open strings.** Adjoint masses of the non-closed stacks are undefined, and those of the closed stacks are not computed.
- **The fixed axion combination.** It is reported in the gauge μ = 0. The σ value is gauge-dependent along z0, as expected.
- **Not decided here.** Uplift to de Sitter (G21), C2–C5 and M02 are untouched. The pilot recommends; it decides nothing. Killing route c is the user's decision under Gate ii.
