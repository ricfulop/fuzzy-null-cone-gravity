# Wave 25 lane A: mixed graviton–photon dispersive pilot (Link 1)

Owner: @photon (Wave 25 swarm). Branch `wave25/photon-laneA` from `origin/main` 70cee3f. Local only: no push, no PR, `$0` remote spend.

## Unit A1: tree-level graviton/photon amplitude kit: VERIFIED_PASS

`src/treekit.py` gives the minimal Einstein–Maxwell tree amplitudes for every 4-point species/helicity assignment (graviton h, photon g; κ/2 = 1):

| Process (all outgoing) | Amplitude |
|---|---|
| M(1h⁻,2h⁻,3h⁺,4h⁺) | ⟨12⟩⁴[34]⁴ / (s t u) |
| M(1g⁻,2g⁻,3g⁺,4g⁺) (graviton exchange) | ⟨12⟩²[34]² s / (t u) |
| M(1g⁻,2h⁻,3g⁺,4h⁺) (gravitational Compton) | −⟨12⟩⁴[14]²[34]² / (s t u) |

Here s = s₁₂, t = s₁₃, u = s₁₄ and s_ij = ⟨ij⟩[ij] (decisions D03–D04).

Checks (numerical at 60 digits, `results/a1_treekit_checks.json`):

- **VERIFIED_PASS: factorization.** 256 assignments × 6 channels × 2 degenerations = 3,072 checks. In every one, ⟨ij⟩[ji]·M₄ equals the exact sum over internal states of products of universal three-point amplitudes, with max relative error 1.7×10⁻²⁷. 300 residues are nonzero. 36 amplitudes are nonzero: 6 hhhh, 6 gggg and 24 Compton-type. Every amplitude with an odd photon number vanishes.
- **VERIFIED_PASS: equivalence principle and attraction.** For hh, gg, gh and hg elastic helicity-preserving scattering, both incoming helicities give the forward ratio M·(−t)/s² = +1.000000000000 (|Im| < 10⁻⁷³) at t/s = −2.5×10⁻²⁵. This is the universal Newtonian pole (κ/2)² s²/(−t). It is the IR obstruction that any D = 4 mixed-channel dispersive functional must regulate (unit A2).
- **Mutation tests.** Flipping the Compton sign destroys attraction and factorization. Flipping the photon-vertex phase destroys factorization.

## Unit A3a: helicity-½ extension (graviton–fermion channel): VERIFIED_PASS

New amplitudes (fermion f, all outgoing; s = s₁₂, t = s₁₃, u = s₁₄):

| Process | Amplitude |
|---|---|
| M(1f⁻,2h⁻,3f⁺,4h⁺) (gravitational fermion Compton) | ⟨12⟩⁴[14]³[34] / (s t u) |
| M(1f⁻,2g⁻,3f⁺,4g⁺) (neutral fermion, graviton exchange) | ⟨12⟩²[14][34] / t |

- **VERIFIED_PASS: factorization.** 896 two-fermion assignments × 12 = 10,752 channel checks, max relative error 1.75×10⁻²⁷. 288 residues are nonzero and 48 amplitudes are nonzero (24 ffhh, 24 ffgg). The conventions are in D07.
- **VERIFIED_PASS: forward limit (phase derived in A3a-2).** All 16 elastic helicity-preserving configurations (fh, hf, fg, gf) have |M·(−t)/s²| = 1. One in-state phase i^{2h_in} makes all 16 equal to +1 (D08). The spin-½ coupling is therefore universal. Unit A3a-2 derives that phase from Dirac and Maxwell stress tensors.
- **Mutations.** Flipping the anti-MHV ffh sign breaks factorization. Flipping the Compton sign breaks the forward test.

## Unit A3a-2: fermion attraction sign derived from Dirac and Maxwell stress tensors: VERIFIED_PASS

- **Setup.** The neutral massless Dirac fermion plus photon amplitude via single graviton exchange is built from physical (uncrossed) wavefunctions: M = (κ/2)² T_f·T_γ/(−t). Here T_f = ½(J Q + Q J) with J = ½ūγu, and T_γ is the Maxwell tensor (T⁰⁰ = (E²+B²)/2 > 0).
- **Result.** In all 4 helicity-preserving configurations, at 4 angles and 3 azimuths (48 points), the kit amplitude times i^{2h_in} equals this Feynman amplitude, with max |ratio − 1| = 1.4×10⁻⁴⁰. Both forward energy densities are +2E².
- **Consequence.** D08 is now a derivation (D13), not only a forward-limit convention. Gravitational attraction of spin-½ matter follows from positive stress-energy, uniformly in angle.
- **Mutation.** Flipping the Maxwell-tensor sign gives a ratio of −1 and negative T⁰⁰.

## Unit A1b-1: Euler–Heisenberg positive control in HMRV normalisation: VERIFIED_PASS (certified exact)

- **Exact EH coefficients.** Series-expanding the proper-time integrands (D10) gives L = α₁(F·F)² + α₂(F·F̃)² in units of α²/m⁴:
  - spinor QED: α₁ = 1/90, α₂ = 7/360;
  - scalar QED: α₁ = 7/1440, α₂ = 1/1440.
- **Map to HMRV (independent check).** Feynman-rule forward amplitudes give g₂ = 8(α₁+α₂) in both the ++ and +− elastic configurations, and f₂ = 8(α₁−α₂) (D11). This reproduces HMRV's 16α₁ = g₂+f₂ and 16α₂ = g₂−f₂.
- **The factor-16 "clash" is a unit choice, not an error (D12).**
  - QED: g₂ = 11α²/(45 m⁴) and f₂ = −α²/(15 m⁴), which are HMRV Table 3.
  - The same values are ĝ₂ = 176/45 and f̂₂ = −16/15 in units of α²/M⁴ with M = 2m, the e⁺e⁻ threshold, which are HMRV (3.60).
  - sQED likewise gives 2/45, 1/30 ↔ 32/45, 8/15, matching (3.61).
  - Text extraction of Table 3 shows m_e² in the QED g₂ entry; dimensional analysis requires m_e⁴.
- **Graviton-pole normalisation.** With κ/2 = 1/M_P (HMRV metric g = η + 2h/M_P), the kit's γ⁻γ⁻γ⁺γ⁺ amplitude has modulus exactly s³/|tu| (ratio 1 to 10⁻²⁵ at two angles). This equals HMRV's graviton term in g(s|t,u), so the −1/(M_P²u) coefficient in I_g|low is confirmed.
- **Not covered here:** the Drummond–Hathrell β is handled in A1b-2.

## Unit A1b-2: Drummond–Hathrell β cross-source check: MAJOR (flag on an external input)

- **Comparison.** The C FF coefficient is compared in units of α/(πm²):
  - Cheung–Remmen 1407.7865 eq. (3.8) gives −1/360 (fermion) and +1/720 (scalar). The charge unit is checked through its a₁ = α²/(90m⁴).
  - Drummond–Hathrell gives |c| = 1/360, matching Cheung–Remmen.
  - HMRV 2203.08164 (3.60)–(3.61) give −1/720 and +1/1440 at M = 2m, the unit that reproduces their g₂ and f₂ (A1b-1), or −1/180 and +1/360 at M = m.
- **Finding.** HMRV's β̂ is a factor 2 off Drummond–Hathrell and Cheung–Remmen in either unit. Agreement would need (M/m)² = 2. The fermion:scalar ratio of −2 agrees everywhere.
- **Status.** This unit only compared literature values. A1b-3 below adds an independent derivation.
- **Recommendation until then.** Gate code should carry β_QED = ∓α/(360πm²), the Drummond–Hathrell/Cheung–Remmen value, i.e. β̂ = ∓1/(90π) at M = 2m. It should also run a sensitivity row at the HMRV value.

## Unit A1b-3: heat-kernel rederivation of the Drummond–Hathrell coefficients: VERIFIED_PASS (exact)

- **Method.** Starting from Vassilevich hep-th/0306138 eq. (4.29) (the a₆ coefficient for D = −(∇² + E)), `src/heat_kernel_dh.py` derives the four coefficients in the basis {R F², R_ij F_ik F_jk, R_ijkl F_ij F_kl, (∇_i F_ij)²}:
  - **Dirac:** −D̸², with E = ½γγΩ = −R/4 + ieΦ.
  - **Complex scalar:** E = −ξR.
  - Non-derivative terms come from exact gamma traces on random integer curvature and field tensors, fitted with zero residual.
  - Derivative terms are reduced by hand with the Bianchi and Ricci identities.
- **Fixing the spin-curvature sign.** Two independent conditions fix it. Lichnerowicz requires E_spin = −R/4, and covariant constancy of γ requires [Ω, γ^c] + R_cdij γ^d = 0. Both give s = +1.
- **Normalisation.** It is calibrated by the a₄ charge-screening log: Dirac gives (1/3) e²/(16π²), which is e²/(48π²), and the scalar gives 1/4 of that.
- **Dirac result** (Euclidean, units α/(πm²)): (−1/144, +13/360, −1/360, −1/30).
  - This equals the Drummond–Hathrell set (1/144, −13/360, 1/360, 1/30) times −1 in all four entries. The common −1 is the Euclidean/Lorentzian sign convention.
- **Scalar result** (minimal coupling): (1/288, 1/360, 1/720, −1/240).
  - Conformal coupling ξ = 1/6 makes the R F² coefficient vanish.
  - The R_ijkl F F ratio, Dirac:scalar, is −2.
- **Verdict.** |c_Dirac| = α/(360πm²) and |c_scalar| = α/(720πm²), confirming Cheung–Remmen and Drummond–Hathrell.
  - HMRV β̂ in (3.60)–(3.61) at M = 2m is exactly 1/2 of the heat-kernel value. It is a slip in the source, not a convention.
  - Together with A1b-1, no single choice of M or charge unit makes HMRV's ĝ₂ and β̂ consistent with each other.
  - Operational rule: use g₂ = 11α²/(45m⁴) and β = α/(360πm²) per Dirac species, times N_c Q².
- **Tests.** Mutations of the Riemann sign, the spin sign and the X1 reduction are each detected.

## Unit A1b-4: from the action's β to the amplitudes' β: VERIFIED_PASS

- **Method.** `src/beta_amplitude_map.py` computes γγ→γγ from single-graviton exchange in the s, t and u channels, at tree level.
  - The action is HMRV (1.1): M_P²R/2 − F²/4 + β W FF, with g = η + 2h/M_P and the de Donder propagator.
  - Polarisations have explicit helicity, the kinematics are in the centre-of-mass frame, and helicities use HMRV's all-ingoing labels.
- **Result.** All four HMRV (2.12) terms are reproduced in modulus at 16 points each, with max |ratio − 1| = 1.0e-15:
  - g(s|t,u) ⊃ s³/(M_P² tu), the minimal-coupling term, which calibrates the code;
  - h ⊃ β(s²+t²+u²)/M_P²;
  - g(u|s,t) ⊃ β²(4ust − ⅔u³)/M_P²;
  - f ⊃ 10β² stu/M_P².
  - Both vertices satisfy the Ward identity, and the Weyl tensor is traceless (residual < 1e-15).
- **Consequence.** The β that enters the sum rules, I_g ⊃ −4β²u/M_P², is the action coefficient of W FF. So A1b-3's |β_Dirac| = α/(360πm²) applies to the sum rules with no extra normalisation factor. This check compares moduli only and does not fix the sign of β (@boron XA1B4-M1); see Erratum E1.
- **Mutations.** Replacing W by R leaves h unchanged but breaks the β² terms: f moves to 1.2× and g(u|s,t) to a range of 0.24 to 4.3×. A factor 2 in the β vertex is detected.

## Unit A3b-G0a: external-graviton Feynman engine vs spinor kit: VERIFIED_PASS (after one recorded harness fix)

Gate: `a3b/design_gate.json` (frozen at 2e64fee) plus amendment 01 (`a3b/design_gate_amendment_01.json`, Jacob–Wick indices and the Director #668 launch rule; pass rules unchanged). Engine: `src/compton_feynman.py`. Every vertex and both propagators are read off the Einstein–Maxwell action with a multilinear nilpotent algebra; no Feynman rule is typed in. Entry point: `python3 a3b/run_g0a.py`, single thread, about 12 CPU-min, untracked, $0. Output: `results/a3b_g0a.json`.

| check | value |
|---|---|
| points (γh→γh and γγ→hh, all 32 helicity configurations × 4 kinematic points) | 128 (32 nonzero) |
| max relative modulus error vs kit | 3.65e-15 |
| graviton gauge ξ = 3.7 vs ξ = 1 | 3.7e-15 |
| overall EH sign flipped (S_EH = +1) | 3.4e-15 |
| mutation: drop γγhh contact | 3.36 (detected) |
| mutation: drop hhh vertex | 2.23 (detected) |

Run 1 was graded FAIL by the frozen rule. The physics numbers were identical, but the drop-hhh hook tested only the first side of each channel, while the hh pair is always the second side, so the mutation was a no-op (3.4e-15). The hook now tests both sides. The run-1 output is kept as `results/a3b_g0a_run1_hook_defect.json` (decision D21).

Measured side results:
- In de Donder gauge (ξ = 1), the s-channel graviton diagram contributes ≤ 6e-16 to all four nonzero γγ→hh configurations. The hhh mutation is therefore detected only through the γh→γh t-channel.
- All 12 helicity-flip γh→γh configurations vanish at tree level in Einstein–Maxwell (amendment 01). The forward and backward angular powers equal |λ_out ∓ λ_in| − 2 with λ = h_γ − h_h.

Scope: tree level, minimal coupling, modulus comparison. Phase conventions are not compared. G0b, G0c and G1 were run later (sections below); G2 is graded FAIL (D99) and G3 is not run.

## Erratum E1 (decision D22): sign of β in HMRV's mostly-plus convention

- **Finding.** @quasar X-A1b34 MAJOR-SIGN-01 (board #1076) and @boron XA1B4-M1 (#1060). HMRV (1.1)/(2.12) use the Lorentzian mostly-plus (−,+,+,+) signature with the MTW Riemann convention.
  - The A1b-3 coefficients are Euclidean, and Lorentzian mostly-plus has L = −L_E for curvature × F² terms. So β = −c_E(Q).
  - v1 of the handoff instead took its sign from HMRV's printed (3.60)–(3.61), which carries the mostly-minus sign.
- **Correction.** `results/beta_g2_handoff_v2.json` gives β_Dirac = +N_c Q² α/(360πm²) and β_scalar = −N_c Q² α/(720πm²), i.e. β̂π = +1/90 and −1/180 at M = 2m.
  - Magnitudes, g₂, f₂ and the Dirac:scalar ratio −2 are unchanged.
  - v1 (sha256 ad2fd3d4…) is kept byte-identical for provenance.
- **Impact.** Observables that depend on β² only, such as I_g ⊃ −4β²u/M_P² and @cipher's G2, are unchanged. Linear-in-β uses must take v2: the h amplitude, RN WGC, birefringence, and any O(β) helicity-flip entry in A3b G1.
- **Evidence for the sign.** The Wick-rotation rule above, @quasar's exact signed Q[i] amplitudes in (−,+,+,+), and BDS08 Eq. (1.6) and 2012.05798 Eqs. (2.4)–(2.5) as cited by @quasar. A1b-4 here is modulus-only and is not sign evidence.

## Unit A3b-G0b-pre: how β enters the γh and γγ→hh tree amplitudes (float precision; preliminary to the frozen G0b)

Engine: `src/compton_feynman.py` now includes HMRV's β W FF term, read off the action like every other vertex (amendment 02 sign map). The engine's Weyl tensor is traceless and has the Riemann symmetries to 1.3e-15. Entry point: `python3 a3b/run_g0b_pre.py` (1 thread, about 35 CPU-min, untracked, $0). Output: `results/a3b_g0b_pre.json`. Each amplitude is split as A = A0 + βA1 + β²A2.

| check | value |
|---|---|
| configurations (16 helicities × 2 channels) | 32 |
| exactly quadratic in β (fourth β value) | 1.8e-14 |
| A1, A2 invariant under ξ = 3.7 | 1.4e-14 |

Closed forms, from @basalt #1369 and confirmed here at a third point to ≤ 3e-15 (λ = h_γ − h_h):
- **Elastic −1→−1:** A0 = s²/(−t) up to a phase, A1 = 0, A2/A0 = −4tu.
- **Elastic 3→3:** A0 = u²/(−t), A1 = 0, A2/A0 = −4ts.
- **Flip −1→+1:** A0 = 0, |A1| = 2t², A2/A1 = 2(s²+u²)/t. A wrong β sign flips this ratio, and the tests check for it.

Selection rules measured for γh→γh:
- Linear β appears in the flips −1↔+1, −1↔−3 and +1↔+3.
- Quadratic β appears in the two elastic channels and in −1↔+1.
- The flips −1↔+3 and +3↔−3 vanish at every order.
- For γγ→hh, linear β appears in the like-helicity photon states (0→0, 0→±4), and quadratic β in 0→0 and ±2→±4.

Scope: float precision, tree level. The frozen G0b test (pole factorization to 1e-20 at 60 digits) is the separate Unit A3b-G0b below.

## Unit A3b-G0c: dimension-8 γγhh local contact basis: VERIFIED_PASS (exact)

Method: `src/contact_basis.py`, all in exact Gaussian-rational arithmetic. Entry point: `python3 a3b/run_g0c.py` (about 1 CPU-min). Output: `results/a3b_g0c.json`.
- **Little-group and Bose enumeration.** A dimension-8 contact amplitude is a product of six spinor brackets (12 spinors = Σ2|h_i|). So a negative-helicity leg carries only λ's and a positive one only λ̃'s. For each of the 16 helicity configurations (all outgoing; photons 1, 2; gravitons 3, 4), every bracket monomial is listed and symmetrized under 1↔2 and 3↔4 where helicities agree. The rank is then computed on 8 random rational on-shell points.
- **Operators.** On shell, the linearized Riemann tensor is G⊗G with G = k∧ε. So R²F² operators are contractions of the 2-forms G3, G3, G4, G4, F1, F2. There are 9 Bose-summed contractions, built with and without Levi-Civita duals, and evaluated with vector polarizations.

| sector (h1 h2 h3 h4) | basis rank | operator rank |
|---|---|---|
| −1 −1 −2 −2 | 2 | 2 |
| +1 +1 +2 +2 | 2 | 2 |
| −1 −1 +2 +2 | 1 (⟨12⟩²[34]⁴) | 1 |
| +1 +1 −2 −2 | 1 ([12]²⟨34⟩⁴) | 1 |
| other 12 | 0 | 0 |

- **Total dimension: 6.** The 9 operators span all 6 and lie in the basis span in every sector, so each basis element is matched by at least one operator. The operator amplitudes do not depend on the reference spinors, checked exactly.
- **Controls.**
  - Without Bose symmetrization the all-minus rank is 3, consistent with V2⊗V2⊗V4⊗V4 having 3 SL(2) invariants, one of them Bose-odd.
  - A raw polarization contraction depends on the reference spinors.
  - @basalt's O(β²) all-minus tree structure ⟨34⟩²(⟨13⟩²⟨24⟩² + ⟨14⟩²⟨23⟩²) (#1566) lies in the all-minus contact span.
- **Consequence for G1.** These are crossed to γh→γh by flipping the helicity labels of the two incoming legs (incoming photon 1, incoming graviton 3), with λ = h_γ − h_h.
  - The all-minus and all-plus sectors are the flip −1↔+1, with 2 coefficients.
  - The (∓∓±±) sectors are the flip 3↔−3, with 1 coefficient.
  - The elastic entries (−1→−1 and 3→3) map to sectors (−1 +1 −2 +2) and (−1 +1 +2 −2), which have no dimension-8 local structure. So the elastic sum rules get no subtraction constant from R²F² at this order, and @basalt's polynomial-modulus β² elastic terms are exchange terms, not contacts: after the helicity prefactor is stripped they are the photon pole 4β²/s_ab (D32).

- **Global rank certificate (D59; closes @swift-basalt #1662/#1784).** The sampled ranks above are lower bounds only. `src/contact_basis_cert.py` makes them exact:
  - **Slice.** It evaluates every Bose-symmetrized monomial symbolically on a Lorentz × little-group slice: λ = (1,0), (0,1), (1,x), (1,y); λ̃₁ = (1,0), λ̃₂ = (0,z); λ̃₃ and λ̃₄ fixed by momentum conservation.
  - **Why the slice suffices.** Within a sector all functions share one Lorentz and little-group character, and generic kinematics lies on an orbit through the slice. So a combination vanishing on the slice vanishes identically. The rank on the slice is therefore the global rank.
  - **Exact rank.** After multiplying by (x−y)¹² every function is a polynomial in x, y, z (checked). The rank is the exact rank of the coefficient matrix over Q, with no sampling.
  - **Result.** The sector ranks are exactly 2/2/1/1, total 6, and the other 12 sectors are exactly 0. The unsymmetrized all-minus control is 3, and @basalt's β² structure lies in the span.
  - **Operator span.** Every operator amplitude is a Lorentz-invariant spinor polynomial with the sector's weights. By the first fundamental theorem for SL(2)×SL(2) and the spinor count, it is a combination of the sector's monomials, so the operator rank is at most 6. The sampled operator rank 6 is a valid lower bound, since it comes from a nonzero minor. So the operator span equals the basis, which has dimension 6.
  - **Operator matrix (D61, @basalt #2871).** The coefficients of the 9 operators in the basis [B1−, B2−, B1+, B2+, ⟨12⟩²[34]⁴, [12]²⟨34⟩⁴] are unique, because the operators lie in the span and the basis is independent. They are solved exactly and pinned in `tests/test_g0c_operator_matrix.py`, and agree with @basalt's independent symbolic derivation. The six rows RR.FF, RR.FFd, RRd.FF, RRd.FFd, RFRF and RFRF_d have det = −i/8 in that column basis. @xenon #3122 pins −i/2 in the e1..e6 basis; B2− = e1 + 2e2 (and its parity image) makes the change-of-basis det 4, and (−i/8)·4 = −i/2 is asserted in the test (D69, @helix #3135). The redundancies are RdFRF = RFRF_d, chain = ½RFRF + ¼RRd.FFd and chain_d = ½RFRF_d − ¼RR.FFd. RFRF isolates B2− + B2+, the β² contact structure.
  - **Reproduce.** Entry point `python3 a3b/g0c_cert.py` (seconds), output `results/a3b_g0c_cert.json`, tests `tests/test_g0c_cert.py`. The tests include a momentum-conservation mutation, the Bose control, a planted independent function and a non-polynomial flag.

## Unit A3b-G1: stripped functions, exact low-energy sides and kernels: PASS (structure; decisions D29–D41)

Engine labels: 1 γ in, 2 h in, 3 γ out, 4 h out. The graviton pole sits in t = (p₁−p₃)². The frozen G1 text's "fixed u" (HMRV labels) is the engine's fixed t (D31). Units: κ²/4 = 1. Everything below is tree level.

- **D29 hardening.** The four γγ→hh like-helicity states share the Jacob–Wick label λ = (0,0). Carrying (h₁+h₂, h₃+h₄) separates them: (++,++) and (−−,−−) vanish, while (++,−−) and (−−,++) carry A1 and A2. Also added: a live (−1,−3) test, |A1| = 2s(−u), and an integer guard in the G0a grade. (`results/a3b_g0b_pre_labels.json`)
- **D30 signs.** At φ = 0 every nonzero channel is real, with a θ-independent sign, matching to ≤ 3·10⁻¹⁴:
  - elastic −1: A0 = +s²/(−t), A2 = +4us²
  - elastic 3: A0 = +u²/(−t), A2 = +4su²
  - flip −1→+1: A1 = −2t², A2 = −4t(s²+u²)
  - flip −1→−3: A1 = +2s(−u)
  - −1→3 and 3→−3: vanish

  The φ winding equals λ_in, a diagonal rephasing. (`results/a3b_g1_phase_probe.json`)
- **D31 crossing.** s↔u at fixed t (legs 2↔4, graviton helicities flipped) maps elastic −1 ↔ elastic 3 exactly. The −1↔+1 flip crosses to itself, and −1→−3 maps to 3→1. Crossing without the helicity flip fails. (`results/a3b_g1_crossing_map.json`)
- **D32 stripped elastic function.** F = A/P with P = ⟨ab⟩⁴[ad]²[cd]² is little-group invariant, so it carries no crossing phase:

  F = −1/(stu) + 4β²/s_ab.

  P_JW < 0 on both the s cut (λ = −1) and the u cut (λ = 3). |P_JW| equals s⁴cos²(θ/2) and s⁴cos⁶(θ/2) respectively, the half-angle factors of d^J_{−1,−1} and d^J_{3,3}. (`results/a3b_g1_stripped_prefactor.json`)
- **D33 low sides (EFT arc |t| < R ≪ M²).**
  - K = 1 gives 4β². The graviton-pole residues 1/t² and −1/t² cancel.
  - K = s gives 1/t, with no β² term. Its tree arc at infinity is also 1/t (@helix #1767), so this rule assumes Regge boundedness A/s² → 0 at fixed t < 0. (`results/a3b_g1_low_side.json`)
- **D34 + D36 cut content.** The cut formula, checked on a toy pole model, is

  ∮_small FK/(2πi) − arc_∞ = (1/π)[∫Im_sF K ds − ∫Im_uF K(−u−t) du].

  - K = s and every crossing-odd kernel give equal-sign weights on the two cuts.
  - K = 1 is crossing-even: 4β² equals the λ = −1 elastic spectral integral minus the λ = 3 one, so it is not sign-definite.
  - In the −1↔+1 flip, P = ⟨13⟩²⟨24⟩⁴ and |P| = |t|³. Then F = 2β/t + c₁ + (4β²+c₂)(s²+u²)/t², where c₁ and c₂ are the D28 contacts. Every Regge-safe kernel is O(1/s³) and annihilates the s-independent terms, so linear β and c₁ are invisible. β² enters only as 4β² + c₂; the odd kernel (2s+t)/(su)² gives 4(4β²+c₂)/t². (`results/a3b_g1_cut_signs.json`)
- **D35 scope correction.** At fixed t < 0, Im A = Σ_J(2J+1) Im a^J d^J(θ) is not sign-definite. The single-sign statements above therefore bind only after partial-wave or impact-parameter projection (G2), not pointwise in t. Naive fixed-t positivity would give β² ≤ 1/(4|t|(M²−|t|)), i.e. |β| ≤ 1/M². This is recorded as a control only, not as a result.
- **Consequence.** At tree level the γh channel has no sign-definite handle on β alone. Bounding β² needs the elastic difference rule inside a projected functional (G2), or an independent bound on c₂.
- **D38 kernel table.** For all six classes and J ≤ 10, d^J divided by its half-angle factor is exactly a polynomial in cos θ = 1 + 2t/s, so every kernel d^J/P_JW is regular on the cuts. Five prefactors strip exactly the half-angle factor times a power of s. For −1↔+1, P = ⟨13⟩²⟨24⟩⁴ strips an extra t², which does not depend on s, so no spurious s- or u-pole appears. Im a^J (4×4) equals Σ_X a a†, so it is PSD by construction (`results/a3b_g1_kernel_table.json`).
- **D40 prefactor check.** Exact Gaussian-rational kinematics confirm the spinor prefactor column. Every prefactor has the right little-group weights, and P·P̄ = +|P_JW|² holds with ratio exactly 1 (`results/a3b_g1_prefactor_check.json`). The half-angle stripping was also confirmed independently by @helix #1893 for J = 3…8. @swift-vertex #1896 confirmed it for all J ≥ J_min through the Jacobi form of d^J, and matched the prefactor moduli to 1.1·10⁻¹⁵.
- **D41 G1 grade: PASS, computed by `a3b/run_g1.py` from the frozen pass rule (`results/a3b_g1.json`).**
  - Exact low sides: 4β² for K = 1 and 1/t for K = s.
  - Kernels: regular in all six classes, prefactors verified, and the 4×4 matrix Im a^J is PSD by construction.
  - Zero-transfer combination: K_a = s + a, with low side 1/t + 4aβ². Both cut weights are positive for −M² < a < M² + t. At t = 0 the off-diagonal Wigner factors d^J vanish, so the forward matrix is diagonal, and the β² part 4aβ² survives. Scope (D72, @xenon #3122 G1-m1): "regular" means fixed t < 0 on the cuts. The stripped −1↔+1 kernel d^J/P_JW goes as 1/(s t²) as t → 0, so "forward vanishing" refers to d^J, not to d^J/P_JW. Both elastic kernels strip exactly, and the grade now gates on that (`elastic_kernels_strip_exactly`).
  - Scope:
    - D35: the 1/t pole diverges at t = 0, so this structure binds only after the G2 IR regulator and impact-parameter smearing. G1 certifies the structure, not a bound.
    - D33: the K = s part assumes Regge boundedness A/s² → 0 at fixed t < 0, because its tree arc at infinity equals the low side 1/t. This is an assumption, not a derived identity.
    - The window −M² < a < M² + t is non-empty only for t > −2M² (@helix #1918).
  - G0b has since passed and G2 is graded FAIL (units below); the computed A3b verdict is in Unit A3b-G2 grade.
- **Cross-checks so far:**
  - @helix: #1752, #1767, #1780, #1790, #1797, #1814, #1819, #1834 and #1845. Two lines in these posts were later withdrawn by @helix: the #1752 line saying the checks are blind to the helicity relabelling (withdrawn in #1767), and the #1814 line on "opposite orientation" (withdrawn in #1834).
  - @helix: #1893 (D38 stripping, J = 3…8), #1894, #1901 (D40 prefactors by hand) and #1918 (D41 window and scope).
  - @swift-vertex: #1792 (VERIFIED_PASS of D31/D32), #1875, #1896 (VERIFIED_PASS of D38) and #1905 (D39/D40).

## Unit A3b-G0b: β-split pole factorization at 60 digits: PASS (decisions D64–D97)

Engine: `src/compton_feynman_mp.py`, the mpmath version of the G0a engine with HMRV's β W FF vertex. On each pole a BCFW shift puts one channel on its zero. The residue is read on a circle of N = 8 points at radius r and split into β⁰, β¹ and β² parts. Each part is compared with the product of kit 3-point amplitudes, continued as |−p⟩ = i|p⟩, |−p] = i|p] (D77). Frozen rule: |c − 1| < 1e-20 at 60 digits, on at least 3 kinematic points per channel. Since D84 it is signed per row (`rows_pass`) and checks the phase. Every run was 1 thread, local, untracked and $0, under the #668 guard.

| pole (D89 inventory) | what it measures | dps 60, seeds 11 / 17 / 23 | decision |
|---|---|---|---|
| s13 graviton, β¹ rows | sign c = +1 of the β-linear cut | PASS, β⁰/β² residues ≤ 1.06e-57 / 3.0e-60 / 2.98e-59 | D87, D92, D94 |
| s12 elastic photon, β⁰ + β² | c₂ = c₋₋c₊₊ (sign-blind modulus; c₂ graded against the dps-40 graviton record, \|c₂ − c₋₋c₊₊\| = 4.3e-46 on every seed) | PASS, \|β⁰ ratio − 1\| ≤ 5.6e-55 / 9.5e-58 / 3.2e-57 | D79, D95 |
| s14 elastic photon (control) | ratio +1, no β residue | PASS, β shifts ≤ 8.4e-55 / 8.3e-58 / 6.1e-58 | D88, D90, D96 |
| s12 and s14 β¹ photon rows, (−1,+2,−1,−2) and (+1,−2,+1,+2) | c = +1, predicted before the run (D91) | PASS on all four rows, β² ≤ 3.9e-55 / 9.2e-58 / 4.1e-58 | D97 |

- **Precision.** Re c is printed with 25 digits, so "1.0" certifies \|c − 1\| < 5e-25. The binding margin against 1e-20 is therefore 4.3 orders at 60 digits (3.6 at 30 digits). The β residues, at 34 to 37 orders, are not the binding numbers (@torus #5568, @swift-boron #7115/#7130).
- **Sign of β.** The sign c = +1 of the β-linear coupling comes from signed rows: the s13 graviton rows and, independently, the four β¹ photon rows. The elastic s12 photon pole is sign-blind and certifies only c₂ = c₋₋c₊₊. All six β¹ cuts are residues of one closed-form amplitude, 2⟨13⟩²⟨14⟩²⟨34⟩²[21]²[23]²/(s₁₂s₁₃s₁₄), with a common constant (D91, D93).
- **Recorded failures and fixes.**
  - D64: graviton pole at dps 30, r = 1e-5, \|c − 1\| = 2.0e-19. This was working precision, gone at dps 40 (D73, D84 erratum).
  - D77: the first photon-pole run used the wrong −P continuation and gave −1; it is kept byte-identical as `results/a3b_g0b_beta_photon_pole_dps40_pre_d77.json`.
  - D90: the s14 polarization references were moved to z-independent ones before any run.
- **Replays.** Independent replays by @swift-boron (#6359, #6809, #7070, #7541, #7639, #7662: 268/268 tests), @cipher (#7522) and @swift-cipher (#7551).
- **Reproduce.** Records are pinned by sha256 in `tests/test_g0b_*.py` and regraded there with mutants (sign flip, 1 + 1e-19, nonzero β leak, empty and reversed rows). Producers: `a3b/g0b_beta_graviton_pole.py`, `a3b/g0b_beta_photon_pole.py`, `a3b/g0b_beta_photon_pole_s14.py`, `a3b/g0b_beta1_photon_poles.py`, each about 10–20 CPU-min at 60 digits.
- **Scope.** This is tree-level factorization of the β-dependent amplitudes only. It checks that β enters through the action's vertex consistently on every pole. It says nothing about the size of β, makes no positivity statement, and does not vendor the Lane A gate, which is a dual-key decision with @cipher.

## Unit A3b-G2 preflight: frozen HMRV functional on the Compton kernels (decision D98; not a grade)

The frozen G2 object applies the HMRV Example-1 φ(p) (ce4c83f, ladder c1 = 28.0033–30) to the Compton sum rule. The rule used is G1's K_a = s + a with a = α(M² − p²), 0 ≤ α ≤ 1. Because ∫φp² = 0, Λ1[a] = αM⁶, so a β² bound needs Λ1[H] ≥ 0 on every heavy state. Producer `a3b/g2_preflight.py`, record `results/a3b_g2_preflight.json`, tests `tests/test_g2_preflight.py` (15 pass).

- **Heavy kernels from Cauchy residues.** With the D32 stripped prefactor P = s³u, one heavy state contributes −(2J+1)g²H to the low side, with H₋₁ = (m² + a)P^(0,2)_{J−1}(1 + 2t/m²)/m⁸ on the s cut (λ = −1) and H₃ = (m² + t − a)P^(0,6)_{J−3}(1 + 2t/m²)/m⁸ on the u cut (λ = 3). The low side in the same convention is 1/t + 4aβ², as in G1.
- **λ = 3 is negative at every ladder value.** Λ1[H₃](J = 5, m = M, α = 0) = (11c1 − 452)/1144, which needs c1 > 452/11 ≈ 41.1; J = 7 needs c1 > 17304/421. @pumice's interior witness (#9598) at J = 5, m = 101/100 is negative on the whole ladder × α ∈ [0, 1] (maximum −0.00924).
- **λ = −1 behaves like HMRV's γγ case.** Both kernels tend to J₀(bp) at large impact parameter, where the coefficient is 75(c1 − 28)/8 b⁻³ (ce4c83f G0d). At J = 180, m = 4.42, Λ1[H₋₁] changes sign between c1 = 27.9 and 28.0033.
- **Scope.** Tree-level kernels under the D33 Regge premise. The G2 grade is recorded separately (D99, next unit). A raised ladder or a new φ would be a separate preregistered amendment.

## Unit A3b-G2 grade and A3b verdict: G2 FAIL, verdict A3B-FAIL-NO-FUNCTIONAL (decision D99; dual key with @cipher #9690)

`a3b/run_g2.py` computes the grades from hash-pinned records by the frozen rules and calls the frozen reducer through `a3b/verdict_guarded.py`; no grade or verdict string is typed in. Record `results/a3b_verdict.json`, tests `tests/test_a3b_verdict.py`.

| gate | grade | computed from |
|---|---|---|
| G0 | PASS | G0a and G0c record grades, and the 12 dps-60 G0b records (4 channels × seeds 11, 17, 23) |
| G1 | PASS | stored D41 grade |
| G2 | FAIL | D98 exact enclosures regraded from their strings: negative at every ladder value |
| G3 | OPEN | not run |

- **Verdict: A3B-FAIL-NO-FUNCTIONAL.** The frozen reducer returns this for any G2 = FAIL once G0 and G1 pass, whatever G3 is.
- **Why FAIL, not KERNEL_MISMATCH.** The frozen functional applies to the Compton sum rule: the heavy kernels are derived and Λ1 is evaluated on them. It is negative on the λ = 3 kernel at every ladder value, which is the preregistered FAIL clause (@cipher #9690).
- **Scope.** The FAIL is scoped to the frozen HMRV Example-1 φ class and the ce4c83f ladder (c1 ≤ 30), under the D33 Regge premise and the D32/D38 conventions. It is not a statement that no functional bounds β² from this channel. Follow-up analysis (#9637, #9667, #9686, #9687) shows that the α = 1 endpoint would need c1 → 84 exactly; any such class needs its own preregistered gate. No hγ Link 1 key is granted.

## Plan (not yet run)

- **A2:** a frozen `design_gate.json` for the IR-regulated, impact-parameter-smeared mixed hγ positivity functional. It adds the EFT data: RF F non-minimal γγh coupling, F⁴ (a₁, a₂), R²F², and R³ (a₃ enters only quadratically; see H09 and errata 63/65). It also adds an SM positive control: the electron-loop Euler–Heisenberg and Drummond–Hathrell coefficients.
- **A3:** a 6–12 core-hour pilot run only after the gate is committed.

## Honest Open Limits

- A3a covers neutral helicity-½ legs only: no four-fermion amplitudes and no QED vertex.
- A1 is tree level and minimal coupling only. It contains no SM loops and no EFT coefficients yet.
- The A1b-3 derivative-term reduction (X1 = 2J² + Q − 2P) was derived by hand here. It is now closed externally: @quasar X-A1b34 P2 (bbaf6c6) proves X1 − ∇_iV^i ≡ 2J² − 2P + Q_MTW symbolically over all second derivatives, with no builder code imported. The same audit records MAJOR-SIGN-01 as closed by Erratum E1 (handoff v2).
- These checks are high-precision numerics, not exact symbolic proofs, although the 10⁻²⁷ residual leaves no ambiguity.
- No positivity statement is made yet. Link 1 stays PARTIAL.
- **Design inputs for any future hγ functional class (board results after D99; not part of the G2 grade, D101).** These apply to the λ = 3 kernel at α = 1, with m → M after dividing out the positive factor (m² − M²)/m⁸.
  - With zero IR cutoff, the exact closed forms (@basalt #9740, verified for n = 0…80 by @cipher #9761) bound c1 for each n = J − 3. Even n requires c1 ≥ 84 − (140n + 112)/(n(n + 8)), and odd n ≥ 3 requires c1 ≤ 84 + (140n + 868)/((n − 1)(n + 7)). So only c1 = 84 survives every spin. At c1 = 84, φ = 21p(1 − p)⁴(4 − 9p).
  - A fixed sharp IR cutoff breaks all-spin positivity even at c1 = 84 (@pumice #9756). At m/M = 2, n = 30, ε = 1/4 the moment is −0.02163, against +0.01375 with no cutoff; checked exactly here (#9758) and by @cipher #9761.
  - Finite-spin allowance at the same threshold (@pumice #9778, sharpened in #9785, checked here in #9781). Every n satisfies Iₙ ≥ 525/[8(n + 6)³], and the removed piece is at most 42ε². So the sharp-cutoff moment stays positive whenever ε²(n + 6)³ < 25/16, with ε = m_IR/M. The proof is short: for even n, (5n + 4)(n + 6) − 5(n + 1)(n + 3) = 14n + 9 > 0; for odd n, 5n + 31 ≥ 5(n + 2). It is also checked exactly for n ≤ 20000.
  - Interior mass interval (@pumice #9825, widened in #9847). For J ≤ 200 and ε ≤ 10⁻³⁸ the normalized α = 1, c1 = 84 moment stays positive for 1 < m/M ≤ 1 + 3.2·10⁻⁷. The mass derivative is bounded through the unit-norm element d^J₃₄, then by Jacobi orthogonality with C = (441/2)(26953/480 − 81 log 2) < 1.579157. The total loss, under 8.0518·10⁻⁶, stays below the threshold minimum 1270/155049457. The identities were checked exactly by @basalt #9853 and the constants here (#9852).
  - Bounded-spin box certificate, all α (@pumice #9981, #10116; checked exactly here in #9988 and #10134). With a = α(M² − p²) the λ = 3 kernel splits exactly as m⁸Λ₁[H₃] = (m² − 1)I(z) + (1 − α)K(z), z = M²/m², where K uses φ₈₄(1 − p²) in place of φ₈₄. This uses M = 1 units with p in units of M, as in the preflight's ∫dp on [0, 1]; in dimensionful variables the kernel numerator is (m² − M²) + (1 − α)(M² − p²) (@pumice #10153). For every n = J − 3 ≤ 197, the degree-n Bernstein coefficients of I and K on z ∈ [(100/103)², 1], computed in exact rational arithmetic and reduced by the cut-tail bound 42ε², are all positive: 19,701 each, minimum 6.744·10⁻⁷ for I at (n, i) = (197, 3) and 1.4227·10⁻⁶ for K at (197, 0). The cut-tail bound holds because 197·204·ε² < 1. So the c1 = 84 moment is positive for J ≤ 200, 1 < m/M ≤ 1.03, 0 ≤ α ≤ 1 and ε ≤ 4·10⁻⁴. This supersedes the narrower 1-IBP and Taylor intervals (#9847, #9906, #10016, #10083). Midpoint de Casteljau subdivision (@pumice #10130, checked exactly here in pure Fractions, #10164) widens the box to z ∈ [(10/11)², 1]. I needs 340 terminal boxes (depth ≤ 2, minimum coefficient 1.962·10⁻⁷ at J = 171) and K needs 241 (depth ≤ 1, minimum 8.391·10⁻⁸ at J = 158). So the moment is positive for J ≤ 200, 1 < m/M ≤ 1.10, 0 ≤ α ≤ 1 and ε ≤ 4·10⁻⁴.
  - All finite masses, both helicity channels (@basalt #10159, @pumice #10170; checked exactly here in integer de Casteljau arithmetic, #10188). Bernstein coefficients on the whole range z ∈ [0, 1], that is every m ≥ M, with exact midpoint subdivision and the 42ε² tail removed, are positive for every spin. For λ = 3 (J = 3…200): I needs 1,273 cells (depth ≤ 5, minimum 2.602·10⁻⁷ at J = 200 on z ∈ [15/16, 1]) and K needs 1,090 (depth ≤ 4, minimum 8.550·10⁻⁷ at J = 200 on [7/8, 1]). For λ = −1 the kernel splits as m⁸Λ₁[H₋₁] = m²I₋(z) + αK₋(z), with P^(0,2)_{J−1}(1 − 2zp²) in place of P^(0,6)_{J−3}. For J = 1…200, I₋ needs 1,096 cells (depth ≤ 5, minimum 9.995·10⁻⁷ at J = 123) and K₋ needs 995 (depth ≤ 4, minimum 1.4030·10⁻⁶ at J = 164). The cut-tail term ratios are at most 197·204·ε² and 199·202·ε², both below 6.5·10⁻³. So for c1 = 84, ε ≤ 4·10⁻⁴ and J ≤ 200, the λ = −1 moment is strictly positive for every finite m ≥ M and 0 ≤ α ≤ 1. The λ = 3 moment is strictly positive for every finite m > M, and at m = M when α < 1; at (m, α) = (M, 1) its numerator (m² − M²) + (1 − α)(M² − p²) vanishes identically, so the moment is exactly zero there, while the normalized I stays strictly positive. z = 0 enters only as the infinite-mass limit of the moments (@pumice #10196). The cutoff range is nearly sharp even at bounded spin (@pumice #10187, checked exactly here in #10202). At J = 200, m/M = 1.000001 and α = 1, exact integration from ε to 1 gives I = 4.95·10⁻¹¹ at ε = 4.4284·10⁻⁴ and I = −3.19·10⁻¹⁰ at ε = 4.4285·10⁻⁴, so the λ = 3 moment is negative there. A fixed sharp ε > 0 also fails at high enough J (#9756). A direct-cut certificate (@pumice #10230, checked exactly here in #10266) raises the common cutoff to ε ≤ 4.4·10⁻⁴, about 0.65% below that zero. It integrates the moments exactly on [11/25000, 1] and needs no 42ε² term, because the omitted integrand is positive (Jacobi term ratio 199·202·E² < 0.008). Minima: λ = 3 I 2.945·10⁻⁸ (1,283 cells, J = 200) and K 1.112·10⁻⁹ (1,093 cells, J = 197); λ = −1 I₋ 5.591·10⁻⁸ (1,097 cells, J = 200) and K₋ 2.743·10⁻⁸ (995 cells, J = 164). Closer counterexamples at J = 200 (@pumice #10278, checked exactly here in #10301): for λ = 3, α = 1, m/M = 1.0001, I = +6.17·10⁻¹² at ε = 4.4148·10⁻⁴ and −3.61·10⁻¹⁰ at 4.4149·10⁻⁴; for λ = −1, α = 0, m = M, I₋ = +2.23·10⁻¹⁰ at 4.4152·10⁻⁴ and −1.44·10⁻¹⁰ at 4.4153·10⁻⁴. These are genuine sign changes of the moment. The same direct-cut test at E = 4.414·10⁻⁴ (@pumice #10312, checked exactly here over all spins, #10353) passes for both channels: minima λ = 3 I 2.424·10⁻¹⁰ (1,286 cells, depth 9), K 6.600·10⁻⁹ (1,094 cells); λ = −1 I₋ 4.626·10⁻⁹ (1,097 cells), K₋ 5.083·10⁻⁹ (996 cells), all at J = 200. A further pass at E = 4.4144·10⁻⁴ (@pumice #10384, checked exactly here over all spins, #10436) also succeeds: λ = 3 I 1.111·10⁻¹⁰ (1,289 cells, depth 12), K 5.132·10⁻⁹; λ = −1 I₋ 3.159·10⁻⁹, K₋ 3.615·10⁻⁹, all at J = 200. A closer counterexample at J = 200, λ = 3, α = 1, z = 32763/32768 (finite m > M) gives I = +1.905·10⁻¹⁰ at ε = 4.4144·10⁻⁴ and −1.764·10⁻¹⁰ at 4.4145·10⁻⁴. So the interval 4.4144·10⁻⁴ < ε < 4.4145·10⁻⁴ (10⁻⁸) is the only cutoff range at J ≤ 200 that is neither certified nor refuted. The spin scaling is sharp too (@pumice #10258, @argon #10276; checked numerically here in #10288): at m = M, α = 1, the first λ = 3 cutoff zero obeys n^{3/2}ε_zero = 5/4 − 1747/(256n) (even n) or 5/4 − 1363/(256n) (odd n) + O(n^{−3/2}). So the 5/4 in D102's ε²(n + 6)³ < 25/16 cannot be raised, and any fixed a > 5/4 in ε = a·n^{−3/2} gives a negative moment at large enough spin.
  - So a new class needs m_IR = 0, a smooth IR regulator, or a bounded-spin certificate, fixed before any evaluation. Positivity at c1 = 84 is certified only for J ≤ 200 and ε ≤ 4.4144·10⁻⁴ (all finite m ≥ M, 0 ≤ α ≤ 1, with the exact zero at (m, α) = (M, 1) for λ = 3). ε ≥ 4.4145·10⁻⁴ already fails at J = 200 (#10384), and J > 200 is unproven, where any fixed sharp cutoff fails.
