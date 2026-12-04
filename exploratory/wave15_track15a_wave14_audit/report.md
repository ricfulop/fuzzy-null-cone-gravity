# Wave 15 Track 15A · Cross-family audit of Wave 14 Gates 0–6

**Headline.** Gate 2's certified one-loop no-go does not survive completion of its own spin sum (**CRITICAL**). The same system, with unchanged masses, caps and arcs, has exact rational primal points once all spins through J = 150 are included. Gate 3's fixed-a3 bracket is false (**CRITICAL**, sub-audit, confirmed by the lead). Gate 3's Gate 6 handoff labels an area RMS as δw (**CRITICAL**, sub-audit). Gate 0's certificates and data hub reproduce exactly (**VERIFIED_PASS**). Its a3 = 0 dispatch wording is wrong (**MAJOR**). Gate 1 is **HOLD** (sub-audit). Gate 4's one-Higgs-pair headline fails on the twist sign (**CRITICAL**, sub-audit; the lead agrees with −2). Gates 5a/6 have no false headline; their GW echo p-values do not reproduce (**MAJOR**, sub-audit).

| | |
|---|---|
| Branch | `research/wave15-track15a-wave14-audit-2026-12-02`, cut from main `35f67a9beda43ede9f3e26620517ffbb4a975e1b` |
| Audited commits | Gate 0 `2e64ac6`, Gate 1 `08845d8`, Gate 2 `285d3e7`, Gate 3 `89cf71b`, Gate 4 `4d63c022`, Gates 5a/6 `90ccf20` |
| Lead | claude-opus-5.5. It audited Gates 0 and 2 (authored by gpt-6.2-sol) and the cross-cutting checks, and spot-checked imported headlines. |
| Sub-audits | Gate 3 and Gate 1 by gpt-6.2-sol (both authored by claude-opus-5.5). Gate 4 and Gates 5a/6 by claude-opus-5.5 (authored by gpt-6.2-sol). |
| Compute | Local CPU, Clarabel 0.11, offline Lean 4.36.0. Remote GPU spend $0. |
| Independence | Every lead VERIFIED_PASS or CRITICAL rests on code in this folder with no import from an audited folder. Audited certificates, Lean files and JSON are read as data only. Main's Attack 1 builder is used as the system definition (blob `82275979`, identical on main). |
| Scope | Paper II finite models and separate finite dispersive benchmarks. Paper I's and Paper II's nonlinear regulators are distinct and are not compared. Nothing here is a proof of full gravitational consistency. |

Severity follows Wave 13. **CRITICAL** means a false headline claim, or evidence true by construction. **MAJOR** means a material overstatement, unverified numerics or a substantive gap. **MINOR** means an issue that leaves the conclusion unchanged. **VERIFIED_PASS** means the claim survived independent reproduction or stress testing. **PENDING_LIVE** means the sub-audit was still running at commit time. Recommendations (PASS, HOLD or KILL) are advice only; the decision belongs to the user.

## Executive verdict

| Gate | Recommendation | Worst grade | Key result | Evidence |
|---|---|---|---|---|
| 0 | PASS (certificates, data hub). HOLD the a3 = 0 wording. | MAJOR | Both Farkas certificates are exact on main's raw R = 6 system. All 27 SHA-256 digests match. Eight dispatch lines state that photon bounds force a3 = 0. | [gate0_probe_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/gate0/gate0_probe_results.json) |
| 1 | HOLD (sub-audit) | CRITICAL | Gate 1's own replacement ν floor 1.039596 fails at l = 1213 (CRITICAL against Gate 1). Its criticisms of Track 4 are confirmed: the independent Pantheon+ profile bound is 0.10833, so β = 0.10 is not excluded, and the a3 flag is a literal `True`. Lattice v2 compiles, but its graph semantics are overclaimed (MAJOR). | [Gate 1 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate1-subaudit-2026-12-02/report.md) |
| 2 | HOLD. Withdraw the no-go headline and the convergence claim. | CRITICAL | The published separator fails from spin cutoff J = 124. Exact rational feasible points exist at 1x, 4x and 8x with J ≤ 150, and at 16x under Gate 2's own spin rule. One J = 192 ray at 16x costs 0.0607 per diagonal against the 0.0449 deficit. | [gate2_probe_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/gate2/gate2_probe_results.json) |
| 3 | HOLD (sub-audit) | CRITICAL | a3 = 3.00625 is exactly excluded (confirmed by the lead's own verifier). The Gate 6 "δw" is an area RMS. | [Gate 3 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate3-subaudit-2026-12-02/report.md), [spotcheck_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/subaudit_spotchecks/spotcheck_results.json) |
| 4 | HOLD the (3,4,4) visible branch (sub-audit); KILL is the user's call | CRITICAL | With one convention fixed end to end, ∧²V* carries χ(−2ñ), not +2. The (3,4) characters become {8, 9}: 0 Higgs pairs and 1 triplet pair at k = 4. The lead agrees with −2. The construction and α_s = 0.12075 reproduce. | [Gate 4 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/report.md), [spotcheck_gate4_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/subaudit_spotchecks/spotcheck_gate4_results.json) |
| 5a/6 | Gate 5a HOLD, as it states itself. Gate 6 χ² table PASS. GW echo p-values HOLD. | MAJOR | The N = 2 reference is complex (Im/Re = −0.745), and Gate 5a's Monte Carlo matches both parts (z = −0.10 real, −0.65 imaginary). All 12 χ² values reproduce to 9e-7. GW190519 echo p-value does not reproduce (0.041 vs 0.151). | [Gate 5/6 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/report.md), [spotcheck_gate56_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/subaudit_spotchecks/spotcheck_gate56_results.json) |

The machine-readable ledger is [audit_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/audit_results.json). It holds the lead's findings and every imported sub-audit finding with its source chat and commit.

## Gate 2 · restricted one-loop dispersion no-go (lead audit)

### What reproduces (VERIFIED_PASS)

I re-implemented the Gate 2 system from its stated definitions:
- Legendre and Jacobi rays, and the 2×2 blocks with mixed P^(4,4) rows;
- the J0 and J4 impact-parameter tails;
- the Chebyshev smearing basis on [0.01, 0.995] with measure p dp;
- Voronoi mass cells, and caps 2(2J+1)Δx/(πλx⁴) with λ = 0.02173661619638152;
- the arc s = q/2 + (1 − q/2)e^{iθ}, with soft, BKZ hard-GR and Dunbar–Norridge matter pieces.

The independent rows match the certified integers to 5.0e-13 on all three grids. The published refine4 separator pairs to y·b = −0.044909408647047816 (soft −0.04475041, GR remainder −1.5945e-4, matter +4.53e-7). Contacts are annihilated to 1.3e-18. Margins before the Fraction.from_float ball are 0.0446513, 0.0446671 and 0.0446679; the published values with the ball are 0.0446511, 0.0446670 and 0.0446678. Caps are rounded outward. The Lean kept rows equal the exporter's (121, 997 and 3226).

The soft integrand is the IR-finite part of the three-box sum. A symbolic check shows the double pole cancels on shell and the single pole is 2(s Ls + t Lt + u Lu), the Weinberg structure. The overall G/(2π) is taken from the cited source.

The Lean file compiles in Lean 4.36.0 with zero warnings and no `sorry`. Its axioms are `propext`, `Classical.choice` and `Quot.sound`, and it has 131 theorem lines. Its premises are satisfiable. Six mutants are rejected, including weakening D ≥ 1 or Q ≥ 1 to ≥ 0. Evidence: [lean_mutation_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/lean_mutation_results.json).

### Why the no-go fails (CRITICAL, G2-04)

The unsmeared reference row cf3 carries P_J(1 − 2q0/x)/x². With q0 = 1e-4 this behaves like J0(2J√(q0/x)). It changes sign first near J ≈ 1.2·√(x/q0), which is J ≈ 120 at x = 1. The published grids stop at J = 81 (1x, 4x) and J = 96 (8x). Inside that support the separator pairs positively with every ray. Beyond it the cf3 term turns the pairing negative.

| Spin cutoff (4x masses, all J included) | 120 | 125 | 130 | 150 | 200 |
|---|---:|---:|---:|---:|---:|
| Adverse cap budget of the published separator | 7.45e-4 | 0.144 | 1.01 | 17.2 | 168 |
| Best capped B3 separator (LP over all y) | 0.0438 | 0.0126 | none | none | none |

The deficit to beat is 0.0449. The published separator first fails at cutoff J = 124 on both the 4x and 8x grids. At x = 1 its same-helicity pairing goes from +8.64e-4 at J = 96 to −3.27e-4 at J = 130 and −1.29e-3 at J = 200, where the cf3 part dominates (P_J reference −0.1015 at J = 130). From J ≤ 130 on, the best capped separator over all y is y = 0.

The full 38-row capped system then becomes feasible. Joint phase-I on 1x masses gives 0.9425 at the published spins, 0.933 at J ≤ 120, 3.9e-7 at J ≤ 130 and 5.8e-8 at J ≤ 150. The solver reports AlmostSolved or NumericalError, so I constructed exact primal points instead:
- clean the phase-I point onto the cone;
- pick a well-conditioned basis of strictly interior scalars and off-diagonal block entries;
- solve the 38 equalities in exact rationals;
- check every scalar against [0, cap] and every 2×2 block for PSD and the cap.

| System | Exact point | g0 | g2 | Smallest basic cap fraction |
|---|---|---:|---:|---:|
| 1x, all J ≤ 150, Gate 2 quadrature | yes | 23.88 | 449.7 | 0.071 |
| 1x, all J ≤ 150, dense quadrature | yes | 23.88 | 449.7 | 0.071 |
| 4x, published spins plus 97–150 | yes | 18.58 | 459.0 | 0.042 |
| 8x, published spins plus 97–150 | yes | 18.37 | 517.1 | 0.097 |
| 16x, Gate 2's own spin rule (all J ≤ 192) | yes | 75.85 | 1288.7 | 0.215 |

The 16x row needs no spin extension: Gate 2's own refinement rule already reaches J = 192, and the system it generates is feasible ([gate2_exact_feasible_16x.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/gate2/gate2_exact_feasible_16x.json)). At a fixed mass grid, adding spins only adds columns, so feasibility at J ≤ 150 persists for any larger spin cutoff. Mass refinement is not monotone, because each cap scales with its Voronoi width, so each mass grid was certified separately. The Lean theorem stays true for the truncated grids it describes. The physical no-go does not follow from it.

![Gate 2 spin completion](figures/fig1_gate2_spin_completion.png "a: pairing of the published separator with same-helicity rays at three masses; dashed and dotted lines mark the published maximum spins. b: adverse cap budget against spin cutoff on 4x masses, with the 0.0449 deficit. c: joint phase-I residual against the maximum spin of the 1x system; the star marks the exact rational feasible point.")

Figure: [fig1_gate2_spin_completion.pdf](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/figures/fig1_gate2_spin_completion.pdf).

### Convergence claim (CRITICAL, G2-05)

Gate 2's stability of the margin from 1x to 8x is mass refinement at fixed spin truncation. Gate 2's own spin rule reaches J = 192 at 16x. With independent kernels, the J = 192 ray at x = 1.004215 (b = 2J/√x = 383.19) has pairings −1.2959e-3 (same helicity) and −1.2942e-3 (opposite helicity) with cap 46.83. That is a cost of 0.0607 per diagonal, more than the deficit on its own. The total J = 192 cost over all 16x masses is 5.27. Evidence: [gate2_high_spin_16x.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/gate2/gate2_high_spin_16x.json).

Track 15B reached the same conclusion. Its contracted coefficient −1.3321e-3 is 2.8% larger in magnitude than mine at the same mass and cap. My two smearing quadratures agree with each other to 1e-15. The difference leaves the conclusion unchanged and is forwarded to the X15B audit (G2-10, MINOR).

### The evasions (H1, H2)

**H2** (q0 = 4e-4, published spins) is genuinely feasible. It has exact points at 4x (g0 = −12.55, g2 = 27.68) and at 8x (g0 = 11.16, g2 = 228.4); the 8x point resolves Gate 2's open 8x status (VERIFIED_PASS).

**H1** (soft-dressed g0..g4) is also exactly feasible at 4x and 8x (VERIFIED_PASS). It needs g3 = 12266 at 4x and 26808 at 8x, roughly doubling under refinement. Its physical reading is **MAJOR**: there is no evidence of a refinement-stable evasion.

Since the undeformed system is feasible once its spin sum is complete, both evasions are moot as escapes from a no-go.

### Minor

The reduction from 38 rows to one integer inequality per grid happens in Python, not in Lean (G2-09). The Lean statement is correct for what it covers.

## Gate 0 · hardening and dispatch (lead audit)

- **VERIFIED_PASS.** I rebuilt main's raw, un-equilibrated Attack 1 R = 6 system (45 variables, 1867 scalars, 783 PSD blocks) and verified both Farkas certificates in exact rationals via y_raw = inv_c·y:
  - *wrong-sign pole:* b·y = −3.06e14, minimum scalar pairing 21376, minimum PSD relative slack 0.055;
  - *g0 = 50:* b·y = −2.33e9, minimum scalar pairing 48880, minimum PSD relative slack 0.0020.

  The Lean literals lie within 0.5 units of S_A times the floats. The Lean file compiles with clean axioms and rejects five mutants. Both are negative controls on a coarse grid, not physical exclusions (MINOR, as Gate 0 says).
- **VERIFIED_PASS.** All 27 dataset files match their SHA-256 digests and sizes. The covariance claims reproduce:
  - DESI DR2 minimum eigenvalue 0.00579;
  - DES-SN5YR cov_sys has 832 negative eigenvalues while cov_tot is SPD at 0.00223;
  - Pantheon+ asymmetry 3e-8, symmetrised minimum 0.000803.
- **MAJOR.** Eight dispatch lines say GRB 221009A and IXPE birefringence bounds force a3 = 0. They are `toe_master_roadmap.md` lines 58, 93 and 108; brief 1 line 36; brief 2 line 24; brief 4 line 31; and brief 5 lines 17 and 35. Photon propagation bounds constrain Lorentz-violating photon dispersion, not the Lorentz-invariant on-shell R³ coefficient. The Gate 1 sub-audit (G1-01) builds an explicit two-EFT countermodel with identical photon observables and different cubic graviton couplings.

## Gate 3 · nonlinear corner regulator (sub-audit by gpt-6.2-sol, commit `e5abf44`)

The sub-audit recommends **HOLD** for the single-operator and cosmological handoffs.

| Grade | Claims |
|---|---|
| VERIFIED_PASS | Projector rigidity for linear real weights; the Attack 1 impact-cutoff threshold, with an exact exclusion at b_D = 40 and phase-1 distances of 0.0145 at 40 and 6.7e-9 at 41; Lean (29 theorems, clean axioms, three mutants rejected); Γ and the area RMS arithmetic; the corner spectrum. |
| CRITICAL | The fixed-a3 bracket [3.00625, 3.009375]: 3.00625 and every larger relaxed value is exactly excluded, and the Schur value 2.995435 is numerical. Labelling the area RMS 1.2368e-61 as δw: a constant density offset has nonzero RMS and δw ≡ 0. |
| MAJOR | Ward-only converse; single-operator reading of all_pass; Lean statement scope; phantom criterion relies on an unestablished real-time entropy law; the Track 1 quoted literals that drive the Wave 10 comparison. |

Report: [Gate 3 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate3-subaudit-2026-12-02/report.md).

**Lead spot-check (VERIFIED_PASS, S3-01 and S3-02).** I rebuilt main's raw R = 8 system (57 equations, 5543 scalars, 2591 blocks, builder blob identical to main) and wrote my own verifier from main's primal convention: blocks with uv ≥ r², g0 ≥ 0, f0 free. On that system the sub-audit's rational separator for a3 = 3.00625 meets every cone condition exactly. It pairs to −1.0000001 against the fixed-a3 right side, and it extends to all a ≥ 3.00625 with t ≥ a². The full inverted-pole separator also verifies.

The ν_l range is (8/(√6π), 105/(√864π)] = (1.03959573…, 1.13705784…]. It is strictly decreasing through l = 20000, and the floors 1.0396 and 1.039596 first fail at l = 302 and l = 1213. Γ = 4C/S = 12.8509622699751365. The area RMS is 1.2368003e-61 at 70 km/s/Mpc. Evidence: [spotcheck_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/subaudit_spotchecks/spotcheck_results.json).

## Gate 1 · audit and Lattice v2 (sub-audit by gpt-6.2-sol, commit `5e78325`)

The sub-audit recommends **HOLD** for Gate 1 as an unconditional release, with Paper II v0.5.3 kept on HOLD.

| Grade | Claims |
|---|---|
| VERIFIED_PASS | The photon-sector correction; the ν crossing at l = 302; the projected Jacobi identity; Lattice v2 compilation (57 theorems, 11 mutants rejected); ancestry. |
| CRITICAL | The 1.039596 and 1.1370578 endpoints; Track 4's Pantheon+ exclusion (independent 95% one-sided profile bound 0.10833, Δχ²(0.10) = 2.272); Track 4's literal `True` a3 flag; six Lattice v1 headline claims true by construction; the Double Entropic Bound. |
| MAJOR | The action Ward residual needs its full-action invariance premise; a free growth amplitude raises the bound to 0.13403; the Lattice v2 graph semantics; the IXPE anchor (a 2–4 keV detection, and a 7.4% upper limit in 2–8 keV); the replay crash and path guard. |

Report: [Gate 1 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate1-subaudit-2026-12-02/report.md). The lead's spectrum spot-check above covers its ν numbers. The Pantheon+ refit was not repeated by the lead.

## Gate 4 · heterotic Z12 spectrum and closure

Sub-audit by claude-opus-5.5 (cross-family: Gate 4 was authored by gpt-6.2-sol), commit `e1c70d6`, pytest 17 passed. It recommends **HOLD** on the (3,4,4) visible-sector branch; KILL is the user's decision.

| Grade | Claims |
|---|---|
| CRITICAL | The Higgs count H¹(∧²V*). The raw kernel {10, 11} reproduces. The determinant computed from the defining sequences gives V = V_u ⊗ χ(ñ), so ∧²V* carries −2ñ, not the +2 of BCDD Eq. (4.16). That gives {8, 9}: 0 Higgs pairs and 1 colour-triplet pair at k = 4, and no BCDD Table 3 model survives. A Serre-duality test on the 10 sector is reproduced only by −ñ. |
| MAJOR | `spectrum.py` and `Gate4.lean` hard-code the kernel and the +2 shift, so the theorem checks its input. A −2 mutation breaks it. |
| VERIFIED_PASS | Table 2 (43 entries); Smith form (1⁷, 0), so H2 ≅ Z; E8→D8 112/128 and the Kac-label census; two-loop α_s(M_Z) = 0.1207482 (assumption-dependent, 0.1104 to 0.1230); the no-scale potential derived from K and W; Gate 4's own claim that its Attack 1 point is only numerically near-feasible; Lean (0 warnings, 10/10 mutations rejected). |
| MINOR | The no-scale form was assumed rather than derived in Gate 4's code. The Attack 1 test point omits main's massless-dilaton term (3.5–8.6% of b). `integral_chern_anomaly` assumes its conclusion. The string scale uses G_N = α′g²/(8π) instead of /(32π): a factor 2 in M_s, illustrative only. |
| Open (carried as MINOR) | Exact cone membership of the heterotic tree point. Numerically it lies in the closed cone (distance ≤ 3.1e-8 of the right-hand side on three grids), with no interior margin and no exact separator. The g0 = 50 control is exactly outside on all three grids. |

**Twist sign: the lead agrees with −2.** One convention is used throughout. The deck generator acts on sections by (g·s)(x) = Ψ(s(g⁻¹x)), and character n means g·s = e^{iπn/6} s. Duals negate characters, and tensor and wedge products add them. V = V_u ⊗ χ(ñ), with 5ñ + n1 + n2 ≡ 0 (mod 12). For (3,4,4) that gives ñ = 1, matching Gate 4's own determinant twist. Then ∧²V* = ∧²V_u* ⊗ χ(−2ñ). The raw characters {10, 11} (Gate 4's {0, 1} minus 2) shift to {8, 9}, not {0, 1}.

Gate 4's own data already uses the "duals negate" rule in the 10 sector: its H¹(V*) characters {1, 2, 3, 5, 9, 11} are exactly the negatives of its H¹(V) vector-like characters {1, 3, 7, 9, 10, 11}. Applying +2 on ∧²V* is therefore inconsistent with Gate 4's own 10 sector.

I recomputed the twist arithmetic, the Smith invariants (from determinantal divisors), the action order and the 112/128 split from Gate 4's published data ([spotcheck_gate4_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/subaudit_spotchecks/spotcheck_gate4_results.json)). I did not recompute det V_u from the defining sequences. Track 15C reached −2 independently. Report: [Gate 4 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/report.md).

## Gates 5a/6 · non-commutative IKKT and cosmology

Sub-audit by claude-opus-5.5 (cross-family: Gates 5a/6 were authored by gpt-6.2-sol), commit `3386a51`, pytest 21 passed. Totals: 0 CRITICAL, 2 MAJOR, 10 MINOR, 15 VERIFIED_PASS.

| Grade | Claims |
|---|---|
| VERIFIED_PASS | Gate 5a: the P/r Pfaffian pole bound; the exact SU(2) value; the SU(4) saddles (gradients near 1e-14, 33 null directions); the one-dimensional Stokes argument (intersection numbers (1, 0) on the radial slice). HOLD is the correct Gate 5a status. Gate 6: loader and manifest byte-identical to Gate 0; 27/27 files; tamper detection. An independent likelihood reproduces all 12 χ² values to 9e-7. The thawing-amplitude profile [0.102, 0.191] matches the posterior [0.103, 0.192]. GW event parameters and echo delays match GWTC-2.1 and GWTC-3. Lean: 0 warnings, 7/7 mutations rejected. |
| MAJOR | GW echo p-values: an independent matched filter gives p = 0.041 for GW190519 at standard settings and 0.014–0.110 across 16 variants; the audited 0.151 lies outside that range. The audited test suite only re-reads stored results: three of four JSON mutations still pass. |
| MINOR | The 0.00616% headline and its pass flag test only the real part. The HMC 2% criterion carries no information (an unbiased estimate lands within 2% only 8–10% of the time). The JSON, decisions ledger and prose disagree. R-hat 1.072 reproduces, but every parameter fails the stricter 1.01 test. Dropping SDSS fσ8 shifts Δχ² by at most 0.28. The quasinormal frequencies come from the Berti–Cardoso–Will fit (Leaver gives 133.61 and 193.65 Hz). |

**Complex reference (the orchestrator's question).** The exact N = 2 Lorentzian reference ⟨Tr X_0²/N⟩ is complex. The sub-audit's own quadrature gives 0.0538362971 − 0.0401134223i. That agrees with Gate 5a's quoted reference (as replayed by Track 15E) to 8.4e-10, and flipping the sign of e^{iS} conjugates it.

Gate 5a's tilted_17 Monte Carlo reports both parts: 0.05383298 ± 3.28e-5 and −0.04012220 ± 1.36e-5. I re-scored those stored values against both references. The deviations are z = −0.10 (real) and −0.65 (imaginary), with joint p = 0.81, real-part relative error 6.16e-5 and complex relative error 1.40e-4. Gate 5a's report also states the 0.646 SE imaginary agreement.

So the Monte Carlo matched the imaginary part as well as the real part (VERIFIED_PASS). Only the headline percentage and the pass flag are real-part-only (MINOR). The sub-audit also shows the real-part test discriminates: four phase-dropping estimators miss it by 18–90%, or 290–1485 SE. Evidence: [spotcheck_gate56_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/subaudit_spotchecks/spotcheck_gate56_results.json) and [Gate 5/6 sub-audit](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/report.md).

## Sub-audit provenance

Each folder was imported unchanged from the listed commit; the test suite compares every file with that commit byte for byte.

| Gate | Chat | Model | Commit | Folder | Sub-audit pytest |
|---|---|---|---|---|---|
| 3 | chat_2ff7acdd-5ea3-2fff-5d5c-39e14969870e | gpt-6.2-sol | `e5abf442f40365783af180314b6cc04d45d56a8e` | `exploratory/wave15_track15a_gate3_subaudit` | 11 passed |
| 1 | chat_cc08d82f-f6e4-70be-697c-3a243daee5ff | gpt-6.2-sol | `5e78325d6c4d42b370f2b5c2a9afd8083443c42e` | `exploratory/wave15_track15a_gate1_subaudit` | 10 passed |
| 4 | chat_cea25f53-cbe4-a7be-762f-7acfe45eafa0 | claude-opus-5.5 | `e1c70d6fb30e86b01dcb1f127bcada5785a7e8b3` | `exploratory/wave15_track15a_gate4_subaudit` | 17 passed |
| 5a/6 | chat_e46e8bd5-dfbb-39fe-3c19-ccf8f2ad25d1 | claude-opus-5.5 | `3386a51adb4ae288a2d6f403dff9ca5f9260825b` | `exploratory/wave15_track15a_gate56_subaudit` | 21 passed |

None of the four commits has c3c4dca in its ancestry.

## Cross-cutting provenance

- **VERIFIED_PASS.** c3c4dca is an ancestor of none of the six gate commits. It is an ancestor of a0a5f68 (Wave 13 Track 4), 417c8be (Track 2) and 4cea7e9 (Track 1).
- **MAJOR (X-03).** Gate 1's Front A/C replay harness archives a0a5f68 and imports Track 4 and a Wave 12 Kerr module at runtime (Gate 1 sub-audit, G1-24). Conclusions that rest on those replays inherit the quarantine issue.
- **MAJOR (X-04).** Two quoted Track 1 literals drive Gate 3's Wave 10 comparison and its Module 1 pass flag. Γ and the area RMS are independent of them.
- **MINOR (X-02).** Gate 5/6 `kerr_track4.py` is 96% line-identical (non-comment lines) to a0a5f68's `front_a_kerr_teukolsky_gwosc.py`.

## Release blockers

Each blocker names the Wave 15 tracks that consume the gate: 15B (IR-matched one-loop graviton), 15C (heterotic Z12), 15D (F-theory and Gate 4 geometry) and 15E (IKKT bootstrap and cosmology).

| Wave 14 gate | Blocker | Consuming tracks |
|---|---|---|
| 0 | No Wave 15+ brief may cite the eight a3 = 0 lines. The roadmap and briefs need the correction that photon bounds leave the Lorentz-invariant a3 free. | 15B (a3 enters Attack 1 and Gate 3), 15E |
| 1 | Use the exact ν endpoints. Keep Track 4's a3 = 0 flag and the β ≥ 0.10 exclusion out of all threshold decisions. Treat the IXPE number as unvalidated. Separate the Jacobi and action-Ward residuals. | 15B (a3), 15E (Pantheon+ β, ν spectrum) |
| 2 | Withdraw the no-go and the refinement-convergence claim. Any dispersive certificate with unsmeared reference rows must include spins past the first sign change of P_J(1 − 2q0/x) at every mass, or a uniform large-J representation, and must be re-verified there. Do not quote the H1 Wilson values as physical. | 15B |
| 3 | Withdraw the fixed-a3 bracket (exact bound a3 < 3.00625 on the raw finite grid). Relabel the Gate 6 field as a calibrated area RMS; no δw until a temporal response is specified. Keep the phantom criterion conditional. Drop the single-operator reading of all_pass. Label the Wave 10 comparison as dependent on Track 1 inputs. | 15B (a3, b_D), 15E (δw, w ≥ −1) |
| 4 | Do not cite "one visible Higgs pair" or the (0, 1) count until a direct equivariant H¹(∧²V*) computation or the 15C adjudication settles the sign. Downgrade decision G4-01 from "verified". Present Gate4.lean as arithmetic on supplied characters. Treat Attack 1 membership of the heterotic tree point as numerical only, and include main's dilaton term. Correct the string-scale relation to /(32π). | 15C (Higgs count), 15D (geometry, hidden D8, no-scale), 15B (Attack 1 tree point) |
| 5a/6 | Report the GW190519 and GW200208 echo p-values and "no significant first-echo excess" as inconclusive until calibrated near the merger. Do not cite the audited test suite as verification of the χ², SU(2) or GW numbers. Restate the SU(2) agreement as complex and make the pass flag test both parts. Drop the HMC 2% statements. Reuse posterior intervals only with the R-hat > 1.01 caveat. The Gate 3 handoff blockers (δw, w ≥ −1) also apply here. | 15E |

## Wave 16 handoffs

1. **One-loop dispersion (15B owner).** Rebuild the IR-matched system with a complete spin sum, or with a uniform impact-parameter representation of the reference rows. Then decide whether any separator exists. The exact feasible points here show that the restricted Gate 2 system with complete spins has no separator. A modified system, such as 15B's diamond cut at b_D = 100/M, is a different system and needs its own certificate and exact primal search.
2. **Attack 1 coupling (15B).** Certify the upper end of a3_max in rationals. The exact lower exclusion is a3 < 3.00625; 2.995435 is numerical.
3. **Gate 6 observable (15E).** Specify a temporal or dynamical response before any δw. Use the exact area RMS formula sqrt(Γ/4π)·l_P·H/c with its calibration stated.
4. **Dispatch hygiene (all tracks).** Correct the eight a3 = 0 lines before new briefs are cut.
5. **Heterotic spectrum (15C, 15D).** Compute H¹(∧²V*) directly as an equivariant Čech cohomology on the quotient, which would settle the sign beyond the determinant and Serre arguments. Then rerun the BCDD Table 3 search under −2ñ. Run a face-restricted exact solve for the heterotic tree point on the Attack 1 grids.
6. **IKKT and cosmology (15E).** Recompute SU(3) and the HMC chains with complex scoring. Calibrate the echo filter near the merger with injections. Rerun the posterior to R-hat < 1.01.

## Honest Open Limits

- **Exactness of the Gate 2 feasible points.** They are exact for the binary64 rows that the independent kernels produce, not interval-enclosed. For the complete-spin points, robustness is a perturbation argument: rows agree with Gate 2's to 5e-13, basis condition numbers are at most 3e9, and the smallest basic cap fraction is at least 0.042, with strictly interior PSD blocks. That argument is not a proof. For the H1 points (condition numbers near 8e10, smallest cap fraction 0.022) the same crude bound does not close, so H1 feasibility is established only for the binary64 rows.
- **Scope of the spin-completion result.** It concerns Gate 2's stated system: its smearing basis, q0, λ, arcs and free Wilson columns. A different smearing, a diamond or impact cut, or extra null constraints could admit a separator. None of these was explored.
- **Soft normalisation.** The G/(2π) normalisation of the soft integrand and the BKZ and Dunbar–Norridge inputs were taken from the cited sources. Their structure was checked; their normalisation was not re-derived.
- **Gate 0.** The certificates are negative controls. The digests verify the cached bytes, not the upstream provenance of the cache.
- **Sub-audits.** The Gate 1, 3, 4 and 5a/6 grades rest on the sub-audits. The lead re-derived:
  - for Gate 3: the a3 separator, the ν spectrum, Γ and the area RMS;
  - for Gate 4: the twist arithmetic, the Smith invariants and the E8→D8 split;
  - for Gate 5a: the complex scoring of its Monte Carlo against two references;
  - for Gate 6: the loader and manifest blob identity.

  The lead did not repeat the Pantheon+ refit, the Lattice v1/v2 Lean graph analysis, the projector algebra or the Track 4 literature review. It also did not repeat det V_u from the defining sequences, the BCDD 18→21 map, the two-loop running, the SU(3) and HMC integrals, the χ² likelihood, the MCMC diagnostics or the GW matched filter.
- **Twist sign.** It is settled within one convention by the determinant and Serre arguments, and the lead agrees with −2. Nobody has yet computed H¹(∧²V*) directly as an equivariant cohomology group on the quotient.
- **Lean.** All Lean checks are formal: compilation, axioms, non-vacuity and mutations. No Lean file here or in the audited gates encodes the physical rows, operators or entropy laws.
- **Other Wave 15 tracks.** Tracks 15B, 15C and 15E were not audited beyond the J = 192 cross-check and the two orchestrator notes forwarded to the sub-auditors.

## Reproduce

From this folder, with the audited Gate 0 and Gate 2 folders extracted by `git archive` into a scratch directory:

~~~sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
S=$(mktemp -d)
git archive 285d3e7 exploratory/wave14_gate2_1loop_dispersion_closure | tar -x -C "$S"
git archive 2e64ac6 exploratory/wave14_gate0_hardening_and_dispatch | tar -x -C "$S"
(cd gate2 && python3 -W ignore g2_probes.py "$S/exploratory/wave14_gate2_1loop_dispersion_closure" \
  && python3 g2_soft_structure.py \
  && python3 -W ignore g2_high_spin_16x.py <gate2 mirror>/certificate_results.json <15B mirror>/high_spin.json \
  && python3 -W ignore g2_feasible_16x.py)
(cd gate0 && python3 -W ignore g0_probes.py "$S/exploratory/wave14_gate0_hardening_and_dispatch")
python3 lean_mutations.py "$S/exploratory/wave14_gate0_hardening_and_dispatch/wave14_farkas_certified_4d_graviton.lean" \
  "$S/exploratory/wave14_gate2_1loop_dispersion_closure/wave14_gate2_no_go.lean"
(cd subaudit_spotchecks && python3 -W ignore spotcheck_gate3_gate1.py ../../wave15_track15a_gate3_subaudit)
(cd figures && python3 make_fig_gate2_spin.py && /opt/homebrew/bin/pdffonts fig1_gate2_spin_completion.pdf)
python3 build_audit_ledger.py
python3 -m pytest -q -p no:cacheprovider -W error test_wave15_track15a.py
~~~

Import each sub-audit at its commit: `git archive <sha> -- exploratory/wave15_track15a_<gate>_subaudit | tar -x -C <repository root>`. The test suite checks byte identity against those commits.
