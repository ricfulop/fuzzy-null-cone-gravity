# W48-XDESERT probe P1d: independent two-loop Pati-Salam rebuild (notes)

Module: `ps2l.py` (stdlib + numpy + scipy). It imports nothing from the W47 lane. I read the W47 files as text only (rge_core.py:456-597, pillar_c1.py:444-668, reproduce.py:117-133, results.json, report.md:53-64). Every coefficient used in the flow is computed by `ps2l.py` from explicit generator matrices and Yukawa matrices. W47 numbers appear only as hard-coded comparison references (`W47_RESULTS`, `W47_QUARTIC_CONSTANTS`, `W47_FAILURE_MODES`).

Scope: this is a limited RGE consistency check of a declared field content. It says nothing about the consistency of gravity.

## 1. Result in one paragraph

The rebuild ran all 7 spectra (`executed_all_7 = True`). For every spectrum, M_PS, M_U and alpha_U agree with W47 to at most 1.9e-5 relative, and lambda_H(M_PS^-) agrees to at most 2e-6 absolute. All 7 recomputed per-spectrum flags agree with W47 for all 7 spectra. Both C1b flags are False, as in W47, and no spectrum passes every criterion (`0/7`, as in report.md:53). A11 does not fire on any of its three conditions. Two W47-listed failure modes are not reproduced: the PS1 Delta_R Landau pole and the PS2a auxiliary-S non-perturbativity. Both come from W47's underived lambda_Delta gauge constants (Section 4). Each spectrum still has at least two other listed failure modes confirmed.

## 2. Gauge beta coefficients

### 2.1 Formulas (Machacek-Vaughn NPB 222 (1983) 83; Luo-Wang-Xiao hep-ph/0211440 Eq. 30)

The convention is beta_{g_i} = g_i^3/(16 pi^2) [ b_i + sum_j b_ij g_j^2/(16 pi^2) - (Yukawa trace)_i/(16 pi^2) ].

- b_i = -11/3 C2(G_i) + 2/3 sum_Weyl S2_i(F) + 1/6 sum_real S2_i(S).
- b_ij = -34/3 C2(G_i)^2 delta_ij + sum_Weyl [10/3 C2(G_i) S2_i delta_ij + 2 S2_i(F) C2_j(F)] + sum_real [1/3 C2(G_i) S2_i delta_ij + 2 S2_i(S) C2_j(S)].

Here S2_i is the index of the whole multiplet: the irrep index times the dimension of the other factors. A complex scalar counts as two real copies.

In code (`gauge_coefficients`), the indices and Casimirs are not tabulated. They come from explicit generators: generalised Gell-Mann matrices for SU(N), the symmetric square of SU(4) for the 10, the adjoint built from f_ABC for the 15, and spin-j matrices for SU(2). The resulting group invariants are:

| irrep | S2 | C2 | dim |
|---|---|---|---|
| SU(4) 4 | 1/2 | 15/8 | 4 |
| SU(4) 10 | 3 | 9/2 | 10 |
| SU(4) 15 | 4 | 4 | 15 |
| SU(2) 2 | 1/2 | 3/4 | 2 |
| SU(2) 3 | 2 | 2 | 3 |
| C2(G) | SU(4): 4, SU(2): 2, SU(3): 3 | | |

`selftest()` checks the same code on the SM content. It reproduces b = (41/10, -19/6, -7) and the textbook b_ij = ((199/50, 27/10, 44/5), (9/10, 35/6, 12), (11/10, 9/2, -26)) exactly.

Fermions are 3 x [F_L (4,2,1) + F_R^c (4bar,1,2)], which is 48 Weyl. The species weight is W = n_real + 3 x 48 + 12 x 21, the same rule as pillar_c1.py:533.

### 2.2 Per-spectrum coefficients (exact) vs W47

The ordering is (SU(4), SU(2)_L, SU(2)_R). In the "W47" column, "=" means the matrix equals results.json `b1_4_L_R` / `b2_4_L_R` to the 11 printed digits; the largest relative gap is 3.1e-11. W47 builds them in rge_core.py:464-486 from (Casimir, real-index) triples typed by hand at pillar_c1.py:449-523. That construction is correct, and the triples equal my computed invariants.

| Spectrum | n_real | W | b_i | b_ij | W47 |
|---|---:|---:|---|---|---|
| PS1_W46_10R_126C | 184 | 580 | (-7/3, 11/6, 17/2) | ((2435/6, 105/2, 249/2), (525/2, 425/6, 93/2), (1245/2, 93/2, 515/2)) | = |
| PS2a_min_PhiR_DelR | 64 | 460 | (-23/3, -19/6, 7/2) | ((643/6, 9/2, 153/2), (45/2, 35/6, 3/2), (765/2, 3/2, 385/2)) | = |
| PS2b_PhiC_DelR | 68 | 464 | (-23/3, -3, 11/3) | ((643/6, 9/2, 153/2), (45/2, 8, 3), (765/2, 3, 584/3)) | = |
| PS2c_PhiC_DelR_Sig15 | 83 | 479 | (-7, -3, 11/3) | ((289/2, 9/2, 153/2), (45/2, 8, 3), (765/2, 3, 584/3)) | = |
| PS2d_LR_PhiC_DelR_DelL | 128 | 524 | (-14/3, 11/3, 11/3) | ((1759/6, 153/2, 153/2), (765/2, 584/3, 3), (765/2, 3, 584/3)) | = |
| PS3_PhiR_ChiR | 20 | 416 | (-31/3, -19/6, -5/2) | ((-206/3, 9/2, 15/2), (45/2, 35/6, 3/2), (75/2, 3/2, 29/2)) | = |
| PS3b_PhiC_ChiR_Sig15 | 39 | 435 | (-29/3, -3, -7/3) | ((-94/3, 9/2, 15/2), (45/2, 8, 3), (75/2, 3, 50/3)) | = |

The y_F trace in the two-loop gauge beta is Tr[C2_p(F) Y Y^dagger]/d(G_p) = (4, 4, 4) y_F^2. This equals W47's rge_core.py:511, for both the real and the complex bidoublet. Selftest calibrates the trace on the SM top, which gives (2, 3/2) for (SU(3), SU(2)).

## 3. Yukawa and quartic sector: derivation

I use the field content W47 declares (rge_core.py:489-597):

- one third-family Yukawa y_F F_L Phi F_R^c;
- the bidoublet Phi as O(N_Phi), with N_Phi = 4 for a real and 8 for a complex bidoublet;
- the breaking multiplet as O(N_Delta), with N_Delta = 60 for Delta_R (10bar,1,3) and 16 for chi_R (4,1,2);
- the potential V = lPhi/4 (phi.phi)^2 + lDel/4 (chi.chi)^2 + lPD/4 (phi.phi)(chi.chi), whose normalisation is fixed by W47's tree matching lH = lPhi - lPD^2/(4 lDel) at pillar_c1.py:544.

Other multiplets ((15,2,2), (15,1,1), (10,3,1)) enter the gauge running only, as in W47.

Every coefficient is a projection of the general MV one-loop tensors, built in code:

- **Real generators.** Each complex rep is realified as the antisymmetric block [[-Im T, -Re T], [Re T, -Im T]]. The real bidoublet is the +1 eigenspace of Phi -> sigma2 Phi^* sigma2; the code checks that this subspace is invariant.
- **Yukawa matrices.** These are explicit symmetric 16 x 16 Weyl matrices Y^a, one per real component of Phi. The real bidoublet is normalised as (1/2)Tr dPhi^dag dPhi and the complex one as Tr dPhi^dag dPhi. With this choice, y_F = y_t at M_PS is the correct tree matching.
- **One-loop Yukawa beta.** beta(Y^a) = 1/2[Y2(F)^* Y^a + Y^a Y2(F)] + 2 Y^b Y^{a dag} Y^b + Y^b Y2(S)_ba - 3{C2(F), Y^a}. The projection residual onto the y_F direction is below 1e-15, so the single y_F is closed.
- **Quartic gauge term.** 3 A_abcd, with A = sum_AB [M_ab M_cd + 2 perms] and M = {t^A, t^B}. It is projected onto S_abcd = d_ab d_cd + 2 perms: beta_l = (3/2)(A.S)/(S.S), where A.S = 3 sum_AB [(Tr M)^2 + 2 Tr M^2]. The portal projection is 3 sum_AB Tr M1 Tr M2/(N1 N2).
- **Yukawa terms in the quartics.** Four legs times Y2(S), and the box -4 H_abcd projected onto S.
- **Pure-scalar one loop and two loop.** These come from the full tensors Lambda^2 and k Sym(lambda_abef lambda_cegh lambda_dfgh) + sum_legs gamma lambda, with gamma_ab = (1/12) lambda_acde lambda_bcde. The single weight k = -6 is fixed by the O(N) result -12(3N+14) lambda^3 and is N-independent: its spread over N = 1..4 is 0. Coefficients for N up to 60 come from an exact fit of the form alpha + beta N1 + gamma N2 + delta N1 N2 on N1, N2 in {1,2,3}. The fit residual is 6e-13, and the validation error at (4,1), (1,4) and (4,2) is 1e-12.

The calibration checks in `selftest()` all pass:

- SM top: y_t cubic 9/2, Y2(S) = 3, box 6, gauge traces 2 and 3/2.
- SM Higgs gauge term: 27/200 g1^4 + 9/20 g1^2 g2^2 + 9/8 g2^4.
- Two-doublet portal: 9/4 g^4.
- SM + real singlet two loop (N1 = 4, N2 = 1): -312, -5, -2 in lH; -204, -20, -8 in lS; -60, -72, -21/2, -36, -30 in lHS. These are the literature values that W47 itself uses at rge_core.py:291-292.
- Real bidoublet: y_F cubic = 8, which equals SM with y_t = y_b = y_tau = y_nu.

Loop order above M_PS:

- gauge: two loops;
- y_F: complete one loop;
- quartics: complete one loop plus two-loop pure-scalar terms.

The two-loop gauge-scalar and Yukawa-scalar quartic terms and the two-loop y_F are omitted. They do not enter the gauge root (M_PS, M_U agree with W47 to 1e-5) or the lambda_H flags, which come from the SM side.

SM side, below M_PS:

- **Gauge.** Two loops, with the coefficients computed from the SM field content and the MV Yukawa traces.
- **Yukawas.** y_t, y_b, y_tau at two loops in the Luo-Xiao (hep-ph/0207271) form.
- **Higgs quartic.** lambda_H at two loops in the Buttazzo et al. (1307.3536) gauge/top form, with b and tau added through the Luo-Xiao traces. The O(y_b^2) cross terms -42 lambda y_t^2 y_b^2 and -6 y_t^2 y_b^2 (y_t^2 + y_b^2), which W47 carries, are omitted. Their effect is below 1e-6 on lambda.
- **Inputs.** W47's recipe exactly: g1, g2 at M_Z from 127.95 / 0.23122 by running down from m_t, plus the Buttazzo fits at m_t. The +2 sigma flow uses m_t + 0.58 GeV with g1, g2 re-matched, as in W47 (pillar_c1.py:717, 585).

## 4. Yukawa and quartic coefficients: W48 vs W47

| term | W47 (where) | W48 | status |
|---|---|---|---|
| y_F one-loop cubic, real Phi | 8 (rge_core.py:514) | 8 | agrees |
| y_F one-loop cubic, complex Phi (single y_F) | 8 (rge_core.py:514) | **6** | defect D2 |
| lPhi Yukawa leg (4 Y2(S)), real / complex | 32 / 32 (rge_core.py:540) | 32 / **16** | defect D2 |
| lPhi Yukawa box, real / complex | 16 / 16 (rge_core.py:540) | 16 / 32/5 (O(8)-projected) | D2 |
| lPhi gauge a_L a_R, real Phi (exact SO(4) vector) | 3/4 (rge_core.py:541) | **9/4** | defect D1 |
| lPhi gauge a_L^2, a_R^2 | 9/8 (rge_core.py:541) | 9/8 | agrees |
| lPD gauge a_R^2, Delta_R (exact: 3 C2_R(Delta)) | 9/2 (rge_core.py:563) | **6** | defect D3 |
| lPD gauge a_R^2, chi_R (exact) | 9/8 (rge_core.py:566) | **9/4** | defect D3 |
| lDel gauge (a4^2, a4 aR, aR^2), Delta_R | 27/2, 18, 6 (rge_core.py:562) | 675/62, 108/31, 258/31 (O(60)-projected) | D4: no derivation; drives two failure modes |
| lDel gauge (a4^2, a4 aR, aR^2), chi_R | 45/16, 45/16, 9/8 (rge_core.py:565) | 75/32, 15/8, 9/8 (O(16)-projected) | D4 |
| lPD two loop, lPD^3 | -(N1+N2+6) (rge_core.py:585); -70 at (4,60) | -((N1+N2)/2+8); -40 | defect D5 |
| lPD two loop, lDel lPD^2 | -6(N2+2) (rge_core.py:584); -372 | -12(N2+2); -744 | defect D5 |
| lPD two loop, lPhi^2 lPD, lDel^2 lPD, lPhi lPD^2 | -10(N1+2), -10(N2+2), -12(N1+2) | same | agrees |
| lPhi, lDel two loop pure scalar | -12(3N+14), -5N', -2N' | same | agrees |

## 5. Seven-spectrum comparison (central inputs; W47 values from results.json C1.C1b_pati_salam.spectra)

| Spectrum | W | M_PS W47 | M_PS W48 | rel | M_U W47 | M_U W48 | rel | alpha_U W48 (rel) | lH(M_PS^-) cent / +2s, W48 | flags |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `PS1_W46_10R_126C` | 580 | 7.99363e+09 | 7.99361e+09 | 2.1e-06 | 6.72623e+16 | 6.72624e+16 | 8.9e-07 | 0.031645 (9.3e-07) | +0.00277 / -0.00059 | 7/7 agree |
| `PS2a_min_PhiR_DelR` | 460 | 9.60999e+10 | 9.61000e+10 | 1.1e-06 | 1.12019e+16 | 1.12019e+16 | 2.9e-07 | 0.021919 (1.2e-06) | -0.00172 / -0.00525 | 7/7 agree |
| `PS2b_PhiC_DelR` | 464 | 1.50564e+11 | 1.50563e+11 | 3.8e-06 | 7.42084e+15 | 7.42085e+15 | 8.6e-07 | 0.022163 (4.8e-06) | -0.00240 / -0.00596 | 7/7 agree |
| `PS2c_PhiC_DelR_Sig15` | 479 | 1.00231e+10 | 1.00229e+10 | 1.9e-05 | 8.54270e+16 | 8.54277e+16 | 8.2e-06 | 0.021655 (1.0e-05) | +0.00231 / -0.00107 | 7/7 agree |
| `PS2d_LR_PhiC_DelR_DelL` | 524 | 4.34291e+13 | 4.34291e+13 | 8.6e-11 | 8.05341e+14 | 8.05341e+14 | 1.3e-08 | 0.024597 (4.2e-07) | -0.00835 / -0.01213 | 7/7 agree |
| `PS3_PhiR_ChiR` | 416 | 3.66436e+13 | 3.66436e+13 | 3.9e-10 | 1.23101e+15 | 1.23101e+15 | 4.2e-09 | 0.022449 (1.3e-07) | -0.00823 / -0.01201 | 7/7 agree |
| `PS3b_PhiC_ChiR_Sig15` | 435 | 3.61132e+13 | 3.61132e+13 | 1.5e-09 | 1.64048e+15 | 1.64048e+15 | 1.0e-08 | 0.022430 (5.1e-07) | -0.00822 / -0.01200 | 7/7 agree |

For every spectrum, the scan over M_PS in [1e6, 1e17] GeV finds exactly one unification root. The default quartic seeds (0.02, 0.02) stay perturbative to M_U in all 7 spectra, so the W47 root (which reads the last point of a possibly cutoff-terminated run, pillar_c1.py:565-568) is not contaminated at these inputs.

Flags (W48 = W47 for each):

| Spectrum | M_PS>=1e10 | Super-K | ceil 20.5 | ceil 100.5 | splits | lH 2 sigma | scalar grid |
|---|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| PS1 | F | T | T | F | T | F | T |
| PS2a | T | T | T | T | F | F | T |
| PS2b | T | F | T | T | T | F | T |
| PS2c | T | T | T | F | T | F | T |
| PS2d | T | F | T | T | T | F | T |
| PS3 | T | F | T | T | F | F | T |
| PS3b | T | F | T | T | T | F | T |

Two of these flags sit close to their thresholds:

- PS2a passes Super-K only by M_U / 1.11e16 = 1.009. It still fails the joint flag through splits_mt_mb = False.
- PS2c passes M_PS >= 1e10 only by 0.2%. It still fails the 100.5 ceiling by 2.3x.

C1b flags (reproduce.py:117-133 definitions):

- joint_gauge_unification_proton_and_species_safe = **False**;
- global_2loop_higgs_stability_2sigma_and_perturbative = **False**, because no spectrum has lambda_H(M_PS^-) > 0 at both central and +2 sigma top mass.

## 6. Failure-mode confirmations (report.md:58-64)

| Spectrum | W47-listed mode | W48 |
|---|---|---|
| PS1 | fails M_PS >= 1e10 | confirmed (7.99e9) |
| PS1 | breaches tightened ceiling 2.0x | confirmed (6.73e16 / 3.36e16 = 2.00) |
| PS1 | +2 sigma lambda_H < 0 below M_PS | confirmed (-0.00059) |
| PS1 | Delta_R Landau pole for lDel0 = 0.05 | **not confirmed**: max lDel 0.217, all grid rows reach M_U |
| PS2a | bare SM quartic negative below M_PS | confirmed (-0.00172) |
| PS2a | real bidoublet forces y_t = y_b = y_tau | confirmed (declared; y_F cubic = 8 = SM with equal Yukawas) |
| PS2a | aux S(1e7): Delta_R non-perturbative below M_P | **not confirmed**: reaches M_P, max lDel 0.185 |
| PS2b | M_U below Super-K floor | confirmed (7.42e15 < 1.11e16) |
| PS2b | lambda_H(M_PS^-) < 0 | confirmed |
| PS2c | breaches tightened ceiling 2.3x | confirmed (8.54e16 / 3.70e16) |
| PS2c | +2 sigma unstable below M_PS | confirmed (-0.00107) |
| PS2d | M_U 12x below Super-K | confirmed (9.76e15 / 8.05e14 = 12.1) |
| PS2d | lambda_H < 0 | confirmed |
| PS3 | M_U 9x below Super-K | confirmed |
| PS3 | lambda_H < 0 | confirmed |
| PS3 | y_t = y_b | confirmed (declared) |
| PS3b | M_U 7x below Super-K | confirmed |
| PS3b | lambda_H < 0 | confirmed |

**Attribution of the two unconfirmed modes.** I substituted W47's lDel gauge constants (27/2, 18, 6; rge_core.py:562) into my system and changed nothing else:

- PS1 at (lDel0, lPD0) = (0.05, 0.05) hits the 4 pi cutoff at 6.2e16 GeV, below M_U. At (0.05, 0.0) it reaches 8.8.
- PS2a aux hits the cutoff at 2.29e18 GeV, below M_P = 2.44e18 GeV (W47 reports 1.69e18).

W47's portal constant 9/2 and its two-loop portal coefficients do not change this. The listed Landau poles are therefore produced by an underived O(N_Delta) truncation constant, not by the declared field content. Each of these spectra still fails on other confirmed modes, so the "0/7" claim is unaffected.

## 7. A11 assessment (design_gate.json amend_triggers.A11_pati_salam_claim_not_reproduced)

| condition | fires | detail |
|---|---|---|
| (i) M_PS or M_U outside 25% of W47 | **no** | max relative difference 1.9e-5 (PS2c M_PS) |
| (ii) a spectrum with no listed failure mode confirmed | **no** | every spectrum has >= 2 confirmed modes |
| (iii) a spectrum passes every W47 criterion | **no** | full_pati_salam_pass False for 7/7 |

**A11 does not fire.** The F1 C1b inputs from this rebuild are:

- joint_gauge_unification_proton_and_species_safe = False;
- global_2loop_higgs_stability_2sigma_and_perturbative = False;
- pati_salam_2loop_audit_resolved = True (all 7 executed).

## 8. W47 defects found (none changes a C1b flag or the 0/7 verdict)

- **D1, rge_core.py:541.** The lPhi gauge term uses 3/4 a_L a_R. A real (1,2,2) is an SO(4) vector with a single quartic invariant, so the exact value is 9/4 a_L a_R. W47's 3/4 counts only the T3R generator, like the SM's hypercharge term. The other two SU(2)_R generators add 3/4 each.
- **D2, rge_core.py:514 and 540.** The y_F one-loop cubic coefficient (8) and the lPhi Yukawa terms (32 lPhi y^2, -16 y^4) are the real-bidoublet values. W47 applies them unchanged to the complex-bidoublet spectra PS2b/2c/2d/3b. With the declared single y_F coupling to a complex Phi, the values are 6, 16 lPhi y^2 and -(32/5) y^4 (O(8)-projected). The effect on M_PS and M_U is below 1e-5, because y_F enters the gauge running only at two loops.
- **D3, rge_core.py:563 and 566.** The portal gauge term is 9/2 a_R^2 for Delta_R and 9/8 a_R^2 for chi_R. Because SU(2)_R acts on Phi as doublets, {t^A, t^B}_Phi = -(1/2) delta^AB, and the mixed tensor is exactly C2_R(Delta) d_ij d_ab. The exact values are therefore 3 C2_R = 6 and 9/4. The same formula reproduces the two-Higgs-doublet value 9/4 g^4.
- **D4, rge_core.py:562 and 565.** The lDel gauge constants have no derivation in the code; the comment at rge_core.py:558-560 is not a formula. The O(N_Delta)-projected MV values are (675/62, 108/31, 258/31) for Delta_R and (75/32, 15/8, 9/8) for chi_R. The W47 constants are the sole cause of the PS1 "Delta_R Landau pole" and PS2a "aux-S non-perturbative" claims (report.md:58-59). A single-lDel truncation of a 60-real-component multiplet is in any case scheme-dependent, and W47 does not say so.
- **D5, rge_core.py:584-585.** The two-loop portal coefficients -(N_Phi + N_Delta + 6) lPD^3 and -6(N_Delta + 2) lDel lPD^2 do not match W47's own SM + singlet and complex-flavon formulas at rge_core.py:291-292 and 330-331: -21/2, -36, -11 and -48 there, against the -11, -18, -12 and -24 the PS formula gives. The MV tensor result is -((N_Phi + N_Delta)/2 + 8) and -12(N_Delta + 2). Both reduce to the literature values at N_Delta = 1 and 2.
- **D6, pillar_c1.py:457, 479, 491, 503 and 526.** splits_mt_mb = True is a hard-coded literal for the complex-bidoublet spectra and for PS1. Every spectrum runs one y_F, so y_t = y_b at M_PS in the actual flow. A second Yukawa would be needed to split them: to Phi-tilde, or for PS1 to (15,2,2). It is not declared or run. The flag is declared rather than computed, which is relevant to A4. reproduce.py:117 also sets C1b `full_2loop_consistent_rges` to the literal True.
- **D7, pillar_c1.py:565-568 (latent).** `_res` reads `s.y[:3, -1]` from a run with a terminal quartic cutoff event. If the cutoff fired before M_U, the unification residual would be evaluated at the wrong scale. This does not happen at W47's default seeds (verified for all 7 spectra).
- **Not audited:** W47's two-loop y_F gauge pieces (rge_core.py:516-530) and the two-loop gauge-scalar lPhi pieces (rge_core.py:543-557, including the `cL_l`/`cR_l` expressions). My rebuild does not run those orders.

## 9. Reproducibility and timing

- `selftest()`: 0.12-0.16 s. `ps_audit()`: 5.2 s on one core (7.8 s wall including import on a loaded machine).
- I ran both on Python 3.13.7 / numpy 2.3.3 / scipy 1.16.2, and on Python 3.12.11 / numpy 1.26.4 / scipy 1.11.4 via uv (3.12.3 was not available locally). All 14 selftest checks pass on both. Every value in ps_audit() agrees between the two to at most 5e-10 relative; the only exceptions are round-off-level diagnostic fields. Repeated runs in one environment are byte-identical.
- Coefficients that are exact rationals are snapped to them (`_snap`), which removes BLAS round-off. For strict single-threading, the caller may set OMP_NUM_THREADS=1; the matrices involved are at most 60 x 60.
- Output is JSON-safe: `json.dumps(..., allow_nan=False)` succeeds.
