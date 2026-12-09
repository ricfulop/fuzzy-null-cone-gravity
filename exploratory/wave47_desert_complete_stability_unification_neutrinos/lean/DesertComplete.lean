set_option warningAsError true

/-!
Wave 47 Track 3 (W47-DESERT-COMPLETE) Pure-Init Lean 4.36.0 Certificate.

Certifies exact algebraic, charge-selection, RGE beta-coefficient, species-ceiling,
scalar-threshold positivity, and 1-loop EFT positivity identities underlying Pillars
C1, C2, and C3. Floating-point ODE trajectories and Boltzmann integrals are verified
independently in Python and lie outside this formal file.

Cross-checked read-only via GigaLean against:
  * leanprover-community/physlib (SHA a710980296f52359659be8abd30a2b1b3b254713)
    Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean & Representations.lean
  * ricfulop/fuzzy-null-cone-gravity (SHA a3877c2a74acfb918fc71d9095581578be6c5df8)
    exploratory/wave42_inv1_instanton_safe_chiral_smg/lean/InstantonSafe.lean
-/

namespace W47

-- Integer charges per left-handed Weyl creation operator (matching W42-INV1):
-- 6Y (hypercharge), 3B (baryon), L (lepton)
def yQ : Int := 1
def yU : Int := -4
def yD : Int := 2
def yL : Int := -3
def yE : Int := 6
def yN : Int := 0
def yH : Int := 3

def bQ : Int := 1
def bU : Int := -1
def bD : Int := -1

def lL : Int := 1
def lE : Int := -1
def lN : Int := -1
def lSig : Int := 2

-- ===========================================================================
-- Section 1: SM48 Anomaly Cancellation & INV-1 Dirac vs Majorana Selection
-- ===========================================================================

/-- All six perturbative gauge, gravitational, and (B-L) anomalies vanish identically for SM48. -/
theorem sm48AnomaliesCancel :
    (2 * yQ + yU + yD : Int) = 0 ∧
    (3 * yQ + yL : Int) = 0 ∧
    (6 * yQ + 3 * yU + 3 * yD + 2 * yL + yE + yN : Int) = 0 ∧
    (6 * yQ ^ 3 + 3 * yU ^ 3 + 3 * yD ^ 3 + 2 * yL ^ 3 + yE ^ 3 + yN ^ 3 : Int) = 0 ∧
    (6 * bQ + 3 * bU + 3 * bD - 3 * (2 * lL + lE + lN) : Int) = 0 ∧
    (6 * bQ ^ 3 + 3 * bU ^ 3 + 3 * bD ^ 3 - 27 * (2 * lL ^ 3 + lE ^ 3 + lN ^ 3) : Int) = 0 := by
  decide

/-- Fermion parity equals 3(B - L) mod 2 on every SM48 Weyl field. -/
theorem fermionParityFromBminusL :
    (bQ - 3 * 0) % 2 = 1 ∧ (bU - 3 * 0) % 2 = 1 ∧ (bD - 3 * 0) % 2 = 1 ∧
    (0 - 3 * lL) % 2 = 1 ∧ (0 - 3 * lE) % 2 = 1 ∧ (0 - 3 * lN) % 2 = 1 := by
  decide

/-- Option N1 Dirac-leptogenesis couplings L^dag Phi~ nu_R and Q^dag Phi~ u_R preserve U(1)_{B-L} x Z_3^lep. -/
theorem diracMediatorCouplingsTrialitySafe :
    (-yL + (-yH) + (-yN) : Int) = 0 ∧
    (-lL + (-lN) : Int) = 0 ∧
    (-yQ + (-yH) + (-yU) : Int) = 0 ∧
    (-bQ + (-bU) : Int) = 0 := by
  decide

/-- Bare Majorana mass nu^c nu^c (Delta L = -2) and dim-6 proton decay (Delta L = ±1) are forbidden by Z_3^lep. -/
theorem bareMajoranaAndDim6ProtonTrialityForbidden :
    ¬ ((3 : Int) ∣ (2 * lN)) ∧ ¬ ((3 : Int) ∣ (-2 * lN)) ∧
    ¬ ((3 : Int) ∣ lL) ∧ ¬ ((3 : Int) ∣ lE) := by
  unfold lN lL lE
  omega

-- ===========================================================================
-- Section 2: Option N2 Spontaneous Delta L = 2 Flavon Residual Proton Safety
-- ===========================================================================

/-- The flavon Majorana Yukawa sigma nu^c nu^c is strictly invariant under U(1)_Y x U(1)_{B-L} x Z_3^lep. -/
theorem flavonMajoranaYukawaInvariant :
    (2 * yN : Int) = 0 ∧ (lSig + 2 * lN : Int) = 0 := by
  decide

/-- Universal residual symmetry theorem for Option N2 under INV-1's full U(1)_{B-L} x Z_3^lep UV symmetry:
    for ANY counts of SM48 fields + flavon sigma/sigma^dag, post-VEV operators obey exact Z_3^B x Z_2^{B-L}. -/
theorem inv1FlavonResidualBaryonTriality
    (Qp Qm up um dp dm Lp Lm ep em np nm sp sm : Int)
    (hB3 : ((Qp - Qm) - (up - um) - (dp - dm)) % 3 = 0)
    (hBL : (Qp - Qm) - (up - um) - (dp - dm) =
           3 * (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)))
    (hT : (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)) % 3 = 0) :
    (((Qp - Qm) - (up - um) - (dp - dm)) / 3) % 3 = 0 ∧
    ((((Qp - Qm) - (up - um) - (dp - dm)) / 3) - ((Lp - Lm) - (ep - em) - (np - nm))) % 2 = 0 := by
  omega

/-- Under INV-1 full symmetry + arbitrary <sigma> insertions, ALL Delta B = ±1 proton decay operators are forbidden. -/
theorem inv1FlavonBlocksAllDeltaB1ProtonDecay
    (Qp Qm up um dp dm Lp Lm ep em np nm sp sm : Int)
    (hBL : (Qp - Qm) - (up - um) - (dp - dm) =
           3 * (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)))
    (hT : (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)) % 3 = 0) :
    (Qp - Qm) - (up - um) - (dp - dm) ≠ 3 ∧ (Qp - Qm) - (up - um) - (dp - dm) ≠ -3 := by
  omega

/-- Under INV-1 full symmetry + arbitrary <sigma> insertions, ALL Delta B = ±2 n-nbar operators are forbidden. -/
theorem inv1FlavonBlocksAllDeltaB2NNbar
    (Qp Qm up um dp dm Lp Lm ep em np nm sp sm : Int)
    (hBL : (Qp - Qm) - (up - um) - (dp - dm) =
           3 * (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)))
    (hT : (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)) % 3 = 0) :
    (Qp - Qm) - (up - um) - (dp - dm) ≠ 6 ∧ (Qp - Qm) - (up - um) - (dp - dm) ≠ -6 := by
  omega

/-- Any nonzero-Delta B operator under INV-1 full symmetry + <sigma> requires at least 9 quark fields
    and at least 10 total fermions (mass dimension >= 15 post-VEV). -/
theorem inv1FlavonMinDeltaBNonzeroQuarkAndFermionCount
    (Qp Qm up um dp dm Lp Lm ep em np nm sp sm : Int)
    (h1 : 0 ≤ Qp) (h2 : 0 ≤ Qm) (h3 : 0 ≤ up) (h4 : 0 ≤ um) (h5 : 0 ≤ dp) (h6 : 0 ≤ dm)
    (h7 : 0 ≤ Lp) (h8 : 0 ≤ Lm) (h9 : 0 ≤ ep) (h10 : 0 ≤ em) (h11 : 0 ≤ np) (h12 : 0 ≤ nm)
    (hF : (Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm) % 2 = 0)
    (hBL : (Qp - Qm) - (up - um) - (dp - dm) =
           3 * (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)))
    (hT : (((Lp - Lm) - (ep - em) - (np - nm)) + 2 * (sp - sm)) % 3 = 0)
    (hNZ : (Qp - Qm) - (up - um) - (dp - dm) ≠ 0) :
    9 ≤ Qp + Qm + up + um + dp + dm ∧
    10 ≤ Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm := by
  omega

/-- Sharpness witnesses for Option N2:
    (a) dim-5 post-VEV Weinberg operator sigma^dag L^2 H^2;
    (b) dim-15 post-VEV triple-nucleon operator sigma^dag (u^c d^c d^c)^3 nu^c (Delta B = -3, Delta L_SM = -1). -/
theorem optionN2SharpnessWitnesses :
    (2 * yL + 2 * yH : Int) = 0 ∧ (2 * lL - lSig : Int) = 0 ∧
    (3 * (yU + 2 * yD) + yN : Int) = 0 ∧ (3 * (bU + 2 * bD) : Int) = -9 ∧
    (lN - lSig : Int) = -3 ∧ (-9 : Int) = 3 * (-3) := by
  decide

/-- Contrast witness: under Z_3^lep ALONE (without U(1)_{B-L}), dim-7 sigma*QQQL and sigma^dag*uude
    are Z_3^lep-invariant (Delta L_UV = ±3) and collapse post-VEV to effective dim-6 proton decay. -/
theorem z3OnlyDim7ProtonCollapseWitness :
    (3 * yQ + yL : Int) = 0 ∧ (3 * bQ : Int) = 3 ∧ ((lL + lSig) % 3 : Int) = 0 ∧
    (2 * yU + yD + yE : Int) = 0 ∧ (2 * bU + bD : Int) = -3 ∧ ((lE - lSig) % 3 : Int) = 0 := by
  decide

/-- Majoron-gapping cubic sigma^3 has Delta B = 0, Delta L = 6, preserving Z_3^B x Z_3^lep x Z_2^{B-L}. -/
theorem majoronGappingSigmaCubeSafe :
    (3 * lSig : Int) = 6 ∧ (6 % 3 : Int) = 0 ∧ (6 % 2 : Int) = 0 := by
  decide

-- ===========================================================================
-- Section 3: Exact 1-Loop & 2-Loop RGE Beta-Function Coefficients (Pillar C1)
-- ===========================================================================

/-- Exact 1-loop gauge beta shifts of 2(Q+D): Delta b = (4/5, 4, 4), preserving Delta(b2 - b3) = 0 and b3 < 0. -/
theorem twoQDExactBetaShifts :
    (2 : Rat) * (2 / 15 + 4 / 15) = 4 / 5 ∧
    (2 : Rat) * (2 + 0) = 4 ∧
    (2 : Rat) * (4 / 3 + 2 / 3) = 4 ∧
    ((4 : Rat) - 4 = 0) ∧
    (-(7 : Rat) + 4 = -3) ∧ (-(3 : Rat) < 0) := by
  decide +kernel

/-- Exact 1-loop gauge betas of C1a_N1 (SM + 2Q + 2D + 2Phi): (51/10, 7/6, -3) with QCD asymptotic freedom. -/
theorem n1CompleteOneLoopBetas :
    (41 : Rat) / 10 + 4 / 5 + 2 * (1 / 10) = 51 / 10 ∧
    -(19 : Rat) / 6 + 4 + 2 * (1 / 6) = 7 / 6 ∧
    -(7 : Rat) + 4 + 0 = -3 := by
  decide +kernel

/-- Exact 1-loop Pati-Salam G_422 gauge betas for PS1 (-7/3, 11/6, 17/2) and PS2a (-23/3, -19/6, 7/2). -/
theorem patiSalamOneLoopBetas :
    -(44 : Rat) / 3 + 4 + (32 + 18) / 6 = -7 / 3 ∧
    -(22 : Rat) / 3 + 4 + (1 + 30) / 6 = 11 / 6 ∧
    -(22 : Rat) / 3 + 4 + (1 + 30 + 40) / 6 = 17 / 2 ∧
    -(44 : Rat) / 3 + 4 + 18 / 6 = -23 / 3 ∧
    -(22 : Rat) / 3 + 4 + 1 / 6 = -19 / 6 ∧
    -(22 : Rat) / 3 + 4 + (1 + 40) / 6 = 7 / 2 := by
  decide +kernel

/-- Exact Luo-Wang-Xiao / Costa et al. 2-loop SM + real-singlet scalar-portal rational coefficients. -/
theorem twoLoopSingletExactCoeffs :
    (297 : Rat) / 100 + 4 * (1293 / 800) = 1887 / 200 ∧
    (99 : Rat) / 4 + 4 * (-271 / 32) = -73 / 8 ∧
    (9 : Rat) / 2 + 4 * (27 / 80) = 117 / 20 ∧
    (189 : Rat) / 200 + 2 * (1293 / 800) = 1671 / 400 ∧
    (9 : Rat) / 20 + 2 * (27 / 80) = 9 / 8 ∧
    (63 : Rat) / 8 + 2 * (-271 / 32) = -145 / 16 ∧
    -(12 : Rat) * (3 * 1 + 14) = -204 ∧
    -(12 : Rat) * (3 * 4 + 14) = -312 := by
  decide +kernel

/-- Exact 2-loop Weyl S_2(F) vacuum-polarization coefficients (correcting W46 sm.py:66-70). -/
theorem twoLoopVacPolWeylCorrections :
    (5 : Rat) / 3 * (1 / 12) - 1 * (3 / 20) = -1 / 90 ∧
    (5 : Rat) / 3 * (17 / 60) - 1 * (3 / 20) = 29 / 90 ∧
    4 * ((5 : Rat) / 3) * (3 / 20) = 1 ∧
    4 * ((5 : Rat) / 3) * (3 / 4) = 5 ∧
    -(16 : Rat) / 3 * (9 / 200) = -6 / 25 ∧
    -(16 : Rat) / 3 * (3 / 8) = -2 := by
  decide +kernel

-- ===========================================================================
-- Section 4: Species Budget, Tightened Ceilings, Threshold & EFT Positivity
-- ===========================================================================

/-- Exact species weights W = n_s + 3 n_f + 12 n_v across all Wave 47 architectures. -/
theorem speciesWeightAccounting :
    (4 + 3 * 48 + 12 * 12 : Nat) = 292 ∧
    (292 + 1 + 1 + 2 * (36 + 18) : Nat) = 402 ∧
    (402 + 2 : Nat) = 404 ∧
    (402 + 8 : Nat) = 410 ∧
    (64 + 3 * 48 + 12 * 21 : Nat) = 460 ∧
    (184 + 3 * 48 + 12 * 21 : Nat) = 580 := by
  decide

/-- Species-ceiling monotonicity: larger weight W2 >= W1 strictly tightens the squared ceiling Lambda^2 = K / W. -/
theorem speciesCeilingMonotone (w1 w2 l1sq l2sq K : Rat)
    (h1 : w1 * l1sq = K) (h2 : w2 * l2sq = K)
    (hw : w1 ≤ w2) (hl : 0 < l2sq) (hp : 0 < w1) :
    l2sq ≤ l1sq := by
  have h := Rat.mul_le_mul_of_nonneg_right hw (Rat.le_of_lt hl)
  rw [h2, ← h1] at h
  exact Rat.le_of_mul_le_mul_left h hp

/-- Exact rational brackets proving C1a_N1 (W=410, M_U=1.447e16) and C1a_N2 (W=404, M_U=3.311e16)
    sit strictly above the 1.11e16 GeV Super-K floor and strictly below the tightened alpha_max=100.5
    species ceiling (4.73256e16 * sqrt(292/W)), while Pati-Salam PS1 (W=580, M_U=6.726e16) breaches it. -/
theorem unificationAndTightenedSpeciesBrackets :
    ((111 : Rat) / 100) ^ 2 < ((1447 : Rat) / 1000) ^ 2 ∧
    410 * ((1448 : Rat) / 1000) ^ 2 < 292 * ((473256 : Rat) / 100000) ^ 2 ∧
    ((111 : Rat) / 100) ^ 2 < ((3310 : Rat) / 1000) ^ 2 ∧
    404 * ((3311 : Rat) / 1000) ^ 2 < 292 * ((473256 : Rat) / 100000) ^ 2 ∧
    292 * ((473257 : Rat) / 100000) ^ 2 < 580 * ((6725 : Rat) / 1000) ^ 2 := by
  decide +kernel

/-- Exact tree-level scalar-portal threshold shift Delta lambda_H = lambda_HS^2 / (4 lambda_S) > 0. -/
theorem higgsPortalThresholdPositive (lHS lS : Rat) (hp : 0 < lHS) (hs : 0 < lS) :
    0 < lHS * lHS / (4 * lS) := by
  have hnum : 0 < lHS * lHS := Rat.mul_pos hp hp
  have h4 : (0 : Rat) < 4 := by decide
  have hden : 0 < 4 * lS := Rat.mul_pos h4 hs
  have hinv : 0 < (4 * lS)⁻¹ := Rat.inv_pos.mpr hden
  rw [Rat.div_def]
  exact Rat.mul_pos hnum hinv

/-- Exact 1-loop Euler-Heisenberg WGC positivity (Delta g_2 - |Delta f_2| = (8/11) Delta g_2 > 0)
    for both complex scalars (11, +3) and Dirac fermions (44, -12), plus exact 2Q+2D charge sums. -/
theorem eulerHeisenbergAndChargeSums :
    ((11 : Rat) - 3) / 11 = 8 / 11 ∧
    ((44 : Rat) - 12) / 44 = 8 / 11 ∧
    (2 : Rat) * (3 * (4 / 9 + 1 / 9)) + 2 * (3 * (1 / 9)) = 4 ∧
    (2 : Rat) * (3 * (16 / 81 + 1 / 81)) + 2 * (3 * (1 / 81)) = 4 / 3 := by
  decide +kernel

end W47
