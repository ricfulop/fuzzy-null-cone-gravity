import Init

/-!
W42-INV1 finite certificates (pure Init, Lean 4.36.0).

Charges are integers per creation operator: 6Y, 3B and L. The counting
theorems use creation (p) and annihilation (m) counts of each field type.
Spectra, Lanczos data and the open-chain singular-value bound are outside
this file.
-/

namespace W42

def yQ : Int := 1
def yU : Int := -4
def yD : Int := 2
def yL : Int := -3
def yE : Int := 6
def yN : Int := 0
def bQ : Int := 1
def bU : Int := -1
def bD : Int := -1
def lL : Int := 1
def lE : Int := -1
def lN : Int := -1

theorem fermionParityIsBminusL : (bQ - 3 * 0) % 2 = 1 ∧ (bU - 3 * 0) % 2 = 1 ∧ (bD - 3 * 0) % 2 = 1 ∧ (0 - 3 * lL) % 2 = 1 ∧ (0 - 3 * lE) % 2 = 1 ∧ (0 - 3 * lN) % 2 = 1 := by decide

theorem quarkQuarticNeutral : 2 * yQ + yU + yD = 0 ∧ 2 * bQ + bU + bD = 0 := by decide

theorem leptonQuarticNeutral : 2 * yL + yE + yN = 0 ∧ 2 * lL + lE + lN = 0 := by decide

theorem dodecicHypercharge : 3 * (3 * yQ + yL) = 0 := by decide

theorem dodecicBaryonLepton : 3 * (3 * bQ) = 9 ∧ 3 * lL = 3 := by decide

theorem dodecicTrialityNeutral : (3 * lL) % 3 = 0 ∧ 3 * (3 * bQ) - 3 * (3 * lL) = 0 := by decide

theorem protonQQQLForbidden : lL % 3 = 1 := by decide

theorem protonUUDEForbidden : lE % 3 = 2 := by decide

/-- Any triality-invariant, fermion-even, integer-baryon operator that changes L has degree at least 6. -/
theorem minimalDegreeTriality (Qp Qm up um dp dm Lp Lm ep em np nm : Int)
    (h1 : 0 ≤ Qp) (h2 : 0 ≤ Qm) (h3 : 0 ≤ up) (h4 : 0 ≤ um) (h5 : 0 ≤ dp) (h6 : 0 ≤ dm)
    (h7 : 0 ≤ Lp) (h8 : 0 ≤ Lm) (h9 : 0 ≤ ep) (h10 : 0 ≤ em) (h11 : 0 ≤ np) (h12 : 0 ≤ nm)
    (hB : ((Qp - Qm) - (up - um) - (dp - dm)) % 3 = 0)
    (hF : (Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm) % 2 = 0)
    (hT : ((Lp - Lm) - (ep - em) - (np - nm)) % 3 = 0)
    (hL : (Lp - Lm) - (ep - em) - (np - nm) ≠ 0) :
    6 ≤ Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm := by omega

/-- With exact U(1)_{B-L} in addition, the minimal degree is 12. -/
theorem minimalDegreeBminusL (Qp Qm up um dp dm Lp Lm ep em np nm : Int)
    (h1 : 0 ≤ Qp) (h2 : 0 ≤ Qm) (h3 : 0 ≤ up) (h4 : 0 ≤ um) (h5 : 0 ≤ dp) (h6 : 0 ≤ dm)
    (h7 : 0 ≤ Lp) (h8 : 0 ≤ Lm) (h9 : 0 ≤ ep) (h10 : 0 ≤ em) (h11 : 0 ≤ np) (h12 : 0 ≤ nm)
    (hBL : (Qp - Qm) - (up - um) - (dp - dm) = 3 * ((Lp - Lm) - (ep - em) - (np - nm)))
    (hT : ((Lp - Lm) - (ep - em) - (np - nm)) % 3 = 0)
    (hL : (Lp - Lm) - (ep - em) - (np - nm) ≠ 0) :
    12 ≤ Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm := by omega

/-- Degree at most five forces Delta L = 0: every such operator commutes with U(1)_L. -/
theorem lowDegreeConservesL (Qp Qm up um dp dm Lp Lm ep em np nm : Int)
    (h1 : 0 ≤ Qp) (h2 : 0 ≤ Qm) (h3 : 0 ≤ up) (h4 : 0 ≤ um) (h5 : 0 ≤ dp) (h6 : 0 ≤ dm)
    (h7 : 0 ≤ Lp) (h8 : 0 ≤ Lm) (h9 : 0 ≤ ep) (h10 : 0 ≤ em) (h11 : 0 ≤ np) (h12 : 0 ≤ nm)
    (hB : ((Qp - Qm) - (up - um) - (dp - dm)) % 3 = 0)
    (hF : (Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm) % 2 = 0)
    (hT : ((Lp - Lm) - (ep - em) - (np - nm)) % 3 = 0)
    (hD : Qp + Qm + up + um + dp + dm + Lp + Lm + ep + em + np + nm ≤ 5) :
    (Lp - Lm) - (ep - em) - (np - nm) = 0 := by omega

/-- Sharpness: the sextic eps u u d e nu nu (annihilators) has degree 6, Delta 3B = 3, Delta L = 3, Delta 6Y = 0. -/
theorem sexticWitness : (0 - (0 - 2) - (0 - 1) : Int) = 3 ∧ ((0 - 0) - (0 - 1) - (0 - 2) : Int) = 3 ∧ yU * (0 - 2) + yD * (0 - 1) + yE * (0 - 1) + yN * (0 - 2) = 0 ∧ (2 + 1 + 1 + 2 : Nat) = 6 := by decide

/-- Sharpness: the dodecic (9 Q and 3 L creators) has degree 12 and Delta 3B = 3 Delta L. -/
theorem dodecicWitness : (9 : Int) = 3 * 3 ∧ yQ * 9 + yL * 3 = 0 ∧ (9 + 3 : Nat) = 12 := by decide

/-- Exact norm bound: 4 a (2a + 6b)^2 <= N_T^2 with a = 2401/100, b = 4801/100, N_T = 3300. -/
theorem dodecicNormBound : 4 * 2401 * (2 * 2401 + 6 * 4801) ^ 2 ≤ 3300 ^ 2 * 100 ^ 3 := by decide

/-- The pure-gauge loop chain floor 2 (h - J) with h = 7/10, J = 9/50 equals 26/25, above 1/2 and above 0.346077. -/
theorem stabilizedFloor : 2 * (35 - 9) = (52 : Int) ∧ 52 * 2 > (50 : Int) ∧ 52 * 1000000 > (50 * 346077 : Int) := by decide

/-- W35-C1 sits on the ordered side of the loop chain: h = 175/1000 < J = 180/1000. -/
theorem baselineNearCritical : (175 : Int) < 180 := by decide

/-- Gauss-space dimensions 2^w C(8w, 2) for w = 2, 3, 4, 5. -/
theorem gaussDimensions : 2 ^ 2 * (16 * 15 / 2) = 480 ∧ 2 ^ 3 * (24 * 23 / 2) = 2208 ∧ 2 ^ 4 * (32 * 31 / 2) = 7936 ∧ 2 ^ 5 * (40 * 39 / 2) = 24960 := by decide

/-- The tapered transverse string energy 0.35 sum 0.4^s stays below 7/12 for w = 2..5 (scaled by 10^(w-1) * 100). -/
theorem stringEnergyBounded : 12 * 35 < 7 * 100 ∧ 12 * (35 * 10 + 35 * 4) < 7 * 1000 ∧ 12 * (35 * 100 + 35 * 4 * 10 + 35 * 16) < 7 * 10000 ∧ 12 * (35 * 1000 + 35 * 4 * 100 + 35 * 16 * 10 + 35 * 64) < 7 * 100000 := by decide

end W42
