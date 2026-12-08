import Init

def yQ : Int := 1
def yU : Int := -4
def yD : Int := 2
def yL : Int := -3
def yE : Int := 6
def yN : Int := 0
def lL : Int := 1
def lE : Int := -1
def lN : Int := -1

theorem quarkHypercharge : yQ + yQ + yU + yD = 0 := by decide
theorem leptonHypercharge : yL + yL + yE + yN = 0 := by decide
theorem leptonQuarticCharge : lL + lL + lE + lN = 0 := by decide
theorem unitWeakLeptonIndex : 3 * lL = 3 := by decide
theorem weakIndexAllowedByTriality : (3 * lL) % 3 = 0 := by decide
theorem protonOneForbidden : lL % 3 = 1 := by decide
theorem protonTwoForbidden : lE % 3 = 2 := by decide
theorem wilsonCornerMassSeparation : (3 : Int) ≠ 0 ∧ (-5 : Int) ≠ 0 ∧ (-13 : Int) ≠ 0 ∧ (-21 : Int) ≠ 0 := by decide
theorem gaussLinkCancellation (a b : Bool) : Bool.xor (Bool.xor a b) b = a := by
  cases a <;> cases b <;> rfl

#print axioms quarkHypercharge
#print axioms leptonHypercharge
#print axioms leptonQuarticCharge
#print axioms unitWeakLeptonIndex
#print axioms weakIndexAllowedByTriality
#print axioms protonOneForbidden
#print axioms protonTwoForbidden
#print axioms wilsonCornerMassSeparation
#print axioms gaussLinkCancellation
