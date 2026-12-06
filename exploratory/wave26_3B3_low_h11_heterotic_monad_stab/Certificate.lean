import Init

namespace Bicubic

theorem smoothSupportMinors :
    ([1, 2, 5, -9, -23, -1, 104] : List Int).all (· != 0) = true ∧
    (1 : Int)^3 + 2^3 + 5^3 - 3*1*2*5 = 104 ∧
    (1 : Int) + 2 + 5 = 8 := by decide

theorem quotientHodge :
    (2 : Int) - (-162 / 9) / 2 = 11 ∧ (12 : Nat) - 1 = 11 := by decide

theorem bianchiPairings :
    (18 + 18 : Int) / 9 = 4 ∧ (3 * 18 : Int) / 9 = 6 ∧
    (36 + 36 : Int) / 9 = 8 ∧ (3 * 36 : Int) / 9 = 12 ∧
    (4 : Int) + 4 = 8 ∧ (6 : Int) + 6 = 12 := by decide

theorem familyIndex :
    (45 : Nat) - 18 = 27 ∧ (27 : Nat) / 9 = 3 ∧
    (-54 : Int) / (2*9) = -3 := by decide

theorem oneCharacterCannotGiveBothHiggs (a : Nat)
    (up : a = 2) (down : a = 1) : False := by omega

def vectorWilson : List (Nat × Nat) := [(1,0), (2,0), (1,1), (2,2)]

theorem noWilsonInvariantVectors :
    vectorWilson.filter (· == (0,0)) = [] ∧ (351 : Nat) - 350 = 1 := by decide

theorem oddWilsonKeepsCartan (nontrivialPairs trivialDim : Nat)
    (dimension : 2*nontrivialPairs + trivialDim = 10) :
    nontrivialPairs + trivialDim/2 = 5 := by omega

theorem hyperchargeAndProtonSelection :
    2*(3*(2 : Int)^2 + 2*3^2) = 60 ∧
    (-3 : Int) + (-3) + 3 = -3 ∧ (1 : Int) + (-3) + (-1) = -3 ∧
    (-1 : Int) + (-1) + (-1) = -3 ∧
    (1 : Int) + 1 + 1 + (-3) = 0 ∧
    (-1 : Int) + (-1) + (-1) + 3 = 0 := by decide

theorem hiddenMatterBeta :
    (3 : Int)*8 - 3*2 - 1 = 17 := by decide

theorem phaseBudget (m rank : Nat) (relative : rank ≤ m-1)
    (full : rank = 3) : 4 ≤ m := by omega

def det3 (a b c d e f g h i : Int) : Int :=
  a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

theorem noSPhaseMinor (b c e f h i : Int) :
    det3 0 b c 0 e f 0 h i = 0 := by simp [det3]

theorem TOnlyPhaseRank (phaseRank : Nat) (bound : phaseRank ≤ 2) :
    1 ≤ 3 - phaseRank := by omega

theorem commonShiftWithoutS (p t1 t2 axionS delta : Int) :
    0*(axionS+delta) + p*t1 + t2 = 0*axionS + p*t1 + t2 := by simp

end Bicubic
