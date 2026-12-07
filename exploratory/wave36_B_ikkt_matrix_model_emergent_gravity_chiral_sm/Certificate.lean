-- Implicit Init only. These are exact algebra and gate checks.
set_option warningAsError true

theorem finiteTraceObstruction (traceH2 traceKstarK : Nat)
    (h : 2 * traceH2 + traceKstarK = 0) :
    traceH2 = 0 ∧ traceKstarK = 0 := by
  omega

theorem finiteSaddleTrace (time spatial : Nat) (ht : time = 0)
    (hs : spatial + time = 0) : spatial = 0 := by
  omega

theorem balancedNullities (grade rank : Nat) : (grade - rank) - (grade - rank) = 0 := by
  omega

theorem nullitiesFromCommonRank (grade p m rank : Nat)
    (hp : p + rank = grade) (hm : m + rank = grade) : p = m := by
  omega

theorem determinantDegrees : 2 * 10 - 16 - 4 = (0 : Nat) := by decide

theorem vectorDegrees : (5 + 3 + 1 + 7 * 3 : Nat) = 30 := by decide

theorem leadingSpinWeights : (10 - 8 - 2 : Int) = 0 := by decide

theorem onePlaneFourthMoment : (2 * 16 - 8 : Int) = 24 := by decide

theorem threePairs : (12 - 9 : Nat) = 3 := by decide

theorem weylNumerator : (4 + 3 * 48 + 12 * 12 : Nat) = 4 * 73 := by decide

theorem twoTraceDirections : (5 - 2 : Nat) = 3 := by decide

theorem corridorOrder : (1211972769 : Nat) < 6444 * 2500000 ∧
    (1211972769 : Nat) < 16811 * 2500000 := by decide

theorem mirrorCountRequiresPartner (l r : Nat) (h : l = r) (hl : l = 3) : r = 3 := by
  omega

def grade (pins covariance chirality exchange loop sm : Bool) : Nat :=
  if !pins || (covariance && exchange) || (chirality && sm) then 0
  else if exchange && loop && sm then 2
  else if covariance && chirality then 1
  else 0

theorem scopedGate : grade true true true false false false = 1 := by decide

theorem rejectConflict : grade true true true true true true = 0 := by decide

theorem constructiveGate : grade true false false true true true = 2 := by decide

theorem rejectMissingPins : grade false true true false false false = 0 := by decide
