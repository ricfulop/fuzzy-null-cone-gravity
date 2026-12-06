import Init

def four (xs ys : List Int) : Bool := xs.length == 4 && ys.length == 4

def pilot (n1 n2 n3 n4 n5 : Bool) : Nat :=
  if !n1 then 1 else if !n2 then 2 else if !n3 then 3 else if !n4 then 4 else if !n5 then 5 else 0

theorem bkz612 : (-(2 : Int)) = -1 * 2 := by decide
theorem crossedB2 : (-40 : Int) + 40 = 0 := by decide
theorem droppedCrossed : (-40 : Int) ≠ 0 := by decide
theorem betaFirst : (1 : Nat) + 625 = 2 * 313 ∧ (4 : Nat) + 625 = 629 := by decide
theorem softZ4 : (2 : Int) * (6 - 1) = 2 * 5 := by decide
theorem zeroSourceCoefficient : ([3, 0, 4] : List Int)[6]?.getD 0 = 0 := by decide
theorem rankCount : (4 + 7 + 2 + 2 : Nat) - (4 + 1 + 1) = 9 := by decide
theorem h10SlackOverMargin : (10611797546446723 : Nat) * 100000000 > 200000000000000 := by decide
theorem rejectsBadShape : four [] [0, 0, 0, 0] = false ∧ four [0, 0, 0, 0] [0, 0, 0] = false := by decide
theorem validShape : four [0, 0, 0, 0] [0, 0, 0, 0] = true := by decide
theorem stopsAtFirstFailure : pilot true false false false false = 2 := by decide
theorem syntheticPass : pilot true true true true true = 0 := by decide

#print axioms bkz612
#print axioms crossedB2
#print axioms droppedCrossed
#print axioms betaFirst
#print axioms softZ4
#print axioms zeroSourceCoefficient
#print axioms rankCount
#print axioms h10SlackOverMargin
#print axioms rejectsBadShape
#print axioms validShape
#print axioms stopsAtFirstFailure
#print axioms syntheticPass
