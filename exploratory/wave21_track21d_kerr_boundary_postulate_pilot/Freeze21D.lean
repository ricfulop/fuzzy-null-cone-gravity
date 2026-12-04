import Init

namespace Freeze21D

inductive Candidate where
  | membrane | dirichlet | boltzmann | area | corner | curvature
  deriving DecidableEq

def candidates : List Candidate :=
  [.membrane, .dirichlet, .boltzmann, .area, .corner, .curvature]

inductive Outcome where
  | fixedPass | familyPass | fail | undetermined
  deriving DecidableEq

structure Gates where
  echo : Bool
  gain : Bool
  passivity : Bool
  causality : Bool
  constraints : Bool
  wellPosed : Bool

def allPass (g : Gates) : Bool :=
  g.echo && g.gain && g.passivity && g.causality && g.constraints && g.wellPosed

def classifyCandidate (fixedPass familyPass allMembersFailed : Bool) : Outcome :=
  if fixedPass then .fixedPass
  else if familyPass then .familyPass
  else if allMembersFailed then .fail
  else .undetermined

def go (outcomes : List Outcome) : Bool :=
  outcomes.any (fun o => decide (o = .fixedPass))

def weakest : Nat := 9991054975
def largest : Nat := 2652368271342
def programSlots : Nat := 8
def events : Nat := 3
def trials : Nat := candidates.length * events * programSlots
def alphaNum : Nat := 27
def alphaDen : Nat := 10000

theorem candidateCount : candidates.length = 6 := by decide
theorem thresholdPins : weakest = 9991054975 ∧ largest = 2652368271342 := by decide
theorem dampingScaleOrder : weakest < 10 ^ 10 ∧ largest < 3 * 10 ^ 12 := by decide
theorem noEchoFails (a b c d e : Bool) :
    allPass ⟨false, a, b, c, d, e⟩ = false := rfl
theorem missingKerrEstimateBlocksPass (a b c d e : Bool) :
    allPass ⟨a, b, c, d, e, false⟩ = false := by simp [allPass]
theorem familyAloneStops : go [.familyPass, .fail, .undetermined] = false := by decide
theorem fixedPassTriggers : go [.familyPass, .fixedPass, .fail] = true := by decide
theorem undeterminedWithoutFailure : classifyCandidate false false false = .undetermined := rfl
theorem frozenFamilySize : trials = 144 := by decide
theorem singleWindowFloor :
    alphaNum * (369 + 1) < alphaDen ∧ alphaDen ≤ alphaNum * (370 + 1) := by decide
theorem correctedWindowFloor :
    alphaNum * (53332 + 1) < alphaDen * trials ∧
    alphaDen * trials ≤ alphaNum * (53333 + 1) := by decide

#print axioms candidateCount
#print axioms thresholdPins
#print axioms dampingScaleOrder
#print axioms noEchoFails
#print axioms missingKerrEstimateBlocksPass
#print axioms familyAloneStops
#print axioms fixedPassTriggers
#print axioms undeterminedWithoutFailure
#print axioms frozenFamilySize
#print axioms singleWindowFloor
#print axioms correctedWindowFloor

end Freeze21D
