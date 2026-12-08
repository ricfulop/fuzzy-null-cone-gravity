import Init

namespace N6

inductive Verdict where
  | primal | dual | hold
  deriving DecidableEq

def classify (common primal dual : Bool) : Verdict :=
  if common then
    if primal == dual then .hold else if primal then .primal else .dual
  else .hold

theorem missingCommon (p d : Bool) : classify false p d = .hold := rfl
theorem bothCertificates : classify true true true = .hold := by decide
theorem noCertificate : classify true false false = .hold := by decide
theorem primalReachable : classify true true false = .primal := by decide
theorem dualReachable : classify true false true = .dual := by decide

theorem primalRequiresEvidence (c p d : Bool) :
    classify c p d = .primal → c = true ∧ p = true ∧ d = false := by
  cases c <;> cases p <;> cases d <;> decide

theorem dualRequiresEvidence (c p d : Bool) :
    classify c p d = .dual → c = true ∧ p = false ∧ d = true := by
  cases c <;> cases p <;> cases d <;> decide

-- Denominator-cleared slack difference for scalar contractions x/n and y/n.
-- x + d = y <= n. The proof uses d <= n and is sharp at y = n.
theorem squareIncrementBound (x d n : Nat) (h : x + d ≤ n) :
    (x+d)*(x+d) ≤ x*x + d*(n+n-d) := by
  have hd : x+x+d ≤ n+n-d := by omega
  have hp := Nat.mul_le_mul_left d hd
  calc
    (x+d)*(x+d) = x*x + d*(x+x+d) := by
      simp [Nat.mul_add, Nat.mul_comm, Nat.add_assoc]
    _ ≤ x*x + d*(n+n-d) := Nat.add_le_add_left hp _

-- Fixed exact examples for unweighted loss 1 and weighted loss 1/k,
-- and equal detector intensity for two opposite real amplitudes.
def detectorIntensity (s : Int) : Int := s*s
theorem detectorPhaseDegeneracy :
    detectorIntensity 1 = detectorIntensity (-1) ∧ (1 : Int) - (-1) = 2 := by decide
theorem noUniformInverseForAnyNaturalMultiplier (k : Nat) :
    ∃ n : Nat, 0 < n ∧ k * 1 < n * 1 := by
  exact ⟨k+1, by omega, by simp⟩
theorem twoByTwoViolation : (2 : Int) * 2 > 1 * 1 := by decide

end N6
