import Init

set_option warningAsError true
set_option maxRecDepth 10000
set_option maxHeartbeats 0

namespace SmoothReference

def tailTerm (j : Rat) : Rat :=
  (2*j + 1) / ((j*j) * ((j+1)*(j+1)))

def inverseSquare (j : Rat) : Rat := 1 / (j*j)

theorem tailStep (j : Rat) (hj : 0 < j) :
    tailTerm j = inverseSquare j - inverseSquare (j+1) := by
  let a := j*j
  let b := (j+1)*(j+1)
  have ja : a ≠ 0 := Rat.ne_of_gt (Rat.mul_pos hj hj)
  have hp : 0 < j+1 := by grind
  have jb : b ≠ 0 := Rat.ne_of_gt (Rat.mul_pos hp hp)
  have hn : 2*j+1 = b-a := by dsimp [a,b]; grind
  change (2*j+1)/(a*b) = 1/a-1/b
  rw [hn, Rat.div_def, Rat.inv_mul_rev, Rat.sub_eq_add_neg, Rat.add_mul, Rat.neg_mul]
  have h₁ : b * (b⁻¹ * a⁻¹) = a⁻¹ := by
    rw [← Rat.mul_assoc, Rat.mul_inv_cancel _ jb, Rat.one_mul]
  have h₂ : a * (b⁻¹ * a⁻¹) = b⁻¹ := by
    rw [Rat.mul_comm b⁻¹ a⁻¹, ← Rat.mul_assoc, Rat.mul_inv_cancel _ ja, Rat.one_mul]
  rw [h₁, h₂]
  simp [Rat.div_def, Rat.sub_eq_add_neg]

def partialTail (a : Nat) : Nat → Rat
  | 0 => 0
  | n+1 => partialTail a n + tailTerm ((a+n+1 : Nat) : Rat)

theorem telescope (a n : Nat) :
    partialTail a n = inverseSquare ((a+1 : Nat) : Rat) -
      inverseSquare ((a+n+1 : Nat) : Rat) := by
  induction n with
  | zero => simp [partialTail]; grind
  | succ k ih =>
    have hpN : 0 < a+k+1 := by omega
    have hp : (0 : Rat) < ((a+k+1 : Nat) : Rat) := by exact_mod_cast hpN
    have hs : ((a+(k+1)+1 : Nat) : Rat) = ((a+k+1 : Nat) : Rat)+1 := by
      push_cast
      grind
    rw [partialTail, ih, tailStep _ hp, hs]
    grind

theorem tailUpper (a n : Nat) :
    partialTail a n ≤ inverseSquare ((a+1 : Nat) : Rat) := by
  rw [telescope]
  have hpN : 0 < a+n+1 := by omega
  have hp : (0 : Rat) < ((a+n+1 : Nat) : Rat) := by exact_mod_cast hpN
  have hpp := Rat.mul_pos hp hp
  unfold inverseSquare
  have hpos : (0 : Rat) ≤ 1 / (((a+n+1 : Nat) : Rat) * ((a+n+1 : Nat) : Rat)) := by
    rw [Rat.div_def, Rat.one_mul]
    exact Rat.le_of_lt (Rat.inv_pos.mpr hpp)
  grind

def supportMultiplier (k : Rat) (eqL1 oppL1 eqC oppC : Rat) : Rat :=
  (k+1)^2 * (eqL1+oppL1) + (eqC+oppC)/k

def massIntegral (lo : Rat) (hi : Option Rat) : Rat :=
    (1/lo^3 - (hi.map (fun r => 1/r^3)).getD 0)/3

def piece (row : Rat × Option Rat × Rat × Rat × Rat × Rat × Rat) : Rat :=
  let (lo, hi, k, eqL1, oppL1, eqC, oppC) := row
  supportMultiplier k eqL1 oppL1 eqC oppC * massIntegral lo hi

inductive Verdict where
  | pass | partialGate | stop | openGate
  deriving DecidableEq

def gate (retains summable outside inside stable continuum scope obstruction : Bool) : Verdict :=
  if retains && summable && outside && inside && stable && continuum && scope then .pass
  else if retains && summable && outside && inside then .partialGate
  else if obstruction && !(retains && summable) then .stop
  else .openGate

def synthetic (contact : Rat) : Verdict :=
  let source : Rat := 1/2
  let centerTarget := source + contact * 0
  let badTarget := source + contact * (-1/8)
  let outside := decide (badTarget < 0)
  gate (decide (contact ≠ 0)) true outside (decide (0 ≤ centerTarget ∧ centerTarget ≤ 1))
    outside true true (decide (contact = 0))

theorem syntheticRetains : synthetic 8 = .pass := by decide +kernel
theorem syntheticCancels : synthetic 0 = .stop := by decide +kernel

-- Numerical certificate declarations are appended by lean_check.py.
