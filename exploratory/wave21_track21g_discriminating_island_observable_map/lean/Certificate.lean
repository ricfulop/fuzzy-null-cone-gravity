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

def rows : List (Rat × Option Rat × Rat × Rat × Rat × Rat × Rat) := [
  ((1/1), some (9/8), 4, (1/1), (1306985373/625000000), (581820172383/5000000000), (549278597693/1250000000)),
  ((9/8), some (5/4), 4, (1/1), (19100120519/10000000000), (593978351039/5000000000), (3768044286949/10000000000)),
  ((5/4), some (3/2), 4, (1/1), (1783981801/1000000000), (61353485991/500000000), (1744881059473/5000000000)),
  ((3/2), some (2/1), 4, (1/1), (16141605799/10000000000), (637695452301/5000000000), (3049538761213/10000000000)),
  ((2/1), some (3/1), 4, (1/1), (3572967839/2500000000), (82674273407/625000000), (1264471356549/5000000000)),
  ((3/1), some (4/1), 4, (1/1), (6345778487/5000000000), (671940384089/5000000000), (2025961421993/10000000000)),
  ((4/1), some (8/1), 4, (1/1), (3002166801/2500000000), (690457802637/5000000000), (951373760559/5000000000)),
  ((8/1), some (16/1), 4, (1/1), (2761826987/2500000000), (1396818827553/10000000000), (1632975839851/10000000000)),
  ((16/1), some (32/1), 4, (1/1), (5304684657/5000000000), (280956520609/2000000000), (379355878437/2500000000)),
  ((32/1), some (128/1), 4, (1/1), (10400354547/10000000000), (1411251557687/10000000000), (734492032237/5000000000)),
  ((128/1), some (62710/1), 4, (1/1), (10247133367/10000000000), (1412994438059/10000000000), (285553009977/2000000000)),
  ((62710/1), none, 4, (1/1), (10196946653/10000000000), (706377402609/5000000000), (1412784746747/10000000000))]

def piLower : Rat := (3141592653589793/1000000000000000)
def lambda : Rat := 1/800
def supportUpper : Rat := (40512868429/2500000)
def controlTargetLower : Rat := (59374694773/1000000000000) +
    (4828125/128) * (7952654833893/8000000000000) + (265625/256) * (112258437447/3500000000000) + (46875/64) * (-20266873/80000000000) + (15625/256) * (-6981565277249/3500000000000000)

theorem firstCellArithmetic :
    supportMultiplier 4 1 (1306985373/625000000)
      (581820172383/5000000000)
      (549278597693/1250000000)
      = (864904572311/4000000000) := by decide +kernel

theorem continuumSupportArithmetic :
    (rows.map piece).foldl (· + ·) 0 / (piLower * lambda) ≤ supportUpper := by decide +kernel

theorem controlFarkas : controlTargetLower > supportUpper := by decide +kernel

#print axioms tailStep
#print axioms telescope
#print axioms tailUpper
#print axioms firstCellArithmetic
#print axioms continuumSupportArithmetic
#print axioms controlFarkas
#print axioms syntheticRetains
#print axioms syntheticCancels

end SmoothReference
