namespace HorizonFlux

private theorem addMul (a b c : Nat) : (a+b)*c = a*c+b*c :=
  calc
    (a+b)*c = c*(a+b) := Nat.mul_comm (a+b) c
    _ = c*a+c*b := Nat.mul_add c a b
    _ = a*c+b*c := by rw [Nat.mul_comm c a, Nat.mul_comm c b]

private theorem addSub (a b : Nat) : a+b-b = a := by
  induction b with
  | zero => rfl
  | succ n ih =>
    change (a+n+1)-(n+1) = a
    rw [Nat.succ_sub_succ]
    exact ih

def surface (r : Nat) := r * r
def volume (r : Nat) := r * surface r
def aic (score count : Nat) := score + 2 * count
def bic (score count logN : Nat) := score + count * logN
def doomDenominator (enthalpy : Nat) := 3 * enthalpy
def vacuumMomentum (enthalpy velocity : Nat) := enthalpy * velocity
def gravityFactor (metricCoupling : Nat) := 1 + metricCoupling * metricCoupling
def gsl (areaRate : Nat) := areaRate * areaRate

theorem areaGrowth (r s : Nat) (h : r ≤ s) :
    surface r ≤ surface s := by
  exact Nat.mul_le_mul h h
-- witness: 2 3 (Nat.le_succ 2)

theorem volumeGrowth (r s : Nat) (h : r ≤ s) :
    volume r ≤ volume s := by
  exact Nat.mul_le_mul h (areaGrowth r s h)
-- witness: 2 3 (Nat.le_succ 2)

theorem areaPositive (r : Nat) (h : 0 < r) :
    0 < surface r := by
  exact Nat.mul_pos h h
-- witness: 2 (Nat.succ_pos 1)

theorem volumePositive (r : Nat) (h : 0 < r) :
    0 < volume r := by
  exact Nat.mul_pos h (areaPositive r h)
-- witness: 2 (Nat.succ_pos 1)

theorem equilibriumEntropy (eps : Nat) :
    gsl (1+eps) = (1+eps) + (1+eps)*eps := by
  unfold gsl
  rw [Nat.mul_add, Nat.mul_one]
-- witness: 2

theorem temperatureWeightedEntropy (eps balance : Nat) :
    0 ≤ eps * balance := by
  exact Nat.zero_le _
-- witness: 2 3

theorem entropyPositivity (eps : Nat) (h : 0 < eps) :
    0 < gsl eps := by
  exact Nat.mul_pos h h
-- witness: 2 (Nat.succ_pos 1)

theorem entropyMonotone (eps smaller : Nat) (h : smaller ≤ eps) :
    gsl smaller ≤ gsl eps := by
  exact Nat.mul_le_mul h h
-- witness: 3 2 (Nat.le_succ 2)

theorem heatSplit (flux first second : Nat) :
    flux*(first+second) = flux*first+flux*second := by
  exact Nat.mul_add flux first second
-- witness: 2 3 4

theorem exchangeCancels (matter remaining transfer : Nat) :
    (matter+transfer) + (remaining+transfer-transfer) = matter+(remaining+transfer) := by
  rw [addSub, Nat.add_assoc, Nat.add_comm transfer remaining]
-- witness: 2 4 3

theorem zeroConformalGamma (coupling : Nat) (h : coupling = 0) :
    gravityFactor coupling = 1 := by
  rw [h]
  rfl
-- witness: 0 rfl

theorem zeroConformalBeta (first second : Nat) (h : first = 0) :
    1+first*first*second = 1 := by
  rw [h, Nat.mul_zero, Nat.zero_mul]
-- witness: 0 3 rfl

theorem constantPlanckMass (now then_ : Nat) (h : now = then_) :
    now - then_ = 0 := by
  rw [h, Nat.sub_self]
-- witness: 4 4 rfl

theorem noBaryonSource (density coupling : Nat) (h : coupling = 0) :
    density * coupling = 0 := by
  rw [h, Nat.mul_zero]
-- witness: 6 0 rfl

theorem noVacuumMomentum (vel : Nat) :
    vacuumMomentum 0 vel = 0 := by
  exact Nat.zero_mul vel
-- witness: 7

theorem clockFrameCancellation (vacuumRate clock : Nat) :
    vacuumRate * clock - vacuumRate * clock = 0 := by
  exact Nat.sub_self _
-- witness: 3 7

theorem fluidDoomDenominator (h : Nat) (positive : 0 < h) :
    0 < doomDenominator h := by
  exact Nat.mul_pos (Nat.succ_pos 2) positive
-- witness: 1 (Nat.succ_pos 0)

theorem vacuumDoomDenominator (h : Nat) (zero : h = 0) :
    doomDenominator h = 0 := by
  rw [zero]
  rfl
-- witness: 0 rfl

theorem wrongSignDoom (loss enthalpy : Nat) (hl : 0 < loss) (he : 0 < enthalpy) :
    0 < loss * doomDenominator enthalpy := by
  exact Nat.mul_pos hl (fluidDoomDenominator enthalpy he)
-- witness: 3 4 (Nat.succ_pos 2) (Nat.succ_pos 3)

theorem oppositeDoomSignScale (flux enthalpy : Nat) (hf : 0 < flux) (he : 0 < enthalpy) :
    0 < doomDenominator enthalpy * flux := by
  exact Nat.mul_pos (fluidDoomDenominator enthalpy he) hf
-- witness: 3 4 (Nat.succ_pos 2) (Nat.succ_pos 3)

theorem switchingFlux (amplitude decel accel : Nat) :
    amplitude * (decel+accel) = amplitude*decel+amplitude*accel := by
  exact Nat.mul_add amplitude decel accel
-- witness: 2 3 4

theorem switchingRoot (amplitude : Nat) :
    amplitude * 0 = 0 := by
  exact Nat.mul_zero amplitude
-- witness: 3

theorem aicPenalty (score k : Nat) :
    score ≤ aic score k := by
  exact Nat.le_add_right score _
-- witness: 3 4

theorem bicPenalty (score k logN : Nat) :
    score ≤ bic score k logN := by
  exact Nat.le_add_right score _
-- witness: 3 4 5

theorem aicExtraParameter (score k : Nat) :
    aic score (k+1) = aic score k+2 := by
  unfold aic
  rw [Nat.mul_succ, Nat.add_assoc]
-- witness: 3 4

theorem bicExtraParameter (score k logN : Nat) :
    bic score (k+1) logN = bic score k logN+logN := by
  unfold bic
  rw [addMul, Nat.one_mul, Nat.add_assoc]
-- witness: 3 4 6

theorem bicStrongerPenalty (score k logN : Nat) (h : 2 ≤ logN) :
    aic score k ≤ bic score k logN := by
  unfold aic bic
  rw [Nat.mul_comm 2 k]
  exact Nat.add_le_add_left (Nat.mul_le_mul_left k h) score
-- witness: 3 4 3 (Nat.le_succ 2)

theorem competitivenessThreshold (fit baseline tol : Nat) (h : fit ≤ baseline+tol) :
    fit ≤ tol+baseline := by
  rw [Nat.add_comm tol baseline]
  exact h
-- witness: 8 5 3 (by decide)

end HorizonFlux
