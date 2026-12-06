-- Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/Pilot.lean
import Init

set_option warningAsError true

def adjointDimension (n : Nat) := n*n-1
def fermionDimension (d : Nat) := 16*d
def radialDegree (d : Nat) := 10*d + 8*d

theorem suFiveAdjoint : adjointDimension 5 = 24 := by decide
theorem suFiveFermion : fermionDimension (adjointDimension 5) = 384 := by decide
theorem suFiveWardTarget : radialDegree (adjointDimension 5) = 432 := by decide

def squared (x y : Int) := x*x + y*y

-- For rational coordinates take a common denominator and clear it first.
def sumX : List (Int × Int) → Int
  | [] => 0
  | (x, _) :: rest => x + sumX rest

def sumY : List (Int × Int) → Int
  | [] => 0
  | (_, y) :: rest => y + sumY rest

def energy : List (Int × Int) → Int
  | [] => 0
  | (x, y) :: rest => squared x y + energy rest

def centeredEnergy (mx my : Int) : List (Int × Int) → Int
  | [] => 0
  | (x, y) :: rest => squared (x-mx) (y-my) + centeredEnergy mx my rest

theorem centeredIdentity (xs : List (Int × Int)) (mx my : Int) :
    centeredEnergy mx my xs =
      energy xs - 2 * (mx * sumX xs + my * sumY xs) + (xs.length : Int) * squared mx my := by
  induction xs with
  | nil => simp [centeredEnergy, energy, sumX, sumY]
  | cons p rest ih =>
    rcases p with ⟨x, y⟩
    simp only [centeredEnergy, energy, sumX, sumY, List.length_cons, Int.natCast_add,
      Int.ofNat_one, squared] at ih ⊢
    grind

private theorem squareNonnegative (a : Int) : 0 ≤ a*a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have h' : a ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h' h'

theorem centeredNonnegative (xs : List (Int × Int)) (mx my : Int) :
    0 ≤ centeredEnergy mx my xs := by
  induction xs with
  | nil => simp [centeredEnergy]
  | cons p rest ih =>
    rcases p with ⟨x, y⟩
    simp only [centeredEnergy, squared]
    exact Int.add_nonneg
      (Int.add_nonneg (squareNonnegative _) (squareNonnegative _)) ih

theorem fixedNormEnergy (xs : List (Int × Int)) (q : Int)
    (hnorm : ∀ p ∈ xs, squared p.1 p.2 = q*q) :
    energy xs = (xs.length : Int) * (q*q) := by
  induction xs with
  | nil => simp [energy]
  | cons p rest ih =>
    rcases p with ⟨x, y⟩
    have hp := hnorm (x, y) (by simp)
    have hr : ∀ p ∈ rest, squared p.1 p.2 = q*q := by
      intro p hp
      exact hnorm p (by simp [hp])
    simp only [energy, hp, ih hr, List.length_cons, Int.natCast_add, Int.ofNat_one]
    grind

-- This is the unit-modulus variance identity before division by length and q².
theorem unitPhaseVariance (xs : List (Int × Int)) (q mx my : Int)
    (hnorm : ∀ p ∈ xs, squared p.1 p.2 = q*q)
    (hx : sumX xs = (xs.length : Int) * mx)
    (hy : sumY xs = (xs.length : Int) * my) :
    0 ≤ centeredEnergy mx my xs ∧
      centeredEnergy mx my xs = (xs.length : Int) * (q*q - squared mx my) := by
  refine ⟨centeredNonnegative xs mx my, ?_⟩
  rw [centeredIdentity, fixedNormEnergy xs q hnorm, hx, hy]
  unfold squared
  grind

def blockSize (ceilTwentyTau : Nat) : Nat := max 50 ceilTwentyTau

theorem blockImplication (ceilTwentyTau : Nat) :
    50 ≤ blockSize ceilTwentyTau ∧ ceilTwentyTau ≤ blockSize ceilTwentyTau := by
  exact ⟨Nat.le_max_left _ _, Nat.le_max_right _ _⟩

theorem tenBlocksGiveFiveDoubled (samples b : Nat) (h : 10*b ≤ samples) :
    5*(2*b) ≤ samples := by omega

def taskZeroCap : Nat := 540
def warmupCap : Nat := 660
def measurementCap : Nat := 1200
def analysisCap : Nat := 540
def startCap : Nat := 3060
def totalCap : Nat := 7200

theorem exactCaps :
    warmupCap + 2*measurementCap = startCap ∧
    taskZeroCap + 2*startCap + analysisCap = totalCap ∧
    measurementCap = 20*60 ∧ warmupCap = 11*60 := by decide

theorem ledgerBounds (t0 a s0 s1 s2 t1 t2 t3 : Nat)
    (h0 : t0 ≤ taskZeroCap) (ha : a ≤ analysisCap)
    (hs0 : s0 ≤ warmupCap) (ht1 : t1 ≤ warmupCap)
    (hs1 : s1 ≤ measurementCap) (hs2 : s2 ≤ measurementCap)
    (ht2 : t2 ≤ measurementCap) (ht3 : t3 ≤ measurementCap) :
    s0+s1+s2 ≤ startCap ∧ t1+t2+t3 ≤ startCap ∧
    t0+a+s0+s1+s2+t1+t2+t3 ≤ totalCap := by
  unfold taskZeroCap analysisCap warmupCap measurementCap at *
  unfold startCap totalCap
  omega

#print axioms suFiveAdjoint
#print axioms suFiveFermion
#print axioms suFiveWardTarget
#print axioms centeredIdentity
#print axioms centeredNonnegative
#print axioms fixedNormEnergy
#print axioms unitPhaseVariance
#print axioms blockImplication
#print axioms tenBlocksGiveFiveDoubled
#print axioms exactCaps
#print axioms ledgerBounds
