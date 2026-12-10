-- Integer models for the finite algebra and gate inequalities.
set_option warningAsError true

def commDiag (a : Int) : Int × Int × Int × Int :=
  (0, a, a - a, -a)

theorem rotationCommutator (a : Int) :
    commDiag a = (0, a, 0, -a) := by
  simp [commDiag]

def tripletCasimir (a : Int) : Int × Int × Int × Int :=
  (0, 0 + a, a + 0, a + 0)

theorem rotationCasimir (a : Int) :
    tripletCasimir a = (0, a, a, a) := by
  simp [tripletCasimir]

theorem canonicalAreaGrid :
    836341 < 2^21 ∧ 1177178 < 2^21 ∧ 2^21 < 2^22 ∧ 2^22 < 2^23 ∧ 2^23 < 2^24 := by
  decide

theorem rankEndpointAblation (s : Nat) (h : s ≤ min 8 (8 - 8)) : s = 0 := by
  omega

theorem rankMidpointBound (i s : Nat) (h : s ≤ min i (8-i)) : s ≤ 4 := by
  omega

theorem contactLiftDistributes (v c g : Int) :
    g * (v + c) = g*v + g*c := by
  exact Int.mul_add g v c

theorem contactDeficit (v c : Int) (hc : 0 < c) :
    v + c > v := by
  omega

theorem weightedContactRatio (u : Int) (hu : 0 < u) : 2*u > u := by
  omega

theorem fixedTransferBelowTwo (d n₁ n₂ : Int) (h₁ : 0 < n₁) (h₂ : 0 < n₂) :
    2*d - n₁ - n₂ < 2*d := by
  omega

theorem approachForward (d a b : Int) (ha : 0 < a) (hb : a < b) :
    2*d - b < 2*d - a ∧ 2*d - a < 2*d := by
  omega

theorem coupledGram2 (x y : Int) :
    0 ≤ x*x + y*y := by
  exact Int.add_nonneg ((by simpa [Int.pow_succ, Int.pow_zero] using Int.sq_nonneg x)) ((by simpa [Int.pow_succ, Int.pow_zero] using Int.sq_nonneg y))

theorem coupledGram3 (x y z : Int) :
    0 ≤ x*x + y*y + z*z := by
  exact Int.add_nonneg (coupledGram2 x y) ((by simpa [Int.pow_succ, Int.pow_zero] using Int.sq_nonneg z))

theorem negativeMinorObstruction : (3 : Int)*3 - 4*4 < 0 := by
  decide

theorem canonicalSpeciesScale :
    10492224237219270 < 39890272957338536 ∧ 39890272957338536 < 40121936411513250 := by
  decide

def admit (checksums : Bool) (reference : Option Nat) (skip : Nat) (residual : Int) : Bool :=
  checksums && (reference.isSome && (decide (skip = 0) && decide (0 ≤ residual)))

theorem gateMissingReference (checksums : Bool) (skip : Nat) (err : Int) :
    admit checksums none skip err = false := by
  simp [admit]

theorem gateBadChecksum (ref : Option Nat) (skip : Nat) (err : Int) :
    admit false ref skip err = false := by
  rfl

theorem gateSkippedDense (checksums : Bool) (ref : Option Nat) (err : Int) :
    admit checksums ref 1 err = false := by
  simp [admit]

theorem gateNegativeResidual (checksums : Bool) (ref : Option Nat) (skip : Nat) :
    admit checksums ref skip (-1) = false := by
  simp [admit]
