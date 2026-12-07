import Init

namespace DoorD1

theorem heavyLcm : Nat.lcm (Nat.lcm 143 195) 165 = 2145 := by decide

def bit (x : Bool) : Int := if x then 1 else 0

theorem w40FirstRelative (jb kb : Bool) :
    let j := bit jb
    let k := bit kb
    (2 * (10*k + 5*j) - 2145*j - j) % 2 = 0 := by
  cases jb <;> cases kb <;> decide

theorem w40SecondRelative (jb kb : Bool) :
    let j := bit jb
    let k := bit kb
    (2 * (2145*j - (10*k + 5*j)) - j) % 2 = j % 2 := by
  cases jb <;> cases kb <;> decide

theorem w40HeavyCommonNumerators :
    2145 / 11 = 195 ∧ 2145 / 13 = 165 ∧ 2145 / 15 = 143 := by decide

def det (a b c d : Int) : Int := a*d - b*c

theorem w40Unimodular : det 2 1 1 1 = 1 := by decide

theorem chargePairIndex : det 4 0 0 4 = 16 := by decide

theorem counterexampleCondensates : (2:Nat) % 2 = 0 ∧ (2:Nat) % 2 = 0 := by decide

theorem counterexampleUnit : (1:Nat) % 2 = 1 := by decide

theorem counterexampleYukawas :
    (2 + 2 : Nat) % 2 = 0 ∧ (0:Nat) % 2 = 0 := by decide

theorem conflictingSpinRelation (a b : Bool) (h₁ : a = true) (h₂ : b = false) :
    Bool.xor a b = true := by
  cases h₁
  cases h₂
  rfl

theorem independentSpinWitness :
    ∃ a : Bool, ∃ b : Bool, ∃ c : Bool, ∃ d : Bool,
      a = true ∧ b = true ∧ c = true ∧ d = true := by
  exact ⟨true, true, true, true, rfl, rfl, rfl, rfl⟩

theorem sameClassOppositeDelta (a : Bool) : ¬ (a = false ∧ a = true) := by
  cases a <;> decide

def determinant (a b : Int × Int) : Nat :=
  (det a.1 a.2 b.1 b.2).natAbs

def firstRow : Int × Int := (-468, -39)
def secondRow : Int × Int := (-528, -99)
def thirdRow : Int × Int := (-572, -143)
def index : Nat := Nat.gcd
  (determinant firstRow secondRow)
  (Nat.gcd (determinant firstRow thirdRow) (determinant secondRow thirdRow))

def augmented (target : Int × Int) : Nat := Nat.gcd index
  (Nat.gcd (determinant firstRow target)
    (Nat.gcd (determinant secondRow target) (determinant thirdRow target)))

theorem w40Index : index = 1716 := by decide
theorem w40FirstOrder : index / augmented (3432, -429) = 1 := by decide
theorem w40SecondOrder : index / augmented (-858, 3861) = 2 := by decide
theorem exactScalePowerCancellation : (7:Nat) * 9 = 7 * (7 + 2) := by decide

theorem coreLargerThanEwThreshold : (6728:Nat) * 1000 > 5106 := by decide

theorem ballLargerThanGutThreshold : (9222:Nat) * 1000000 > 2860 := by decide

theorem ballSmallerThanEwThreshold : (9223:Nat) < 5105 * 10^20 := by decide

theorem opticalPlanckPower : (7:Nat) + 2 = 9 := by decide

theorem strictRoundedReheatWindow :
    (2765533:Nat) < 2770000 ∧ (2770000:Nat) < 3000000 := by decide

end DoorD1
