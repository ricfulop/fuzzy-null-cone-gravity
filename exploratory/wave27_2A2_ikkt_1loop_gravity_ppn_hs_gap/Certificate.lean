import Init

namespace Audit

structure Gates where
  stationarity : Bool
  newton : Bool
  exchange : Bool
  higherSpin : Bool
  dispersive : Bool

def passes (g : Gates) : Bool :=
  g.stationarity && g.newton && g.exchange && g.higherSpin && g.dispersive

def hardFailure (gate algebra finiteMatrix kernel : Bool) : Bool :=
  gate && algebra && finiteMatrix && kernel

inductive Evidence where
  | pass | fail | gap
  deriving DecidableEq

inductive Verdict where
  | save | scopedObstruction | hold
  deriving DecidableEq

def classify (a b c : Evidence) : Verdict :=
  if a = .pass ∨ b = .pass ∨ c = .pass then .save
  else if a = .fail ∧ b = .fail ∧ c = .fail then .scopedObstruction
  else .hold

theorem save_iff (a b c : Evidence) :
    classify a b c = .save ↔ a = .pass ∨ b = .pass ∨ c = .pass := by
  cases a <;> cases b <;> cases c <;> decide

theorem obstruction_iff (a b c : Evidence) :
    classify a b c = .scopedObstruction ↔ a = .fail ∧ b = .fail ∧ c = .fail := by
  cases a <;> cases b <;> cases c <;> decide

theorem hold_iff (a b c : Evidence) :
    classify a b c = .hold ↔
      (a ≠ .pass ∧ b ≠ .pass ∧ c ≠ .pass) ∧
      (a = .gap ∨ b = .gap ∨ c = .gap) := by
  cases a <;> cases b <;> cases c <;> decide

theorem gates_iff (a b c d e : Bool) :
    passes ⟨a,b,c,d,e⟩ = true ↔ a = true ∧ b = true ∧ c = true ∧ d = true ∧ e = true := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

theorem failure_requires_kernel (g a n : Bool) :
    hardFailure g a n false = false := by
  cases g <;> cases a <;> cases n <;> decide

theorem undeformed_rank : (10 : Int) - 2 - 8 = 0 := by decide

theorem undeformed_flux_square (x : Int) : 8*x - 8*x = 0 := by
  omega

def softFirst (d : Int) : Int := 10 * (-3) * d
def softSecond (d trBox : Int) : Int := 10 * 9 * d + 20 * (-3) * trBox

theorem soft_mass (d : Int) : softFirst d = -30*d := by
  simp only [softFirst]
  omega

theorem soft_log (d trBox : Int) : softSecond d trBox = 90*d - 60*trBox := by
  simp only [softSecond]
  omega

-- The conjugate chiral mass squares to (8/32)^2 times the identity.
theorem polarized_first : (7 : Int) + 3*3 - 8*2 = 0 := by decide

-- Four times 32^2 times the constant supertrace coefficient.
theorem polarized_constant_fourth :
    (4 : Int) * (7 + 3*3*3) - 8*16 = 8 := by decide

-- l(l+1) coefficient of the compact fourth moment, times 8^4.
def polarizedSlope (a : Int) : Int :=
  2*(8*a-2*a*a)^2 + 64*a*a - 8*(a^4 - 8*a^3 + 24*a*a)

theorem polarized_slope_small : polarizedSlope 1 = 0 := by decide
theorem polarized_slope_large : polarizedSlope 3 = 0 := by decide

theorem requested_first : (7 : Int) + 3*3 - 8*18 = -128 := by decide

def radiusEquation (a : Int) : Int := 2*a*a - 8*a + 6
def radialHessian (a : Int) : Int := 6*a*a - 16*a + 6

theorem small_radius : radiusEquation 1 = 0 ∧ radialHessian 1 = -4 := by decide
theorem large_radius : radiusEquation 3 = 0 ∧ radialHessian 3 = 12 := by decide

def det (a b c d : Int) : Int := a*d - b*c

theorem det_on_diagonal (a b : Int) : det a 0 0 b = a*b := by
  simp [det]

theorem opposite_simple_residue_denominators (u v : Int) :
    (v-u) = -(u-v) := by omega

theorem signed_simple_residue_denominators (u v : Int) (h : u < v) :
    0 < v-u ∧ u-v < 0 := by
  exact ⟨Int.sub_pos.mpr h, Int.sub_lt_iff.mpr (by simpa only [Int.zero_add] using h)⟩

theorem source_numerator_cancellation (x a b : Int) :
    (a*(x-b))*(x-a) = a*((x-a)*(x-b)) := by
  rw [Int.mul_assoc, Int.mul_comm (x-b) (x-a)]

-- Positive source denominator after writing the scalar residue as n/d.
theorem cassini_signed (n d : Int) :
    (-23*(d+2*n) < 4000000*n ∧ 4000000*n < 23*(d+2*n)) ↔
      (-23*d < 4000046*n ∧ 3999954*n < 23*d) := by
  have lower : (-23*(d+2*n) < 4000000*n) ↔ (-23*d < 4000046*n) := by
    rw [show -23*(d+2*n) = -23*d - 46*n by omega, Int.sub_lt_iff]
    rw [show 4000000*n + 46*n = 4000046*n by omega]
  have upper : (4000000*n < 23*(d+2*n)) ↔ (3999954*n < 23*d) := by
    rw [← Int.add_lt_add_iff_right (-46*n)]
    rw [show 4000000*n + -46*n = 3999954*n by omega]
    rw [show 23*(d+2*n) + -46*n = 23*d by omega]
  exact and_congr lower upper

theorem cassini_strict_boundary :
    ¬ (3999954 * (23 : Int) < 23 * 3999954) := by decide

end Audit
