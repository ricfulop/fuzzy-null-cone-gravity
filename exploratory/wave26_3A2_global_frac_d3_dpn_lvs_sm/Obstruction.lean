import Init

/-! Degree and Jacobian certificate for the literal Eq. (4.11)
    specialization of the Table 3 complete intersection. -/
namespace Wave26

-- A linear x2 monomial nonzero at P7 after differentiation has support
-- {x2,x3,x4,x7,x9}. The x3 equation fixes x3 independently.
theorem noNormalP7 (x4 x7 x9 : Nat)
    (row1 : x7 + x9 = 4) (row2 : 1 + x9 = 2)
    (row4 : x4 + x7 = 2) : False := by omega

-- At P8 the x4 equation is independent, with x8 in row 3.
theorem noNormalP8 (x3 x8 x9 : Nat)
    (row1 : x8 + x9 = 4) (row2 : x9 + 1 = 2)
    (row3 : x3 + x8 = 2) : False := by omega

def JacobianP7 : Fin 2 → Fin 5 → Int :=
  fun row col => if row = 0 ∧ col = 4 then -1 else 0

def JacobianP8 : Fin 2 → Fin 5 → Int :=
  fun row col => if row = 0 ∧ col = 4 then -1 else 0

def minor {n : Nat} (jacobian : Fin 2 → Fin n → Int) (i j : Fin n) : Int :=
  jacobian 0 i * jacobian 1 j - jacobian 0 j * jacobian 1 i

theorem rankBelowTwoP7 (i j : Fin 5) : minor JacobianP7 i j = 0 := by
  simp [minor, JacobianP7]

theorem rankBelowTwoP8 (i j : Fin 5) : minor JacobianP8 i j = 0 := by
  simp [minor, JacobianP8]

theorem rankAtLeastOneP7 : JacobianP7 0 4 = -1 := rfl
theorem rankAtLeastOneP8 : JacobianP8 0 4 = -1 := rfl

-- The O7 imposes x5=0, deleting the x5 derivative (column 2).
def o7Column : Fin 4 → Fin 5 :=
  fun i => if i.val < 2 then ⟨i.val, by omega⟩ else ⟨i.val + 1, by omega⟩

theorem o7RankBelowTwoP7 (i j : Fin 4) :
    minor (fun row col => JacobianP7 row (o7Column col)) i j = 0 :=
  rankBelowTwoP7 (o7Column i) (o7Column j)

theorem o7RankBelowTwoP8 (i j : Fin 4) :
    minor (fun row col => JacobianP8 row (o7Column col)) i j = 0 :=
  rankBelowTwoP8 (o7Column i) (o7Column j)

-- A nonzero gauge-invariant covector on (bulk axion, charged matter phase).
def residualPhase (bulk phase : Int) : Int := 2 * bulk - 4 * phase

theorem residualPhaseGaugeInvariant (bulk phase gauge : Int) :
    residualPhase (bulk + 4 * gauge) (phase + 2 * gauge) =
      residualPhase bulk phase := by
  simp [residualPhase]
  omega

theorem residualPhaseNonconstant :
    residualPhase 1 0 ≠ residualPhase 0 0 := by decide

-- A potential independent of a coordinate has vanishing finite mixed
-- differences in that direction, for arbitrary steps and other fields.
theorem phaseMixedDifference
    (potential : Int → Int → Int)
    (shift : ∀ x a b, potential x a = potential x b)
    (x angle dx da : Int) :
    potential (x + dx) (angle + da) - potential (x + dx) angle -
      potential x (angle + da) + potential x angle = 0 := by
  rw [shift (x + dx) (angle + da) angle, shift x (angle + da) angle]
  omega

-- Three independent requirements, of which the two-point geometry fails.
def link4 (geometry quiver hessian : Bool) : Bool := geometry && quiver && hessian

theorem withholdAtFailedGeometry (quiver hessian : Bool) :
    link4 false quiver hessian = false := rfl

theorem link4Reachable : link4 true true true = true := rfl

end Wave26
