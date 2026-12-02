import Init

namespace Track2Control

structure BoundedTerm where
  lower : Rat
  upper : Rat
  cap : Rat
  coefficient : Rat
  primal : Rat

def BoundedTerm.admissible (t : BoundedTerm) : Prop :=
  0 ≤ t.lower ∧ t.lower ≤ t.coefficient ∧ t.coefficient ≤ t.upper ∧
  0 ≤ t.primal ∧ t.primal ≤ t.cap

def value (ts : List BoundedTerm) : Rat :=
  match ts with
  | [] => 0
  | t :: tail => t.coefficient*t.primal + value tail

def capValue (ts : List BoundedTerm) : Rat :=
  match ts with
  | [] => 0
  | t :: tail => t.upper*t.cap + capValue tail

/-- The selected row pairs with nonnegative scalar and PSD diagonal entries.
Endpoints can differ independently within the certified boxes. -/
theorem row_bounds (ts : List BoundedTerm)
    (h : ∀ t, t ∈ ts → t.admissible) :
    0 ≤ value ts ∧ value ts ≤ capValue ts := by
  induction ts with
  | nil => exact ⟨Rat.le_refl, Rat.le_refl⟩
  | cons t ts ih =>
    rcases h t (by simp) with ⟨hlo,hcoeff,hup,hx,hcap⟩
    obtain ⟨hn,hm⟩ := ih (fun w hw => h w (by simp [hw]))
    have hc := Rat.le_trans hlo hcoeff
    have hnn : 0 ≤ t.coefficient*t.primal := Rat.mul_nonneg hc hx
    have hl := Rat.mul_le_mul_of_nonneg_right hup hx
    have hr := Rat.mul_le_mul_of_nonneg_left hcap (Rat.le_trans hc hup)
    have ha := Rat.le_trans hl hr
    constructor
    · exact Rat.add_nonneg hnn hn
    · exact Rat.le_trans (Rat.add_le_add_right.mpr ha) (Rat.add_le_add_left.mpr hm)

theorem negative_rhs_infeasible (ts : List BoundedTerm) (rhs rhsUpper : Rat)
    (h : ∀ t, t ∈ ts → t.admissible)
    (eq : value ts = rhs) (hb : rhs ≤ rhsUpper) (cert : rhsUpper < 0) : False := by
  have hle := Rat.le_trans (row_bounds ts h).1 (show value ts ≤ rhsUpper from eq ▸ hb)
  exact (Rat.not_lt.mpr hle) cert

theorem overshoot_infeasible (ts : List BoundedTerm) (rhs rhsLower : Rat)
    (h : ∀ t, t ∈ ts → t.admissible)
    (eq : value ts = rhs) (hb : rhsLower ≤ rhs) (cert : capValue ts < rhsLower) : False := by
  have le := (row_bounds ts h).2
  rw [eq] at le
  exact (Rat.not_lt.mpr (Rat.le_trans hb le)) cert

/-- Lorentz constraints for P and its cap imply the diagonal box. -/
theorem soc_diagonal_caps (p q cap : Int)
    (hlo : -(p+q) ≤ p-q ∧ p-q ≤ p+q)
    (hhi : -(2*cap-p-q) ≤ p-q ∧ p-q ≤ 2*cap-p-q) :
    0 ≤ p ∧ 0 ≤ q ∧ p ≤ cap ∧ q ≤ cap := by
  omega

end Track2Control

#print axioms Track2Control.row_bounds
#print axioms Track2Control.negative_rhs_infeasible
#print axioms Track2Control.overshoot_infeasible
#print axioms Track2Control.soc_diagonal_caps
