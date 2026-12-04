import Init

set_option warningAsError true

def step : Rat := 1 / 8192
def eta : Rat := 1 / 4096
def cutoff : Rat := 512
def modes : Nat := 4194304
def node (j : Nat) : Rat := ((j : Rat) + 1/2) * step

theorem lattice_parameters :
    (modes : Rat) * step = cutoff ∧ eta = 2 * step ∧
    node 0 = 1/16384 ∧ node (modes - 1) = cutoff - 1/16384 := by decide +kernel

theorem node_ohmic_nonnegative (a g : Rat) (hg : 0 ≤ g) (ha : 0 ≤ a) :
    0 ≤ g * step * eta * a :=
  Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg hg (by decide +kernel)) (by decide +kernel)) ha

theorem first_drude_weights :
    let nu := node 0
    (1/10 : Rat)^2 / ((1/10 : Rat)^2 + nu^2) = 67108864 / 67108889 ∧
    (1 : Rat)^2 / (1 + nu^2) = 268435456 / 268435457 := by decide +kernel

theorem cayley_norms (d r y : Int) (hd : 0 ≤ d) (hr : 0 ≤ r) :
    (d-r)*(d-r) + y*y ≤ (d+r)*(d+r) + y*y := by
  have h : 0 ≤ d * r := Int.mul_nonneg hd hr
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_comm r d]
  omega

theorem kms_positive_line (q p w : Rat) : (q * p) * w = q * (p * w) :=
  Rat.mul_assoc q p w

theorem kms_negative_line (q p w : Rat) (hq : q ≠ 0) :
    (q⁻¹ : Rat) * ((q * p) * w) = p * w := by
  rw [Rat.mul_assoc q p w, ← Rat.mul_assoc, Rat.inv_mul_cancel _ hq, Rat.one_mul]

theorem fdt_signed_lines (p0 pj weight : Int) :
    (p0 * weight - pj * weight = (p0 - pj) * weight) ∧
    (pj * weight - p0 * weight = -((p0 - pj) * weight)) := by
  rw [Int.sub_mul]
  omega

theorem nonunique_normalization (q : Rat) :
    ((1 - 1/2) / (1 + 1/2) : Rat) = 1/3 ∧
    ((1 - 1/3) / (1 + 1/3) : Rat) = 1/2 ∧
    (q * (1/2)) / (1/2) = q ∧ (q * (1/3)) / (1/3) = q := by
  exact ⟨by decide +kernel, by decide +kernel,
    Rat.mul_div_cancel (by decide +kernel : (1/2 : Rat) ≠ 0),
    Rat.mul_div_cancel (by decide +kernel : (1/3 : Rat) ≠ 0)⟩

-- Integer accounting for the analytic two-sign surrogate after the
-- existence and sign of its sole local root are supplied externally.
def upperCount (sign : Int) : Nat := if sign > 0 then 1 else 0

theorem surrogate_counts : upperCount (-1) = 0 ∧ upperCount 1 = 1 := by decide +kernel

theorem corotation_sign_bounds :
    (0 : Rat) < (185/100)*(185/100 + 2) - 12*(69/100)^2 ∧
    (151/100 : Rat)*(151/100 + 2) - 12*(79/100)^2 < 0 := by decide +kernel

#print axioms lattice_parameters
#print axioms node_ohmic_nonnegative
#print axioms first_drude_weights
#print axioms cayley_norms
#print axioms kms_positive_line
#print axioms kms_negative_line
#print axioms fdt_signed_lines
#print axioms nonunique_normalization
#print axioms surrogate_counts
#print axioms corotation_sign_bounds
