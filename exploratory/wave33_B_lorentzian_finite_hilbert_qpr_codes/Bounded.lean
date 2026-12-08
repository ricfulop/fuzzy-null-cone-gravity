import Init

-- Ordered products transport if both generators intertwine on every
-- admitted state. The analytic argument supplies the invariant subspace.
theorem transport_xy (A B : Type) (J : A → B)
    (x y : A → A) (X Y : B → B)
    (hx : ∀ a, X (J a) = J (x a)) (hy : ∀ a, Y (J a) = J (y a))
    (a : A) : X (Y (J a)) = J (x (y a)) := by
  rw [hy, hx]

theorem transport_yx (A B : Type) (J : A → B)
    (x y : A → A) (X Y : B → B)
    (hx : ∀ a, X (J a) = J (x a)) (hy : ∀ a, Y (J a) = J (y a))
    (a : A) : Y (X (J a)) = J (y (x a)) := by
  rw [hx, hy]

theorem scalar_ceiling (b e a : Int) (h : b < e)
    (intertwines : b * a = e * a) : a = 0 := by
  by_cases ha : a = 0
  · exact ha
  · have he : b = e := (Int.mul_eq_mul_right_iff ha).mp intertwines
    omega

-- Integer certificates for the particular matrix entries supplied in the
-- analytic argument. These do not formalize the Gel'fand--Naimark matrices.
theorem stretched_certificate : (50 : Int)^2 + 15^2 = 2725 := by decide
theorem next_budget_certificate : (36 : Int)^2 = 1296 := by decide
theorem edge_certificate : (2 : Int)^2 = 4 := by decide
theorem thermal_rational_bound :
    (2725 : Int) * (535^3 - 1) * 1000^2 > 7457^2 * 49 * 535^3 := by decide
theorem edge_costs :
    (18 : Nat) = 6*3 ∧ 19 = 3*3+10 ∧ 20 = 2*10 := by decide

-- These values are the singlet entry of the spin-1/2 adjacency powers.
def paths : Nat → Nat × Nat × Nat
  | 0 => (1, 0, 0)
  | n+1 =>
    let (a,b,c) := paths n
    (b,a+c,b)

theorem fusion_small :
    (paths 4).1 = 2 ∧ (paths 6).1 = 4 ∧ (paths 8).1 = 8 ∧ (paths 10).1 = 16 := by decide

#print axioms transport_xy
#print axioms transport_yx
#print axioms scalar_ceiling
#print axioms stretched_certificate
#print axioms next_budget_certificate
#print axioms edge_certificate
#print axioms thermal_rational_bound
#print axioms edge_costs
#print axioms fusion_small
