import Init

/-!
Audit X18A arithmetic certificates (pure Init, Lean 4.36.0).

The geometric inputs (pairings of the unique three-family vertical flux G and of
c2 with integral surfaces, divisor volumes) are computed exactly in Python
(audit_flux.json, volumes.json).  These theorems certify only the arithmetic
consequences: non-integrality of x = G + c2/2 on graph-free toric surfaces, the
family-number congruences against the D3 budget, and the tree-level unification
no-go from effectivity of d3 and d8.  They do not formalize the geometry.
-/

/-- x.T12 = 20483/96456 - 1 is not an integer (Sage 410, W2 = D4, W3 = D6). -/
theorem t12_not_integral : ∀ k : Int, 96456 * k ≠ 20483 - 96456 := by
  intro k; omega

/-- x.V(t,u1,y) = -16577/96456 + 1 is not an integer. -/
theorem v1_not_integral : ∀ k : Int, 96456 * k ≠ -16577 + 96456 := by
  intro k; omega

/-- x.V(t,u5,y) = 1263/4019 - 1 is not an integer. -/
theorem v5_not_integral : ∀ k : Int, 4019 * k ≠ 1263 - 4019 := by
  intro k; omega

/-- (D2,D3): x.V(t,u0,y) = -58296/8665907 - 2 is not an integer. -/
theorem d23_v0_not_integral : ∀ k : Int, 8665907 * k ≠ -58296 - 2 * 8665907 := by
  intro k; omega

/-- (D2,D3): x.V(t,u5,y) = 1623460/8665907 - 1 is not an integer. -/
theorem d23_v5_not_integral : ∀ k : Int, 8665907 * k ≠ 1623460 - 8665907 := by
  intro k; omega

/-- Family line G_n = (n/3) G: integrality on T12 needs 20483 n = 289368 k (c2.T12/2 = -1). -/
theorem family_toric_congruence (n k : Int) (h : 20483 * n = 289368 * k) (pos : 0 < n) :
    289368 ≤ n := by
  omega

/-- D3 budget: chi/24 - (n/3)^2 G^2/2 >= 0 with G^2 = 654253/64304 allows n <= 7 only. -/
theorem budget_window :
    (654253 * 49 : Int) ≤ 35 * 18 * 64304 ∧ (35 * 18 * 64304 : Int) < 654253 * 64 := by
  decide

/-- No positive family number in the budget window is quantized on T12 alone. -/
theorem no_family_in_budget (n k : Int) (h : 20483 * n = 289368 * k) (pos : 1 ≤ n) (le : n ≤ 7) :
    False := by
  omega

/-- (D2,D3) graph member: x_n.C_u1 = n 8331/(3 8665907) + 5/2 is never an integer (parity). -/
theorem d23_graph_no_family (n k : Int) : 2 * 8331 * n + 5 * 25997721 ≠ 2 * 25997721 * k := by
  omega

/-- Sage 356 (D1,D0): x_n.V(e0,u4,y) = -3345 n/(3 35249) - 3/2 is never an integer. -/
theorem s356_no_family (n k : Int) : -2 * 3345 * n - 9 * 35249 ≠ 6 * 35249 * k := by
  omega

/-- Sage 420 (D0,D4): x_n.V(t,u2,y) = 11907 n/(3 339349) + 1/2 is never an integer. -/
theorem s420_no_family (n k : Int) : 2 * 11907 * n + 3 * 339349 ≠ 6 * 339349 * k := by
  omega

/-- Tree unification no-go for the Y31 coefficient classes, any S7, S9.
Volumes v(D) = D.J^2 with v(W2) = v(W3) = t > 0; effectivity of
[d3] = Kbar + S7 - S9 - W2 - 2 W3 and [d8] = Kbar - S7 + S9 gives
alpha1^-1 = (3/5)(2 vK - t/2 - 2t/3) >= (11/5) alpha2^-1, alpha2^-1 = t/2. -/
theorem unification_bound (t vK v7 v9 : Rat)
    (d3 : 0 ≤ vK + v7 - v9 - 3 * t) (d8 : 0 ≤ vK - v7 + v9) :
    (11 / 5) * (t / 2) ≤ (3 / 5) * (2 * vK - t / 2 - 2 * t / 3) := by
  grind

/-- On the S7 = S9 = Kbar slice the bound is 29/5. -/
theorem unification_bound_slice (t vK : Rat) (d3 : 0 ≤ vK + vK - vK - 3 * t) :
    (29 / 5) * (t / 2) ≤ (3 / 5) * (2 * vK - t / 2 - 2 * t / 3) := by
  grind

/-- Hence alpha1 = alpha2 is impossible at tree level. -/
theorem no_tree_unification (t vK v7 v9 : Rat) (ht : 0 < t)
    (d3 : 0 ≤ vK + v7 - v9 - 3 * t) (d8 : 0 ≤ vK - v7 + v9) :
    (3 / 5) * (2 * vK - t / 2 - 2 * t / 3) ≠ t / 2 := by
  have := unification_bound t vK v7 v9 d3 d8
  grind

/-- Sharpness of 11/5: t = 1, (vK, v7, v9) = (3/2, 5/2, 1) makes all nine Y31 coefficient
volumes nonnegative (values 0,0,0,1/2,3/2,3/2,0,1,1) with ratio exactly 11/5. -/
theorem unification_bound_sharp :
    let vK : Rat := 3 / 2; let v7 : Rat := 5 / 2; let v9 : Rat := 1
    (0 ≤ 3 * vK - v7 - v9 - 1) ∧ (0 ≤ 2 * vK - v9 - 2) ∧ (0 ≤ vK + v7 - v9 - 3) ∧
    (0 ≤ 2 * vK - v7) ∧ (0 ≤ vK) ∧ (0 ≤ v7 - 1) ∧ (0 ≤ vK - v7 + v9) ∧ (0 ≤ v9) ∧
    (0 ≤ -vK + v7 + v9 - 1) ∧ (3 / 5) * (2 * vK - 1 / 2 - 2 / 3) = (11 / 5) * (1 / 2) := by
  decide +kernel

/-- At 18A's equal-volume point J_eq: tau(W2) = tau(W3) = 3/2, b.J^2 = 215/2, ratio 43. -/
theorem j_eq_ratio : (3 / 5 : Rat) * (215 / 2) = 43 * (3 / 2) := by
  decide +kernel

/-- Fourfold numerology: Hodge (11,0,121,572), chi = 840 = 24*35, 3 c2^2 - chi = 1440. -/
theorem fourfold_numbers :
    (6 * (8 + 11 + 121 - 0) : Int) = 840 ∧ (840 : Int) = 24 * 35 ∧ (3 * 760 - 840 : Int) = 1440 ∧
    (44 + 4 * 11 - 2 * 0 + 4 * 121 : Int) = 572 := by
  decide

/-- Formal tadpole of the unique vertical flux: 35 - 654253/128608 = 3847027/128608, fractional. -/
theorem formal_tadpole :
    (35 * 128608 - 654253 : Int) = 3847027 ∧ ∀ k : Int, 128608 * k ≠ 3847027 := by
  refine ⟨by decide, ?_⟩
  intro k; omega

#print axioms t12_not_integral
#print axioms v1_not_integral
#print axioms v5_not_integral
#print axioms d23_v0_not_integral
#print axioms d23_v5_not_integral
#print axioms family_toric_congruence
#print axioms budget_window
#print axioms no_family_in_budget
#print axioms d23_graph_no_family
#print axioms s356_no_family
#print axioms s420_no_family
#print axioms unification_bound
#print axioms unification_bound_slice
#print axioms no_tree_unification
#print axioms unification_bound_sharp
#print axioms j_eq_ratio
#print axioms fourfold_numbers
#print axioms formal_tadpole
