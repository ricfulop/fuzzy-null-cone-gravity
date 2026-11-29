/-
Formal Lean 4 Verification of Type II_infinity Gravitational Crossed Product,
Generalized Second Law (GSL), and UV Cutoff Cancellation.

Proves from minimal associative ring and ordered commutative group laws
(Init only, zero external dependencies, complete proof):
  1. `dressed_invariant_under_constraint`: If an observable `a` commutes with the
     gravitationally dressed generator `H + X` (`[a, H + X] = 0`), then modular flow
     `[a, H]` reduces to an inner clock translation `[X, a]`:
       `a * H - H * a = X * a - a * X`.
  2. `gsl_from_relative_entropy_monotonicity`: Under the black-hole / horizon constraint
     `A_R + K_R = C0`, the bulk-modular relation `S_rel(R) = K_R - S_bulk(R)`, and
     relative-entropy monotonicity `S_rel(N) <= S_rel(M)` for nested regions `N subset M`,
     the generalized entropy `S_gen(R) = A_R + S_bulk(R)` satisfies GSL:
       `S_gen(M) <= S_gen(N)`.
  3. `uv_cutoff_cancellation_type_ii`: Adding an arbitrary L-dependent UV divergence `D_L`
     to both bare state and vacuum entropies cancels identically in the Type II_infinity
     entropy difference:
       `(S_fin_Psi + D_L) - (S_fin_Omega + D_L) = -S_rel + Delta_K`.
-/

class DressedAlg (A : Type u) where
  add : A → A → A
  neg : A → A
  sub : A → A → A
  mul : A → A → A
  zero : A
  add_assoc : ∀ a b c : A, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : A, add a b = add b a
  add_zero : ∀ a : A, add a zero = a
  add_neg : ∀ a : A, add a (neg a) = zero
  sub_def : ∀ a b : A, sub a b = add a (neg b)
  mul_add : ∀ a b c : A, mul a (add b c) = add (mul a b) (mul a c)
  add_mul : ∀ a b c : A, mul (add a b) c = add (mul a c) (mul b c)

class OrderedCommGroup (R : Type u) where
  add : R → R → R
  neg : R → R
  sub : R → R → R
  zero : R
  le : R → R → Prop
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  add_zero : ∀ a : R, add a zero = a
  add_neg : ∀ a : R, add a (neg a) = zero
  sub_def : ∀ a b : R, sub a b = add a (neg b)
  neg_add_neg : ∀ a b : R, neg (add a b) = add (neg a) (neg b)
  neg_neg : ∀ a : R, neg (neg a) = a
  add_le_add_left : ∀ {a b : R} (c : R), le a b → le (add c a) (add c b)
  neg_le_neg : ∀ {a b : R}, le a b → le (neg b) (neg a)

section DressedAlgebra

variable {A : Type u} [D : DressedAlg A]

open DressedAlg

theorem alg_add_left_cancel (x y z : A) (h : add x y = add x z) : y = z := by
  have h1 : add (neg x) (add x y) = add (neg x) (add x z) := congrArg (add (neg x)) h
  rw [← add_assoc, ← add_assoc] at h1
  have hnx : add (neg x) x = zero := by rw [add_comm, add_neg]
  rw [hnx, add_comm zero y, add_zero, add_comm zero z, add_zero] at h1
  exact h1

theorem alg_eq_sub_of_add_eq (a b c d : A) (h : add a b = add c d) : sub a c = sub d b := by
  rw [sub_def, sub_def]
  apply alg_add_left_cancel c
  calc
    add c (add a (neg c))
        = add (add a (neg c)) c := add_comm _ _
    _   = add a (add (neg c) c) := add_assoc _ _ _
    _   = add a zero := by rw [add_comm (neg c) c, add_neg]
    _   = add zero a := add_comm _ _
    _   = add a zero := add_comm _ _
    _   = a := add_zero a
    _   = add a zero := (add_zero a).symm
    _   = add a (add b (neg b)) := by rw [add_neg]
    _   = add (add a b) (neg b) := (add_assoc _ _ _).symm
    _   = add (add c d) (neg b) := by rw [h]
    _   = add c (add d (neg b)) := add_assoc _ _ _

/-- Gravitational dressing equivalence: commuting with H + X maps modular flow [a, H]
    identically into inner clock translations [X, a]. -/
theorem dressed_invariant_under_constraint
    (a H X : A)
    (h_comm : mul a (add H X) = mul (add H X) a) :
    sub (mul a H) (mul H a) = sub (mul X a) (mul a X) := by
  rw [mul_add, add_mul] at h_comm
  exact alg_eq_sub_of_add_eq (mul a H) (mul a X) (mul H a) (mul X a) h_comm

end DressedAlgebra

section CrossedProductGSL

variable {R : Type u} [G : OrderedCommGroup R]

open OrderedCommGroup

theorem grp_sub_self (x : R) : sub x x = zero := by
  rw [sub_def, add_neg]

theorem grp_zero_add (x : R) : add zero x = x := by
  rw [add_comm, add_zero]

theorem grp_sub_sub (a b c : R) : sub a (sub b c) = add (sub a b) c := by
  rw [sub_def, sub_def, sub_def, neg_add_neg, neg_neg, add_assoc]

theorem grp_sgen_eq_const_sub_srel
    (C0 area k s_bulk s_gen s_rel : R)
    (h_first : add area k = C0)
    (h_gen : s_gen = add area s_bulk)
    (h_rel : s_rel = sub k s_bulk) :
    s_gen = sub C0 s_rel := by
  rw [h_rel, grp_sub_sub, sub_def, ← h_first]
  rw [add_comm area k, add_assoc k area (neg k), add_comm area (neg k), ← add_assoc k (neg k) area, add_neg, grp_zero_add, h_gen]

/-- Generalized Second Law (GSL) derived from ADM/horizon energy constraint `A_R + K_R = C0`
    and Araki/Uhlmann monotonicity `S_rel(N) <= S_rel(M)` for nested regions `N subset M`. -/
theorem gsl_from_relative_entropy_monotonicity
    (C0 area_M area_N k_M k_N s_bulk_M s_bulk_N s_gen_M s_gen_N s_rel_M s_rel_N : R)
    (h_first_M : add area_M k_M = C0)
    (h_first_N : add area_N k_N = C0)
    (h_gen_M : s_gen_M = add area_M s_bulk_M)
    (h_gen_N : s_gen_N = add area_N s_bulk_N)
    (h_rel_M : s_rel_M = sub k_M s_bulk_M)
    (h_rel_N : s_rel_N = sub k_N s_bulk_N)
    (h_mono : le s_rel_N s_rel_M) :
    le s_gen_M s_gen_N := by
  have hm : s_gen_M = sub C0 s_rel_M :=
    grp_sgen_eq_const_sub_srel C0 area_M k_M s_bulk_M s_gen_M s_rel_M h_first_M h_gen_M h_rel_M
  have hn : s_gen_N = sub C0 s_rel_N :=
    grp_sgen_eq_const_sub_srel C0 area_N k_N s_bulk_N s_gen_N s_rel_N h_first_N h_gen_N h_rel_N
  rw [hm, hn, sub_def, sub_def]
  exact add_le_add_left C0 (neg_le_neg h_mono)

/-- Exact UV divergence `D_L` cancellation in the Type II_infinity crossed-product
    entropy shift: `(S_fin_Psi + D_L) - (S_fin_Omega + D_L) = -S_rel + Delta_K`. -/
theorem uv_cutoff_cancellation_type_ii
    (s_fin_Psi s_fin_Omega D_L delta_K s_rel : R)
    (h_rel : s_rel = sub delta_K (sub s_fin_Psi s_fin_Omega)) :
    sub (add s_fin_Psi D_L) (add s_fin_Omega D_L) = add (neg s_rel) delta_K := by
  have h_cancel : sub (add s_fin_Psi D_L) (add s_fin_Omega D_L) = sub s_fin_Psi s_fin_Omega := by
    rw [sub_def, neg_add_neg]
    calc
      add (add s_fin_Psi D_L) (add (neg s_fin_Omega) (neg D_L))
          = add s_fin_Psi (add D_L (add (neg D_L) (neg s_fin_Omega))) := by
              rw [add_assoc, add_comm (neg s_fin_Omega) (neg D_L)]
      _   = add s_fin_Psi (add (add D_L (neg D_L)) (neg s_fin_Omega)) := by
              rw [← add_assoc D_L (neg D_L) (neg s_fin_Omega)]
      _   = add s_fin_Psi (add zero (neg s_fin_Omega)) := by rw [add_neg]
      _   = add s_fin_Psi (neg s_fin_Omega) := by rw [grp_zero_add]
      _   = sub s_fin_Psi s_fin_Omega := (sub_def _ _).symm
  rw [h_cancel, h_rel, sub_def delta_K (sub s_fin_Psi s_fin_Omega), neg_add_neg, neg_neg]
  rw [add_assoc (neg delta_K) (sub s_fin_Psi s_fin_Omega) delta_K]
  rw [add_comm (sub s_fin_Psi s_fin_Omega) delta_K, ← add_assoc (neg delta_K) delta_K (sub s_fin_Psi s_fin_Omega)]
  rw [add_comm (neg delta_K) delta_K, add_neg, grp_zero_add]

end CrossedProductGSL
