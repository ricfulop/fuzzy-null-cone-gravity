namespace Wave56

private theorem distribute_left (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem associate_product (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem swap_middle (a b c d : Nat) :
    (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc a b, ← Nat.add_assoc b c d, Nat.add_comm b c,
      Nat.add_assoc c b d, ← Nat.add_assoc a c]

/- Paired-subtraction algebra: d = x+y with x=|nu|, y=d-|nu|.
   Thus the two denominators d-x and d+x are y and x+(x+y). -/
theorem crossed_kernel_common_numerator (x y : Nat) :
    x * (x + (x + y)) + x * y = (x + x) * (x + y) := by
  rw [Nat.mul_add x x, Nat.mul_add x x y, distribute_left, Nat.mul_add x x y]
  rw [← Nat.add_assoc (x*x) (x*x) (x*y), Nat.add_assoc (x*x + x*x) (x*y) (x*y),
      swap_middle (x*x) (x*x) (x*y) (x*y)]

theorem twice_subtracted_remainder (x y : Nat) :
    y * (x + (x + y)) + x * x = (x + y) * (x + y) := by
  rw [Nat.mul_add y x, Nat.mul_add y x, distribute_left, Nat.mul_add x, Nat.mul_add y x]
  rw [Nat.mul_comm y x, ← Nat.add_assoc (x * y), Nat.add_comm _ (x * x), Nat.add_assoc (x * y), ← Nat.add_assoc (x * x)]

theorem even_denominator_positive (x y : Nat) (hy : 0 < y) :
    0 < y * (x + (x + y)) := by
  apply Nat.mul_pos hy
  exact Nat.lt_of_lt_of_le hy (Nat.le_trans (Nat.le_add_left y x) (Nat.le_add_left (x + y) x))

theorem paired_kernel_positive (x d : Nat) (hx : 0 < x) (hd : 0 < d) :
    0 < (x * x + x * x) * d := by
  exact Nat.mul_pos (Nat.lt_of_lt_of_le (Nat.mul_pos hx hx) (Nat.le_add_right _ _)) hd

theorem paired_kernel_nondecreasing (x d r1 r2 : Nat) (h : r1 ≤ r2) :
    (x * x + x * x) * d * r1 ≤ (x * x + x * x) * d * r2 := by
  exact Nat.mul_le_mul_left _ h

theorem subtraction_c2_shift (x c0 c2 shift : Nat) :
    c0 + (c2 + shift) * (x * x) = (c0 + c2 * (x * x)) + shift * (x * x) := by
  rw [distribute_left, Nat.add_assoc]

/- Signed amplitudes as explicit positive/negative pairs, with equality
   understood at a shared denominator. -/
structure Signed where
  p : Nat
  n : Nat

def plus (a b : Signed) : Signed := ⟨a.p + b.p, a.n + b.n⟩
def flip (a : Signed) : Signed := ⟨a.n, a.p⟩
def cross (even odd : Signed) : Signed := plus even (flip odd)
def equal (a b : Signed) : Prop := a.p + b.n = b.p + a.n
def scale (n : Nat) (a : Signed) : Signed := ⟨n * a.p, n * a.n⟩

theorem crossing_odd_cancellation (x : Signed) :
    equal (plus x (flip x)) ⟨0, 0⟩ := by
  change (x.p + x.n) + 0 = 0 + (x.n + x.p)
  rw [Nat.add_zero, Nat.zero_add, Nat.add_comm]

theorem crossing_even_projection (e odd : Signed) :
    equal (plus (plus e odd) (cross e odd)) (plus e e) := by
  change ((e.p + odd.p) + (e.p + odd.n)) + (e.n + e.n) =
    (e.p + e.p) + ((e.n + odd.n) + (e.n + odd.p))
  rw [swap_middle e.p, swap_middle e.n, Nat.add_comm odd.n,
      Nat.add_assoc (e.p + e.p), Nat.add_comm (odd.p + odd.n)]

theorem crossing_odd_projection (e odd : Signed) :
    equal (plus (plus e odd) (flip (cross e odd))) (plus odd odd) := by
  change ((e.p + odd.p) + (e.n + odd.p)) + (odd.n + odd.n) =
    (odd.p + odd.p) + ((e.n + odd.n) + (e.p + odd.n))
  rw [swap_middle e.p, swap_middle e.n, Nat.add_comm e.n e.p,
      Nat.add_assoc (e.p + e.n), Nat.add_comm (e.p + e.n),
      Nat.add_assoc (odd.p + odd.p), Nat.add_comm (odd.n + odd.n)]

theorem crossing_commutes_with_weight (r : Nat) (e odd : Signed) :
    scale r (cross e odd) = cross (scale r e) (scale r odd) := by
  cases e
  cases odd
  unfold scale cross plus flip
  rw [Nat.mul_add, Nat.mul_add]

/- General noncommutative operator relations. A and B stand for I-iK and
   I+iK. Their inverses, adjoint relation and commutation are hypotheses. -/
structure Operators (M : Type) where
  mul : M → M → M
  one : M
  star : M → M
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  left : ∀ a, mul one a = a
  right : ∀ a, mul a one = a
  star_mul : ∀ a b, star (mul a b) = mul (star b) (star a)

theorem cayley_left_unitary {M : Type} (o : Operators M) (a b ai bi : M)
    (ht : o.star b = a) (hsi : o.star ai = bi)
    (hai : o.mul a ai = o.one) (hbi : o.mul bi b = o.one)
    (hc : o.mul a b = o.mul b a) :
    o.mul (o.star (o.mul b ai)) (o.mul b ai) = o.one := by
  rw [o.star_mul, ht, hsi, o.assoc bi a, ← o.assoc a b ai, hc, o.assoc b a, hai,
      o.right, hbi]

theorem cayley_right_unitary {M : Type} (o : Operators M) (a b ai bi : M)
    (ht : o.star b = a) (hsi : o.star ai = bi)
    (hai : o.mul ai a = o.one) (hbi : o.mul b bi = o.one)
    (hc : o.mul ai bi = o.mul bi ai) :
    o.mul (o.mul b ai) (o.star (o.mul b ai)) = o.one := by
  rw [o.star_mul, ht, hsi, o.assoc b ai, ← o.assoc ai bi a, hc, o.assoc bi ai, hai,
      o.right, hbi]

theorem cayley_orientations_coincide {M : Type} (o : Operators M) (a b ai : M)
    (leftInv : o.mul ai a = o.one) (rightInv : o.mul a ai = o.one)
    (commutes : o.mul a b = o.mul b a) :
    o.mul ai b = o.mul b ai := by
  calc
    o.mul ai b = o.mul ai (o.mul b o.one) := by rw [o.right]
    _ = o.mul ai (o.mul b (o.mul a ai)) := by rw [rightInv]
    _ = o.mul ai (o.mul (o.mul b a) ai) := by rw [o.assoc]
    _ = o.mul ai (o.mul (o.mul a b) ai) := by rw [commutes]
    _ = o.mul b ai := by rw [o.assoc a, ← o.assoc ai a, leftInv, o.left]

theorem cayley_star_is_inverse {M : Type} (o : Operators M) (b ai a bi : M)
    (hb : o.star b = a) (hi : o.star ai = bi) :
    o.star (o.mul b ai) = o.mul bi a := by
  rw [o.star_mul, hi, hb]

theorem cayley_product_left_isometry {M : Type} (o : Operators M) (s t : M)
    (hs : o.mul (o.star s) s = o.one) (ht : o.mul (o.star t) t = o.one) :
    o.mul (o.star (o.mul s t)) (o.mul s t) = o.one := by
  rw [o.star_mul, o.assoc (o.star t), ← o.assoc (o.star s), hs, o.left, ht]

theorem cayley_preserves_gram {M : Type} (o : Operators M) (s b : M)
    (isometry : o.mul (o.star s) s = o.one) :
    o.mul (o.star (o.mul s b)) (o.mul s b) = o.mul (o.star b) b := by
  rw [o.star_mul, o.assoc (o.star b), ← o.assoc (o.star s), isometry, o.left]

def square (x : Signed) : Nat :=
  let magnitude := max x.p x.n - min x.p x.n
  magnitude * magnitude

def squaredNorm : List Signed → Nat
  | [] => 0
  | h :: t => square h + squaredNorm t

theorem squared_norm_split (v w : List Signed) :
    squaredNorm (v ++ w) = squaredNorm v + squaredNorm w := by
  induction v with
  | nil => exact (Nat.zero_add _).symm
  | cons x xs ih =>
    change square x + squaredNorm (xs ++ w) =
      (square x + squaredNorm xs) + squaredNorm w
    rw [ih, Nat.add_assoc]

theorem optical_flux_identity (inc el inel : List Signed)
    (conserves : squaredNorm (el ++ inel) = squaredNorm inc) :
    squaredNorm inel + squaredNorm el = squaredNorm inc := by
  rw [Nat.add_comm, ← squared_norm_split]
  exact conserves

theorem elastic_contraction (inc el inel : List Signed)
    (conserves : squaredNorm (el ++ inel) = squaredNorm inc) :
    squaredNorm el ≤ squaredNorm inc := by
  rw [← optical_flux_identity inc el inel conserves]
  exact Nat.le_add_left _ _

theorem elastic_contraction_strict (inc el inel : List Signed)
    (conserves : squaredNorm (el ++ inel) = squaredNorm inc)
    (leaks : 0 < squaredNorm inel) : squaredNorm el < squaredNorm inc := by
  rw [← optical_flux_identity inc el inel conserves, Nat.add_comm]
  exact Nat.lt_add_of_pos_right leaks

theorem optical_T_bound (re im : Nat) (inel : List Signed)
    (balance : 4 * (re * re + im * im) + squaredNorm inel = 4 * im) :
    re * re + im * im ≤ im := by
  have le' : 4 * (re * re + im * im) ≤ 4 * im :=
    Nat.le_trans (Nat.le_add_right _ _) (Nat.le_of_eq balance)
  exact Nat.le_of_mul_le_mul_left le' (Nat.succ_pos 3)

theorem optical_T_strict (re im : Nat) (inel : List Signed)
    (balance : 4 * (re * re + im * im) + squaredNorm inel = 4 * im)
    (leaks : 0 < squaredNorm inel) :
    re * re + im * im < im := by
  have lt' : 4 * (re * re + im * im) < 4 * im := by
    rw [← balance]
    exact Nat.lt_add_of_pos_right leaks
  apply Nat.lt_of_not_ge
  intro h
  exact Nat.not_le_of_lt lt' (Nat.mul_le_mul_left _ h)

def hornerFrom (x : Nat) : List Nat → Nat → Nat
  | [], acc => acc
  | c :: rest, acc => hornerFrom x rest (acc * x + c)

theorem horner_append (x : Nat) (xs ys : List Nat) (acc : Nat) :
    hornerFrom x (xs ++ ys) acc = hornerFrom x ys (hornerFrom x xs acc) := by
  induction xs generalizing acc with
  | nil => rfl
  | cons c rest ih => exact ih (acc * x + c)

theorem horner_drop_zero_constant (x acc : Nat) (highToLow : List Nat) :
    hornerFrom x (highToLow ++ [0]) acc = hornerFrom x highToLow acc * x := by
  rw [horner_append]
  rfl

theorem horner_double_zero_extra_factor (x acc : Nat) (highToLow : List Nat) :
    hornerFrom x ((highToLow ++ [0]) ++ [0]) acc = hornerFrom x highToLow acc * (x * x) := by
  rw [horner_drop_zero_constant, horner_drop_zero_constant, associate_product]

theorem horner_zero_extra_factor_strict (x acc : Nat) (highToLow : List Nat)
    (hx : 1 < x) (hp : 0 < hornerFrom x highToLow acc) :
    hornerFrom x highToLow acc < hornerFrom x (highToLow ++ [0]) acc := by
  rw [horner_drop_zero_constant]
  have h := Nat.mul_lt_mul_of_pos_left hx hp
  rwa [Nat.mul_one] at h

end Wave56
