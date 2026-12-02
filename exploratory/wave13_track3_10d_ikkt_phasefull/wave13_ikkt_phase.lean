import Init

namespace Wave13IKKT

structure GaussianInt where
  re : Int
  im : Int

def GaussianInt.conj (z : GaussianInt) : GaussianInt := ⟨z.re, -z.im⟩
def GaussianInt.neg (z : GaussianInt) : GaussianInt := ⟨-z.re, -z.im⟩
def GaussianInt.add (z w : GaussianInt) : GaussianInt :=
  ⟨z.re + w.re, z.im + w.im⟩
def GaussianInt.mul (z w : GaussianInt) : GaussianInt :=
  ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩

theorem conj_add (z w : GaussianInt) :
    (z.add w).conj = z.conj.add w.conj := by
  cases z
  cases w
  simp [GaussianInt.conj, GaussianInt.add, Int.neg_add]

theorem conj_mul (z w : GaussianInt) :
    (z.mul w).conj = z.conj.mul w.conj := by
  cases z
  cases w
  simp [GaussianInt.conj, GaussianInt.mul, Int.neg_add, Int.mul_neg, Int.neg_mul]

theorem neg_mul_neg (z w : GaussianInt) :
    z.neg.mul w.neg = z.mul w := by
  cases z
  cases w
  simp [GaussianInt.neg, GaussianInt.mul, Int.neg_mul_neg]

def matchingProduct : List (GaussianInt × GaussianInt) → GaussianInt
  | [] => ⟨1, 0⟩
  | (z, w) :: rest => (z.mul w).mul (matchingProduct rest)

def conjugateWithMinus (pair : GaussianInt × GaussianInt) : GaussianInt × GaussianInt :=
  (pair.1.conj.neg, pair.2.conj.neg)

theorem matching_reflection (pairs : List (GaussianInt × GaussianInt)) :
    matchingProduct (pairs.map conjugateWithMinus) = (matchingProduct pairs).conj := by
  induction pairs with
  | nil => rfl
  | cons pair rest ih =>
    cases pair with
    | mk z w =>
      rw [List.map_cons, matchingProduct, matchingProduct, conjugateWithMinus,
        neg_mul_neg, ih, conj_mul, conj_mul]

def matchingSum : List (List (GaussianInt × GaussianInt)) → GaussianInt
  | [] => ⟨0, 0⟩
  | term :: terms => (matchingProduct term).add (matchingSum terms)

-- An even number of skew entries in each matching can be grouped into pairs.
-- Relative permutation signs can be absorbed into any factor of each term.
theorem pfaffian_matching_sum_reflection (terms : List (List (GaussianInt × GaussianInt))) :
    matchingSum (terms.map (List.map conjugateWithMinus)) = (matchingSum terms).conj := by
  induction terms with
  | nil => rfl
  | cons term terms ih =>
    rw [List.map_cons, matchingSum, matchingSum, matching_reflection, ih, conj_add]

def reflectCoefficient (degree : Nat) (coefficient : Int) : Int :=
  if degree % 2 = 0 then coefficient else -coefficient

theorem odd_imaginary_coefficient (degree : Nat) (coefficient : Int)
    (nonzero : coefficient ≠ 0)
    (anti : reflectCoefficient degree coefficient = -coefficient) :
    degree % 2 = 1 := by
  by_cases even : degree % 2 = 0
  · have opposite : coefficient = -coefficient := by
      simpa [reflectCoefficient, even] using anti
    have doubleZero : (2 : Int) * coefficient = 0 := calc
      (2 : Int) * coefficient = coefficient + coefficient := by
        rw [show (2 : Int) = 1 + 1 from rfl, Int.add_mul, Int.one_mul]
      _ = coefficient + -coefficient := congrArg (coefficient + ·) opposite
      _ = 0 := Int.add_right_neg coefficient
    have zero := (Int.mul_eq_zero.mp doubleZero).resolve_left (by decide)
    exact False.elim (nonzero zero)
  · exact (Nat.mod_two_eq_zero_or_one degree).resolve_left even

theorem sum_of_odd_degrees_ge_length (degrees : List Nat)
    (odd : ∀ degree, degree ∈ degrees → degree % 2 = 1) :
    degrees.length ≤ degrees.sum := by
  induction degrees with
  | nil => exact Nat.le_refl 0
  | cons first rest ih =>
    have oddFirst := odd first List.mem_cons_self
    have oddRest : ∀ degree, degree ∈ rest → degree % 2 = 1 :=
      fun degree mem => odd degree (List.mem_cons_of_mem first mem)
    have restBound := ih oddRest
    have firstBound : 1 ≤ first := oddFirst ▸ Nat.mod_le first 2
    rw [List.length_cons, List.sum_cons, Nat.add_comm rest.length]
    exact Nat.add_le_add firstBound restBound

-- Applied to all ten directional degrees of a nonzero imaginary coefficient,
-- or to just the three exterior degrees with the other axes held fixed.
theorem imaginary_term_needs_every_reflected_axis
    (degrees : List Nat) (coefficient : Int) (nonzero : coefficient ≠ 0)
    (anti : ∀ degree, degree ∈ degrees →
      reflectCoefficient degree coefficient = -coefficient) :
    (∀ degree, degree ∈ degrees → degree ≥ 1) ∧ degrees.length ≤ degrees.sum := by
  have odd : ∀ degree, degree ∈ degrees → degree % 2 = 1 :=
    fun degree mem => odd_imaginary_coefficient degree coefficient nonzero (anti degree mem)
  refine ⟨?_, sum_of_odd_degrees_ge_length degrees odd⟩
  intro degree mem
  exact odd degree mem ▸ Nat.mod_le degree 2

def normSq (z : GaussianInt) : Int := z.re ^ 2 + z.im ^ 2

theorem normSq_nonnegative (z : GaussianInt) : 0 ≤ normSq z :=
  Int.add_nonneg (Int.sq_nonneg z.re) (Int.sq_nonneg z.im)

/-- One sample's contribution to the joint phase Gram quadratic form. -/
theorem phase_gram_sample_nonnegative (p : Int) (hp : 0 ≤ p)
    (u v w : GaussianInt) :
    0 ≤ p * normSq (u.add (w.mul v)) :=
  Int.mul_nonneg hp (normSq_nonnegative (u.add (w.mul v)))

-- Positive base weights (2, 1), phases (+1, -1), observable (0, 1).
theorem signed_square_can_be_negative :
    (0 : Int) < 2 - 1 ∧ (2 : Int) * (0 * 0) - (1 * 1) < 0 := by decide

#print axioms pfaffian_matching_sum_reflection
#print axioms imaginary_term_needs_every_reflected_axis
#print axioms phase_gram_sample_nonnegative
#print axioms signed_square_can_be_negative

end Wave13IKKT
