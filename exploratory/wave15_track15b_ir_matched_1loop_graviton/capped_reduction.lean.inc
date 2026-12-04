set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace Gate2

open Wave14Farkas

theorem psd_diagonals_nonnegative (v : Psd2Var) (hv : psd2Valid v = true) :
    0 ≤ v.p ∧ 0 ≤ v.q := by
  simp only [psd2Valid, Bool.and_eq_true, decide_eq_true_eq] at hv
  have hsq : 0 ≤ (2*v.r)*(2*v.r) := by
    by_cases h : 0 ≤ 2*v.r
    · exact Int.mul_nonneg h h
    · have h' : 0 ≤ -(2*v.r) := by omega
      simpa [Int.neg_mul_neg] using Int.mul_nonneg h' h'
  constructor
  · by_cases hp : 0 ≤ v.p
    · exact hp
    · have hprod : v.p * v.q < 0 := Int.mul_neg_of_neg_of_pos (by omega) (by omega)
      omega
  · by_cases hq : 0 ≤ v.q
    · exact hq
    · have hprod : v.p * v.q < 0 := Int.mul_neg_of_pos_of_neg (by omega) (by omega)
      omega

def scale : Int := 1000000000000

def deficit (e : Int) : List (Int × Int) → Int
  | [] => 0
  | (a,c) :: rows => max 0 (e-a) * c + deficit e rows

def value (Q : Int) : List (Int × Int) → List Int → List Int → Int
  | (a,_) :: rows, x :: xs, d :: ds => (Q*a+d)*x + value Q rows xs ds
  | _, _, _ => 0

def valid (D Q e : Int) : List (Int × Int) → List Int → List Int → Prop
  | [], [], [] => True
  | (_,c) :: rows, x :: xs, d :: ds =>
    0 ≤ x ∧ scale*x ≤ D*c ∧ -(Q*e) ≤ d ∧ d ≤ Q*e ∧ valid D Q e rows xs ds
  | _, _, _ => False

theorem deficit_append (e : Int) (l r : List (Int × Int)) :
    deficit e (l ++ r) = deficit e l + deficit e r := by
  induction l with
  | nil => simp [deficit]
  | cons ac l ih =>
    rcases ac with ⟨a,c⟩
    simp [deficit, ih, Int.add_assoc]

private theorem row_bound (D Q e a c x d : Int)
    (hQ : 0 ≤ Q) (hx : 0 ≤ x) (hc : scale*x ≤ D*c) (hd : -(Q*e) ≤ d) :
    0 ≤ scale*((Q*a+d)*x) + (Q*D)*(max 0 (e-a)*c) := by
  have hw0 : 0 ≤ max 0 (e-a) := Int.le_max_left _ _
  have hw1 : e-a ≤ max 0 (e-a) := Int.le_max_right _ _
  have h := Int.mul_le_mul_of_nonneg_left hw1 hQ
  rw [Int.mul_sub] at h
  have hs : 0 ≤ scale := by decide
  have h1 : -(Q * max 0 (e-a)) ≤ Q*a+d := by omega
  have h2 := Int.mul_le_mul_of_nonneg_right h1 hx
  have h3 := Int.mul_le_mul_of_nonneg_left h2 hs
  have h4 := Int.mul_le_mul_of_nonneg_left hc (Int.mul_nonneg hQ hw0)
  have hl : scale * (-(Q * max 0 (e-a)) * x) = -((Q * max 0 (e-a)) * (scale*x)) := by
    simp [Int.mul_neg, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  have hr : (Q * max 0 (e-a)) * (D*c) = (Q*D)*(max 0 (e-a)*c) := by
    simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  rw [hl] at h3
  rw [hr] at h4
  omega

theorem lower_bound (D Q e : Int) (rows : List (Int × Int)) (xs ds : List Int)
    (hQ : 0 ≤ Q) (hx : valid D Q e rows xs ds) :
    0 ≤ scale*value Q rows xs ds + (Q*D)*deficit e rows := by
  induction rows generalizing xs ds with
  | nil =>
    cases xs <;> cases ds <;> simp_all [value, valid, deficit]
  | cons ac rows ih =>
    rcases ac with ⟨a,c⟩
    cases xs with
    | nil => simp [valid] at hx
    | cons x xs =>
      cases ds with
      | nil => simp [valid] at hx
      | cons d ds =>
        simp only [valid] at hx
        obtain ⟨hx, hc, hd, _, ht⟩ := hx
        have h := row_bound D Q e a c x d hQ hx hc hd
        have htail := ih xs ds ht
        simp only [value, deficit, Int.mul_add]
        omega

private def first : Vec45 := { zero45 with x0 := 1 }

private theorem gate0_scalar (D x b : Int) (hD : 1 ≤ D) (hx : 0 ≤ x) (hb : b < 0)
    (heq : x = D*b) : False := by
  have hneg : decide (dot45 (scale45 (b-1) first) first + absSum45 first < 0) = true := by
    simp [dot45, absSum45, absInt, scale45, first, zero45]
    omega
  apply ball_robust_conic_farkas_infeasible first [first] [] (scale45 (b-1) first) 1 1
    (by decide) (by decide) (by decide) (by decide) (by simpa using hneg)
    D [x] [] [zero45] [] first hD (by simpa using hx) (by decide)
    (by decide) (by decide) (by decide)
  simp [sumPertNn, sumPertPsd, add45, scale45, zero45, first]
  exact heq

-- Coefficients have denominator Q*scale and weights have denominator D.
-- The proof covers independent rational perturbations with any common Q ≥ 1.
theorem capped_ball (D Q db : Int) (xs ds : List Int) (rows : List (Int × Int))
    (eA eB b upper : Int) (hD : 1 ≤ D) (hQ : 1 ≤ Q)
    (hdb : -Q*eB ≤ db ∧ db ≤ Q*eB)
    (hx : valid D Q eA rows xs ds)
    (hle : value Q rows xs ds ≤ D*(Q*b+db))
    (hbudget : deficit eA rows = upper)
    (hbad : decide (scale*(b+eB)+upper < 0) = true) : False := by
  have h := lower_bound D Q eA rows xs ds (by omega) hx
  rw [hbudget] at h
  have hD0 : 0 ≤ D := by omega
  have h_scale : 0 ≤ scale := by decide
  have hh := Int.mul_le_mul_of_nonneg_left hle h_scale
  have h' : 0 ≤ scale * (D * (Q*b+db)) + (Q*D)*upper := by omega
  clear h
  have hQpos : 0 < Q := by omega
  have hDpos : 0 < D := by omega
  have hcap := Int.mul_le_mul_of_nonneg_left hdb.2 (Int.mul_nonneg h_scale hD0)
  have he : scale * (D * (Q*b+db)) + (Q*D)*upper =
      ((scale*D)*(Q*b) + (Q*D)*upper) + (scale*D)*db := by
    simp [Int.mul_add, Int.mul_assoc, Int.add_left_comm, Int.add_comm]
  rw [he] at h'
  let x := (Q*D)*(scale*(b+eB)+upper)
  have hxform : x = ((scale*D)*(Q*b) + (Q*D)*upper) + (scale*D)*(Q*eB) := by
    simp [x, Int.mul_add, Int.mul_left_comm, Int.mul_comm, Int.add_left_comm, Int.add_comm]
  have hDQ := Int.mul_pos hQpos hDpos
  exact gate0_scalar (Q*D) x (scale*(b+eB)+upper) (by omega) (by rw [hxform]; omega)
    (of_decide_eq_true hbad) rfl
