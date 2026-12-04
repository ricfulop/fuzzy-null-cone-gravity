import Init

/-
Wave 14 Gate 0: Unified Formally Linked Exact-Rational Ball-Robust Conic Farkas Verifier
Pure core `Init` Lean 4.36.0 (`ELAN_OFFLINE=1`, zero imports, zero `sorry`, zero `native_decide`).
Closes Brief 0 findings G0-M1, G0-M2, and G0-m1 on `main`-branch Attack 1 4D graviton SDP.
-/

namespace Wave14Farkas

structure Vec45 where
  x0 : Int
  x1 : Int
  x2 : Int
  x3 : Int
  x4 : Int
  x5 : Int
  x6 : Int
  x7 : Int
  x8 : Int
  x9 : Int
  x10 : Int
  x11 : Int
  x12 : Int
  x13 : Int
  x14 : Int
  x15 : Int
  x16 : Int
  x17 : Int
  x18 : Int
  x19 : Int
  x20 : Int
  x21 : Int
  x22 : Int
  x23 : Int
  x24 : Int
  x25 : Int
  x26 : Int
  x27 : Int
  x28 : Int
  x29 : Int
  x30 : Int
  x31 : Int
  x32 : Int
  x33 : Int
  x34 : Int
  x35 : Int
  x36 : Int
  x37 : Int
  x38 : Int
  x39 : Int
  x40 : Int
  x41 : Int
  x42 : Int
  x43 : Int
  x44 : Int

def absInt (v : Int) : Int := if 0 ≤ v then v else -v

def vecAsList (v : Vec45) : List Int :=
  [v.x0, v.x1, v.x2, v.x3, v.x4, v.x5, v.x6, v.x7, v.x8, v.x9, v.x10, v.x11, v.x12, v.x13, v.x14, v.x15, v.x16, v.x17, v.x18, v.x19, v.x20, v.x21, v.x22, v.x23, v.x24, v.x25, v.x26, v.x27, v.x28, v.x29, v.x30, v.x31, v.x32, v.x33, v.x34, v.x35, v.x36, v.x37, v.x38, v.x39, v.x40, v.x41, v.x42, v.x43, v.x44]

def dotList : List Int → List Int → Int
  | x :: xs, y :: ys => x * y + dotList xs ys
  | _, _ => 0

def absSumList : List Int → Int
  | y :: ys => absInt y + absSumList ys
  | [] => 0

def dot45 (a b : Vec45) : Int :=
  a.x0 * b.x0 + (a.x1 * b.x1 + (a.x2 * b.x2 + (a.x3 * b.x3 + (a.x4 * b.x4 + (a.x5 * b.x5 + (a.x6 * b.x6 + (a.x7 * b.x7 + (a.x8 * b.x8 + (a.x9 * b.x9 + (a.x10 * b.x10 + (a.x11 * b.x11 + (a.x12 * b.x12 + (a.x13 * b.x13 + (a.x14 * b.x14 + (a.x15 * b.x15 + (a.x16 * b.x16 + (a.x17 * b.x17 + (a.x18 * b.x18 + (a.x19 * b.x19 + (a.x20 * b.x20 + (a.x21 * b.x21 + (a.x22 * b.x22 + (a.x23 * b.x23 + (a.x24 * b.x24 + (a.x25 * b.x25 + (a.x26 * b.x26 + (a.x27 * b.x27 + (a.x28 * b.x28 + (a.x29 * b.x29 + (a.x30 * b.x30 + (a.x31 * b.x31 + (a.x32 * b.x32 + (a.x33 * b.x33 + (a.x34 * b.x34 + (a.x35 * b.x35 + (a.x36 * b.x36 + (a.x37 * b.x37 + (a.x38 * b.x38 + (a.x39 * b.x39 + (a.x40 * b.x40 + (a.x41 * b.x41 + (a.x42 * b.x42 + (a.x43 * b.x43 + (a.x44 * b.x44 + 0))))))))))))))))))))))))))))))))))))))))))))

def absSum45 (v : Vec45) : Int :=
  absInt v.x0 + (absInt v.x1 + (absInt v.x2 + (absInt v.x3 + (absInt v.x4 + (absInt v.x5 + (absInt v.x6 + (absInt v.x7 + (absInt v.x8 + (absInt v.x9 + (absInt v.x10 + (absInt v.x11 + (absInt v.x12 + (absInt v.x13 + (absInt v.x14 + (absInt v.x15 + (absInt v.x16 + (absInt v.x17 + (absInt v.x18 + (absInt v.x19 + (absInt v.x20 + (absInt v.x21 + (absInt v.x22 + (absInt v.x23 + (absInt v.x24 + (absInt v.x25 + (absInt v.x26 + (absInt v.x27 + (absInt v.x28 + (absInt v.x29 + (absInt v.x30 + (absInt v.x31 + (absInt v.x32 + (absInt v.x33 + (absInt v.x34 + (absInt v.x35 + (absInt v.x36 + (absInt v.x37 + (absInt v.x38 + (absInt v.x39 + (absInt v.x40 + (absInt v.x41 + (absInt v.x42 + (absInt v.x43 + (absInt v.x44 + 0))))))))))))))))))))))))))))))))))))))))))))

def zero45 : Vec45 :=
  { x0 := 0, x1 := 0, x2 := 0, x3 := 0, x4 := 0, x5 := 0, x6 := 0, x7 := 0, x8 := 0, x9 := 0, x10 := 0, x11 := 0, x12 := 0, x13 := 0, x14 := 0, x15 := 0, x16 := 0, x17 := 0, x18 := 0, x19 := 0, x20 := 0, x21 := 0, x22 := 0, x23 := 0, x24 := 0, x25 := 0, x26 := 0, x27 := 0, x28 := 0, x29 := 0, x30 := 0, x31 := 0, x32 := 0, x33 := 0, x34 := 0, x35 := 0, x36 := 0, x37 := 0, x38 := 0, x39 := 0, x40 := 0, x41 := 0, x42 := 0, x43 := 0, x44 := 0 }

def add45 (a b : Vec45) : Vec45 :=
  { x0 := a.x0 + b.x0, x1 := a.x1 + b.x1, x2 := a.x2 + b.x2, x3 := a.x3 + b.x3, x4 := a.x4 + b.x4, x5 := a.x5 + b.x5, x6 := a.x6 + b.x6, x7 := a.x7 + b.x7, x8 := a.x8 + b.x8, x9 := a.x9 + b.x9, x10 := a.x10 + b.x10, x11 := a.x11 + b.x11, x12 := a.x12 + b.x12, x13 := a.x13 + b.x13, x14 := a.x14 + b.x14, x15 := a.x15 + b.x15, x16 := a.x16 + b.x16, x17 := a.x17 + b.x17, x18 := a.x18 + b.x18, x19 := a.x19 + b.x19, x20 := a.x20 + b.x20, x21 := a.x21 + b.x21, x22 := a.x22 + b.x22, x23 := a.x23 + b.x23, x24 := a.x24 + b.x24, x25 := a.x25 + b.x25, x26 := a.x26 + b.x26, x27 := a.x27 + b.x27, x28 := a.x28 + b.x28, x29 := a.x29 + b.x29, x30 := a.x30 + b.x30, x31 := a.x31 + b.x31, x32 := a.x32 + b.x32, x33 := a.x33 + b.x33, x34 := a.x34 + b.x34, x35 := a.x35 + b.x35, x36 := a.x36 + b.x36, x37 := a.x37 + b.x37, x38 := a.x38 + b.x38, x39 := a.x39 + b.x39, x40 := a.x40 + b.x40, x41 := a.x41 + b.x41, x42 := a.x42 + b.x42, x43 := a.x43 + b.x43, x44 := a.x44 + b.x44 }

def scale45 (c : Int) (a : Vec45) : Vec45 :=
  { x0 := c * a.x0, x1 := c * a.x1, x2 := c * a.x2, x3 := c * a.x3, x4 := c * a.x4, x5 := c * a.x5, x6 := c * a.x6, x7 := c * a.x7, x8 := c * a.x8, x9 := c * a.x9, x10 := c * a.x10, x11 := c * a.x11, x12 := c * a.x12, x13 := c * a.x13, x14 := c * a.x14, x15 := c * a.x15, x16 := c * a.x16, x17 := c * a.x17, x18 := c * a.x18, x19 := c * a.x19, x20 := c * a.x20, x21 := c * a.x21, x22 := c * a.x22, x23 := c * a.x23, x24 := c * a.x24, x25 := c * a.x25, x26 := c * a.x26, x27 := c * a.x27, x28 := c * a.x28, x29 := c * a.x29, x30 := c * a.x30, x31 := c * a.x31, x32 := c * a.x32, x33 := c * a.x33, x34 := c * a.x34, x35 := c * a.x35, x36 := c * a.x36, x37 := c * a.x37, x38 := c * a.x38, x39 := c * a.x39, x40 := c * a.x40, x41 := c * a.x41, x42 := c * a.x42, x43 := c * a.x43, x44 := c * a.x44 }

def vecBounded (e : Int) (d : Vec45) : Bool :=
  (vecAsList d).all (fun z => decide (-e ≤ z) && decide (z ≤ e))

theorem dot45_eq_dotList (a b : Vec45) : dot45 a b = dotList (vecAsList a) (vecAsList b) := by
  rfl

theorem absSum45_eq_absSumList (v : Vec45) : absSum45 v = absSumList (vecAsList v) := by
  rfl

theorem dot45_zero_left (y : Vec45) : dot45 zero45 y = 0 := by
  dsimp [dot45, zero45]; simp

theorem dot45_add (a b y : Vec45) : dot45 (add45 a b) y = dot45 a y + dot45 b y := by
  dsimp [dot45, add45]; simp only [Int.add_mul]; ac_rfl

theorem dot45_scale (c : Int) (a y : Vec45) : dot45 (scale45 c a) y = c * dot45 a y := by
  dsimp [dot45, scale45]; simp only [Int.mul_add, Int.mul_assoc, Int.mul_zero]

private theorem term_abs_bound (e d y : Int) (hlo : -e ≤ d) (hhi : d ≤ e) :
    -(e * absInt y) ≤ d * y ∧ d * y ≤ e * absInt y := by
  by_cases hy : 0 ≤ y
  · have ha : absInt y = y := by simp [absInt, hy]
    rw [ha]
    have h1 : (-e) * y ≤ d * y := Int.mul_le_mul_of_nonneg_right hlo hy
    have h2 : d * y ≤ e * y := Int.mul_le_mul_of_nonneg_right hhi hy
    rw [Int.neg_mul] at h1
    exact ⟨h1, h2⟩
  · have hny : 0 ≤ -y := by omega
    have ha : absInt y = -y := by simp [absInt, hy]
    rw [ha]
    have h1 : (-e) * (-y) ≤ d * (-y) := Int.mul_le_mul_of_nonneg_right hlo hny
    have h2 : d * (-y) ≤ e * (-y) := Int.mul_le_mul_of_nonneg_right hhi hny
    rw [Int.neg_mul_neg] at h1
    simp only [Int.mul_neg] at *
    exact ⟨by omega, by omega⟩

private theorem absSumList_nonneg (ys : List Int) : 0 ≤ absSumList ys := by
  induction ys with
  | nil => simp [absSumList]
  | cons y ys ih =>
    simp only [absSumList]
    by_cases hy : 0 ≤ y
    · have : absInt y = y := by simp [absInt, hy]
      omega
    · have : absInt y = -y := by simp [absInt, hy]
      omega

private theorem dotList_pert_bound (e : Int) (ds ys : List Int) (he : 0 ≤ e)
    (hb : ds.all (fun z => decide (-e ≤ z) && decide (z ≤ e)) = true) :
    -(e * absSumList ys) ≤ dotList ds ys ∧ dotList ds ys ≤ e * absSumList ys := by
  induction ds generalizing ys with
  | nil =>
    simp only [dotList]
    have hnn : 0 ≤ e * absSumList ys := Int.mul_nonneg he (absSumList_nonneg ys)
    exact ⟨by omega, hnn⟩
  | cons d ds ih =>
    cases ys with
    | nil => simp [dotList, absSumList]
    | cons y ys =>
      simp only [List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at hb
      simp only [dotList, absSumList]
      have hhd := term_abs_bound e d y hb.1.1 hb.1.2
      have htl := ih ys hb.2
      have hmul : e * (absInt y + absSumList ys) = e * absInt y + e * absSumList ys :=
        Int.mul_add e (absInt y) (absSumList ys)
      rw [hmul]
      exact ⟨by omega, by omega⟩

theorem dot45_pert_bound (e : Int) (d y : Vec45) (he : 0 ≤ e) (hb : vecBounded e d = true) :
    -(e * absSum45 y) ≤ dot45 d y ∧ dot45 d y ≤ e * absSum45 y := by
  rw [dot45_eq_dotList, absSum45_eq_absSumList]
  exact dotList_pert_bound e (vecAsList d) (vecAsList y) he hb

private theorem sq_nonneg (a : Int) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -a := by omega
    have heq : (-a) * (-a) = a * a := Int.neg_mul_neg a a
    rw [← heq]; exact Int.mul_nonneg hneg hneg

private theorem abs_bound_sq_le (a b : Int) (h1 : a ≤ b) (h2 : -a ≤ b) : a * a ≤ b * b := by
  have hdiff : 0 ≤ (b - a) * (b + a) := Int.mul_nonneg (by omega) (by omega)
  have hid : (b - a) * (b + a) = b * b - a * a := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add]; have hc : a * b = b * a := Int.mul_comm a b; omega
  omega

private theorem le_of_sq_le_nonneg (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hsq : a * a ≤ b * b) : a ≤ b := by
  by_cases h : a ≤ b
  · exact h
  · have hba : 1 ≤ a - b := by omega
    have hab : 0 ≤ a + b := by omega
    have hpos : 1 * (a + b) ≤ (a - b) * (a + b) := Int.mul_le_mul_of_nonneg_right hba hab
    have hid : (a - b) * (a + b) = a * a - b * b := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add]; have hc : b * a = a * b := Int.mul_comm b a; omega
    rw [Int.one_mul, hid] at hpos
    omega

private theorem sum_add_ge_zero_of_sq_le (a b : Int) (ha : 0 ≤ a) (hsq : b * b ≤ a * a) : 0 ≤ a + b := by
  by_cases hb : 0 ≤ b
  · omega
  · have hnb : 0 ≤ -b := by omega
    have heq : (-b) * (-b) = b * b := Int.neg_mul_neg b b
    have hnb_sq : (-b) * (-b) ≤ a * a := by rw [heq]; exact hsq
    have hle := le_of_sq_le_nonneg (-b) a hnb ha hnb_sq
    omega

private theorem cs_2d_sq_le (v w x1 x2 : Int) :
    (v * x1 + w * x2) * (v * x1 + w * x2) ≤ (v * v + w * w) * (x1 * x1 + x2 * x2) := by
  have hnn : 0 ≤ (v * x2 - w * x1) * (v * x2 - w * x1) := sq_nonneg (v * x2 - w * x1)
  have hid : (v * v + w * w) * (x1 * x1 + x2 * x2) - (v * x1 + w * x2) * (v * x1 + w * x2) =
      (v * x2 - w * x1) * (v * x2 - w * x1) := by
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    have h1 : (v * x1) * (w * x2) = v * w * x1 * x2 := by ac_rfl
    have h2 : (w * x2) * (v * x1) = v * w * x1 * x2 := by ac_rfl
    have h3 : (v * x2) * (w * x1) = v * w * x1 * x2 := by ac_rfl
    have h4 : (w * x1) * (v * x2) = v * w * x1 * x2 := by ac_rfl
    have h5 : (v * v) * (x1 * x1) = (v * x1) * (v * x1) := by ac_rfl
    have h6 : (v * v) * (x2 * x2) = (v * x2) * (v * x2) := by ac_rfl
    have h7 : (w * w) * (x1 * x1) = (w * x1) * (w * x1) := by ac_rfl
    have h8 : (w * w) * (x2 * x2) = (w * x2) * (w * x2) := by ac_rfl
    omega
  omega

theorem soc3_pairing_nonneg (u v w x0 x1 x2 : Int)
    (hu : 0 ≤ u) (hx0 : 0 ≤ x0)
    (hzu : v * v + w * w ≤ u * u)
    (hxq : x1 * x1 + x2 * x2 ≤ x0 * x0) :
    0 ≤ u * x0 + v * x1 + w * x2 := by
  have hdot_sq : (v * x1 + w * x2) * (v * x1 + w * x2) ≤ (u * x0) * (u * x0) := by
    have hcs := cs_2d_sq_le v w x1 x2
    have hzw_nn : 0 ≤ v * v + w * w := by have hv := sq_nonneg v; have hw := sq_nonneg w; omega
    have hx_nn : 0 ≤ x1 * x1 + x2 * x2 := by have h1 := sq_nonneg x1; have h2 := sq_nonneg x2; omega
    have hstep1 : (v * v + w * w) * (x1 * x1 + x2 * x2) ≤ (u * u) * (x1 * x1 + x2 * x2) :=
      Int.mul_le_mul_of_nonneg_right hzu hx_nn
    have hstep2 : (u * u) * (x1 * x1 + x2 * x2) ≤ (u * u) * (x0 * x0) :=
      Int.mul_le_mul_of_nonneg_left hxq (sq_nonneg u)
    have hrearr : (u * u) * (x0 * x0) = (u * x0) * (u * x0) := by ac_rfl
    omega
  have hmain := sum_add_ge_zero_of_sq_le (u * x0) (v * x1 + w * x2) (Int.mul_nonneg hu hx0) hdot_sq
  omega

theorem soc3_ball_robust (u v w du dv dw du' dv' dw' : Int)
    (hrob : 0 ≤ u - du)
    (hquad : (absInt v + dv) * (absInt v + dv) + (absInt w + dw) * (absInt w + dw) ≤ (u - du) * (u - du))
    (hdu1 : -du ≤ du') (_hdu2 : du' ≤ du)
    (hdv1 : -dv ≤ dv') (hdv2 : dv' ≤ dv)
    (hdw1 : -dw ≤ dw') (hdw2 : dw' ≤ dw) :
    0 ≤ u + du' ∧ (v + dv') * (v + dv') + (w + dw') * (w + dw') ≤ (u + du') * (u + du') := by
  have hu' : 0 ≤ u + du' := by omega
  have hv_abs : -absInt v ≤ v ∧ v ≤ absInt v := by
    by_cases hv : 0 ≤ v <;> simp [absInt, hv] <;> omega
  have hw_abs : -absInt w ≤ w ∧ w ≤ absInt w := by
    by_cases hw : 0 ≤ w <;> simp [absInt, hw] <;> omega
  have hv_sq : (v + dv') * (v + dv') ≤ (absInt v + dv) * (absInt v + dv) :=
    abs_bound_sq_le (v + dv') (absInt v + dv) (by omega) (by omega)
  have hw_sq : (w + dw') * (w + dw') ≤ (absInt w + dw) * (absInt w + dw) :=
    abs_bound_sq_le (w + dw') (absInt w + dw) (by omega) (by omega)
  have hu_le : u - du ≤ u + du' := by omega
  have hu_sq : (u - du) * (u - du) ≤ (u + du') * (u + du') := by
    have h1 := Int.mul_le_mul_of_nonneg_right hu_le hrob
    have h2 := Int.mul_le_mul_of_nonneg_left hu_le hu'
    omega
  exact ⟨hu', by omega⟩

structure PsdCols where
  colP : Vec45
  colQ : Vec45
  colR : Vec45

structure Psd2Var where
  p : Int
  q : Int
  r : Int

def psd2Valid (v : Psd2Var) : Bool :=
  decide (0 ≤ v.p + v.q) && decide ((2 * v.r) * (2 * v.r) ≤ 4 * (v.p * v.q))

def psdColsBounded (e : Int) (d : PsdCols) : Bool :=
  vecBounded e d.colP && vecBounded e d.colQ && vecBounded e d.colR

def scBallCheck (y : Vec45) (d1 : Int) (c : Vec45) : Bool :=
  decide (d1 ≤ dot45 c y)

def psdBallCheck (y : Vec45) (d1 d2 : Int) (pc : PsdCols) : Bool :=
  let gp := dot45 pc.colP y
  let gq := dot45 pc.colQ y
  let u := gp + gq
  let v := gp - gq
  let w := dot45 pc.colR y
  let uRob := u - d2
  let vRob := absInt v + d2
  let wRob := absInt w + d1
  decide (0 ≤ uRob) && decide (vRob * vRob + wRob * wRob ≤ uRob * uRob)

def sumPertNn : List Int → List Vec45 → List Vec45 → Vec45
  | x :: xs, c :: cs, d :: ds => add45 (scale45 x (add45 c d)) (sumPertNn xs cs ds)
  | _, _, _ => zero45

def sumPertPsd : List Psd2Var → List PsdCols → List PsdCols → Vec45
  | v :: vs, pc :: pcs, pd :: pds =>
      let t1 := scale45 v.p (add45 pc.colP pd.colP)
      let t2 := scale45 v.q (add45 pc.colQ pd.colQ)
      let t3 := scale45 v.r (add45 pc.colR pd.colR)
      add45 (add45 (add45 t1 t2) t3) (sumPertPsd vs pcs pds)
  | _, _, _ => zero45

theorem dot45_sumPertNn_nonneg (xs : List Int) (cols dms : List Vec45) (y : Vec45) (eA : Int)
    (heA : 0 ≤ eA)
    (hx : xs.all (fun x => decide (0 ≤ x)) = true)
    (hc : cols.all (scBallCheck y (eA * absSum45 y)) = true)
    (hdm : dms.all (vecBounded eA) = true) :
    0 ≤ dot45 (sumPertNn xs cols dms) y := by
  induction xs generalizing cols dms with
  | nil => simp [sumPertNn, dot45_zero_left]
  | cons x xs ih =>
    cases cols with
    | nil => simp [sumPertNn, dot45_zero_left]
    | cons c cs =>
      cases dms with
      | nil => simp [sumPertNn, dot45_zero_left]
      | cons dm ds =>
        simp only [List.all_cons, Bool.and_eq_true, scBallCheck, decide_eq_true_eq] at hx hc hdm
        simp only [sumPertNn, dot45_add, dot45_scale]
        have hbd := dot45_pert_bound eA dm y heA hdm.1
        have hsum : 0 ≤ dot45 c y + dot45 dm y := by omega
        have hhd : 0 ≤ x * (dot45 c y + dot45 dm y) := Int.mul_nonneg hx.1 hsum
        have htl := ih cs ds hx.2 hc.2 hdm.2
        omega

private theorem psd2_lin_eq (a b c p q r : Int) :
    (a + b) * (p + q) + (a - b) * (p - q) + c * (2 * r) = 2 * (p * a + q * b + r * c) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  have hc1 : a * p = p * a := Int.mul_comm a p
  have hc2 : b * q = q * b := Int.mul_comm b q
  have hc3 : c * (2 * r) = 2 * (r * c) := by ac_rfl
  omega

theorem dot45_sumPertPsd_double_nonneg (vs : List Psd2Var) (pcs pds : List PsdCols) (y : Vec45) (eA : Int)
    (heA : 0 ≤ eA)
    (hv : vs.all psd2Valid = true)
    (hpc : pcs.all (psdBallCheck y (eA * absSum45 y) (2 * (eA * absSum45 y))) = true)
    (hpd : pds.all (psdColsBounded eA) = true) :
    0 ≤ 2 * dot45 (sumPertPsd vs pcs pds) y := by
  induction vs generalizing pcs pds with
  | nil => simp [sumPertPsd, dot45_zero_left]
  | cons v vs ih =>
    cases pcs with
    | nil => simp [sumPertPsd, dot45_zero_left]
    | cons pc pcs =>
      cases pds with
      | nil => simp [sumPertPsd, dot45_zero_left]
      | cons pd pds =>
        simp only [List.all_cons, Bool.and_eq_true] at hv hpc hpd
        simp only [psd2Valid, Bool.and_eq_true, decide_eq_true_eq] at hv
        simp only [psdBallCheck, Bool.and_eq_true, decide_eq_true_eq] at hpc
        simp only [psdColsBounded, Bool.and_eq_true] at hpd
        simp only [sumPertPsd, dot45_add, dot45_scale]
        have hp := dot45_pert_bound eA pd.colP y heA hpd.1.1.1
        have hq := dot45_pert_bound eA pd.colQ y heA hpd.1.1.2
        have hr := dot45_pert_bound eA pd.colR y heA hpd.1.2
        have hrob := soc3_ball_robust (dot45 pc.colP y + dot45 pc.colQ y) (dot45 pc.colP y - dot45 pc.colQ y)
          (dot45 pc.colR y) (2 * (eA * absSum45 y)) (2 * (eA * absSum45 y)) (eA * absSum45 y)
          (dot45 pd.colP y + dot45 pd.colQ y) (dot45 pd.colP y - dot45 pd.colQ y) (dot45 pd.colR y)
          hpc.1.1 hpc.1.2 (by omega) (by omega) (by omega) (by omega) hr.1 hr.2
        have hvq : (v.p - v.q) * (v.p - v.q) + (2 * v.r) * (2 * v.r) ≤ (v.p + v.q) * (v.p + v.q) := by
          have hid : (v.p + v.q) * (v.p + v.q) - (v.p - v.q) * (v.p - v.q) = 4 * (v.p * v.q) := by
            simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]; have hc : v.q * v.p = v.p * v.q := Int.mul_comm v.q v.p; omega
          omega
        have hpair := soc3_pairing_nonneg
          ((dot45 pc.colP y + dot45 pc.colQ y) + (dot45 pd.colP y + dot45 pd.colQ y))
          ((dot45 pc.colP y - dot45 pc.colQ y) + (dot45 pd.colP y - dot45 pd.colQ y))
          (dot45 pc.colR y + dot45 pd.colR y)
          (v.p + v.q) (v.p - v.q) (2 * v.r) hrob.1 hv.1.1 hrob.2 hvq
        have hlin := psd2_lin_eq (dot45 pc.colP y + dot45 pd.colP y) (dot45 pc.colQ y + dot45 pd.colQ y)
          (dot45 pc.colR y + dot45 pd.colR y) v.p v.q v.r
        have ha : (dot45 pc.colP y + dot45 pc.colQ y) + (dot45 pd.colP y + dot45 pd.colQ y) =
            (dot45 pc.colP y + dot45 pd.colP y) + (dot45 pc.colQ y + dot45 pd.colQ y) := by omega
        have hb : (dot45 pc.colP y - dot45 pc.colQ y) + (dot45 pd.colP y - dot45 pd.colQ y) =
            (dot45 pc.colP y + dot45 pd.colP y) - (dot45 pc.colQ y + dot45 pd.colQ y) := by omega
        rw [ha, hb] at hpair
        have hhd : 0 ≤ 2 * (v.p * (dot45 pc.colP y + dot45 pd.colP y) + v.q * (dot45 pc.colQ y + dot45 pd.colQ y) + v.r * (dot45 pc.colR y + dot45 pd.colR y)) := by omega
        have htl := ih pcs pds hv.2 hpc.2 hpd.2
        omega

theorem ball_robust_conic_farkas_infeasible
    (y : Vec45) (cols_nn : List Vec45) (cols_psd : List PsdCols) (b_Z : Vec45) (eA eB : Int)
    (heA : 1 ≤ eA) (heB : 1 ≤ eB)
    (h_nn : cols_nn.all (scBallCheck y (eA * absSum45 y)) = true)
    (h_psd : cols_psd.all (psdBallCheck y (eA * absSum45 y) (2 * (eA * absSum45 y))) = true)
    (h_b : decide (dot45 b_Z y + eB * absSum45 y < 0) = true) :
    ∀ (D : Int) (x_nn : List Int) (x_psd : List Psd2Var) (dm_nn : List Vec45) (dm_psd : List PsdCols) (db : Vec45),
      1 ≤ D →
      x_nn.all (fun x => decide (0 ≤ x)) = true →
      x_psd.all psd2Valid = true →
      dm_nn.all (vecBounded eA) = true →
      dm_psd.all (psdColsBounded eA) = true →
      vecBounded eB db = true →
      add45 (sumPertNn x_nn cols_nn dm_nn) (sumPertPsd x_psd cols_psd dm_psd) = scale45 D (add45 b_Z db) →
      False := by
  intro D x_nn x_psd dm_nn dm_psd db hD hxn hxp hdn hdp hdb heq
  have h0A : 0 ≤ eA := by omega
  have h0B : 0 ≤ eB := by omega
  have h1 := dot45_sumPertNn_nonneg x_nn cols_nn dm_nn y eA h0A hxn h_nn hdn
  have h2 := dot45_sumPertPsd_double_nonneg x_psd cols_psd dm_psd y eA h0A hxp h_psd hdp
  have hdb_b := dot45_pert_bound eB db y h0B hdb
  simp only [decide_eq_true_eq] at h_b
  have hdot := congrArg (fun v => dot45 v y) heq
  rw [dot45_add, dot45_scale, dot45_add] at hdot
  have hneg1 : 1 ≤ -(dot45 b_Z y + dot45 db y) := by omega
  have hDnn : 0 ≤ D := by omega
  have hmul1 : D * 1 ≤ D * (-(dot45 b_Z y + dot45 db y)) := Int.mul_le_mul_of_nonneg_left hneg1 hDnn
  rw [Int.mul_one, Int.mul_neg] at hmul1
  omega

theorem all_append {α : Type} (p : α → Bool) (xs ys : List α)
    (hx : xs.all p = true) (hy : ys.all p = true) : (xs ++ ys).all p = true := by
  rw [List.all_append, hx, hy]; rfl

end Wave14Farkas
