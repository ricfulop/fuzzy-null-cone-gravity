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


def refine1_chunk_0 : List (Int × Int) := [(807,2863508983), (291,1030941788), (105,1084679549), (3,35964021), (0,916567), (0,23360), (0,210), (660,5423397742), (17,179820101), (0,4582835), (0,116797), (0,1047), (729,11931475032), (19,395604222), (0,10082237), (0,256953), (0,2304), (80,539460302), (2,13748504), (0,350390), (0,3141), (0,19042234546353), (160,683316382), (4,17414772), (0,443828), (0,3979), (259,827172463), (7,21081040), (0,537265), (0,4816), (387,149400409), (10,3807569), (0,34128), (50,323676181), (1,8249103), (0,210234), (0,1885), (102,467532262), (3,11915370), (0,303672), (0,2722), (173,611388342), (4,15581638), (0,397109), (0,3560), (262,755244423), (7,19247906), (0,490546)]
theorem refine1_chunk_0_deficit : deficit 1001 refine1_chunk_0 = 19072931111452343 := by decide
def refine1_chunk_1 : List (Int × Int) := [(0,4397), (371,899100503), (9,22914174), (0,583983), (0,5235), (644,1186812664), (16,30246709), (0,770858), (0,6910), (36,44911780), (1,1144607), (0,10260), (98,74241921), (3,1892105), (0,16960), (216,110904598), (6,2826478), (0,25335), (379,147567275), (10,3760850), (0,33709), (-5572662,9020005837747), (-4526790,14498232106638), (-3668422,11847813980454), (-2975761,9681918118221), (-2417585,7911969128026), (-1966838,21008851602100), (-700953,11833889160955), (-251777,4260524734088), (-90596,1533905782189), (-32613,552248160845), (-11741,198824487591), (-4227,71582269836), (-1522,25771580840), (-548,9278476088), (-197,9762115935), (-5,323676181), (0,8249103), (0,210234), (0,1885), (47,467532262), (1,11915370), (0,303672), (0,2722), (0,17037788804632), (118,611388342), (3,15581638), (0,397109)]
theorem refine1_chunk_1_deficit : deficit 1001 refine1_chunk_1 = 258255593451686591840 := by decide
def refine1_chunk_2 : List (Int × Int) := [(0,3560), (207,755244423), (5,19247906), (0,490546), (0,4397), (316,899100503), (8,22914174), (0,583983), (0,5235), (590,1186812664), (15,30246709), (0,770858), (0,6910), (35,44911780), (1,1144607), (0,10260), (97,74241921), (2,1892105), (0,16960), (215,110904598), (6,2826478), (0,25335), (377,147567275), (10,3760850), (0,33709)]
theorem refine1_chunk_2_deficit : deficit 1001 refine1_chunk_2 = 2076356207853 := by decide
def refine1_rows := refine1_chunk_0 ++ refine1_chunk_1 ++ refine1_chunk_2
def refine1_eA : Int := 1001
def refine1_eB : Int := 1001
def refine1_rhs : Int := -44909408647
def refine1_upperDeficit : Int := 258274668459154252036
theorem refine1_budget : deficit refine1_eA refine1_rows = refine1_upperDeficit := by
  simp only [refine1_rows, deficit_append, refine1_chunk_0_deficit, refine1_chunk_1_deficit, refine1_chunk_2_deficit, refine1_eA]
  decide
theorem refine1_sign : decide (scale * (refine1_rhs + refine1_eB) + refine1_upperDeficit < 0) = true := by decide
theorem refine1_ball_infeasible (D Q db : Int) (xs ds : List Int)
    (hD : 1 ≤ D) (hQ : 1 ≤ Q)
    (hdb : -Q * refine1_eB ≤ db ∧ db ≤ Q * refine1_eB)
    (hx : valid D Q refine1_eA refine1_rows xs ds)
    (hLe : value Q refine1_rows xs ds ≤ D * (Q * refine1_rhs + db)) : False := by
  exact capped_ball D Q db xs ds refine1_rows refine1_eA refine1_eB refine1_rhs refine1_upperDeficit
    hD hQ hdb hx hLe refine1_budget refine1_sign
#print axioms refine1_ball_infeasible
def refine1_exchange : Int := 2501027
def refine1_exchangeRadius : Int := 1001
theorem refine1_with_exchange_infeasible (D Q db x dx : Int) (xs ds : List Int)
    (hD : 1 ≤ D) (hQ : 1 ≤ Q) (hx0 : 0 ≤ x)
    (hdb : -Q * refine1_eB ≤ db ∧ db ≤ Q * refine1_eB)
    (hxd : -(Q * refine1_exchangeRadius) ≤ dx)
    (hx : valid D Q refine1_eA refine1_rows xs ds)
    (hEq : value Q refine1_rows xs ds + x * (Q * refine1_exchange + dx) =
      D * (Q * refine1_rhs + db)) : False := by
  have hc : refine1_exchangeRadius ≤ refine1_exchange := by decide
  have hQ0 : 0 ≤ Q := by omega
  have hc' := Int.mul_le_mul_of_nonneg_left hc hQ0
  have hd : 0 ≤ Q * refine1_exchange + dx := by omega
  have hp := Int.mul_nonneg hx0 hd
  exact refine1_ball_infeasible D Q db xs ds hD hQ hdb hx (by omega)
#print axioms refine1_with_exchange_infeasible
def refine4_chunk_0 : List (Int × Int) := [(807,712645263), (625,552023163), (484,427603449), (375,331226517), (291,256571845), (225,198743482), (174,153948972), (135,119250633), (105,224413394), (42,133055072), (17,53162503), (7,21241218), (3,8486985), (1,3390997), (0,1354882), (0,541347), (0,216297), (0,86422), (0,34531), (0,13797), (0,5513), (0,2203), (0,881), (0,352), (0,65), (853,596253163), (660,1122066969), (264,665275359), (105,265812515), (42,106206088), (17,42434922), (7,16954985), (3,6774409), (1,2706733), (0,1081483), (0,432110), (0,172651), (0,68983), (0,27563), (0,11013), (0,4401), (0,1759), (0,325), (941,1311756957), (729,2468547330), (291,1463605789), (116,584787533), (47,233653394)]
theorem refine4_chunk_0_deficit : deficit 1001 refine4_chunk_0 = 5658259417852 := by decide
def refine4_chunk_1 : List (Int × Int) := [(19,93356827), (7,37300965), (3,14903699), (1,5954812), (0,2379261), (0,950640), (0,379831), (0,151763), (0,60638), (0,24228), (0,9681), (0,3868), (0,714), (501,797437545), (200,318618264), (80,127304764), (32,50864953), (13,20323226), (5,8120198), (2,3244447), (1,1296328), (0,517951), (0,206949), (0,82687), (0,33038), (0,13201), (0,5275), (0,974), (0,4700660776157), (401,403583134), (160,161252700), (64,64428940), (26,25742752), (10,10285585), (4,4109633), (2,1642015), (1,656072), (0,262135), (0,104737), (0,41848), (0,16721), (0,6681), (0,1233), (649,488548004), (259,195200637), (104,77992927), (41,31162279), (17,12450971)]
theorem refine4_chunk_1_deficit : deficit 1001 refine4_chunk_1 = 4707278205166037 := by decide
def refine4_chunk_2 : List (Int × Int) := [(7,4974818), (3,1987702), (1,794192), (0,317322), (0,126787), (0,50658), (0,20241), (0,8088), (0,1493), (944,573512875), (377,229148574), (151,91556914), (60,36581806), (24,14616357), (10,5840004), (4,2333389), (2,932312), (1,372508), (0,148837), (0,59468), (0,23761), (0,9494), (0,1752), (514,263096511), (205,105120902), (82,42001332), (33,16781743), (13,6705190), (5,2679076), (2,1070432), (1,427694), (0,170887), (0,68279), (0,27281), (0,10901), (0,2012), (670,297044448), (268,118684889), (107,47420859), (43,18947129), (17,7570375), (7,3024764), (3,1208553), (1,482881), (0,192937), (0,77089), (0,30801), (0,12307)]
theorem refine4_chunk_2_deficit : deficit 1001 refine4_chunk_2 = 856154892682 := by decide
def refine4_chunk_3 : List (Int × Int) := [(0,2271), (844,330992385), (337,132248876), (135,52840386), (54,21112515), (22,8435561), (9,3370451), (3,1346673), (1,538067), (1,214986), (0,85899), (0,34321), (0,13713), (0,2531), (415,145812863), (166,58259912), (66,23277901), (26,9300747), (11,3716138), (4,1484793), (2,593253), (1,237036), (0,94709), (0,37841), (0,15120), (0,2791), (499,159376850), (200,63679439), (80,25443287), (32,10165932), (13,4061825), (5,1622913), (2,648440), (1,259086), (0,103519), (0,41362), (0,16526), (0,3050), (591,172940838), (236,69098966), (95,27608673), (38,11031118), (15,4407513), (6,1761033), (2,703626), (1,281136), (0,112329), (0,44882)]
theorem refine4_chunk_3_deficit : deficit 1001 refine4_chunk_3 = 728078051956 := by decide
def refine4_chunk_4 : List (Int × Int) := [(0,17933), (0,3310), (690,186504825), (276,74518492), (110,29774059), (44,11896304), (18,4753200), (7,1899154), (3,758812), (1,303186), (0,121139), (0,48402), (0,19339), (0,3569), (796,200068812), (319,79938019), (128,31939446), (51,12761490), (20,5098887), (8,2037274), (3,813998), (1,325236), (1,129949), (0,51922), (0,20746), (0,3829), (908,213632799), (364,85357546), (146,34104832), (58,13626675), (23,5444574), (9,2175394), (4,869185), (1,347285), (1,138759), (0,55442), (0,22152), (0,4088), (413,90777072), (165,36270218), (66,14491861), (26,5790261), (11,2313514), (4,924371), (2,369335), (1,147569), (0,58962), (0,23559)]
theorem refine4_chunk_4_deficit : deficit 1001 refine4_chunk_4 = 533557126890 := by decide
def refine4_chunk_5 : List (Int × Int) := [(0,4348), (464,96196599), (186,38435604), (74,15357047), (30,6135949), (12,2451635), (5,979557), (2,391385), (1,156379), (0,62482), (0,24965), (0,4607), (517,101616126), (208,40600990), (83,16222232), (33,6481636), (13,2589755), (5,1034744), (2,413435), (1,165189), (0,66002), (0,26372), (0,4867), (573,107035653), (230,42766376), (92,17087418), (37,6827323), (15,2727875), (6,1089930), (2,435485), (1,173999), (0,69522), (0,27778), (0,5126), (632,112455179), (254,44931762), (102,17952604), (41,7173010), (16,2865995), (7,1145116), (3,457535), (1,182809), (0,73042), (0,29185), (0,5386), (693,117874706), (279,47097148), (112,18817789)]
theorem refine4_chunk_5_deficit : deficit 1001 refine4_chunk_5 = 509246923486 := by decide
def refine4_chunk_6 : List (Int × Int) := [(45,7518697), (18,3004116), (7,1200303), (3,479584), (1,191619), (0,76562), (0,30591), (0,5645), (757,123294233), (305,49262534), (123,19682975), (49,7864385), (20,3142236), (8,1255489), (3,501634), (1,200430), (1,80082), (0,31997), (0,5905), (823,128713759), (332,51427921), (134,20548161), (54,8210072), (21,3280356), (9,1310675), (3,523684), (1,209240), (1,83603), (0,33404), (0,6165), (387,35256318), (155,14086755), (62,5628400), (25,2248842), (10,898531), (4,359011), (2,143444), (1,57314), (0,10577), (782,1197495646), (312,478462527), (125,191170959), (50,76382858), (20,30518972), (8,12193936), (3,4872119), (1,1946668), (1,777797)]
theorem refine4_chunk_6_deficit : deficit 1001 refine4_chunk_6 = 1118838011744 := by decide
def refine4_chunk_7 : List (Int × Int) := [(0,310771), (0,124170), (0,49613), (0,19823), (0,7921), (0,3165), (0,584), (638,691112539), (255,276135829), (102,110330795), (41,44082959), (16,17613462), (6,7037505), (3,2811854), (1,1123484), (0,448891), (0,179356), (0,71662), (0,28633), (0,11441), (0,4571), (0,844), (432,361100699), (173,144278732), (69,57646946), (28,23032989), (11,9202891), (4,3677040), (2,1469171), (1,587011), (0,234542), (0,93712), (0,37443), (0,14961), (0,5978), (0,1104), (657,446065569), (262,178226669), (105,71210933), (42,28452516), (17,11368278), (7,4542225), (3,1814858), (1,725132), (0,289729), (0,115762), (0,46253), (0,18481)]
theorem refine4_chunk_7_deficit : deficit 1001 refine4_chunk_7 = 1439164490703 := by decide
def refine4_chunk_8 : List (Int × Int) := [(0,7384), (0,1363), (928,531030439), (371,212174606), (148,84774921), (59,33872042), (24,13533664), (9,5407411), (4,2160546), (2,863252), (1,344915), (0,137812), (0,55063), (0,22001), (0,8791), (0,1623), (498,246122542), (199,98338908), (80,39291569), (32,15699050), (13,6272597), (5,2506233), (2,1001372), (1,400101), (0,159862), (0,63873), (0,25521), (0,10197), (0,1882), (644,280070479), (258,111902895), (103,44711096), (41,17864436), (16,7137783), (7,2851920), (3,1139492), (1,455287), (0,181912), (0,72684), (0,29041), (0,11604), (0,2142), (809,314018416), (324,125466882), (129,50130622), (52,20029822), (21,8002968), (8,3197607)]
theorem refine4_chunk_8_deficit : deficit 1001 refine4_chunk_8 = 1034418925528 := by decide
def refine4_chunk_9 : List (Int × Int) := [(3,1277613), (1,510474), (1,203961), (0,81494), (0,32561), (0,13010), (0,2401), (992,347966353), (397,139030870), (159,55550149), (63,22195208), (25,8868154), (10,3543294), (4,1415733), (2,565660), (1,226011), (0,90304), (0,36081), (0,14417), (0,2661), (478,152594857), (191,60969676), (76,24360594), (31,9733340), (12,3888982), (5,1553853), (2,620846), (1,248061), (0,99114), (0,39601), (0,15823), (0,2920), (566,166158844), (226,66389202), (90,26525980), (36,10598525), (14,4234669), (6,1691973), (2,676033), (1,270111), (0,107924), (0,43122), (0,17230), (0,3180), (661,179722831), (265,71808729), (106,28691366), (42,11463711)]
theorem refine4_chunk_9_deficit : deficit 1001 refine4_chunk_9 = 654651019599 := by decide
def refine4_chunk_10 : List (Int × Int) := [(17,4580356), (7,1830094), (3,731219), (1,292161), (0,116734), (0,46642), (0,18636), (0,3439), (763,193286819), (306,77228256), (122,30856753), (49,12328897), (20,4926043), (8,1968214), (3,786405), (1,314211), (0,125544), (0,50162), (0,20043), (0,3699), (872,206850806), (350,82647782), (140,33022139), (56,13194082), (22,5271731), (9,2106334), (4,841592), (1,336260), (1,134354), (0,53682), (0,21449), (0,3958), (988,220414793), (397,88067309), (159,35187525), (64,14059268), (25,5617418), (10,2244454), (4,896778), (2,358310), (1,143164), (0,57202), (0,22855), (0,4218), (446,93486836), (179,37352911), (72,14924454), (29,5963105)]
theorem refine4_chunk_10_deficit : deficit 1001 refine4_chunk_10 = 494478832536 := by decide
def refine4_chunk_11 : List (Int × Int) := [(11,2382575), (5,951964), (2,380360), (1,151974), (0,60722), (0,24262), (0,4478), (498,98906363), (200,39518297), (80,15789640), (32,6308792), (13,2520695), (5,1007151), (2,402410), (1,160784), (0,64242), (0,25668), (0,4737), (553,104325889), (222,41683683), (89,16654825), (36,6654479), (14,2658815), (6,1062337), (2,424460), (1,169594), (0,67762), (0,27075), (0,4997), (611,109745416), (246,43849069), (98,17520011), (39,7000167), (16,2796935), (6,1117523), (3,446510), (1,178404), (0,71282), (0,28481), (0,5256), (671,115164943), (270,46014455), (108,18385197), (43,7345854), (17,2935055), (7,1172709), (3,468559), (1,187214)]
theorem refine4_chunk_11_deficit : deficit 1001 refine4_chunk_11 = 418196707098 := by decide
def refine4_chunk_12 : List (Int × Int) := [(0,74802), (0,29888), (0,5516), (733,120584469), (295,48179841), (119,19250382), (48,7691541), (19,3073176), (8,1227896), (3,490609), (1,196025), (0,78322), (0,31294), (0,5775), (798,126003996), (322,50345227), (129,20115568), (52,8037228), (21,3211296), (8,1283082), (3,512659), (1,204835), (1,81842), (0,32701), (0,6035), (865,131423523), (349,52510614), (141,20980754), (56,8382916), (23,3349416), (9,1338268), (4,534709), (1,213645), (1,85363), (0,34107), (0,6294), (535,65502930), (216,26171868), (87,10457039), (35,4178138), (14,1669386), (6,667008), (2,266505), (1,106483), (0,42546), (0,7852), (1000,87156791), (379,34823725)]
theorem refine4_chunk_12_deficit : deficit 1001 refine4_chunk_12 = 358675502571 := by decide
def refine4_chunk_13 : List (Int × Int) := [(151,13913911), (61,5559340), (25,2221249), (10,887506), (4,354606), (2,141684), (1,56610), (0,10447), (-5572662,2226628788706), (-5294094,4216342198483), (-5026453,4008820823412), (-4770587,3811513306487), (-4526790,3623916938539), (-4295003,3445553752909), (-4074955,3275969307665), (-3866251,3114731527757), (-3668422,2961429604149), (-3480968,2815672947147), (-3303377,2677090191233), (-3135140,2545328248885), (-2975761,2420051410965), (-2824762,2300940491380), (-2681685,2187692013849), (-2546097,2080017438691), (-2417585,1977642427667), (-2295759,1880306145015), (-2180254,1787760592876), (-2070722,1699769979432), (-1966838,4981819430923), (-1517330,6336517730332), (-1172039,4908339030472), (-906118,3802055492205), (-700953,2945115623851), (-542465,2281320211038), (-419930,1767136700217), (-325138,1368844278038), (-251777,1060322417213), (-194987,821337858865), (-151016,636217689501), (-116966,492821491259), (-90596,381745157759), (-70173,295704160749), (-54355,229055821423), (-42103,177429256303), (-32613,137438729114), (-25262,106461609849), (-19568,82466379344), (-15157,63879399642)]
theorem refine4_chunk_13_deficit : deficit 1001 refine4_chunk_13 = 242379769802943783673 := by decide
def refine4_chunk_14 : List (Int × Int) := [(-11741,49481712804), (-9095,38329100081), (-7045,29690158844), (-5457,22998336259), (-4227,17814774029), (-3274,13799527502), (-2536,10689271667), (-1965,8280031961), (-1522,6413807359), (-1179,4968208460), (-913,3848431037), (-707,2981038650), (-548,2309146598), (-424,1788691338), (-329,1385540747), (-255,1073255693), (-197,2019720543), (-79,1197495646), (-31,478462527), (-13,191170959), (-5,76382858), (-2,30518972), (-1,12193936), (0,4872119), (0,1946668), (0,777797), (0,310771), (0,124170), (0,49613), (0,19823), (0,7921), (0,3165), (0,584), (735,1729715933), (294,691112539), (117,276135829), (47,110330795), (19,44082959), (7,17613462), (3,7037505), (1,2811854), (0,1123484), (0,448891), (0,179356), (0,71662), (0,28633), (0,11441), (0,4571)]
theorem refine4_chunk_14_deficit : deficit 1001 refine4_chunk_14 = 1674057688003964 := by decide
def refine4_chunk_15 : List (Int × Int) := [(0,844), (0,4205854378667), (737,903762551), (295,361100699), (118,144278732), (47,57646946), (19,23032989), (8,9202891), (3,3677040), (1,1469171), (0,587011), (0,234542), (0,93712), (0,37443), (0,14961), (0,5978), (0,1104), (519,446065569), (207,178226669), (83,71210933), (33,28452516), (13,11368278), (5,4542225), (2,1814858), (1,725132), (0,289729), (0,115762), (0,46253), (0,18481), (0,7384), (0,1363), (791,531030439), (316,212174606), (126,84774921), (50,33872042), (20,13533664), (8,5407411), (3,2160546), (1,863252), (1,344915), (0,137812), (0,55063), (0,22001), (0,8791), (0,1623), (443,246122542), (177,98338908), (71,39291569)]
theorem refine4_chunk_15_deficit : deficit 1001 refine4_chunk_15 = 4211882622998865 := by decide
def refine4_chunk_16 : List (Int × Int) := [(28,15699050), (11,6272597), (5,2506233), (2,1001372), (1,400101), (0,159862), (0,63873), (0,25521), (0,10197), (0,1882), (590,280070479), (236,111902895), (94,44711096), (38,17864436), (15,7137783), (6,2851920), (2,1139492), (1,455287), (0,181912), (0,72684), (0,29041), (0,11604), (0,2142), (755,314018416), (302,125466882), (121,50130622), (48,20029822), (19,8002968), (8,3197607), (3,1277613), (1,510474), (0,203961), (0,81494), (0,32561), (0,13010), (0,2401), (938,347966353), (375,139030870), (150,55550149), (60,22195208), (24,8868154), (10,3543294), (4,1415733), (2,565660), (1,226011), (0,90304), (0,36081), (0,14417)]
theorem refine4_chunk_16_deficit : deficit 1001 refine4_chunk_16 = 728821130773 := by decide
def refine4_chunk_17 : List (Int × Int) := [(0,2661), (456,152594857), (182,60969676), (73,24360594), (29,9733340), (12,3888982), (5,1553853), (2,620846), (1,248061), (0,99114), (0,39601), (0,15823), (0,2920), (544,166158844), (218,66389202), (87,26525980), (35,10598525), (14,4234669), (6,1691973), (2,676033), (1,270111), (0,107924), (0,43122), (0,17230), (0,3180), (639,179722831), (256,71808729), (102,28691366), (41,11463711), (16,4580356), (7,1830094), (3,731219), (1,292161), (0,116734), (0,46642), (0,18636), (0,3439), (742,193286819), (297,77228256), (119,30856753), (48,12328897), (19,4926043), (8,1968214), (3,786405), (1,314211), (0,125544), (0,50162), (0,20043)]
theorem refine4_chunk_17_deficit : deficit 1001 refine4_chunk_17 = 655344748714 := by decide
def refine4_chunk_18 : List (Int × Int) := [(0,3699), (851,206850806), (341,82647782), (137,33022139), (55,13194082), (22,5271731), (9,2106334), (3,841592), (1,336260), (1,134354), (0,53682), (0,21449), (0,3958), (967,220414793), (388,88067309), (155,35187525), (62,14059268), (25,5617418), (10,2244454), (4,896778), (2,358310), (1,143164), (0,57202), (0,22855), (0,4218), (438,93486836), (175,37352911), (70,14924454), (28,5963105), (11,2382575), (4,951964), (2,380360), (1,151974), (0,60722), (0,24262), (0,4478), (490,98906363), (197,39518297), (79,15789640), (31,6308792), (13,2520695), (5,1007151), (2,402410), (1,160784), (0,64242), (0,25668), (0,4737), (545,104325889)]
theorem refine4_chunk_18_deficit : deficit 1001 refine4_chunk_18 = 510695736694 := by decide
def refine4_chunk_19 : List (Int × Int) := [(219,41683683), (88,16654825), (35,6654479), (14,2658815), (6,1062337), (2,424460), (1,169594), (0,67762), (0,27075), (0,4997), (602,109745416), (242,43849069), (97,17520011), (39,7000167), (16,2796935), (6,1117523), (2,446510), (1,178404), (0,71282), (0,28481), (0,5256), (662,115164943), (267,46014455), (107,18385197), (43,7345854), (17,2935055), (7,1172709), (3,468559), (1,187214), (0,74802), (0,29888), (0,5516), (725,120584469), (292,48179841), (117,19250382), (47,7691541), (19,3073176), (8,1227896), (3,490609), (1,196025), (0,78322), (0,31294), (0,5775), (789,126003996), (319,50345227), (128,20115568), (51,8037228), (21,3211296)]
theorem refine4_chunk_19_deficit : deficit 1001 refine4_chunk_19 = 450178149570 := by decide
def refine4_chunk_20 : List (Int × Int) := [(8,1283082), (3,512659), (1,204835), (1,81842), (0,32701), (0,6035), (857,131423523), (346,52510614), (139,20980754), (56,8382916), (22,3349416), (9,1338268), (4,534709), (1,213645), (1,85363), (0,34107), (0,6294), (532,65502930), (215,26171868), (87,10457039), (35,4178138), (14,1669386), (6,667008), (2,266505), (1,106483), (0,42546), (0,7852), (994,87156791), (377,34823725), (151,13913911), (61,5559340), (25,2221249), (10,887506), (4,354606), (2,141684), (1,56610), (0,10447)]
theorem refine4_chunk_20_deficit : deficit 1001 refine4_chunk_20 = 197539704797 := by decide
def refine4_rows := refine4_chunk_0 ++ refine4_chunk_1 ++ refine4_chunk_2 ++ refine4_chunk_3 ++ refine4_chunk_4 ++ refine4_chunk_5 ++ refine4_chunk_6 ++ refine4_chunk_7 ++ refine4_chunk_8 ++ refine4_chunk_9 ++ refine4_chunk_10 ++ refine4_chunk_11 ++ refine4_chunk_12 ++ refine4_chunk_13 ++ refine4_chunk_14 ++ refine4_chunk_15 ++ refine4_chunk_16 ++ refine4_chunk_17 ++ refine4_chunk_18 ++ refine4_chunk_19 ++ refine4_chunk_20
def refine4_eA : Int := 1001
def refine4_eB : Int := 1001
def refine4_rhs : Int := -44909408647
def refine4_upperDeficit : Int := 242390379367759325732
theorem refine4_budget : deficit refine4_eA refine4_rows = refine4_upperDeficit := by
  simp only [refine4_rows, deficit_append, refine4_chunk_0_deficit, refine4_chunk_1_deficit, refine4_chunk_2_deficit, refine4_chunk_3_deficit, refine4_chunk_4_deficit, refine4_chunk_5_deficit, refine4_chunk_6_deficit, refine4_chunk_7_deficit, refine4_chunk_8_deficit, refine4_chunk_9_deficit, refine4_chunk_10_deficit, refine4_chunk_11_deficit, refine4_chunk_12_deficit, refine4_chunk_13_deficit, refine4_chunk_14_deficit, refine4_chunk_15_deficit, refine4_chunk_16_deficit, refine4_chunk_17_deficit, refine4_chunk_18_deficit, refine4_chunk_19_deficit, refine4_chunk_20_deficit, refine4_eA]
  decide
theorem refine4_sign : decide (scale * (refine4_rhs + refine4_eB) + refine4_upperDeficit < 0) = true := by decide
theorem refine4_ball_infeasible (D Q db : Int) (xs ds : List Int)
    (hD : 1 ≤ D) (hQ : 1 ≤ Q)
    (hdb : -Q * refine4_eB ≤ db ∧ db ≤ Q * refine4_eB)
    (hx : valid D Q refine4_eA refine4_rows xs ds)
    (hLe : value Q refine4_rows xs ds ≤ D * (Q * refine4_rhs + db)) : False := by
  exact capped_ball D Q db xs ds refine4_rows refine4_eA refine4_eB refine4_rhs refine4_upperDeficit
    hD hQ hdb hx hLe refine4_budget refine4_sign
#print axioms refine4_ball_infeasible
def refine4_exchange : Int := 2501027
def refine4_exchangeRadius : Int := 1001
theorem refine4_with_exchange_infeasible (D Q db x dx : Int) (xs ds : List Int)
    (hD : 1 ≤ D) (hQ : 1 ≤ Q) (hx0 : 0 ≤ x)
    (hdb : -Q * refine4_eB ≤ db ∧ db ≤ Q * refine4_eB)
    (hxd : -(Q * refine4_exchangeRadius) ≤ dx)
    (hx : valid D Q refine4_eA refine4_rows xs ds)
    (hEq : value Q refine4_rows xs ds + x * (Q * refine4_exchange + dx) =
      D * (Q * refine4_rhs + db)) : False := by
  have hc : refine4_exchangeRadius ≤ refine4_exchange := by decide
  have hQ0 : 0 ≤ Q := by omega
  have hc' := Int.mul_le_mul_of_nonneg_left hc hQ0
  have hd : 0 ≤ Q * refine4_exchange + dx := by omega
  have hp := Int.mul_nonneg hx0 hd
  exact refine4_ball_infeasible D Q db xs ds hD hQ hdb hx (by omega)
#print axioms refine4_with_exchange_infeasible
def refine8_chunk_0 : List (Int × Int) := [(917,404765144), (807,356241947), (710,313535705), (625,275949083), (550,242868340), (484,213753312), (426,188128591), (375,165575758), (330,145726556), (291,128256874), (256,112881455), (225,99349240), (198,87439265), (174,76957057), (153,67731454), (135,59611815), (119,52465558), (105,109023687), (66,104941318), (42,66333591), (26,41929579), (17,26503761), (11,16753074), (7,10589647), (4,6693735), (3,4231122), (2,2674500), (1,1690556), (1,1068604), (0,675466), (0,426964), (0,269885), (0,170595), (0,107833), (0,68162), (0,43085), (0,27235), (0,17215), (0,10882), (0,6879), (0,4348), (0,2749), (0,1738), (0,1099), (0,695), (0,439), (0,278), (0,176)]
theorem refine8_chunk_0_deficit : deficit 1001 refine8_chunk_0 = 1740860760009 := by decide
def refine8_chunk_1 : List (Int × Int) := [(0,111), (0,34), (969,338657268), (853,298059075), (750,262327789), (660,545118434), (417,524706588), (264,331667953), (167,209647894), (105,132518801), (67,83765366), (42,52948235), (27,33468672), (17,21155607), (11,13372496), (7,8452778), (4,5343016), (3,3377330), (2,2134816), (1,1349421), (1,852972), (0,539165), (0,340807), (0,215425), (0,136171), (0,86074), (0,54408), (0,34391), (0,21739), (0,13741), (0,8686), (0,5491), (0,3471), (0,2194), (0,1387), (0,877), (0,555), (0,169), (941,655729964), (828,577121135), (729,1199260555), (461,1154354493), (291,729669496), (184,461225367), (116,291541362), (74,184283806), (47,116486116), (29,73631078)]
theorem refine8_chunk_1_deficit : deficit 1001 refine8_chunk_1 = 3964865071909 := by decide
def refine8_chunk_2 : List (Int × Int) := [(19,46542334), (12,29419491), (7,18596112), (5,11754635), (3,7430126), (2,4696596), (1,2968726), (1,1876537), (0,1186163), (0,749776), (0,473935), (0,299575), (0,189362), (0,119696), (0,75660), (0,47825), (0,30231), (0,19109), (0,12079), (0,7635), (0,4827), (0,3051), (0,1929), (0,1219), (0,371), (792,628943682), (501,397556403), (317,251296098), (200,158844704), (126,100406016), (80,63466819), (51,40117487), (32,25358334), (20,16029048), (13,10131989), (8,6404448), (5,4048263), (3,2558914), (2,1617494), (1,1022421), (1,646274), (1,408511), (0,258221), (0,163222), (0,103173), (0,65216), (0,41223), (0,26058)]
theorem refine8_chunk_2_deficit : deficit 1001 refine8_chunk_2 = 1006542543362 := by decide
def refine8_chunk_3 : List (Int × Int) := [(0,16471), (0,10412), (0,6581), (0,4160), (0,2630), (0,1663), (0,506), (0,2345387764599), (634,318308391), (401,201203292), (253,127180953), (160,80391303), (101,50815484), (64,32120556), (40,20303460), (26,12833853), (16,8112301), (10,5127800), (6,3241291), (4,2048826), (3,1295067), (2,818614), (1,517448), (1,327080), (0,206748), (0,130686), (0,82607), (0,52216), (0,33006), (0,20863), (0,13188), (0,8336), (0,5270), (0,3331), (0,2106), (0,640), (649,243561879), (410,153955891), (259,97315788), (164,61513480), (104,38882779), (66,24577873), (41,15535717), (26,9820154), (17,6207337), (10,3923669), (7,2480158), (4,1567712)]
theorem refine8_chunk_3_deficit : deficit 1001 refine8_chunk_3 = 2348659974911730 := by decide
def refine8_chunk_4 : List (Int × Int) := [(3,990954), (2,626384), (1,395939), (1,250274), (0,158199), (0,99998), (0,63209), (0,39955), (0,25256), (0,15964), (0,10091), (0,6379), (0,4032), (0,2549), (0,775), (944,285920467), (597,180730828), (377,114240273), (239,72211477), (151,45645001), (95,28852285), (60,18237580), (38,11528007), (24,7286873), (15,4606046), (10,2911490), (6,1840358), (4,1163294), (2,735320), (2,464797), (1,293799), (1,185711), (0,117389), (0,74202), (0,46903), (0,29648), (0,18741), (0,11846), (0,7488), (0,4733), (0,2992), (0,910), (813,207505765), (514,131164758), (325,82909473), (205,52407223), (130,33126698), (82,20939444)]
theorem refine8_chunk_4_deficit : deficit 1001 refine8_chunk_4 = 579791681799 := by decide
def refine8_chunk_5 : List (Int × Int) := [(52,13235859), (33,8366410), (21,5288423), (13,3342821), (8,2113003), (5,1335633), (3,844256), (2,533656), (1,337325), (1,213224), (1,134779), (0,85195), (0,53852), (0,34040), (0,21517), (0,13601), (0,8597), (0,5435), (0,3435), (0,1045), (670,148089243), (423,93607470), (268,59169446), (169,37401110), (107,23641308), (68,14943712), (43,9445947), (27,5970800), (17,3774153), (11,2385649), (7,1507973), (4,953193), (3,602515), (2,380851), (1,240737), (1,152170), (0,96187), (0,60800), (0,38432), (0,24293), (0,15356), (0,9707), (0,6136), (0,3879), (0,1179), (844,165013727), (534,104305466), (337,65931668)]
theorem refine8_chunk_5_deficit : deficit 1001 refine8_chunk_5 = 390967679406 := by decide
def refine8_chunk_6 : List (Int × Int) := [(213,41675523), (135,26343171), (85,16651565), (54,10525483), (34,6653177), (22,4205485), (14,2658295), (9,1680313), (5,1062129), (3,671374), (2,424377), (1,268249), (1,169561), (1,107180), (0,67749), (0,42824), (0,27070), (0,17111), (0,10816), (0,6837), (0,4322), (0,1314), (656,115003463), (415,72693890), (262,45949936), (166,29045035), (105,18359418), (66,11605020), (42,7335554), (26,4636817), (17,2930940), (11,1852653), (7,1171065), (4,740232), (3,467902), (2,295762), (1,186952), (1,118173), (0,74697), (0,47217), (0,29846), (0,18866), (0,11925), (0,7538), (0,4765), (0,1449), (789,125701459), (499,79456113)]
theorem refine8_chunk_6_deficit : deficit 1001 refine8_chunk_6 = 352351241596 := by decide
def refine8_chunk_7 : List (Int × Int) := [(316,50224348), (200,31746899), (126,20067270), (80,12684557), (50,8017931), (32,5068148), (20,3203586), (13,2024992), (8,1280001), (5,809091), (3,511428), (2,323275), (1,204343), (1,129166), (1,81646), (0,51609), (0,32622), (0,20621), (0,13035), (0,8239), (0,5208), (0,1584), (934,136399456), (591,86218335), (374,54498761), (236,34448762), (149,21775123), (95,13764094), (60,8700308), (38,5499480), (24,3476231), (15,2197332), (10,1388938), (6,877950), (4,554954), (2,350788), (2,221734), (1,140158), (1,88595), (0,56001), (0,35398), (0,22376), (0,14144), (0,8941), (0,5652), (0,1718), (690,92980557), (436,58773173)]
theorem refine8_chunk_7_deficit : deficit 1001 refine8_chunk_7 = 331165215569 := by decide
def refine8_chunk_8 : List (Int × Int) := [(276,37150626), (175,23482976), (110,14843630), (70,9382685), (44,5930812), (28,3748877), (18,2369672), (11,1497874), (7,946809), (4,598480), (3,378300), (2,239124), (1,151151), (1,95543), (0,60393), (0,38175), (0,24131), (0,15253), (0,9642), (0,6095), (0,1853), (796,99742780), (504,63047586), (319,39852490), (202,25190829), (128,15923167), (81,10065062), (51,6362143), (32,4021522), (20,2542011), (13,1606810), (8,1015668), (5,642005), (3,405813), (2,256515), (1,162144), (1,102492), (1,64785), (0,40951), (0,25885), (0,16362), (0,10343), (0,6538), (0,1988), (908,106505002), (575,67321998), (364,42554353), (231,26898681)]
theorem refine8_chunk_8_deficit : deficit 1001 refine8_chunk_8 = 309400248914 := by decide
def refine8_chunk_9 : List (Int × Int) := [(146,17002704), (92,10747439), (58,6793475), (37,4294168), (23,2714351), (15,1715746), (9,1084526), (6,685531), (4,433326), (2,273906), (1,173137), (1,109440), (1,69178), (0,43727), (0,27640), (0,17472), (0,11044), (0,6981), (0,2122), (651,71596411), (413,45256217), (261,28606534), (165,18082241), (105,11429816), (66,7224807), (42,4566813), (26,2886691), (17,1824683), (11,1153385), (7,729057), (4,460838), (3,291297), (2,184129), (1,116389), (1,73570), (0,46504), (0,29395), (0,18581), (0,11745), (0,7424), (0,2257), (731,75870824), (464,47958081), (294,30314387), (186,19161777), (118,12112193), (74,7656139), (47,4839459)]
theorem refine8_chunk_9_deficit : deficit 1001 refine8_chunk_9 = 264867776624 := by decide
def refine8_chunk_10 : List (Int × Int) := [(30,3059031), (19,1933619), (12,1222244), (8,772583), (5,488351), (3,308688), (2,195122), (1,123337), (1,77962), (0,49280), (0,31150), (0,19690), (0,12446), (0,7868), (0,2392), (815,80145236), (517,50659944), (328,32022240), (208,20241314), (131,12794570), (83,8087470), (53,5112104), (33,3231370), (21,2042555), (13,1291103), (8,816109), (5,515864), (3,326079), (2,206115), (1,130286), (1,82354), (1,52056), (0,32905), (0,20800), (0,13148), (0,8311), (0,2527), (903,84419649), (573,53361808), (364,33730092), (230,21320851), (146,13476947), (92,8518802), (58,5384750), (37,3403710), (23,2151491), (15,1359962), (9,859634)]
theorem refine8_chunk_10_deficit : deficit 1001 refine8_chunk_10 = 218152269609 := by decide
def refine8_chunk_11 : List (Int × Int) := [(6,543377), (4,343469), (2,217108), (1,137234), (1,86746), (1,54833), (0,34660), (0,21909), (0,13849), (0,8754), (0,2661), (995,88694061), (632,56063672), (401,35437945), (254,22400387), (161,14159324), (102,8950134), (65,5657395), (41,3576050), (26,2260428), (16,1428820), (10,903160), (7,570889), (4,360860), (3,228101), (2,144183), (1,91138), (1,57609), (0,36415), (0,23018), (0,14550), (0,9197), (0,2796), (693,58765535), (440,37145798), (279,23479924), (177,14841701), (112,9381466), (71,5930041), (45,3748389), (28,2369364), (18,1497679), (11,946686), (7,598402), (5,378251), (3,239093), (2,151132), (1,95531)]
theorem refine8_chunk_11_deficit : deficit 1001 refine8_chunk_11 = 187115305972 := by decide
def refine8_chunk_12 : List (Int × Int) := [(1,60385), (0,38170), (0,24127), (0,15251), (0,9640), (0,2931), (757,61467399), (481,38853651), (305,24559461), (194,15524078), (123,9812797), (78,6202687), (49,3920729), (31,2478300), (20,1566538), (12,990212), (8,625915), (5,395642), (3,250086), (2,158080), (1,99923), (1,63162), (1,39925), (0,25237), (0,15952), (0,10084), (0,3066), (823,64169263), (523,40561503), (332,25638998), (211,16206455), (134,10244129), (85,6475332), (54,4093069), (34,2587236), (21,1635397), (14,1033737), (9,653427), (5,413033), (3,261079), (2,165029), (1,104315), (1,65938), (1,41680), (0,26346), (0,16654), (0,10527), (0,3200)]
theorem refine8_chunk_12_deficit : deficit 1001 refine8_chunk_12 = 175981531573 := by decide
def refine8_chunk_13 : List (Int × Int) := [(891,66871126), (567,42269356), (360,26718534), (229,16888832), (145,10675461), (92,6747978), (58,4265409), (37,2696172), (23,1704256), (15,1077263), (9,680940), (6,430424), (4,272072), (2,171977), (1,108707), (1,68714), (1,43435), (0,27455), (0,17355), (0,10970), (0,3335), (963,69572990), (612,43977209), (389,27798071), (247,17571210), (157,11106792), (99,7020623), (63,4437748), (40,2805109), (25,1773114), (16,1120789), (10,708453), (6,447814), (4,283064), (3,178926), (2,113099), (1,71491), (1,45189), (0,28565), (0,18056), (0,11413), (0,3470), (659,45685062), (419,28877608), (266,18253587), (169,11538124), (107,7293269), (68,4610088)]
theorem refine8_chunk_13_deficit : deficit 1001 refine8_chunk_13 = 225894612429 := by decide
def refine8_chunk_14 : List (Int × Int) := [(43,2914045), (27,1841973), (17,1164315), (11,735965), (7,465205), (4,294057), (3,185874), (2,117492), (1,74267), (1,46944), (0,29674), (0,18757), (0,11857), (0,3604), (708,47392914), (450,29957144), (286,18935964), (182,11969456), (115,7565914), (73,4782428), (46,3022981), (29,1910832), (19,1207840), (12,763478), (7,482596), (5,305050), (3,192823), (2,121884), (1,77043), (1,48699), (0,30783), (0,19458), (0,12300), (0,3739), (758,49100767), (482,31036681), (306,19618341), (195,12400788), (124,7838560), (78,4954768), (50,3131917), (31,1979691), (20,1251366), (13,790991), (8,499987), (5,316043), (3,199771), (2,126276)]
theorem refine8_chunk_14_deficit : deficit 1001 refine8_chunk_14 = 151716737905 := by decide
def refine8_chunk_15 : List (Int × Int) := [(1,79819), (1,50454), (1,31892), (0,20159), (0,12743), (0,3874), (811,50808620), (515,32116218), (327,20300718), (208,12832119), (132,8111205), (84,5127107), (53,3240854), (34,2048549), (21,1294892), (13,818504), (9,517378), (5,327036), (3,206720), (2,130668), (1,82596), (1,52209), (1,33002), (0,20861), (0,13186), (0,4009), (867,52516473), (549,33195755), (349,20983095), (222,13263451), (141,8383851), (89,5299447), (57,3349790), (36,2117408), (23,1338418), (14,846016), (9,534769), (6,338028), (4,213668), (2,135060), (1,85372), (1,53964), (1,34111), (0,21562), (0,13629), (0,4143), (926,54224325), (585,34275291)]
theorem refine8_chunk_15_deficit : deficit 1001 refine8_chunk_15 = 154783050374 := by decide
def refine8_chunk_16 : List (Int × Int) := [(371,21665472), (236,13694783), (150,8656496), (95,5471787), (60,3458726), (38,2186267), (24,1381943), (15,873529), (10,552159), (6,349021), (4,220617), (2,139453), (2,88148), (1,55719), (1,35220), (0,22263), (0,14073), (0,4278), (989,55932178), (622,35354828), (394,22347849), (251,14126115), (159,8929142), (101,5644126), (64,3567662), (41,2255126), (26,1425469), (16,901042), (10,569550), (7,360014), (4,227566), (3,143845), (2,90925), (1,57474), (1,36330), (0,22964), (0,14516), (0,4413), (661,36434365), (418,23030226), (266,14557446), (169,9201787), (107,5816466), (68,3676599), (43,2323985), (27,1468995), (17,928554), (11,586941)]
theorem refine8_chunk_16_deficit : deficit 1001 refine8_chunk_16 = 163579723650 := by decide
def refine8_chunk_17 : List (Int × Int) := [(7,371007), (4,234514), (3,148237), (2,93701), (1,59229), (1,37439), (0,23665), (0,14959), (0,4548), (703,37513901), (443,23712603), (281,14988778), (179,9474433), (114,5988806), (72,3785535), (46,2392843), (29,1512521), (18,956067), (12,604332), (7,381999), (5,241463), (3,152629), (2,96477), (1,60984), (1,38548), (0,24366), (0,15402), (0,4682), (747,38593438), (469,24394980), (297,15420110), (189,9747079), (120,6161146), (76,3894471), (48,2461702), (31,1556046), (19,983580), (12,621723), (8,392992), (5,248411), (3,157021), (2,99254), (1,62739), (1,39657), (0,25068), (0,15846), (0,4817), (794,39672975)]
theorem refine8_chunk_17_deficit : deficit 1001 refine8_chunk_17 = 124381031369 := by decide
def refine8_chunk_18 : List (Int × Int) := [(496,25077357), (314,15851442), (199,10019724), (127,6333485), (80,4003407), (51,2530561), (32,1599572), (21,1011093), (13,639114), (8,403985), (5,255360), (3,161414), (2,102030), (1,64494), (1,40767), (1,25769), (0,16289), (0,4952), (845,40752512), (525,25759734), (331,16282773), (210,10292370), (133,6505825), (85,4112344), (54,2599420), (34,1643098), (22,1038605), (14,656504), (9,414978), (5,262308), (3,165806), (2,104806), (1,66248), (1,41876), (1,26470), (0,16732), (0,5086), (900,41832048), (555,26442111), (349,16714105), (221,10565015), (140,6678165), (89,4221280), (57,2668279), (36,1686624), (23,1066118), (14,673895), (9,425971)]
theorem refine8_chunk_18_deficit : deficit 1001 refine8_chunk_18 = 152391139471 := by decide
def refine8_chunk_19 : List (Int × Int) := [(6,269257), (4,170198), (2,107583), (1,68003), (1,42985), (1,27171), (0,17175), (0,5221), (961,42911585), (588,27124488), (367,17145437), (232,10837661), (147,6850505), (94,4330216), (60,2737137), (38,1730149), (24,1093631), (15,691286), (10,436963), (6,276205), (4,174590), (2,110359), (2,69758), (1,44094), (1,27872), (0,17618), (0,5356), (623,27806865), (387,17576768), (244,11110306), (155,7022844), (98,4439152), (62,2805996), (40,1773675), (25,1121143), (16,708677), (10,447956), (6,283154), (4,178982), (3,113135), (2,71513), (1,45204), (1,28574), (0,18062), (0,5491), (661,28489242), (408,18008100), (256,11382952)]
theorem refine8_chunk_19_deficit : deficit 1001 refine8_chunk_19 = 125581802755 := by decide
def refine8_chunk_20 : List (Int × Int) := [(162,7195184), (103,4548089), (65,2874855), (42,1817201), (26,1148656), (17,726068), (11,458949), (7,290103), (4,183375), (3,115912), (2,73268), (1,46313), (1,29275), (0,18505), (0,5625), (702,29171619), (430,18439432), (269,11655597), (170,7367524), (108,4657025), (69,2943714), (44,1860727), (28,1176169), (18,743459), (11,469942), (7,297051), (4,187767), (3,118688), (2,75023), (1,47422), (1,29976), (0,18948), (0,5760), (747,29853996), (453,18870764), (282,11928243), (178,7539863), (113,4765961), (72,3012573), (46,1904253), (29,1203682), (18,760849), (12,480934), (7,304000), (5,192159), (3,121464), (2,76778), (1,48532)]
theorem refine8_chunk_20_deficit : deficit 1001 refine8_chunk_20 = 107998835060 := by decide
def refine8_chunk_21 : List (Int × Int) := [(1,30677), (0,19391), (0,5895), (796,30536373), (479,19302095), (296,12200888), (186,7712203), (118,4874897), (75,3081431), (48,1947778), (30,1231194), (19,778240), (12,491927), (8,310948), (5,196551), (3,124240), (2,78533), (1,49641), (1,31378), (0,19834), (0,6030), (851,31218751), (506,19733427), (311,12473534), (195,7884543), (123,4983834), (78,3150290), (50,1991304), (32,1258707), (20,795631), (13,502920), (8,317897), (5,200943), (3,127017), (2,80288), (1,50750), (1,32079), (1,20278), (0,6164), (912,31901128), (536,20164759), (326,12746180), (203,8056883), (128,5092770), (81,3219149), (52,2034830), (33,1286220), (21,813022)]
theorem refine8_chunk_21_deficit : deficit 1001 refine8_chunk_21 = 124101306230 := by decide
def refine8_chunk_22 : List (Int × Int) := [(13,513913), (8,324845), (5,205335), (3,129793), (2,82043), (1,51859), (1,32781), (1,20721), (0,6299), (980,32583505), (568,20596091), (343,13018825), (213,8229222), (134,5201706), (85,3288008), (54,2078356), (34,1313732), (22,830413), (14,524906), (9,331794), (6,209728), (4,132569), (2,83798), (1,52969), (1,33482), (1,21164), (0,6434), (782,597002315), (494,377366209), (312,238533842), (198,150777659), (125,95306823), (79,60243610), (50,38080091), (32,24070493), (20,15215001), (13,9617429), (8,6079194), (5,3842669), (3,2428958), (2,1535349), (1,970497), (1,613453), (1,387765), (0,245107), (0,154933), (0,97933), (0,61904)]
theorem refine8_chunk_22_deficit : deficit 1001 refine8_chunk_22 = 885816710445 := by decide
def refine8_chunk_23 : List (Int × Int) := [(0,39130), (0,24734), (0,15635), (0,9883), (0,6247), (0,3949), (0,2496), (0,1578), (0,998), (0,304), (638,344548882), (403,217789952), (255,137665410), (161,87018547), (102,55004576), (64,34768489), (41,21977223), (26,13891841), (16,8781057), (10,5550522), (6,3508495), (4,2217726), (3,1401829), (2,886099), (1,560105), (1,354043), (0,223792), (0,141459), (0,89417), (0,56521), (0,35727), (0,22583), (0,14275), (0,9024), (0,5704), (0,3606), (0,2279), (0,1441), (0,438), (684,284802245), (432,180023998), (273,113793484), (173,71929061), (109,45466486), (69,28739445), (44,18166254), (28,11482921), (17,7258375)]
theorem refine8_chunk_23_deficit : deficit 1001 refine8_chunk_23 = 1009692110981 := by decide
def refine8_chunk_24 : List (Int × Int) := [(11,4588032), (7,2900103), (4,1833160), (3,1158744), (2,732444), (1,462980), (1,292650), (0,184985), (0,116930), (0,73912), (0,46720), (0,29532), (0,18667), (0,11800), (0,7459), (0,4715), (0,2981), (0,1884), (0,573), (657,222382585), (415,140568422), (262,88853546), (166,56164482), (105,35501668), (66,22440666), (42,14184785), (26,8966227), (17,5667568), (11,3582480), (7,2264492), (4,1431390), (3,904784), (2,571916), (1,361509), (1,228511), (0,144442), (0,91302), (0,57713), (0,36480), (0,23060), (0,14576), (0,9214), (0,5824), (0,3682), (0,2327), (0,708), (928,264741173), (587,167343359)]
theorem refine8_chunk_24_deficit : deficit 1001 refine8_chunk_24 = 462828410771 := by decide
def refine8_chunk_25 : List (Int × Int) := [(371,105778031), (234,66862479), (148,42263890), (94,26715079), (59,16886648), (37,10674080), (24,6747105), (15,4264857), (9,2695824), (6,1704035), (4,1077124), (2,680852), (2,430368), (1,272037), (1,171955), (0,108693), (0,68705), (0,43429), (0,27452), (0,17352), (0,10969), (0,6934), (0,4383), (0,2771), (0,843), (788,194118297), (498,122702515), (315,77560475), (199,49026112), (126,30989492), (80,19588512), (50,12381933), (32,7826642), (20,4947234), (13,3127156), (8,1976681), (5,1249463), (3,789788), (2,499227), (1,315562), (1,199468), (1,126084), (0,79698), (0,50378), (0,31844), (0,20129), (0,12724), (0,8043)]
theorem refine8_chunk_25_deficit : deficit 1001 refine8_chunk_25 = 495878344530 := by decide
def refine8_chunk_26 : List (Int × Int) := [(0,5084), (0,3214), (0,977), (644,139627000), (407,88258472), (258,55788335), (163,35263904), (103,22290376), (65,14089786), (41,8906178), (26,5629611), (16,3558487), (10,2249326), (7,1421803), (4,898724), (3,568086), (2,359088), (1,226980), (1,143475), (0,90691), (0,57326), (0,36236), (0,22905), (0,14479), (0,9152), (0,5785), (0,3657), (0,1112), (809,156551485), (512,98956468), (324,62550557), (205,39538317), (129,24992239), (82,15797638), (52,9985715), (33,6311988), (21,3989819), (13,2521972), (8,1594143), (5,1007661), (3,636944), (2,402614), (1,254493), (1,160866), (1,101684), (0,64275), (0,40628), (0,25681)]
theorem refine8_chunk_26_deficit : deficit 1001 refine8_chunk_26 = 444946868338 := by decide
def refine8_chunk_27 : List (Int × Int) := [(0,16233), (0,10261), (0,6486), (0,4100), (0,1247), (992,173475970), (628,109654465), (397,69312779), (251,43812729), (159,27694103), (100,17505491), (63,11065252), (40,6994365), (25,4421151), (16,2794617), (10,1766483), (6,1116597), (4,705803), (3,446140), (2,282006), (1,178257), (1,112676), (0,71223), (0,45020), (0,28458), (0,17988), (0,11371), (0,7188), (0,4543), (0,1381), (755,120352461), (478,76075002), (302,48087142), (191,30395967), (121,19213344), (76,12144789), (48,7676742), (31,4852482), (19,3067263), (12,1938822), (8,1225533), (5,774662), (3,489665), (2,309518), (1,195647), (1,123669), (0,78172), (0,49413)]
theorem refine8_chunk_27_deficit : deficit 1001 refine8_chunk_27 = 361210272065 := by decide
def refine8_chunk_28 : List (Int × Int) := [(0,31234), (0,19743), (0,12480), (0,7889), (0,4987), (0,1516), (894,131050457), (566,82837224), (358,52361554), (226,33097830), (143,20921197), (90,13224325), (57,8359119), (36,5283814), (23,3339908), (14,2111162), (9,1334469), (6,843521), (4,533191), (2,337031), (1,213038), (1,134662), (1,85120), (0,53805), (0,34010), (0,21498), (0,13589), (0,8590), (0,5430), (0,1651), (661,89599446), (418,56635967), (265,35799694), (167,22629050), (106,14303862), (67,9041496), (42,5715146), (27,3612554), (17,2283502), (11,1443406), (7,912379), (4,576717), (3,364544), (2,230429), (1,145655), (1,92069), (0,58197), (0,36787)]
theorem refine8_chunk_28_deficit : deficit 1001 refine8_chunk_28 = 306429107336 := by decide
def refine8_chunk_29 : List (Int × Int) := [(0,23253), (0,14698), (0,9291), (0,5873), (0,1786), (763,96361668), (483,60910380), (306,38501558), (193,24336902), (122,15383399), (77,9723873), (49,6146478), (31,3885199), (20,2455842), (12,1552342), (8,981238), (5,620243), (3,392057), (2,247820), (1,156648), (1,99017), (0,62589), (0,39563), (0,25008), (0,15808), (0,9992), (0,6316), (0,1920), (872,103123891), (553,65184792), (350,41203421), (221,26044755), (140,16462935), (89,10406251), (56,6577809), (35,4157845), (22,2628181), (14,1661278), (9,1050097), (6,663768), (4,419569), (2,265211), (1,167640), (1,105966), (1,66981), (0,42339), (0,26763), (0,16917)]
theorem refine8_chunk_29_deficit : deficit 1001 refine8_chunk_29 = 270249276192 := by decide
def refine8_chunk_30 : List (Int × Int) := [(0,10693), (0,6760), (0,2055), (988,109886113), (626,69459205), (397,43905285), (251,27752608), (159,17542472), (100,11088628), (64,7009141), (40,4430491), (25,2800521), (16,1770214), (10,1118956), (6,707294), (4,447082), (3,282602), (2,178633), (1,112914), (1,71374), (0,45116), (0,28518), (0,18026), (0,11395), (0,7203), (0,2190), (704,73733617), (446,46607149), (283,29460461), (179,18622009), (113,11771005), (72,7440473), (45,4703136), (29,2972861), (18,1879151), (11,1187815), (7,750820), (5,474595), (3,299992), (2,189626), (1,119863), (1,75766), (0,47892), (0,30273), (0,19136), (0,12096), (0,7646), (0,2325)]
theorem refine8_chunk_30_deficit : deficit 1001 refine8_chunk_30 = 231930595635 := by decide
def refine8_chunk_31 : List (Int × Int) := [(786,78008030), (498,49309012), (316,31168313), (200,19701546), (127,12453382), (80,7871805), (51,4975782), (32,3145200), (20,1988087), (13,1256673), (8,794346), (5,502107), (3,317383), (2,200619), (1,126812), (1,80158), (1,50668), (0,32028), (0,20245), (0,12797), (0,8089), (0,2459), (872,82282442), (553,52010876), (351,32876166), (222,20781082), (141,13135759), (89,8303136), (56,5248427), (36,3317540), (23,2097023), (14,1325532), (9,837871), (6,529620), (4,334774), (2,211611), (1,133760), (1,84550), (1,53445), (0,33783), (0,21354), (0,13498), (0,8532), (0,2594), (962,86556855), (611,54712740), (387,34584019), (246,21860619)]
theorem refine8_chunk_31_deficit : deficit 1001 refine8_chunk_31 = 276516375789 := by decide
def refine8_chunk_32 : List (Int × Int) := [(156,13818136), (98,8734468), (62,5521073), (39,3489880), (25,2205959), (16,1394391), (10,881397), (6,557133), (4,352165), (3,222604), (2,140709), (1,88942), (1,56221), (0,35537), (0,22463), (0,14199), (0,8976), (0,2729), (671,57414603), (426,36291872), (270,22940156), (171,14500513), (108,9165800), (69,5793718), (43,3662220), (27,2314896), (17,1463250), (11,924923), (7,584646), (4,369556), (3,233597), (2,147657), (1,93335), (1,58997), (0,37292), (0,23573), (0,14901), (0,9419), (0,2863), (733,60116467), (466,37999724), (295,24019692), (187,15182890), (119,9597131), (75,6066364), (48,3834559), (30,2423832), (19,1532109)]
theorem refine8_chunk_32_deficit : deficit 1001 refine8_chunk_32 = 213248210434 := by decide
def refine8_chunk_33 : List (Int × Int) := [(12,968449), (8,612158), (5,386947), (3,244590), (2,154606), (1,97727), (1,61773), (0,39047), (0,24682), (0,15602), (0,9862), (0,2998), (798,62818331), (507,39707577), (322,25099229), (204,15865267), (129,10028463), (82,6339009), (52,4006899), (33,2532768), (21,1600967), (13,1011974), (8,639671), (5,404337), (3,255583), (2,161554), (1,102119), (1,64550), (1,40802), (0,25791), (0,16303), (0,10305), (0,3133), (865,65520194), (550,41415430), (349,26178766), (222,16547644), (141,10459795), (89,6611655), (56,4179239), (36,2641704), (23,1669826), (14,1055500), (9,667184), (6,421728), (4,266575), (2,168503), (1,106511)]
theorem refine8_chunk_33_deficit : deficit 1001 refine8_chunk_33 = 173136020099 := by decide
def refine8_chunk_34 : List (Int × Int) := [(1,67326), (1,42557), (0,26901), (0,17004), (0,10749), (0,3268), (935,68222058), (594,43123283), (378,27258303), (240,17230021), (152,10891127), (96,6884300), (61,4351579), (39,2750641), (24,1738685), (15,1099026), (10,694696), (6,439119), (4,277568), (2,175451), (2,110903), (1,70102), (1,44312), (0,28010), (0,17705), (0,11192), (0,3402), (641,44831135), (407,28337839), (259,17912398), (164,11322458), (104,7156946), (66,4523918), (42,2859577), (26,1807544), (17,1142552), (11,722209), (7,456510), (4,288561), (3,182400), (2,115296), (1,72879), (1,46067), (0,29119), (0,18406), (0,11635), (0,3537), (688,46538988)]
theorem refine8_chunk_34_deficit : deficit 1001 refine8_chunk_34 = 167694875622 := by decide
def refine8_chunk_35 : List (Int × Int) := [(438,29417376), (278,18594775), (177,11753790), (112,7429591), (71,4696258), (45,2968513), (28,1876402), (18,1186077), (11,749722), (7,473901), (5,299554), (3,189349), (2,119688), (1,75655), (1,47822), (0,30228), (0,19108), (0,12078), (0,3672), (738,48246841), (469,30496913), (298,19277152), (189,12185122), (120,7702237), (76,4868598), (48,3077449), (31,1945261), (19,1229603), (12,777235), (8,491292), (5,310546), (3,196297), (2,124080), (1,78431), (1,49577), (0,31338), (0,19809), (0,12521), (0,3807), (790,49954694), (502,31576449), (319,19959529), (203,12616454), (129,7974883), (82,5040937), (52,3186386), (33,2014120), (21,1273129)]
theorem refine8_chunk_35_deficit : deficit 1001 refine8_chunk_35 = 198044254930 := by decide
def refine8_chunk_36 : List (Int × Int) := [(13,804747), (8,508682), (5,321539), (3,203246), (2,128472), (1,81208), (1,51332), (1,32447), (0,20510), (0,12965), (0,3941), (845,51662546), (535,32655986), (340,20641906), (216,13047785), (137,8247528), (87,5213277), (55,3295322), (35,2082979), (22,1316655), (14,832260), (9,526073), (6,332532), (4,210194), (2,132864), (1,83984), (1,53087), (1,33556), (0,21211), (0,13408), (0,4076), (902,53370399), (570,33735523), (362,21324283), (230,13479117), (146,8520174), (93,5385617), (59,3404258), (37,2151838), (24,1360181), (15,859773), (9,543464), (6,343525), (4,217143), (2,137257), (2,86760), (1,54841), (1,34666)]
theorem refine8_chunk_36_deficit : deficit 1001 refine8_chunk_36 = 134738827931 := by decide
def refine8_chunk_37 : List (Int × Int) := [(0,21912), (0,13851), (0,4211), (963,55078252), (607,34815060), (385,22006660), (245,13910449), (155,8792819), (99,5557957), (63,3513194), (40,2220696), (25,1403706), (16,887285), (10,560855), (6,354518), (4,224091), (3,141649), (2,89537), (1,56596), (1,35775), (0,22614), (0,14294), (0,4345), (645,35894596), (408,22689037), (259,14341780), (165,9065465), (105,5730296), (66,3622131), (42,2289555), (27,1447232), (17,914798), (11,578246), (7,365510), (4,231040), (3,146041), (2,92313), (1,58351), (1,36884), (0,23315), (0,14737), (0,4480), (686,36974133), (433,23371414), (275,14773112), (175,9338110), (111,5902636), (70,3731067)]
theorem refine8_chunk_37_deficit : deficit 1001 refine8_chunk_37 = 172653572647 := by decide
def refine8_chunk_38 : List (Int × Int) := [(45,2358414), (28,1490758), (18,942311), (11,595636), (7,376503), (5,237988), (3,150433), (2,95089), (1,60106), (1,37993), (0,24016), (0,15181), (0,4615), (729,38053670), (458,24053791), (290,15204444), (185,9610756), (117,6074976), (75,3840003), (47,2427273), (30,1534284), (19,969824), (12,613027), (8,387496), (5,244937), (3,154825), (2,97866), (1,61861), (1,39103), (0,24717), (0,15624), (0,4750), (774,39133207), (485,24736169), (307,15635776), (195,9883401), (124,6247315), (79,3948939), (50,2496132), (32,1577809), (20,997336), (13,630418), (8,398489), (5,251886), (3,159217), (2,100642), (1,63616), (1,40212)]
theorem refine8_chunk_38_deficit : deficit 1001 refine8_chunk_38 = 119699303851 := by decide
def refine8_chunk_39 : List (Int × Int) := [(1,25418), (0,16067), (0,4884), (824,40212743), (513,25418546), (324,16067107), (205,10156047), (130,6419655), (83,4057875), (53,2564990), (33,1621335), (21,1024849), (13,647809), (8,409481), (5,258834), (3,163610), (2,103418), (1,65371), (1,41321), (1,26119), (0,16510), (0,5019), (877,41292280), (543,26100923), (341,16498439), (216,10428692), (137,6591995), (87,4166812), (55,2633849), (35,1664861), (22,1052362), (14,665200), (9,420474), (6,265783), (4,168002), (2,106194), (1,67126), (1,42431), (1,26821), (0,16954), (0,5154), (936,42371817), (574,26783300), (359,16929771), (227,10701338), (144,6764335), (92,4275748), (58,2702708)]
theorem refine8_chunk_39_deficit : deficit 1001 refine8_chunk_39 = 152706399427 := by decide
def refine8_chunk_40 : List (Int × Int) := [(37,1708387), (23,1079874), (15,682591), (9,431467), (6,272731), (4,172394), (2,108971), (2,68881), (1,43540), (1,27522), (0,17397), (0,5289), (1000,43451353), (608,27465677), (379,17361103), (239,10973984), (151,6936674), (96,4384684), (61,2771567), (39,1751912), (25,1107387), (16,699981), (10,442460), (6,279680), (4,176786), (3,111747), (2,70636), (1,44649), (1,28223), (0,17840), (0,5423), (645,28148054), (399,17792434), (251,11246629), (159,7109014), (101,4493620), (64,2840426), (41,1795438), (26,1134900), (16,717372), (10,453452), (7,286628), (4,181178), (3,114523), (2,72391), (1,45758), (1,28924), (0,18283)]
theorem refine8_chunk_40_deficit : deficit 1001 refine8_chunk_40 = 98202982659 := by decide
def refine8_chunk_41 : List (Int × Int) := [(0,5558), (684,28830431), (420,18223766), (263,11519275), (166,7281354), (106,4602557), (67,2909284), (43,1838964), (27,1162412), (17,734763), (11,464445), (7,293577), (4,185571), (3,117300), (2,74146), (1,46868), (1,29625), (0,18726), (0,5693), (728,29512808), (443,18655098), (276,11791920), (174,7453694), (111,4711493), (70,2978143), (45,1882490), (28,1189925), (18,752154), (11,475438), (7,300525), (5,189963), (3,120076), (2,75900), (1,47977), (1,30327), (0,19170), (0,5827), (775,30195185), (468,19086429), (290,12064566), (182,7626033), (116,4820429), (73,3047002), (47,1926015), (30,1217438), (19,769545), (12,486431), (8,307474)]
theorem refine8_chunk_41_deficit : deficit 1001 refine8_chunk_41 = 134572497881 := by decide
def refine8_chunk_42 : List (Int × Int) := [(5,194355), (3,122852), (2,77655), (1,49086), (1,31028), (0,19613), (0,5962), (828,30877562), (494,19517761), (304,12337211), (191,7798373), (121,4929365), (77,3115861), (49,1969541), (31,1244951), (20,786936), (12,497424), (8,314423), (5,198747), (3,125629), (2,79410), (1,50196), (1,31729), (1,20056), (0,6097), (886,31559939), (523,19949093), (320,12609857), (200,7970713), (126,5038302), (80,3184719), (51,2013067), (32,1272463), (21,804326), (13,508416), (8,321371), (5,203139), (3,128405), (2,81165), (1,51305), (1,32430), (1,20499), (0,6232), (951,32242316), (554,20380425), (336,12882502), (209,8143052), (131,5147238)]
theorem refine8_chunk_42_deficit : deficit 1001 refine8_chunk_42 = 114011036700 := by decide
def refine8_chunk_43 : List (Int × Int) := [(83,3253578), (53,2056593), (34,1299976), (21,821717), (14,519409), (9,328320), (5,207532), (3,131181), (2,82920), (1,52414), (1,33131), (1,20942), (0,6366), (588,20811756), (353,13155148), (218,8315392), (137,5256174), (87,3322437), (55,2100118), (35,1327489), (22,839108), (14,530402), (9,335268), (6,211924), (4,133958), (2,84675), (1,53523), (1,33832), (1,21386), (0,6501), (-5572662,1110973151653), (-5432094,2162029506646), (-5294094,2108152453007), (-5158839,2055617997560), (-5026453,2004392683208), (-4897020,1954443886591), (-4770587,1905739797313), (-4647177,1858249397683), (-4526790,1811942442960), (-4409408,1766789442091), (-4295003,1722761638933), (-4183534,1679830993933), (-4074955,1637970166277), (-3969213,1597152496473), (-3866251,1557351989376), (-3766008,1518543297631), (-3668422,1480701705531), (-3573430,1443803113274)]
theorem refine8_chunk_43_deficit : deficit 1001 refine8_chunk_43 = 142870136624068563290 := by decide
def refine8_chunk_44 : List (Int × Int) := [(-3480968,1407824021620), (-3390971,1372741516920), (-3303377,1338533256527), (-3218120,1305177454565), (-3135140,1272652868054), (-3054373,1240938783382), (-2975761,1210015003114), (-2899243,1179861833129), (-2824762,1150460070075), (-2752261,1121790989142), (-2681685,1093836332136), (-2612982,1066578295852), (-2546097,1039999520734), (-2480981,1014083079820), (-2417585,988812467963), (-2355860,964171591318), (-2295759,940144757094), (-2237239,916716663559), (-2180254,893872390295), (-2124762,871597388696), (-2070722,849877472701), (-2018093,828698809763), (-1966838,2469531184845), (-1727200,3598987666499), (-1517330,3167541456227), (-1333381,2787816965951), (-1172039,2453613802075), (-1030444,2159474873445), (-906118,1900597284339), (-796911,1672753909599), (-700953,1472224371326), (-616612,1295734290075), (-542465,1140401818620), (-477267,1003690585233), (-419930,883368278126), (-369499,777470194779), (-325138,684267160976), (-286112,602237295699), (-251777,530041160843), (-221568,466499889985), (-194987,410575939064), (-171597,361356144679), (-151016,318036813348), (-132904,279910598268), (-116966,246354949283), (-102940,216821947478), (-90596,190829358391), (-79733,167952757770)]
theorem refine8_chunk_44_deficit : deficit 1001 refine8_chunk_44 = 98640571871796684606 := by decide
def refine8_chunk_45 : List (Int × Int) := [(-70173,147818601291), (-61759,130098125078), (-54355,114501977431), (-47838,100775494095), (-42103,88694539936), (-37055,78061849115), (-32613,68703803996), (-28703,60467600204), (-25262,53218751536), (-22233,46838893978), (-19568,41223852980), (-17222,36281942423), (-15157,31932467513), (-13340,28104407133), (-11741,24735254173), (-10333,21769994866), (-9095,19160210490), (-8004,16863286752), (-7045,14841717957), (-6200,13062494586), (-5457,11496564300), (-4803,10118357549), (-4227,8905370059), (-3720,7837795363), (-3274,6898201394), (-2882,6071245837), (-2536,5343425614), (-2232,4702856392), (-1965,4139078531), (-1729,3642886293), (-1522,3206177520), (-1339,2821821343), (-1179,2483541739), (-1038,2185815053), (-913,1923779806), (-804,1693157314), (-707,1490181818), (-623,1311539000), (-548,1154311862), (-482,1015933094), (-424,894143157), (-374,786953382), (-329,692613505), (-289,609583081), (-255,536506334), (-224,472190019), (-197,981213181), (-125,944471858)]
theorem refine8_chunk_45_deficit : deficit 1001 refine8_chunk_45 = 47252784320623420 := by decide
def refine8_chunk_46 : List (Int × Int) := [(-79,597002315), (-50,377366209), (-31,238533842), (-20,150777659), (-13,95306823), (-8,60243610), (-5,38080091), (-3,24070493), (-2,15215001), (-1,9617429), (-1,6079194), (-1,3842669), (0,2428958), (0,1535349), (0,970497), (0,613453), (0,387765), (0,245107), (0,154933), (0,97933), (0,61904), (0,39130), (0,24734), (0,15635), (0,9883), (0,6247), (0,3949), (0,2496), (0,1578), (0,998), (0,304), (735,862336677), (465,545084524), (294,344548882), (186,217789952), (117,137665410), (74,87018547), (47,55004576), (30,34768489), (19,21977223), (12,13891841), (7,8781057), (5,5550522), (3,3508495), (2,2217726), (1,1401829), (1,886099), (0,560105)]
theorem refine8_chunk_46_deficit : deficit 1001 refine8_chunk_46 = 2992215687538 := by decide
def refine8_chunk_47 : List (Int × Int) := [(0,354043), (0,223792), (0,141459), (0,89417), (0,56521), (0,35727), (0,22583), (0,14275), (0,9024), (0,5704), (0,3606), (0,2279), (0,1441), (0,438), (0,2098504842010), (737,450563923), (466,284802245), (295,180023998), (186,113793484), (118,71929061), (74,45466486), (47,28739445), (30,18166254), (19,11482921), (12,7258375), (8,4588032), (5,2900103), (3,1833160), (2,1158744), (1,732444), (1,462980), (0,292650), (0,184985), (0,116930), (0,73912), (0,46720), (0,29532), (0,18667), (0,11800), (0,7459), (0,4715), (0,2981), (0,1884), (0,573), (821,351814538), (519,222382585), (328,140568422), (207,88853546)]
theorem refine8_chunk_47_deficit : deficit 1001 refine8_chunk_47 = 2101612725056408 := by decide
def refine8_chunk_48 : List (Int × Int) := [(131,56164482), (83,35501668), (52,22440666), (33,14184785), (21,8966227), (13,5667568), (8,3582480), (5,2264492), (3,1431390), (2,904784), (1,571916), (1,361509), (1,228511), (0,144442), (0,91302), (0,57713), (0,36480), (0,23060), (0,14576), (0,9214), (0,5824), (0,3682), (0,2327), (0,708), (791,264741173), (500,167343359), (316,105778031), (200,66862479), (126,42263890), (80,26715079), (50,16886648), (32,10674080), (20,6747105), (13,4264857), (8,2695824), (5,1704035), (3,1077124), (2,680852), (1,430368), (1,272037), (1,171955), (0,108693), (0,68705), (0,43429), (0,27452), (0,17352), (0,10969), (0,6934)]
theorem refine8_chunk_48_deficit : deficit 1001 refine8_chunk_48 = 512121473185 := by decide
def refine8_chunk_49 : List (Int × Int) := [(0,4383), (0,2771), (0,843), (701,194118297), (443,122702515), (280,77560475), (177,49026112), (112,30989492), (71,19588512), (45,12381933), (28,7826642), (18,4947234), (11,3127156), (7,1976681), (5,1249463), (3,789788), (2,499227), (1,315562), (1,199468), (0,126084), (0,79698), (0,50378), (0,31844), (0,20129), (0,12724), (0,8043), (0,5084), (0,3214), (0,977), (933,220893234), (590,139627000), (373,88258472), (236,55788335), (149,35263904), (94,22290376), (60,14089786), (38,8906178), (24,5629611), (15,3558487), (10,2249326), (6,1421803), (4,898724), (2,568086), (2,359088), (1,226980), (1,143475), (0,90691), (0,57326)]
theorem refine8_chunk_49_deficit : deficit 1001 refine8_chunk_49 = 559160980022 := by decide
def refine8_chunk_50 : List (Int × Int) := [(0,36236), (0,22905), (0,14479), (0,9152), (0,5785), (0,3657), (0,1112), (755,156551485), (477,98956468), (302,62550557), (191,39538317), (121,24992239), (76,15797638), (48,9985715), (30,6311988), (19,3989819), (12,2521972), (8,1594143), (5,1007661), (3,636944), (2,402614), (1,254493), (1,160866), (0,101684), (0,64275), (0,40628), (0,25681), (0,16233), (0,10261), (0,6486), (0,4100), (0,1247), (938,173475970), (593,109654465), (375,69312779), (237,43812729), (150,27694103), (95,17505491), (60,11065252), (38,6994365), (24,4421151), (15,2794617), (10,1766483), (6,1116597), (4,705803), (2,446140), (2,282006), (1,178257)]
theorem refine8_chunk_50_deficit : deficit 1001 refine8_chunk_50 = 429833695776 := by decide
def refine8_chunk_51 : List (Int × Int) := [(1,112676), (0,71223), (0,45020), (0,28458), (0,17988), (0,11371), (0,7188), (0,4543), (0,1381), (721,120352461), (456,76075002), (288,48087142), (182,30395967), (115,19213344), (73,12144789), (46,7676742), (29,4852482), (18,3067263), (12,1938822), (7,1225533), (5,774662), (3,489665), (2,309518), (1,195647), (1,123669), (0,78172), (0,49413), (0,31234), (0,19743), (0,12480), (0,7889), (0,4987), (0,1516), (860,131050457), (544,82837224), (344,52361554), (218,33097830), (138,20921197), (87,13224325), (55,8359119), (35,5283814), (22,3339908), (14,2111162), (9,1334469), (6,843521), (4,533191), (2,337031), (1,213038)]
theorem refine8_chunk_51_deficit : deficit 1001 refine8_chunk_51 = 351630216375 := by decide
def refine8_chunk_52 : List (Int × Int) := [(1,134662), (1,85120), (0,53805), (0,34010), (0,21498), (0,13589), (0,8590), (0,5430), (0,1651), (639,89599446), (405,56635967), (256,35799694), (162,22629050), (102,14303862), (65,9041496), (41,5715146), (26,3612554), (16,2283502), (10,1443406), (7,912379), (4,576717), (3,364544), (2,230429), (1,145655), (1,92069), (0,58197), (0,36787), (0,23253), (0,14698), (0,9291), (0,5873), (0,1786), (742,96361668), (470,60910380), (297,38501558), (188,24336902), (119,15383399), (75,9723873), (48,6146478), (30,3885199), (19,2455842), (12,1552342), (8,981238), (5,620243), (3,392057), (2,247820), (1,156648), (1,99017)]
theorem refine8_chunk_52_deficit : deficit 1001 refine8_chunk_52 = 291507408139 := by decide
def refine8_chunk_53 : List (Int × Int) := [(0,62589), (0,39563), (0,25008), (0,15808), (0,9992), (0,6316), (0,1920), (851,103123891), (539,65184792), (341,41203421), (216,26044755), (137,16462935), (86,10406251), (55,6577809), (35,4157845), (22,2628181), (14,1661278), (9,1050097), (6,663768), (3,419569), (2,265211), (1,167640), (1,105966), (1,66981), (0,42339), (0,26763), (0,16917), (0,10693), (0,6760), (0,2055), (967,109886113), (613,69459205), (388,43905285), (246,27752608), (155,17542472), (98,11088628), (62,7009141), (39,4430491), (25,2800521), (16,1770214), (10,1118956), (6,707294), (4,447082), (3,282602), (2,178633), (1,112914), (1,71374), (0,45116)]
theorem refine8_chunk_53_deficit : deficit 1001 refine8_chunk_53 = 256090627030 := by decide
def refine8_chunk_54 : List (Int × Int) := [(0,28518), (0,18026), (0,11395), (0,7203), (0,2190), (691,73733617), (438,46607149), (277,29460461), (175,18622009), (111,11771005), (70,7440473), (44,4703136), (28,2972861), (18,1879151), (11,1187815), (7,750820), (4,474595), (3,299992), (2,189626), (1,119863), (1,75766), (0,47892), (0,30273), (0,19136), (0,12096), (0,7646), (0,2325), (773,78008030), (490,49309012), (310,31168313), (197,19701546), (124,12453382), (79,7871805), (50,4975782), (31,3145200), (20,1988087), (13,1256673), (8,794346), (5,502107), (3,317383), (2,200619), (1,126812), (1,80158), (1,50668), (0,32028), (0,20245), (0,12797), (0,8089)]
theorem refine8_chunk_54_deficit : deficit 1001 refine8_chunk_54 = 227370285081 := by decide
def refine8_chunk_55 : List (Int × Int) := [(0,2459), (859,82282442), (545,52010876), (345,32876166), (219,20781082), (139,13135759), (88,8303136), (55,5248427), (35,3317540), (22,2097023), (14,1325532), (9,837871), (6,529620), (4,334774), (2,211611), (1,133760), (1,84550), (1,53445), (0,33783), (0,21354), (0,13498), (0,8532), (0,2594), (949,86556855), (602,54712740), (382,34584019), (242,21860619), (153,13818136), (97,8734468), (61,5521073), (39,3489880), (25,2205959), (16,1394391), (10,881397), (6,557133), (4,352165), (2,222604), (2,140709), (1,88942), (1,56221), (0,35537), (0,22463), (0,14199), (0,8976), (0,2729), (662,57414603), (420,36291872), (267,22940156)]
theorem refine8_chunk_55_deficit : deficit 1001 refine8_chunk_55 = 261687415480 := by decide
def refine8_chunk_56 : List (Int × Int) := [(169,14500513), (107,9165800), (68,5793718), (43,3662220), (27,2314896), (17,1463250), (11,924923), (7,584646), (4,369556), (3,233597), (2,147657), (1,93335), (1,58997), (0,37292), (0,23573), (0,14901), (0,9419), (0,2863), (725,60116467), (460,37999724), (292,24019692), (185,15182890), (117,9597131), (74,6066364), (47,3834559), (30,2423832), (19,1532109), (12,968449), (8,612158), (5,386947), (3,244590), (2,154606), (1,97727), (1,61773), (0,39047), (0,24682), (0,15602), (0,9862), (0,2998), (789,62818331), (502,39707577), (319,25099229), (202,15865267), (128,10028463), (81,6339009), (51,4006899), (32,2532768), (21,1600967)]
theorem refine8_chunk_56_deficit : deficit 1001 refine8_chunk_56 = 211489814228 := by decide
def refine8_chunk_57 : List (Int × Int) := [(13,1011974), (8,639671), (5,404337), (3,255583), (2,161554), (1,102119), (1,64550), (1,40802), (0,25791), (0,16303), (0,10305), (0,3133), (857,65520194), (545,41415430), (346,26178766), (220,16547644), (139,10459795), (88,6611655), (56,4179239), (35,2641704), (22,1669826), (14,1055500), (9,667184), (6,421728), (4,266575), (2,168503), (1,106511), (1,67326), (1,42557), (0,26901), (0,17004), (0,10749), (0,3268), (927,68222058), (589,43123283), (374,27258303), (238,17230021), (151,10891127), (96,6884300), (61,4351579), (38,2750641), (24,1738685), (15,1099026), (10,694696), (6,439119), (4,277568), (2,175451), (2,110903)]
theorem refine8_chunk_57_deficit : deficit 1001 refine8_chunk_57 = 166879243598 := by decide
def refine8_chunk_58 : List (Int × Int) := [(1,70102), (1,44312), (0,28010), (0,17705), (0,11192), (0,3402), (1000,70923922), (635,44831135), (404,28337839), (257,17912398), (163,11322458), (103,7156946), (65,4523918), (41,2859577), (26,1807544), (17,1142552), (10,722209), (7,456510), (4,288561), (3,182400), (2,115296), (1,72879), (1,46067), (0,29119), (0,18406), (0,11635), (0,3537), (683,46538988), (434,29417376), (276,18594775), (175,11753790), (111,7429591), (70,4696258), (45,2968513), (28,1876402), (18,1186077), (11,749722), (7,473901), (5,299554), (3,189349), (2,119688), (1,75655), (1,47822), (0,30228), (0,19108), (0,12078), (0,3672), (733,48246841)]
theorem refine8_chunk_58_deficit : deficit 1001 refine8_chunk_58 = 161037833151 := by decide
def refine8_chunk_59 : List (Int × Int) := [(466,30496913), (296,19277152), (188,12185122), (119,7702237), (76,4868598), (48,3077449), (30,1945261), (19,1229603), (12,777235), (8,491292), (5,310546), (3,196297), (2,124080), (1,78431), (1,49577), (0,31338), (0,19809), (0,12521), (0,3807), (785,49954694), (498,31576449), (317,19959529), (201,12616454), (128,7974883), (81,5040937), (51,3186386), (33,2014120), (21,1273129), (13,804747), (8,508682), (5,321539), (3,203246), (2,128472), (1,81208), (1,51332), (1,32447), (0,20510), (0,12965), (0,3941), (839,51662546), (532,32655986), (338,20641906), (215,13047785), (136,8247528), (87,5213277), (55,3295322), (35,2082979), (22,1316655)]
theorem refine8_chunk_59_deficit : deficit 1001 refine8_chunk_59 = 195560541014 := by decide
def refine8_chunk_60 : List (Int × Int) := [(14,832260), (9,526073), (6,332532), (4,210194), (2,132864), (1,83984), (1,53087), (1,33556), (0,21211), (0,13408), (0,4076), (896,53370399), (567,33735523), (360,21324283), (229,13479117), (145,8520174), (92,5385617), (59,3404258), (37,2151838), (23,1360181), (15,859773), (9,543464), (6,343525), (4,217143), (2,137257), (2,86760), (1,54841), (1,34666), (0,21912), (0,13851), (0,4211), (957,55078252), (603,34815060), (383,22006660), (243,13910449), (155,8792819), (98,5557957), (62,3513194), (39,2220696), (25,1403706), (16,887285), (10,560855), (6,354518), (4,224091), (3,141649), (2,89537), (1,56596), (1,35775)]
theorem refine8_chunk_60_deficit : deficit 1001 refine8_chunk_60 = 129660362622 := by decide
def refine8_chunk_61 : List (Int × Int) := [(0,22614), (0,14294), (0,4345), (642,35894596), (406,22689037), (258,14341780), (164,9065465), (104,5730296), (66,3622131), (42,2289555), (27,1447232), (17,914798), (11,578246), (7,365510), (4,231040), (3,146041), (2,92313), (1,58351), (1,36884), (0,23315), (0,14737), (0,4480), (682,36974133), (431,23371414), (273,14773112), (174,9338110), (110,5902636), (70,3731067), (44,2358414), (28,1490758), (18,942311), (11,595636), (7,376503), (5,237988), (3,150433), (2,95089), (1,60106), (1,37993), (0,24016), (0,15181), (0,4615), (724,38053670), (456,24053791), (289,15204444), (184,9610756), (117,6074976), (74,3840003), (47,2427273)]
theorem refine8_chunk_61_deficit : deficit 1001 refine8_chunk_61 = 171367216326 := by decide
def refine8_chunk_62 : List (Int × Int) := [(30,1534284), (19,969824), (12,613027), (8,387496), (5,244937), (3,154825), (2,97866), (1,61861), (1,39103), (0,24717), (0,15624), (0,4750), (770,39133207), (483,24736169), (305,15635776), (194,9883401), (123,6247315), (78,3948939), (50,2496132), (32,1577809), (20,997336), (13,630418), (8,398489), (5,251886), (3,159217), (2,100642), (1,63616), (1,40212), (1,25418), (0,16067), (0,4884), (819,40212743), (510,25418546), (322,16067107), (204,10156047), (130,6419655), (83,4057875), (52,2564990), (33,1621335), (21,1024849), (13,647809), (8,409481), (5,258834), (3,163610), (2,103418), (1,65371), (1,41321), (1,26119)]
theorem refine8_chunk_62_deficit : deficit 1001 refine8_chunk_62 = 115308929220 := by decide
def refine8_chunk_63 : List (Int × Int) := [(0,16510), (0,5019), (872,41292280), (540,26100923), (340,16498439), (215,10428692), (137,6591995), (87,4166812), (55,2633849), (35,1664861), (22,1052362), (14,665200), (9,420474), (6,265783), (4,168002), (2,106194), (1,67126), (1,42431), (1,26821), (0,16954), (0,5154), (930,42371817), (571,26783300), (358,16929771), (226,10701338), (144,6764335), (91,4275748), (58,2702708), (37,1708387), (23,1079874), (15,682591), (9,431467), (6,272731), (4,172394), (2,108971), (2,68881), (1,43540), (1,27522), (0,17397), (0,5289), (994,43451353), (605,27465677), (377,17361103), (238,10973984), (151,6936674), (96,4384684), (61,2771567), (39,1751912)]
theorem refine8_chunk_63_deficit : deficit 1001 refine8_chunk_63 = 147889427797 := by decide
def refine8_chunk_64 : List (Int × Int) := [(25,1107387), (16,699981), (10,442460), (6,279680), (4,176786), (2,111747), (2,70636), (1,44649), (1,28223), (0,17840), (0,5423), (641,28148054), (397,17792434), (250,11246629), (158,7109014), (101,4493620), (64,2840426), (41,1795438), (26,1134900), (16,717372), (10,453452), (7,286628), (4,181178), (3,114523), (2,72391), (1,45758), (1,28924), (0,18283), (0,5558), (681,28830431), (419,18223766), (262,11519275), (166,7281354), (105,4602557), (67,2909284), (43,1838964), (27,1162412), (17,734763), (11,464445), (7,293577), (4,185571), (3,117300), (2,74146), (1,46868), (1,29625), (0,18726), (0,5693), (724,29512808)]
theorem refine8_chunk_64_deficit : deficit 1001 refine8_chunk_64 = 103989763663 := by decide
def refine8_chunk_65 : List (Int × Int) := [(441,18655098), (275,11791920), (174,7453694), (110,4711493), (70,2978143), (45,1882490), (28,1189925), (18,752154), (11,475438), (7,300525), (5,189963), (3,120076), (2,75900), (1,47977), (1,30327), (0,19170), (0,5827), (771,30195185), (466,19086429), (289,12064566), (182,7626033), (115,4820429), (73,3047002), (47,1926015), (30,1217438), (19,769545), (12,486431), (8,307474), (5,194355), (3,122852), (2,77655), (1,49086), (1,31028), (0,19613), (0,5962), (823,30877562), (492,19517761), (303,12337211), (190,7798373), (120,4929365), (76,3115861), (49,1969541), (31,1244951), (20,786936), (12,497424), (8,314423), (5,198747), (3,125629)]
theorem refine8_chunk_65_deficit : deficit 1001 refine8_chunk_65 = 123822104116 := by decide
def refine8_chunk_66 : List (Int × Int) := [(2,79410), (1,50196), (1,31729), (1,20056), (0,6097), (881,31559939), (520,19949093), (318,12609857), (199,7970713), (126,5038302), (80,3184719), (51,2013067), (32,1272463), (20,804326), (13,508416), (8,321371), (5,203139), (3,128405), (2,81165), (1,51305), (1,32430), (1,20499), (0,6232), (945,32242316), (551,20380425), (334,12882502), (208,8143052), (131,5147238), (83,3253578), (53,2056593), (34,1299976), (21,821717), (14,519409), (9,328320), (5,207532), (3,131181), (2,82920), (1,52414), (1,33131), (1,20942), (0,6366), (585,20811756), (352,13155148), (218,8315392), (137,5256174), (87,3322437), (55,2100118), (35,1327489)]
theorem refine8_chunk_66_deficit : deficit 1001 refine8_chunk_66 = 114623576536 := by decide
def refine8_chunk_67 : List (Int × Int) := [(22,839108), (14,530402), (9,335268), (6,211924), (4,133958), (2,84675), (1,53523), (1,33832), (1,21386), (0,6501)]
theorem refine8_chunk_67_deficit : deficit 1001 refine8_chunk_67 = 2221838694 := by decide
def refine8_rows := refine8_chunk_0 ++ refine8_chunk_1 ++ refine8_chunk_2 ++ refine8_chunk_3 ++ refine8_chunk_4 ++ refine8_chunk_5 ++ refine8_chunk_6 ++ refine8_chunk_7 ++ refine8_chunk_8 ++ refine8_chunk_9 ++ refine8_chunk_10 ++ refine8_chunk_11 ++ refine8_chunk_12 ++ refine8_chunk_13 ++ refine8_chunk_14 ++ refine8_chunk_15 ++ refine8_chunk_16 ++ refine8_chunk_17 ++ refine8_chunk_18 ++ refine8_chunk_19 ++ refine8_chunk_20 ++ refine8_chunk_21 ++ refine8_chunk_22 ++ refine8_chunk_23 ++ refine8_chunk_24 ++ refine8_chunk_25 ++ refine8_chunk_26 ++ refine8_chunk_27 ++ refine8_chunk_28 ++ refine8_chunk_29 ++ refine8_chunk_30 ++ refine8_chunk_31 ++ refine8_chunk_32 ++ refine8_chunk_33 ++ refine8_chunk_34 ++ refine8_chunk_35 ++ refine8_chunk_36 ++ refine8_chunk_37 ++ refine8_chunk_38 ++ refine8_chunk_39 ++ refine8_chunk_40 ++ refine8_chunk_41 ++ refine8_chunk_42 ++ refine8_chunk_43 ++ refine8_chunk_44 ++ refine8_chunk_45 ++ refine8_chunk_46 ++ refine8_chunk_47 ++ refine8_chunk_48 ++ refine8_chunk_49 ++ refine8_chunk_50 ++ refine8_chunk_51 ++ refine8_chunk_52 ++ refine8_chunk_53 ++ refine8_chunk_54 ++ refine8_chunk_55 ++ refine8_chunk_56 ++ refine8_chunk_57 ++ refine8_chunk_58 ++ refine8_chunk_59 ++ refine8_chunk_60 ++ refine8_chunk_61 ++ refine8_chunk_62 ++ refine8_chunk_63 ++ refine8_chunk_64 ++ refine8_chunk_65 ++ refine8_chunk_66 ++ refine8_chunk_67
def refine8_eA : Int := 1001
def refine8_eB : Int := 1001
def refine8_rhs : Int := -44909408647
def refine8_upperDeficit : Int := 241562436355049898893
theorem refine8_budget : deficit refine8_eA refine8_rows = refine8_upperDeficit := by
  simp only [refine8_rows, deficit_append, refine8_chunk_0_deficit, refine8_chunk_1_deficit, refine8_chunk_2_deficit, refine8_chunk_3_deficit, refine8_chunk_4_deficit, refine8_chunk_5_deficit, refine8_chunk_6_deficit, refine8_chunk_7_deficit, refine8_chunk_8_deficit, refine8_chunk_9_deficit, refine8_chunk_10_deficit, refine8_chunk_11_deficit, refine8_chunk_12_deficit, refine8_chunk_13_deficit, refine8_chunk_14_deficit, refine8_chunk_15_deficit, refine8_chunk_16_deficit, refine8_chunk_17_deficit, refine8_chunk_18_deficit, refine8_chunk_19_deficit, refine8_chunk_20_deficit, refine8_chunk_21_deficit, refine8_chunk_22_deficit, refine8_chunk_23_deficit, refine8_chunk_24_deficit, refine8_chunk_25_deficit, refine8_chunk_26_deficit, refine8_chunk_27_deficit, refine8_chunk_28_deficit, refine8_chunk_29_deficit, refine8_chunk_30_deficit, refine8_chunk_31_deficit, refine8_chunk_32_deficit, refine8_chunk_33_deficit, refine8_chunk_34_deficit, refine8_chunk_35_deficit, refine8_chunk_36_deficit, refine8_chunk_37_deficit, refine8_chunk_38_deficit, refine8_chunk_39_deficit, refine8_chunk_40_deficit, refine8_chunk_41_deficit, refine8_chunk_42_deficit, refine8_chunk_43_deficit, refine8_chunk_44_deficit, refine8_chunk_45_deficit, refine8_chunk_46_deficit, refine8_chunk_47_deficit, refine8_chunk_48_deficit, refine8_chunk_49_deficit, refine8_chunk_50_deficit, refine8_chunk_51_deficit, refine8_chunk_52_deficit, refine8_chunk_53_deficit, refine8_chunk_54_deficit, refine8_chunk_55_deficit, refine8_chunk_56_deficit, refine8_chunk_57_deficit, refine8_chunk_58_deficit, refine8_chunk_59_deficit, refine8_chunk_60_deficit, refine8_chunk_61_deficit, refine8_chunk_62_deficit, refine8_chunk_63_deficit, refine8_chunk_64_deficit, refine8_chunk_65_deficit, refine8_chunk_66_deficit, refine8_chunk_67_deficit, refine8_eA]
  decide
theorem refine8_sign : decide (scale * (refine8_rhs + refine8_eB) + refine8_upperDeficit < 0) = true := by decide
theorem refine8_ball_infeasible (D Q db : Int) (xs ds : List Int)
    (hD : 1 ≤ D) (hQ : 1 ≤ Q)
    (hdb : -Q * refine8_eB ≤ db ∧ db ≤ Q * refine8_eB)
    (hx : valid D Q refine8_eA refine8_rows xs ds)
    (hLe : value Q refine8_rows xs ds ≤ D * (Q * refine8_rhs + db)) : False := by
  exact capped_ball D Q db xs ds refine8_rows refine8_eA refine8_eB refine8_rhs refine8_upperDeficit
    hD hQ hdb hx hLe refine8_budget refine8_sign
#print axioms refine8_ball_infeasible
def refine8_exchange : Int := 2501027
def refine8_exchangeRadius : Int := 1001
theorem refine8_with_exchange_infeasible (D Q db x dx : Int) (xs ds : List Int)
    (hD : 1 ≤ D) (hQ : 1 ≤ Q) (hx0 : 0 ≤ x)
    (hdb : -Q * refine8_eB ≤ db ∧ db ≤ Q * refine8_eB)
    (hxd : -(Q * refine8_exchangeRadius) ≤ dx)
    (hx : valid D Q refine8_eA refine8_rows xs ds)
    (hEq : value Q refine8_rows xs ds + x * (Q * refine8_exchange + dx) =
      D * (Q * refine8_rhs + db)) : False := by
  have hc : refine8_exchangeRadius ≤ refine8_exchange := by decide
  have hQ0 : 0 ≤ Q := by omega
  have hc' := Int.mul_le_mul_of_nonneg_left hc hQ0
  have hd : 0 ≤ Q * refine8_exchange + dx := by omega
  have hp := Int.mul_nonneg hx0 hd
  exact refine8_ball_infeasible D Q db xs ds hD hQ hdb hx (by omega)
#print axioms refine8_with_exchange_infeasible
end Gate2
