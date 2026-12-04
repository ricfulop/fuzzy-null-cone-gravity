import Init

/-!
# Audit X15B: ball-robust capped Farkas certificate (pure `Init`, Lean 4.36.0)

Generic part. A capped linear system

  sum_i (w_i / D) a_i + C g = b,   0 <= w_i / D <= cap_i,   g free,

has no solution when a separator Y with Y . C = 0 gives

  Sc * (Y . B + e |Y|_1) < sum_i cap_i * min(0, Y . A_i - e |Y|_1),

where A_i, B are integer roundings (scale S) of the true data and every true entry lies within
e / S of its rounding. The theorem quantifies over every common weight denominator D >= 1, every
data refinement T >= 1 (true data At = a S T, any integer vectors within T e of T A), and every
integer contact vector Z annihilated by Y. Nothing about the ray list is assumed: every ray's
11-component row is in the file and its contraction is computed by the kernel.
-/

namespace AuditX15B

def dotN : Nat → (Nat → Int) → (Nat → Int) → Int
  | 0, _, _ => 0
  | k + 1, y, v => dotN k y v + y k * v k

def absI (a : Int) : Int := if 0 ≤ a then a else -a

def absN : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | k + 1, y => absN k y + absI (y k)

def vec (l : List Int) : Nat → Int := fun r => l.getD r 0

structure Ray where
  a : List Int
  cap : Int

def margin (n : Nat) (Y : Nat → Int) (e : Int) (ρ : Ray) : Int :=
  dotN n Y (vec ρ.a) - e * absN n Y

def term (n : Nat) (Y : Nat → Int) (e : Int) (ρ : Ray) : Int :=
  if margin n Y e ρ < 0 then ρ.cap * margin n Y e ρ else 0

def budget (n : Nat) (Y : Nat → Int) (e : Int) : List Ray → Int
  | [] => 0
  | ρ :: rs => term n Y e ρ + budget n Y e rs

def capsOK : List Ray → Bool
  | [] => true
  | ρ :: rs => decide (0 ≤ ρ.cap) && capsOK rs

def lengthsOK (n : Nat) : List Ray → Bool
  | [] => true
  | ρ :: rs => decide (ρ.a.length = n) && lengthsOK n rs

def Pert (n : Nat) (E : Int) (u v : Nat → Int) : Prop :=
  ∀ r, r < n → -E ≤ u r - v r ∧ u r - v r ≤ E

def AllRel (n : Nat) (D T e Sc : Int) : List Ray → List (Int × (Nat → Int)) → Prop
  | [], [] => True
  | ρ :: rs, p :: xs =>
      (0 ≤ p.1 ∧ Sc * p.1 ≤ ρ.cap * D ∧ Pert n (T * e) p.2 (fun r => T * vec ρ.a r)) ∧
        AllRel n D T e Sc rs xs
  | _, _ => False

def wsum : List (Int × (Nat → Int)) → Nat → Int
  | [] => fun _ => 0
  | p :: xs => fun r => p.1 * p.2 r + wsum xs r

def wdot (n : Nat) (Y : Nat → Int) : List (Int × (Nat → Int)) → Int
  | [] => 0
  | p :: xs => p.1 * dotN n Y p.2 + wdot n Y xs

theorem dotN_congr (k : Nat) (y u v : Nat → Int) (h : ∀ r, r < k → u r = v r) :
    dotN k y u = dotN k y v := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [dotN]
    rw [ih (fun r hr => h r (Nat.lt_succ_of_lt hr)), h k (Nat.lt_succ_self k)]

theorem dotN_add (k : Nat) (y u v : Nat → Int) :
    dotN k y (fun r => u r + v r) = dotN k y u + dotN k y v := by
  induction k with
  | zero => simp [dotN]
  | succ k ih =>
    simp only [dotN]
    rw [ih, Int.mul_add]
    omega

theorem dotN_smul (k : Nat) (c : Int) (y v : Nat → Int) :
    dotN k y (fun r => c * v r) = c * dotN k y v := by
  induction k with
  | zero => simp [dotN]
  | succ k ih =>
    simp only [dotN]
    rw [ih]
    grind

theorem dotN_zero (k : Nat) (y : Nat → Int) : dotN k y (fun _ => 0) = 0 := by
  induction k with
  | zero => rfl
  | succ k ih => simp only [dotN]; rw [ih]; simp

theorem dotN_wsum (n : Nat) (Y : Nat → Int) (xs : List (Int × (Nat → Int))) :
    dotN n Y (wsum xs) = wdot n Y xs := by
  induction xs with
  | nil => exact dotN_zero n Y
  | cons p xs ih =>
    have h : wsum (p :: xs) = fun r => p.1 * p.2 r + wsum xs r := rfl
    rw [h, dotN_add, dotN_smul, ih]
    rfl

theorem absI_nonneg (a : Int) : 0 ≤ absI a := by
  unfold absI; split <;> omega

theorem absN_nonneg (k : Nat) (y : Nat → Int) : 0 ≤ absN k y := by
  induction k with
  | zero => simp [absN]
  | succ k ih => simp only [absN]; have := absI_nonneg (y k); omega

theorem term_pert (y d E : Int) (h1 : -E ≤ d) (h2 : d ≤ E) :
    -(E * absI y) ≤ y * d ∧ y * d ≤ E * absI y := by
  unfold absI
  split
  · rename_i hy
    have a := Int.mul_le_mul_of_nonneg_left h1 hy
    have b := Int.mul_le_mul_of_nonneg_left h2 hy
    constructor <;> grind
  · rename_i hy
    have hy' : 0 ≤ -y := by omega
    have a := Int.mul_le_mul_of_nonneg_left h1 hy'
    have b := Int.mul_le_mul_of_nonneg_left h2 hy'
    constructor <;> grind

theorem dotN_pert (k : Nat) (y d : Nat → Int) (E : Int)
    (h : ∀ r, r < k → -E ≤ d r ∧ d r ≤ E) :
    -(E * absN k y) ≤ dotN k y d ∧ dotN k y d ≤ E * absN k y := by
  induction k with
  | zero => simp [dotN, absN]
  | succ k ih =>
    have ih' := ih (fun r hr => h r (Nat.lt_succ_of_lt hr))
    have hk := h k (Nat.lt_succ_self k)
    have t := term_pert (y k) (d k) E hk.1 hk.2
    simp only [dotN, absN]
    rw [Int.mul_add]
    omega

/-- True data within `T e` of `T A` contract to within `T e |Y|_1` of `T (Y . A)`. -/
theorem dot_true_bounds (n : Nat) (Y A At : Nat → Int) (T e : Int)
    (hp : Pert n (T * e) At (fun r => T * A r)) :
    T * dotN n Y A - T * e * absN n Y ≤ dotN n Y At ∧
      dotN n Y At ≤ T * dotN n Y A + T * e * absN n Y := by
  have hsplit : dotN n Y At = dotN n Y (fun r => T * A r + (At r - T * A r)) :=
    dotN_congr n Y _ _ (fun r _ => by omega)
  rw [hsplit, dotN_add, dotN_smul]
  have b := dotN_pert n Y (fun r => At r - T * A r) (T * e) (fun r hr => hp r hr)
  omega

theorem ray_bound (n : Nat) (Y : Nat → Int) (e Sc D T : Int) (ρ : Ray) (w : Int) (At : Nat → Int)
    (hSc : 0 < Sc) (hT : 0 < T)
    (hw : 0 ≤ w) (hwc : Sc * w ≤ ρ.cap * D) (hp : Pert n (T * e) At (fun r => T * vec ρ.a r)) :
    D * T * term n Y e ρ ≤ Sc * (w * dotN n Y At) := by
  have hb := (dot_true_bounds n Y (vec ρ.a) At T e hp).1
  have hlow : T * margin n Y e ρ ≤ dotN n Y At := by
    unfold margin; rw [Int.mul_sub, ← Int.mul_assoc]; exact hb
  unfold term
  generalize hm : margin n Y e ρ = m at hlow ⊢
  generalize hd : dotN n Y At = d at hlow ⊢
  split
  · rename_i hneg
    have h1 : w * (T * m) ≤ w * d := Int.mul_le_mul_of_nonneg_left hlow hw
    have h2 : Sc * (w * (T * m)) ≤ Sc * (w * d) := Int.mul_le_mul_of_nonneg_left h1 (Int.le_of_lt hSc)
    have hTm : 0 ≤ -(T * m) := by
      have := Int.mul_lt_mul_of_pos_left hneg hT
      omega
    have h3 : 0 ≤ (ρ.cap * D - Sc * w) * (-(T * m)) :=
      Int.mul_nonneg (by omega) hTm
    grind
  · rename_i hpos
    have hm0 : 0 ≤ m := by omega
    have hTm : 0 ≤ T * m := Int.mul_nonneg (Int.le_of_lt hT) hm0
    have hd0 : 0 ≤ d := by omega
    have := Int.mul_nonneg (Int.le_of_lt hSc) (Int.mul_nonneg hw hd0)
    simp only [Int.mul_zero]
    exact this

theorem budget_bound (n : Nat) (Y : Nat → Int) (e Sc D T : Int)
    (hSc : 0 < Sc) (hT : 0 < T) :
    ∀ (rays : List Ray) (xs : List (Int × (Nat → Int))), AllRel n D T e Sc rays xs →
      D * T * budget n Y e rays ≤ Sc * wdot n Y xs := by
  intro rays
  induction rays with
  | nil =>
    intro xs h
    cases xs with
    | nil => simp [budget, wdot]
    | cons p xs => exact absurd h (by simp [AllRel])
  | cons ρ rs ih =>
    intro xs h
    cases xs with
    | nil => exact absurd h (by simp [AllRel])
    | cons p xs =>
      simp only [AllRel] at h
      obtain ⟨⟨hw, hwc, hp⟩, hrest⟩ := h
      have hr := ray_bound n Y e Sc D T ρ p.1 p.2 hSc hT hw hwc hp
      have ht := ih xs hrest
      simp only [budget, wdot]
      rw [Int.mul_add, Int.mul_add]
      omega

theorem dotN_comb4 (k : Nat) (y c0 c1 c2 c3 : Nat → Int) (g0 g1 g2 g3 : Int) :
    dotN k y (fun r => g0 * c0 r + g1 * c1 r + g2 * c2 r + g3 * c3 r) =
      g0 * dotN k y c0 + g1 * dotN k y c1 + g2 * dotN k y c2 + g3 * dotN k y c3 := by
  induction k with
  | zero => simp [dotN]
  | succ k ih => simp only [dotN]; rw [ih]; grind

theorem budget_append (n : Nat) (Y : Nat → Int) (e : Int) (l1 l2 : List Ray) :
    budget n Y e (l1 ++ l2) = budget n Y e l1 + budget n Y e l2 := by
  induction l1 with
  | nil => simp [budget]
  | cons ρ rs ih => simp only [List.cons_append, budget]; rw [ih]; omega

/-- Generic no-go: the integer certificate excludes every capped witness. -/
theorem no_witness (n : Nat) (Y B : Nat → Int) (e Sc : Int) (rays : List Ray)
    (hSc : 0 < Sc)
    (hcert : Sc * (dotN n Y B + e * absN n Y) < budget n Y e rays)
    (D T : Int) (hD : 0 < D) (hT : 0 < T) (xs : List (Int × (Nat → Int)))
    (hrel : AllRel n D T e Sc rays xs) (Bt Z : Nat → Int)
    (hB : Pert n (T * e) Bt (fun r => T * B r)) (hZ : dotN n Y Z = 0)
    (heq : ∀ r, r < n → wsum xs r + Z r = D * Bt r) : False := by
  have h1 : dotN n Y (fun r => wsum xs r + Z r) = dotN n Y (fun r => D * Bt r) :=
    dotN_congr n Y _ _ heq
  rw [dotN_add, dotN_smul, dotN_wsum, hZ] at h1
  have hb := (dot_true_bounds n Y B Bt T e hB).2
  have hbud := budget_bound n Y e Sc D T hSc hT rays xs hrel
  generalize dotN n Y Bt = bt at h1 hb
  generalize dotN n Y B = yb at hcert hb
  generalize absN n Y = ay at hcert hb
  generalize budget n Y e rays = bu at hcert hbud
  generalize wdot n Y xs = wd at h1 hbud
  have hDT : 0 < D * T := Int.mul_pos hD hT
  have c1 : D * T * (Sc * (yb + e * ay)) < D * T * bu := Int.mul_lt_mul_of_pos_left hcert hDT
  have c2 : Sc * D * bt ≤ Sc * D * (T * yb + T * e * ay) :=
    Int.mul_le_mul_of_nonneg_left hb (Int.le_of_lt (Int.mul_pos hSc hD))
  have e1 : Sc * wd = Sc * D * bt := by
    have : wd = D * bt := by omega
    rw [this, Int.mul_assoc]
  have e2 : Sc * D * (T * yb + T * e * ay) = D * T * (Sc * (yb + e * ay)) := by grind
  omega

set_option maxRecDepth 100000

def Yv : Nat → Int := vec [-183853609494541439303580287487756468584149617845940743503025162600483428164002623, 359350070814021003101230672347277310915854188297367914446374279841901023096603904, -206243191518079157533768871902251532917096149786061074764009397354915459031327744, 17226036994632903159937925108785727094593078513482819828944857085988596103180312, 140909949050142245322045246778162027076752980740208378863745599526267943396711680, -351258867752172712808374506797609756730748068979107069835108458262299966626702592, 323662744330192355529105605314504335191380386104447609572318293361250992348696320, -324348762532099090242264473047144242368443360426612374714107239438704975553072896, 138566108009610197714709634346897771281422008599687180089132562847390391747940608, 6837877467131878170258239916944810744974787578663312862217087301303910469801175, -20726160265229532628268957240224448032860461984751548815023658244294815369]

def C0 : List Int := [139443430852913184768, -59088962282052034560, -60620330360472911872, 72718264937807896576, -19253627831771877376, -8966254012799587328, 7459025190329871360, -2760114217500490240, 1216544624210447616, 4270501568246169206784, 582540455288393433088]

def C1 : List Int := [-8870180447605238784, 4249975371476618240, 3442710150874168320, -5227652337685423104, 1813241683530547712, 647420679744264832, -626703248586333952, 188653945527431136, -91414909799600640, -308454250488610029568, 8606283100366718369792]

def C2 : List Int := [-551849848307832064, 170577789161043680, 336660917555649984, -250458038966869024, -62345391770458912, 90764376193152320, 8831590008510055, -16552861425986814, -4591647214109752, -8179858070803036160, -15897762793897523200]

def C3 : List Int := [-9738693983368828928, 4748021132831005696, 3632834369053853184, -5722499612160550912, 2172010072765345024, 521505737020779264, -697117576808540160, 308334525696298048, -119828421742742400, -355302609315707682816, -580610589425650237440]

theorem contacts_annihilated :
    dotN 11 Yv (vec C0) = 0 ∧ dotN 11 Yv (vec C1) = 0 ∧ dotN 11 Yv (vec C2) = 0 ∧ dotN 11 Yv (vec C3) = 0 := by
  decide

end AuditX15B
