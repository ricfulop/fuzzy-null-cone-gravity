/-
Track 22B (Wave 22): integer certificates for heterotic S(U(1)^5) line-bundle models on the
tetraquadric quotient X/(Z2 x Z2) (CICY 7862).

This is the hand-written core: definitions, the generic soundness lemmas for lattice,
Farkas and D-flatness certificates, the sqrt(7) descent, and the projection rule.
lean_certs.py appends the model data and the model-specific theorems and writes TQ22B.lean.
Pure Lean 4.36.0 core (Init only).
-/

namespace TQ22B

/-! ## 0. Integer vectors -/

structure V4 where
  a : Int
  b : Int
  c : Int
  d : Int
deriving DecidableEq, Repr

structure V5 where
  x0 : Int
  x1 : Int
  x2 : Int
  x3 : Int
  x4 : Int
deriving DecidableEq, Repr

def V5.add (u v : V5) : V5 := ⟨u.x0 + v.x0, u.x1 + v.x1, u.x2 + v.x2, u.x3 + v.x3, u.x4 + v.x4⟩
def V5.smul (c : Int) (v : V5) : V5 := ⟨c * v.x0, c * v.x1, c * v.x2, c * v.x3, c * v.x4⟩
def V5.neg (v : V5) : V5 := ⟨-v.x0, -v.x1, -v.x2, -v.x3, -v.x4⟩
def V5.zero : V5 := ⟨0, 0, 0, 0, 0⟩
def diag : V5 := ⟨1, 1, 1, 1, 1⟩
def dot (m v : V5) : Int := m.x0 * v.x0 + m.x1 * v.x1 + m.x2 * v.x2 + m.x3 * v.x3 + m.x4 * v.x4
def sumV (v : V5) : Int := v.x0 + v.x1 + v.x2 + v.x3 + v.x4
def sumL : List Int → Int
  | [] => 0
  | x :: xs => x + sumL xs
def vsum : List V5 → V5
  | [] => V5.zero
  | v :: vs => V5.add v (vsum vs)

theorem dot_add (m u v : V5) : dot m (V5.add u v) = dot m u + dot m v := by
  simp only [dot, V5.add]; grind
theorem dot_smul (m v : V5) (c : Int) : dot m (V5.smul c v) = c * dot m v := by
  simp only [dot, V5.smul]; grind
theorem dot_zero (m : V5) : dot m V5.zero = 0 := by
  simp only [dot, V5.zero]; omega
theorem dot_diag (m : V5) : dot m diag = sumV m := by
  simp only [dot, diag, sumV]; omega

/-! ## 1. Lattices: the Z-span of a list of generators -/

/-- `InL gens q`: q lies in the Z-span of `gens`. -/
inductive InL (gens : List V5) : V5 → Prop
  | zero : InL gens V5.zero
  | gen (g : V5) : g ∈ gens → InL gens g
  | add {u v : V5} : InL gens u → InL gens v → InL gens (V5.add u v)
  | smul (c : Int) {u : V5} : InL gens u → InL gens (V5.smul c u)

def lin : List Int → List V5 → V5
  | c :: cs, g :: gs => V5.add (V5.smul c g) (lin cs gs)
  | _, _ => V5.zero

theorem inL_mono {small big : List V5} (h : ∀ g ∈ small, InL big g) {q : V5} (hq : InL small q) :
    InL big q := by
  induction hq with
  | zero => exact InL.zero
  | gen g hg => exact h g hg
  | add _ _ ihu ihv => exact InL.add ihu ihv
  | smul c _ ih => exact InL.smul c ih

theorem inL_lin : ∀ (gs : List V5) (cs : List Int), InL gs (lin cs gs)
  | [], cs => by cases cs <;> exact InL.zero
  | g :: gs, [] => InL.zero
  | g :: gs, c :: cs =>
      InL.add (InL.smul c (InL.gen g List.mem_cons_self))
        (inL_mono (fun h hm => InL.gen h (List.mem_cons_of_mem g hm)) (inL_lin gs cs))

/-- Soundness of a dual-functional certificate: if N divides m.g for every generator, it
divides m.q for every lattice vector q. -/
theorem dvd_of_inL (N : Int) (m : V5) {gens : List V5} (hg : ∀ g ∈ gens, N ∣ dot m g)
    {q : V5} (hq : InL gens q) : N ∣ dot m q := by
  induction hq with
  | zero => rw [dot_zero]; exact Int.dvd_zero N
  | gen g hm => exact hg g hm
  | add _ _ ihu ihv => rw [dot_add]; exact Int.dvd_add ihu ihv
  | smul c _ ih => rw [dot_smul]; exact Int.dvd_trans ih (Int.dvd_mul_left c _)

/-- Certificate that q is NOT in the lattice: a functional m/N integral on every generator
but not on q. -/
def checkForbid (gens : List V5) (q : V5) (c : Int × V5) : Bool :=
  gens.all (fun g => dot c.2 g % c.1 == 0) && (dot c.2 q % c.1 != 0)

theorem forbid_sound (gens : List V5) (q : V5) (c : Int × V5) (h : checkForbid gens q c = true) :
    ¬ InL gens q := by
  intro hq
  simp only [checkForbid, Bool.and_eq_true, List.all_eq_true, beq_iff_eq, bne_iff_ne, ne_eq] at h
  obtain ⟨hg, hnq⟩ := h
  exact hnq (Int.emod_eq_zero_of_dvd
    (dvd_of_inL c.1 c.2 (fun g hm => Int.dvd_of_emod_eq_zero (hg g hm)) hq))

def forbidAll (gens qs : List V5) (certs : List (Int × V5)) : Bool :=
  qs.all (fun q => certs.any (fun c => checkForbid gens q c))

theorem forbidAll_sound (gens qs : List V5) (certs : List (Int × V5))
    (h : forbidAll gens qs certs = true) : ∀ q ∈ qs, ¬ InL gens q := by
  intro q hq
  simp only [forbidAll, List.all_eq_true, List.any_eq_true] at h
  obtain ⟨c, _, hc⟩ := h q hq
  exact forbid_sound gens q c hc

/-- Certificate that q IS in the lattice: an explicit integer combination of the generators. -/
def allowAll (gens qs : List V5) (certs : List (List Int)) : Bool :=
  qs.all (fun q => certs.any (fun cs => lin cs gens == q))

theorem allowAll_sound (gens qs : List V5) (certs : List (List Int))
    (h : allowAll gens qs certs = true) : ∀ q ∈ qs, InL gens q := by
  intro q hq
  simp only [allowAll, List.all_eq_true, List.any_eq_true, beq_iff_eq] at h
  obtain ⟨cs, _, hc⟩ := h q hq
  rw [← hc]; exact inL_lin gens cs

def allowSome (gens qs : List V5) (cs : List Int) : Bool := qs.any (fun q => lin cs gens == q)

theorem allowSome_sound (gens qs : List V5) (cs : List Int) (h : allowSome gens qs cs = true) :
    ∃ q ∈ qs, InL gens q := by
  simp only [allowSome, List.any_eq_true, beq_iff_eq] at h
  obtain ⟨q, hq, hc⟩ := h
  exact ⟨q, hq, hc ▸ inL_lin gens cs⟩

/-! ## 2. Perturbative rule with VEV insertions (a semigroup, not a lattice) -/

def linN : List Nat → List V5 → V5
  | n :: ns, v :: vs => V5.add (V5.smul (n : Int) v) (linN ns vs)
  | _, _ => V5.zero

/-- q + (non-negative integer combination of VEV charges) is a multiple of (1,1,1,1,1). -/
def PertAllowed (vevs : List V5) (q : V5) : Prop :=
  ∃ (c : Int) (ns : List Nat), V5.add q (linN ns vevs) = V5.smul c diag

theorem dot_linN_nonneg (y : V5) : ∀ (vs : List V5) (ns : List Nat),
    (∀ v ∈ vs, 0 ≤ dot y v) → 0 ≤ dot y (linN ns vs)
  | [], ns, _ => by cases ns <;> simp [linN, dot_zero]
  | v :: vs, [], _ => by simp [linN, dot_zero]
  | v :: vs, n :: ns, h => by
      rw [linN, dot_add, dot_smul]
      have h1 : 0 ≤ dot y v := h v List.mem_cons_self
      have h2 := dot_linN_nonneg y vs ns (fun w hw => h w (List.mem_cons_of_mem v hw))
      have h3 : 0 ≤ (n : Int) * dot y v := Int.mul_nonneg (Int.natCast_nonneg n) h1
      omega

/-- Farkas certificate: sum y = 0, y . v >= 0 on every VEV charge, y . q > 0. -/
def checkPertForbid (vevs : List V5) (q y : V5) : Bool :=
  sumV y == 0 && vevs.all (fun v => decide (0 ≤ dot y v)) && decide (0 < dot y q)

theorem pertForbid_sound (vevs : List V5) (q y : V5) (h : checkPertForbid vevs q y = true) :
    ¬ PertAllowed vevs q := by
  intro ⟨c, ns, hc⟩
  simp only [checkPertForbid, Bool.and_eq_true, List.all_eq_true, beq_iff_eq, decide_eq_true_eq] at h
  obtain ⟨⟨hs, hv⟩, hq⟩ := h
  have e1 := congrArg (dot y) hc
  rw [dot_add, dot_smul, dot_diag, hs] at e1
  have := dot_linN_nonneg y vevs ns hv
  omega

def pertForbidAll (vevs qs : List V5) (ys : List V5) : Bool :=
  qs.all (fun q => ys.any (fun y => checkPertForbid vevs q y))

theorem pertForbidAll_sound (vevs qs ys : List V5) (h : pertForbidAll vevs qs ys = true) :
    ∀ q ∈ qs, ¬ PertAllowed vevs q := by
  intro q hq
  simp only [pertForbidAll, List.all_eq_true, List.any_eq_true] at h
  obtain ⟨y, _, hy⟩ := h q hq
  exact pertForbid_sound vevs q y hy

def checkPertAllow (vevs : List V5) (q : V5) (w : Int × List Nat) : Bool :=
  V5.add q (linN w.2 vevs) == V5.smul w.1 diag

theorem pertAllow_sound (vevs : List V5) (q : V5) (w : Int × List Nat)
    (h : checkPertAllow vevs q w = true) : PertAllowed vevs q := by
  simp only [checkPertAllow, beq_iff_eq] at h
  exact ⟨w.1, w.2, h⟩

/-! ## 3. Sign lemma for D-flatness -/

theorem sum_nonpos (xs : List Int) (h : ∀ x ∈ xs, x ≤ 0) : sumL xs ≤ 0 := by
  induction xs with
  | nil => simp [sumL]
  | cons x xs ih =>
      simp only [sumL]
      have h1 := h x List.mem_cons_self
      have h2 := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
      omega

theorem sum_neg_of_nonpos (xs : List Int) (h : ∀ x ∈ xs, x ≤ 0) (hn : ∃ x ∈ xs, x < 0) :
    sumL xs < 0 := by
  induction xs with
  | nil => obtain ⟨x, hx, _⟩ := hn; cases hx
  | cons x xs ih =>
      simp only [sumL]
      have hx := h x List.mem_cons_self
      have hrest : ∀ y ∈ xs, y ≤ 0 := fun y hy => h y (List.mem_cons_of_mem x hy)
      have hle := sum_nonpos xs hrest
      obtain ⟨y, hy, hyn⟩ := hn
      rcases List.mem_cons.mp hy with rfl | hy'
      · omega
      · have := ih hrest ⟨y, hy', hyn⟩; omega

/-! ## 4. Tetraquadric intersection data: d_ijk = 2 for distinct i, j, k; c2(TX) = (24,24,24,24) -/

def V4.get (k : V4) : Nat → Int
  | 0 => k.a
  | 1 => k.b
  | 2 => k.c
  | _ => k.d
def V4.add (u v : V4) : V4 := ⟨u.a + v.a, u.b + v.b, u.c + v.c, u.d + v.d⟩
def V4.neg (u : V4) : V4 := ⟨-u.a, -u.b, -u.c, -u.d⟩
def V4.zero : V4 := ⟨0, 0, 0, 0⟩
def v4sum : List V4 → V4
  | [] => V4.zero
  | k :: ks => V4.add k (v4sum ks)

def dd (i j l : Nat) : Int := if i != j && j != l && i != l then 2 else 0
def idx4 : List Nat := [0, 1, 2, 3]
/-- d_ijk k^i k^j k^k -/
def cubicD (k : V4) : Int :=
  sumL (idx4.map fun i => sumL (idx4.map fun j => sumL (idx4.map fun l =>
    dd i j l * k.get i * k.get j * k.get l)))
/-- (kappa_i)(t) = d_ijk t^j t^k -/
def quadD (i : Nat) (t : V4) : Int :=
  sumL (idx4.map fun j => sumL (idx4.map fun l => dd i j l * t.get j * t.get l))

def e1 (k : V4) : Int := k.a + k.b + k.c + k.d
def e3 (k : V4) : Int := k.a * k.b * k.c + k.a * k.b * k.d + k.a * k.c * k.d + k.b * k.c * k.d

/-- The cubic form of the tetraquadric is 12 e3. -/
theorem cubicD_eq (k : V4) : cubicD k = 12 * e3 k := by
  simp only [cubicD, idx4, List.map, sumL, dd, V4.get, e3]
  simp
  grind

/-- kappa(t) = (d_1jk t^j t^k, ..., d_4jk t^j t^k) -/
def kap (t : V4) : V4 :=
  ⟨4 * (t.b * t.c + t.b * t.d + t.c * t.d), 4 * (t.a * t.c + t.a * t.d + t.c * t.d),
   4 * (t.a * t.b + t.a * t.d + t.b * t.d), 4 * (t.a * t.b + t.a * t.c + t.b * t.c)⟩

theorem kap_eq (t : V4) : kap t = ⟨quadD 0 t, quadD 1 t, quadD 2 t, quadD 3 t⟩ := by
  simp only [kap, quadD, idx4, List.map, sumL, dd, V4.get]
  simp
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- Slopes are homogeneous of degree 2: a rational Kahler point clears to an integer one. -/
theorem kap_homog (n : Int) (t : V4) :
    kap ⟨n * t.a, n * t.b, n * t.c, n * t.d⟩ =
      ⟨n * n * (kap t).a, n * n * (kap t).b, n * n * (kap t).c, n * n * (kap t).d⟩ := by
  simp only [kap, V4.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- chi(X, O(k)) = (1/6) d_ijk k^i k^j k^k + (1/12) c2_i k^i = 2 e3 + 2 e1 (upstairs). -/
def indL (k : V4) : Int := 2 * e3 k + 2 * e1 k

theorem indL_hrr (k : V4) : 6 * indL k = cubicD k + 12 * e1 k := by
  rw [cubicD_eq]; simp only [indL]; omega

def dotK (k s : V4) : Int := k.a * s.a + k.b * s.b + k.c * s.c + k.d * s.d
/-- mu(L) = d_ijk k^i t^j t^k -/
def slope (k t : V4) : Int := dotK k (kap t)
def slopes (ks : List V4) (t : V4) : List Int := ks.map (fun k => slope k t)

/-- c2(V)_i = -(1/2) d_ijk sum_a k_a^j k_a^k  (c1(V) = 0); here -(1/2) * sum_a quadD i k_a. -/
def c2V (ks : List V4) : V4 :=
  ⟨-(sumL (ks.map (quadD 0))) / 2, -(sumL (ks.map (quadD 1))) / 2,
   -(sumL (ks.map (quadD 2))) / 2, -(sumL (ks.map (quadD 3))) / 2⟩
def c2TX : V4 := ⟨24, 24, 24, 24⟩
def evenQuad (ks : List V4) : Bool := idx4.all fun i => sumL (ks.map (quadD i)) % 2 == 0
def inD4 (k : V4) : Bool := e1 k % 2 == 0
def indexV (ks : List V4) : Int := sumL (ks.map indL)
def anomalyOK (ks : List V4) : Bool :=
  let c := c2V ks
  decide (0 ≤ 24 - c.a) && decide (0 ≤ 24 - c.b) && decide (0 ≤ 24 - c.c) && decide (0 ≤ 24 - c.d)

/-! ## 5. No rational poly-stability point for kappa proportional to (3,3,1,1) -/

theorem no_sq7_nat : ∀ (n x y : Nat), y ≤ n → 0 < y → x * x = 7 * (y * y) → False := by
  intro n
  induction n with
  | zero => intro x y hy hp _; omega
  | succ n ih =>
      intro x y hy hp h
      have key : ∀ r, r < 7 → r * r % 7 = 0 → r = 0 := by decide
      have hx7 : x % 7 = 0 := by
        apply key (x % 7) (Nat.mod_lt _ (by decide))
        rw [← Nat.mul_mod, h, Nat.mul_mod_right]
      obtain ⟨x', rfl⟩ : ∃ x', x = 7 * x' := ⟨x / 7, by omega⟩
      have h2 : y * y = 7 * (x' * x') := by
        have : 7 * x' * (7 * x') = 7 * (7 * (x' * x')) := by grind
        omega
      have hy7 : y % 7 = 0 := by
        apply key (y % 7) (Nat.mod_lt _ (by decide))
        rw [← Nat.mul_mod, h2, Nat.mul_mod_right]
      obtain ⟨y', rfl⟩ : ∃ y', y = 7 * y' := ⟨y / 7, by omega⟩
      have h3 : x' * x' = 7 * (y' * y') := by
        have : 7 * y' * (7 * y') = 7 * (7 * (y' * y')) := by grind
        omega
      exact ih x' y' (by omega) (by omega) h3

theorem no_sq7_int (x y : Int) (hy : y ≠ 0) (h : x * x = 7 * (y * y)) : False := by
  have hn := congrArg Int.natAbs h
  rw [Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_mul] at hn
  exact no_sq7_nat y.natAbs x.natAbs y.natAbs (Nat.le_refl _) (Int.natAbs_pos.mpr hy) hn

/-- If kappa(t) is proportional to (3,3,1,1) at a positive integer point, contradiction:
t1 = t2 = a, t3 = t4 = c and c^2 - 4ac - 3a^2 = 0, i.e. (c - 2a)^2 = 7 a^2. -/
theorem no_point_3311 (t : V4) (ha : 0 < t.a) (_hb : 0 < t.b) (hc : 0 < t.c) (hd : 0 < t.d)
    (h12 : (kap t).a = (kap t).b) (h34 : (kap t).c = (kap t).d) (h13 : (kap t).a = 3 * (kap t).c) :
    False := by
  simp only [kap] at h12 h34 h13
  have e1 : (t.a - t.b) * (t.c + t.d) = 0 := by grind
  have e2 : (t.c - t.d) * (t.a + t.b) = 0 := by grind
  have hab : t.a = t.b := by
    rcases Int.mul_eq_zero.mp e1 with h | h <;> omega
  have hcd : t.c = t.d := by
    rcases Int.mul_eq_zero.mp e2 with h | h <;> omega
  have e3 : (t.c - 2 * t.a) * (t.c - 2 * t.a) = 7 * (t.a * t.a) := by
    rw [← hab, ← hcd] at h13; grind
  exact no_sq7_int _ _ (by omega) e3

/-! ### Exact zero of the slopes in Z[sqrt 7] -/

structure Q7 where
  r : Int
  s : Int
deriving DecidableEq, Repr

def Q7.add (x y : Q7) : Q7 := ⟨x.r + y.r, x.s + y.s⟩
def Q7.mul (x y : Q7) : Q7 := ⟨x.r * y.r + 7 * x.s * y.s, x.r * y.s + x.s * y.r⟩
def Q7.ofInt (n : Int) : Q7 := ⟨n, 0⟩
def kap7 (t : List Q7) : List Q7 :=
  let g := fun i => t.getD i ⟨0, 0⟩
  let e2 := fun i j l => Q7.add (Q7.add (Q7.mul (g i) (g j)) (Q7.mul (g i) (g l))) (Q7.mul (g j) (g l))
  [Q7.mul (Q7.ofInt 4) (e2 1 2 3), Q7.mul (Q7.ofInt 4) (e2 0 2 3),
   Q7.mul (Q7.ofInt 4) (e2 0 1 3), Q7.mul (Q7.ofInt 4) (e2 0 1 2)]
def slope7 (k : V4) (t : List Q7) : Q7 :=
  let K := kap7 t
  let g := fun i => K.getD i ⟨0, 0⟩
  Q7.add (Q7.add (Q7.mul (Q7.ofInt k.a) (g 0)) (Q7.mul (Q7.ofInt k.b) (g 1)))
    (Q7.add (Q7.mul (Q7.ofInt k.c) (g 2)) (Q7.mul (Q7.ofInt k.d) (g 3)))
/-- t = (1, 1, 2 + sqrt 7, 2 + sqrt 7); every entry is positive since 2 + sqrt 7 > 0. -/
def tAlg : List Q7 := [⟨1, 0⟩, ⟨1, 0⟩, ⟨2, 1⟩, ⟨2, 1⟩]

/-! ## 6. Gamma = Z2 x Z2 characters, the projection, and the downstairs field content -/

/-- A character of Z2 x Z2 as (p, q) mod 2; the table index is p + 2 q. -/
abbrev Ch := Nat × Nat
def cm (x y : Ch) : Ch := ((x.1 + y.1) % 2, (x.2 + y.2) % 2)
def chIdx (x : Ch) : Nat := x.1 + 2 * x.2

/-- Euler characteristic of one character block [h0, h1, h2, h3]. -/
def altSum (h : List Nat) : Int :=
  (h.getD 0 0 : Int) - (h.getD 1 0 : Int) + (h.getD 2 0 : Int) - (h.getD 3 0 : Int)

/-- Table row check: four character blocks, each with Euler characteristic chi(O(k)) / 4
(holomorphic Lefschetz for the free action), and 4 | chi. -/
def rowOK (row : V4 × List (List Nat)) : Bool :=
  row.2.length == 4 && indL row.1 % 4 == 0 && row.2.all (fun h => h.length == 4 && 4 * altSum h == indL row.1)

structure Fld where
  kind : Nat    -- 0: 10, 1: 10bar, 2: 5bar, 3: 5, 4: 1
  comp : Nat    -- 10: 0 Q, 1 u, 2 e;  5bar/5: 0 triplet, 1 doublet;  1: 0
  charge : V5
  mult : Nat
deriving DecidableEq, Repr

def e5 : Nat → V5
  | 0 => ⟨1, 0, 0, 0, 0⟩
  | 1 => ⟨0, 1, 0, 0, 0⟩
  | 2 => ⟨0, 0, 1, 0, 0⟩
  | 3 => ⟨0, 0, 0, 1, 0⟩
  | _ => ⟨0, 0, 0, 0, 1⟩

def mkF (kind comp : Nat) (ch : V5) (m : Nat) : List Fld := if m == 0 then [] else [⟨kind, comp, ch, m⟩]

def pairsLt : List (Nat × Nat) :=
  [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
def pairsNe : List (Nat × Nat) :=
  [(0, 1), (0, 2), (0, 3), (0, 4), (1, 0), (1, 2), (1, 3), (1, 4), (2, 0), (2, 1), (2, 3), (2, 4),
   (3, 0), (3, 1), (3, 2), (3, 4), (4, 0), (4, 1), (4, 2), (4, 3)]
def five : List Nat := [0, 1, 2, 3, 4]

/-- All line bundles whose cohomology enters the spectrum. -/
def reqBundles (ks : List V4) : List V4 :=
  let K := fun a => ks.getD a V4.zero
  five.flatMap (fun a => [K a, V4.neg (K a)]) ++
  pairsLt.flatMap (fun p => [V4.add (K p.1) (K p.2), V4.neg (V4.add (K p.1) (K p.2))]) ++
  pairsNe.map (fun p => V4.add (K p.1) (V4.neg (K p.2)))

section Projection
variable (tab : List (V4 × List (List Nat)))

def lookupH (k : V4) (x : Ch) (q : Nat) : Nat :=
  match tab.find? (fun e => e.1 == k) with
  | some e => (e.2.getD (chIdx x) []).getD q 0
  | none => 0

def tabHas (ks : List V4) : Bool := (reqBundles ks).all (fun k => tab.any (fun e => e.1 == k))

/-- n(psi) = dim H^1(X, B)^{chi_B W(psi)}: Q, L, H carry W2; u, e, d, T carry the trivial character. -/
def fieldsOf (ks : List V4) (chis : List Ch) (w2 : Ch) : List Fld :=
  let K := fun a => ks.getD a V4.zero
  let X := fun a => chis.getD a (0, 0)
  let h1 := fun k x => lookupH tab k x 1
  (five.flatMap fun a =>
    mkF 0 0 (e5 a) (h1 (K a) (cm (X a) w2)) ++ mkF 0 1 (e5 a) (h1 (K a) (X a)) ++
    mkF 0 2 (e5 a) (h1 (K a) (X a)) ++
    mkF 1 0 (V5.neg (e5 a)) (h1 (V4.neg (K a)) (cm (X a) w2)) ++
    mkF 1 1 (V5.neg (e5 a)) (h1 (V4.neg (K a)) (X a)) ++
    mkF 1 2 (V5.neg (e5 a)) (h1 (V4.neg (K a)) (X a))) ++
  (pairsLt.flatMap fun p =>
    let tw := cm (X p.1) (X p.2)
    let kb := V4.add (K p.1) (K p.2)
    let q := V5.add (e5 p.1) (e5 p.2)
    mkF 2 0 q (h1 kb tw) ++ mkF 2 1 q (h1 kb (cm tw w2)) ++
    mkF 3 0 (V5.neg q) (h1 (V4.neg kb) tw) ++ mkF 3 1 (V5.neg q) (h1 (V4.neg kb) (cm tw w2))) ++
  (pairsNe.flatMap fun p =>
    mkF 4 0 (V5.add (e5 p.1) (V5.neg (e5 p.2)))
      (h1 (V4.add (K p.1) (V4.neg (K p.2))) (cm (X p.1) (X p.2))))
end Projection

def tot (fs : List Fld) (kind comp : Nat) : Nat :=
  ((fs.filter fun f => f.kind == kind && f.comp == comp).map (·.mult)).foldr (· + ·) 0

/-- Frozen C2 matter rule: three 10s (Q, u, e), no 10bar, three 5bar triplets, no 5 triplet,
exactly one H_u doublet and four 5bar doublets (three L plus one H_d). -/
def c2Rule (fs : List Fld) : Bool :=
  tot fs 0 0 == 3 && tot fs 0 1 == 3 && tot fs 0 2 == 3 &&
  tot fs 1 0 == 0 && tot fs 1 1 == 0 && tot fs 1 2 == 0 &&
  tot fs 2 0 == 3 && tot fs 3 0 == 0 && tot fs 3 1 == 1 && tot fs 2 1 == 4

/-! ## 7. Superpotential operator instances and the lattice generators -/

def secs (fs : List Fld) (kind comp : Nat) : List (V5 × Nat) :=
  (fs.filter fun f => f.kind == kind && f.comp == comp).map fun f => (f.charge, f.mult)
def secQ (fs : List Fld) := secs fs 0 0
def secU (fs : List Fld) := secs fs 0 1
def secE (fs : List Fld) := secs fs 0 2
def secD (fs : List Fld) := secs fs 2 0
def secHu (fs : List Fld) := secs fs 3 1
/-- Lepton doublets: the 5bar doublets minus one H_d in the sector `hd`. -/
def secL (fs : List Fld) (hd : V5) : List (V5 × Nat) :=
  (secs fs 2 1).filterMap fun p =>
    let m := p.2 - (if p.1 == hd then 1 else 0)
    if m == 0 then none else some (p.1, m)
def singletCharges (fs : List Fld) : List V5 := (secs fs 4 0).map (·.1)

/-- Unordered pairs with replacement; a repeated sector needs multiplicity >= 2. -/
def pairsWR : List (V5 × Nat) → List (V5 × V5)
  | [] => []
  | (s, n) :: rest => (if 2 ≤ n then [(s, s)] else []) ++ rest.map (fun p => (s, p.1)) ++ pairsWR rest
/-- Unordered pairs with replacement, no multiplicity condition. -/
def pairsAll : List (V5 × Nat) → List (V5 × V5)
  | [] => []
  | (s, _) :: rest => [(s, s)] ++ rest.map (fun p => (s, p.1)) ++ pairsAll rest
/-- Unordered triples with replacement; only a triple of one sector needs multiplicity >= 2. -/
def triplesWR : List (V5 × Nat) → List (V5 × V5 × V5)
  | [] => []
  | (s, n) :: rest =>
      (if 2 ≤ n then [(s, s, s)] else []) ++ rest.map (fun p => (s, s, p.1)) ++
      (pairsAll rest).map (fun pq => (s, pq.1, pq.2)) ++ triplesWR rest

def a3 (x y z : V5) : V5 := V5.add (V5.add x y) z
def a4 (w x y z : V5) : V5 := V5.add (V5.add (V5.add w x) y) z
def ch (l : List (V5 × Nat)) : List V5 := l.map (·.1)

def opQLd (fs : List Fld) (hd : V5) : List V5 :=
  (ch (secQ fs)).flatMap fun q => (ch (secL fs hd)).flatMap fun l => (ch (secD fs)).map fun d => a3 q l d
def opLLe (fs : List Fld) (hd : V5) : List V5 :=
  (pairsWR (secL fs hd)).flatMap fun ll => (ch (secE fs)).map fun e => a3 ll.1 ll.2 e
def opUdd (fs : List Fld) : List V5 :=
  (ch (secU fs)).flatMap fun u => (pairsWR (secD fs)).map fun dd => a3 u dd.1 dd.2
def opLHu (fs : List Fld) (hd : V5) : List V5 :=
  (ch (secL fs hd)).flatMap fun l => (ch (secHu fs)).map fun h => V5.add l h
def opQQQL (fs : List Fld) (hd : V5) : List V5 :=
  (triplesWR (secQ fs)).flatMap fun t => (ch (secL fs hd)).map fun l => a4 t.1 t.2.1 t.2.2 l
def opUdue (fs : List Fld) : List V5 :=
  (pairsWR (secU fs)).flatMap fun uu => (ch (secD fs)).flatMap fun d => (ch (secE fs)).map fun e =>
    a4 uu.1 uu.2 d e
def opYu (fs : List Fld) : List V5 :=
  (ch (secQ fs)).flatMap fun q => (ch (secU fs)).flatMap fun u => (ch (secHu fs)).map fun h => a3 q u h
def opYd (fs : List Fld) (hd : V5) : List V5 :=
  (ch (secQ fs)).flatMap fun q => (ch (secD fs)).map fun d => a3 q hd d
def opMu (fs : List Fld) (hd : V5) : List V5 := (ch (secHu fs)).map fun h => V5.add hd h

/-- Mixed S(U(1)^5)-SU(3)^2 anomaly vector: weight 2 for Q, 1 for u and for colour triplets. -/
def wA (f : Fld) : Int :=
  if f.kind ≤ 1 then (if f.comp == 0 then 2 else if f.comp == 1 then 1 else 0)
  else if f.kind ≤ 3 then (if f.comp == 0 then 1 else 0) else 0
def anomA (fs : List Fld) : V5 := vsum (fs.map fun f => V5.smul (wA f * (f.mult : Int)) f.charge)

/-- Worldsheet-instanton charges (k_a . w)_a for w in a Z-basis of D4* = Z^4 + Z(1/2)(1,1,1,1). -/
def instRows (ks : List V4) : List V5 :=
  let K := fun a => ks.getD a V4.zero
  let col := fun i => (⟨(K 0).get i, (K 1).get i, (K 2).get i, (K 3).get i, (K 4).get i⟩ : V5)
  [col 0, col 1, col 2, col 3, ⟨e1 (K 0) / 2, e1 (K 1) / 2, e1 (K 2) / 2, e1 (K 3) / 2, e1 (K 4) / 2⟩]

/-- EXACT-rule generators: Z(1,...,1) + Lambda_inst + Z A + VEV charges. -/
def gensOf (ks : List V4) (fs : List Fld) (vevs : List V5) : List V5 :=
  diag :: (instRows ks ++ [anomA fs] ++ vevs)

/-- Index certificate data: integer determinant by Laplace expansion. -/
def V5.toList (v : V5) : List Int := [v.x0, v.x1, v.x2, v.x3, v.x4]
def detL : Nat → List (List Int) → Int
  | 0, _ => 1
  | _ + 1, [] => 0
  | n + 1, r :: rs =>
      sumL ((List.range r.length).map fun j =>
        (if j % 2 == 0 then 1 else -1) * r.getD j 0 * detL n (rs.map fun row => row.eraseIdx j))
def det5 (b : List V5) : Int := detL 5 (b.map V5.toList)
def spanCheck (src tgt : List V5) (certs : List (List Int)) : Bool :=
  src.all fun g => certs.any fun cs => lin cs tgt == g

theorem spanCheck_sound (src tgt : List V5) (certs : List (List Int))
    (h : spanCheck src tgt certs = true) : ∀ g ∈ src, InL tgt g :=
  allowAll_sound tgt src certs h

/-! ## 8. Hypercharge, U_X(1) and B - L (scaled to integers) -/

/-- 6 Y of each component. -/
def y6 (f : Fld) : Int :=
  match f.kind, f.comp with
  | 0, 0 => 1 | 0, 1 => -4 | 0, 2 => 6
  | 2, 0 => 2 | 2, 1 => -3 | 3, 0 => -2 | 3, 1 => 3
  | _, _ => 0
/-- (colours, SU(2) components) -/
def nc (f : Fld) : Int := if (f.kind ≤ 1 && f.comp ≤ 1) || ((f.kind == 2 || f.kind == 3) && f.comp == 0) then 3 else 1
def nw (f : Fld) : Int := if (f.kind ≤ 1 && f.comp == 0) || ((f.kind == 2 || f.kind == 3) && f.comp == 1) then 2 else 1
def qX : V5 := ⟨-1, -1, -1, -1, 4⟩
def chX (f : Fld) : Int := dot qX f.charge
/-- 30 (B - L) = 4 (6Y) - 6 Q_X -/
def chBL (f : Fld) : Int := 4 * y6 f - 6 * chX f
def dimF (f : Fld) : Int := (f.mult : Int) * nc f * nw f
/-- The six anomaly coefficients of a U(1) charge z, each multiplied by a positive constant:
SU(3)^2, SU(2)^2, Y^2, Y z^2, z^3 and gravitational. -/
def anom6 (fs : List Fld) (z : Fld → Int) : List Int :=
  [sumL (fs.map fun f => if nc f == 3 then (f.mult : Int) * nw f * z f else 0),
   sumL (fs.map fun f => if nw f == 2 then (f.mult : Int) * nc f * z f else 0),
   sumL (fs.map fun f => dimF f * y6 f * y6 f * z f),
   sumL (fs.map fun f => dimF f * y6 f * z f * z f),
   sumL (fs.map fun f => dimF f * z f * z f * z f),
   sumL (fs.map fun f => dimF f * z f)]
def nuC (fs : List Fld) : Nat :=
  ((fs.filter fun f => f.kind == 4 && chBL f != 0).map (·.mult)).foldr (· + ·) 0

/-! ## 9. Theta-breaking vacua: D-flatness forces a pair of opposite theta charges -/

/-- mu = K s: the slope vector (k_a . s)_a for an arbitrary vector s (s = kappa(t) at a Kahler point). -/
def Kvec (ks : List V4) (s : V4) : V5 :=
  let K := fun a => ks.getD a V4.zero
  ⟨dotK (K 0) s, dotK (K 1) s, dotK (K 2) s, dotK (K 3) s, dotK (K 4) s⟩

theorem dot_neg (m v : V5) : dot m (V5.neg v) = - dot m v := by
  simp only [dot, V5.neg]; grind

theorem dot_vsum_smul (m : V5) : ∀ (S : List (V5 × Int)),
    dot m (vsum (S.map fun p => V5.smul p.2 p.1)) = sumL (S.map fun p => p.2 * dot m p.1)
  | [] => by simp [vsum, sumL, dot_zero]
  | p :: S => by
      simp only [List.map, vsum, sumL]
      rw [dot_add, dot_smul, dot_vsum_smul m S]

theorem sumL_neg (xs : List Int) : sumL (xs.map fun x => -x) = - sumL xs := by
  induction xs with
  | nil => simp [sumL]
  | cons x xs ih => simp only [List.map, sumL]; rw [ih]; omega

def pairCheck (base qs pos neg : List V5) (certs : List (V5 × V5 × List Int)) : Bool :=
  pos.all fun ep => neg.all fun en =>
    certs.any fun c => c.1 == ep && c.2.1 == en && allowSome (base ++ [ep, en]) qs c.2.2

theorem pairCheck_sound (base qs pos neg : List V5) (certs : List (V5 × V5 × List Int))
    (h : pairCheck base qs pos neg certs = true) :
    ∀ ep ∈ pos, ∀ en ∈ neg, ∃ q ∈ qs, InL (base ++ [ep, en]) q := by
  intro ep hp en hn
  simp only [pairCheck, List.all_eq_true, List.any_eq_true, Bool.and_eq_true, beq_iff_eq] at h
  obtain ⟨c, _, ⟨_, _⟩, hc⟩ := h ep hp en hn
  exact allowSome_sound _ qs c.2.2 hc

/-- Every D-flat vacuum whose VEV'd singlets break theta contains a VEV of each theta sign; the
lattice of that pair already allows some operator in `qs`, hence so does the full vacuum. -/
theorem theta_broken_allowed (base sing qs : List V5) (θ : V5) (ks : List V4)
    (hK : ∀ s, dot θ (Kvec ks s) = 0) (certs : List (V5 × V5 × List Int))
    (hc : pairCheck base qs (sing.filter fun v => decide (0 < dot θ v))
      (sing.filter fun v => decide (dot θ v < 0)) certs = true)
    (S : List (V5 × Int)) (s : V4) (hS : ∀ p ∈ S, p.1 ∈ sing ∧ 0 < p.2)
    (hD : vsum (S.map fun p => V5.smul p.2 p.1) = V5.neg (Kvec ks s))
    (hb : ∃ p ∈ S, dot θ p.1 ≠ 0) :
    ∃ q ∈ qs, InL (base ++ S.map Prod.fst) q := by
  have h0 : sumL (S.map fun p => p.2 * dot θ p.1) = 0 := by
    rw [← dot_vsum_smul, hD, dot_neg, hK]; omega
  obtain ⟨p0, hp0, hne⟩ := hb
  have hpos : ∃ p ∈ S, 0 < dot θ p.1 := by
    apply Classical.byContradiction
    intro hno
    have hall : ∀ x ∈ S.map (fun p => p.2 * dot θ p.1), x ≤ 0 := by
      intro x hx
      obtain ⟨p, hp, rfl⟩ := List.mem_map.mp hx
      have hle : dot θ p.1 ≤ 0 := by
        apply Classical.byContradiction; intro h'; exact hno ⟨p, hp, by omega⟩
      have := Int.mul_le_mul_of_nonneg_left hle (Int.le_of_lt (hS p hp).2)
      simpa using this
    have hlt : ∃ x ∈ S.map (fun p => p.2 * dot θ p.1), x < 0 := by
      refine ⟨p0.2 * dot θ p0.1, List.mem_map.mpr ⟨p0, hp0, rfl⟩, ?_⟩
      have hl : dot θ p0.1 < 0 := by
        apply Classical.byContradiction; intro h'; exact hno ⟨p0, hp0, by omega⟩
      have := Int.mul_lt_mul_of_pos_left hl (hS p0 hp0).2
      simpa using this
    have := sum_neg_of_nonpos _ hall hlt
    omega
  have hneg : ∃ p ∈ S, dot θ p.1 < 0 := by
    apply Classical.byContradiction
    intro hno
    have h0' : sumL ((S.map fun p => p.2 * dot θ p.1).map fun x => -x) = 0 := by
      rw [sumL_neg, h0]; rfl
    have hall : ∀ x ∈ (S.map fun p => p.2 * dot θ p.1).map (fun x => -x), x ≤ 0 := by
      intro x hx
      obtain ⟨y, hy, rfl⟩ := List.mem_map.mp hx
      obtain ⟨p, hp, rfl⟩ := List.mem_map.mp hy
      have hle : 0 ≤ dot θ p.1 := by
        apply Classical.byContradiction; intro h'; exact hno ⟨p, hp, by omega⟩
      have := Int.mul_le_mul_of_nonneg_left hle (Int.le_of_lt (hS p hp).2)
      simp at this; omega
    have hlt : ∃ x ∈ (S.map fun p => p.2 * dot θ p.1).map (fun x => -x), x < 0 := by
      refine ⟨-(p0.2 * dot θ p0.1), List.mem_map.mpr ⟨_, List.mem_map.mpr ⟨p0, hp0, rfl⟩, rfl⟩, ?_⟩
      have hl : 0 < dot θ p0.1 := by
        apply Classical.byContradiction; intro h'; exact hno ⟨p0, hp0, by omega⟩
      have := Int.mul_lt_mul_of_pos_left hl (hS p0 hp0).2
      simp at this; omega
    have := sum_neg_of_nonpos _ hall hlt
    omega
  obtain ⟨ep, hep, hepos⟩ := hpos
  obtain ⟨en, hen, henng⟩ := hneg
  have hep' : ep.1 ∈ sing.filter fun v => decide (0 < dot θ v) :=
    List.mem_filter.mpr ⟨(hS ep hep).1, by simpa using hepos⟩
  have hen' : en.1 ∈ sing.filter fun v => decide (dot θ v < 0) :=
    List.mem_filter.mpr ⟨(hS en hen).1, by simpa using henng⟩
  obtain ⟨q, hq, hin⟩ := pairCheck_sound _ _ _ _ certs hc ep.1 hep' en.1 hen'
  refine ⟨q, hq, inL_mono ?_ hin⟩
  intro g hg
  apply InL.gen
  rcases List.mem_append.mp hg with hg | hg
  · exact List.mem_append_left _ hg
  · apply List.mem_append_right
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hg
    rcases hg with rfl | rfl
    · exact List.mem_map.mpr ⟨ep, hep, rfl⟩
    · exact List.mem_map.mpr ⟨en, hen, rfl⟩


/-! ## 10. Model data (frozen candidate list, candidates.py) -/

def m1 : List V4 := [⟨1, -3, 0, 2⟩, ⟨0, 1, 0, -1⟩, ⟨0, 1, 0, -1⟩, ⟨0, 0, -1, 1⟩, ⟨-1, 1, 1, -1⟩]
def m2 : List V4 := [⟨1, -1, -1, 1⟩, ⟨1, -2, 0, 1⟩, ⟨0, 0, -1, 1⟩, ⟨-1, 2, 2, -3⟩, ⟨-1, 1, 0, 0⟩]
def m3 : List V4 := [⟨1, -1, -1, 1⟩, ⟨1, -1, -1, 1⟩, ⟨0, 1, 2, -3⟩, ⟨-1, 1, -1, 1⟩, ⟨-1, 0, 1, 0⟩]
def m4 : List V4 := [⟨1, 0, -2, -1⟩, ⟨1, -2, 1, 2⟩, ⟨0, 0, 1, -1⟩, ⟨-1, 1, 0, 0⟩, ⟨-1, 1, 0, 0⟩]
def m5 : List V4 := [⟨1, 0, -2, -1⟩, ⟨1, -2, 2, 1⟩, ⟨0, 0, 1, -1⟩, ⟨-1, 1, 0, 0⟩, ⟨-1, 1, -1, 1⟩]
def m6 : List V4 := [⟨1, 0, -2, 1⟩, ⟨1, -2, 0, 1⟩, ⟨0, 1, 1, -2⟩, ⟨-1, 1, 1, -1⟩, ⟨-1, 0, 0, 1⟩]
def m7 : List V4 := [⟨1, 0, -2, 1⟩, ⟨1, -2, 1, 0⟩, ⟨0, 1, 1, -2⟩, ⟨-1, 1, 0, 0⟩, ⟨-1, 0, 0, 1⟩]
def m8 : List V4 := [⟨1, 0, -1, 0⟩, ⟨1, -3, 2, 0⟩, ⟨0, 1, 0, -1⟩, ⟨0, 1, 0, -1⟩, ⟨-2, 1, -1, 2⟩]
def m9 : List V4 := [⟨1, 0, -3, 0⟩, ⟨1, -2, 3, 0⟩, ⟨0, 0, 1, -1⟩, ⟨0, 0, 1, -1⟩, ⟨-2, 2, -2, 2⟩]
def m10 : List V4 := [⟨1, 0, -1, 0⟩, ⟨1, -1, 2, -2⟩, ⟨1, -2, 1, 0⟩, ⟨0, 1, -1, 0⟩, ⟨-3, 2, -1, 2⟩]
def bcl : List V4 := [⟨-1, 0, 0, 1⟩, ⟨-1, -3, 2, 2⟩, ⟨0, 1, -1, 0⟩, ⟨1, 1, 0, -2⟩, ⟨1, 1, -1, -1⟩]

/-! ## 11. c1 = 0, D4 equivariance, index -12 and the anomaly bound for every model -/

theorem topo_m1 : v4sum m1 = V4.zero ∧ m1.all inD4 = true ∧ indexV m1 = -12 ∧
    evenQuad m1 = true ∧ c2V m1 = ⟨20, 0, 20, 8⟩ ∧ anomalyOK m1 = true := by decide +kernel
theorem topo_m2 : v4sum m2 = V4.zero ∧ m2.all inD4 = true ∧ indexV m2 = -12 ∧
    evenQuad m2 = true ∧ c2V m2 = ⟨24, 12, 20, 8⟩ ∧ anomalyOK m2 = true := by decide +kernel
theorem topo_m3 : v4sum m3 = V4.zero ∧ m3.all inD4 = true ∧ indexV m3 = -12 ∧
    evenQuad m3 = true ∧ c2V m3 = ⟨20, 20, 12, 4⟩ ∧ anomalyOK m3 = true := by decide +kernel
theorem topo_m4 : v4sum m4 = V4.zero ∧ m4.all inD4 = true ∧ indexV m4 = -12 ∧
    evenQuad m4 = true ∧ c2V m4 = ⟨6, -6, 14, 14⟩ ∧ anomalyOK m4 = true := by decide +kernel
theorem topo_m5 : v4sum m5 = V4.zero ∧ m5.all inD4 = true ∧ indexV m5 = -12 ∧
    evenQuad m5 = true ∧ c2V m5 = ⟨8, -4, 12, 16⟩ ∧ anomalyOK m5 = true := by decide +kernel
theorem topo_m6 : v4sum m6 = V4.zero ∧ m6.all inD4 = true ∧ indexV m6 = -12 ∧
    evenQuad m6 = true ∧ c2V m6 = ⟨16, 12, 12, 8⟩ ∧ anomalyOK m6 = true := by decide +kernel
theorem topo_m7 : v4sum m7 = V4.zero ∧ m7.all inD4 = true ∧ indexV m7 = -12 ∧
    evenQuad m7 = true ∧ c2V m7 = ⟨14, 10, 10, 10⟩ ∧ anomalyOK m7 = true := by decide +kernel
theorem topo_m8 : v4sum m8 = V4.zero ∧ m8.all inD4 = true ∧ indexV m8 = -12 ∧
    evenQuad m8 = true ∧ c2V m8 = ⟨18, 6, 18, 18⟩ ∧ anomalyOK m8 = true := by decide +kernel
theorem topo_m9 : v4sum m9 = V4.zero ∧ m9.all inD4 = true ∧ indexV m9 = -12 ∧
    evenQuad m9 = true ∧ c2V m9 = ⟨24, 12, 12, 24⟩ ∧ anomalyOK m9 = true := by decide +kernel
theorem topo_m10 : v4sum m10 = V4.zero ∧ m10.all inD4 = true ∧ indexV m10 = -12 ∧
    evenQuad m10 = true ∧ c2V m10 = ⟨14, 18, 22, 22⟩ ∧ anomalyOK m10 = true := by decide +kernel
theorem topo_bcl : v4sum bcl = V4.zero ∧ bcl.all inD4 = true ∧ indexV bcl = -12 ∧
    evenQuad bcl = true ∧ c2V bcl = ⟨24, 8, 20, 12⟩ ∧ anomalyOK bcl = true := by decide +kernel

/-! ## 12. Poly-stability: exact zero slopes at an interior Kahler point -/

theorem poly_m1 : slopes m1 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_m2 : slopes m2 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_m3 : slopes m3 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_m6 : slopes m6 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_m7 : slopes m7 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_m8 : slopes m8 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_m10 : slopes m10 ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
theorem poly_bcl : slopes bcl ⟨1, 1, 1, 1⟩ = [0, 0, 0, 0, 0] := by decide +kernel
/-- No positive integer (hence, by `kap_homog`, no positive rational) Kahler point
zeroes every slope of m4: the slope conditions force kappa ~ (3,3,1,1) and (c - 2a)^2 = 7 a^2. -/
theorem m4_no_rational_point (t : V4) (ha : 0 < t.a) (hb : 0 < t.b) (hc : 0 < t.c) (hd : 0 < t.d)
    (h : slopes m4 t = [0, 0, 0, 0, 0]) : False := by
  simp only [slopes, m4, List.map, List.cons.injEq, slope, dotK] at h
  obtain ⟨h1, h2, h3, h4, h5, -⟩ := h
  exact no_point_3311 t ha hb hc hd (by omega) (by omega) (by omega)
/-- The algebraic interior point t = (1, 1, 2 + sqrt 7, 2 + sqrt 7) zeroes every slope of m4 exactly. -/
theorem m4_algebraic_point : m4.map (fun k => slope7 k tAlg) = [⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩] := by
  decide +kernel
/-- No positive integer (hence, by `kap_homog`, no positive rational) Kahler point
zeroes every slope of m5: the slope conditions force kappa ~ (3,3,1,1) and (c - 2a)^2 = 7 a^2. -/
theorem m5_no_rational_point (t : V4) (ha : 0 < t.a) (hb : 0 < t.b) (hc : 0 < t.c) (hd : 0 < t.d)
    (h : slopes m5 t = [0, 0, 0, 0, 0]) : False := by
  simp only [slopes, m5, List.map, List.cons.injEq, slope, dotK] at h
  obtain ⟨h1, h2, h3, h4, h5, -⟩ := h
  exact no_point_3311 t ha hb hc hd (by omega) (by omega) (by omega)
/-- The algebraic interior point t = (1, 1, 2 + sqrt 7, 2 + sqrt 7) zeroes every slope of m5 exactly. -/
theorem m5_algebraic_point : m5.map (fun k => slope7 k tAlg) = [⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩] := by
  decide +kernel
/-- No positive integer (hence, by `kap_homog`, no positive rational) Kahler point
zeroes every slope of m9: the slope conditions force kappa ~ (3,3,1,1) and (c - 2a)^2 = 7 a^2. -/
theorem m9_no_rational_point (t : V4) (ha : 0 < t.a) (hb : 0 < t.b) (hc : 0 < t.c) (hd : 0 < t.d)
    (h : slopes m9 t = [0, 0, 0, 0, 0]) : False := by
  simp only [slopes, m9, List.map, List.cons.injEq, slope, dotK] at h
  obtain ⟨h1, h2, h3, h4, h5, -⟩ := h
  exact no_point_3311 t ha hb hc hd (by omega) (by omega) (by omega)
/-- The algebraic interior point t = (1, 1, 2 + sqrt 7, 2 + sqrt 7) zeroes every slope of m9 exactly. -/
theorem m9_algebraic_point : m9.map (fun k => slope7 k tAlg) = [⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩] := by
  decide +kernel

/-! ## 13. Equivariant cohomology table (results/cohomology_exact.json) -/

def tab : List (V4 × List (List Nat)) :=
  [(⟨-1, -1, -1, 3⟩, [[0, 0, 4, 0], [0, 0, 4, 0], [0, 0, 4, 0], [0, 0, 4, 0]]), (⟨-1, -1, 0, 2⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]),
   (⟨-1, -1, 1, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, -1, 2, 0⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]),
   (⟨-1, -2, 1, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, -2, 2, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, -3, 2, 2⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]), (⟨-1, -4, 3, 2⟩, [[0, 5, 0, 0], [0, 5, 0, 0], [0, 5, 0, 0], [0, 5, 0, 0]]),
   (⟨-1, 0, -1, 2⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨-1, 0, -3, 4⟩, [[0, 0, 6, 0], [0, 0, 6, 0], [0, 0, 6, 0], [0, 0, 6, 0]]),
   (⟨-1, 0, 0, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 0, 1, 0⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 0, 1, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 0, 2, -1⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]),
   (⟨-1, 0, 2, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 0, 3, 0⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]),
   (⟨-1, 0, 4, -1⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨-1, 1, -1, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 1, -2, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 1, 0, 0⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 1, 1, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 1, 2, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 1, 3, -3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 2, -1, -2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨-1, 2, -1, 0⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨-1, 2, -2, -1⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨-1, 2, -2, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-1, 2, -3, 0⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]),
   (⟨-1, 2, -3, 2⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]), (⟨-1, 2, -4, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 2, -5, 2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨-1, 2, 0, -1⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]),
   (⟨-1, 2, 0, -3⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]), (⟨-1, 2, 1, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 2, 2, -3⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]), (⟨-1, 2, 3, -4⟩, [[0, 5, 0, 0], [0, 5, 0, 0], [0, 5, 0, 0], [0, 5, 0, 0]]),
   (⟨-1, 3, -1, -1⟩, [[0, 0, 4, 0], [0, 0, 4, 0], [0, 0, 4, 0], [0, 0, 4, 0]]), (⟨-1, 3, -2, 0⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨-1, 3, 0, -2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨-1, 3, 1, -3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-1, 4, -2, -1⟩, [[0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0]]), (⟨-1, 4, 0, -3⟩, [[0, 0, 6, 0], [0, 0, 6, 0], [0, 0, 6, 0], [0, 0, 6, 0]]),
   (⟨-2, -1, 0, 3⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨-2, -1, 1, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, -2, 1, 3⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]), (⟨-2, -3, 2, 3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, -4, 2, 4⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-2, -4, 3, 3⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨-2, 0, -1, 3⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨-2, 0, 0, 2⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨-2, 0, 2, 0⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]), (⟨-2, 1, -1, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, 1, 0, 1⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨-2, 1, 1, 0⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]),
   (⟨-2, 1, 1, 2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨-2, 1, 2, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, 1, 2, 1⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨-2, 1, 3, -2⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]),
   (⟨-2, 2, -1, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-2, 2, -2, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, 2, -3, 3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-2, 2, 0, 0⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨-2, 2, 1, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-2, 2, 2, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, 3, -1, -2⟩, [[0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0]]), (⟨-2, 3, -1, 0⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨-2, 3, -2, -1⟩, [[0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0]]), (⟨-2, 3, -3, 0⟩, [[0, 0, 8, 0], [0, 0, 8, 0], [0, 0, 8, 0], [0, 0, 8, 0]]),
   (⟨-2, 3, -3, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-2, 3, 0, -1⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨-2, 3, 1, -2⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]), (⟨-2, 3, 2, -3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨-2, 3, 3, -4⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨-2, 4, 1, -3⟩, [[0, 0, 5, 0], [0, 0, 5, 0], [0, 0, 5, 0], [0, 0, 5, 0]]),
   (⟨-2, 4, 2, -4⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-3, 1, 0, 2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨-3, 2, -1, 2⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]), (⟨-3, 2, 1, 2⟩, [[0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0]]),
   (⟨-3, 3, -2, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-3, 4, -3, 2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨-3, 4, -5, 2⟩, [[0, 0, 12, 0], [0, 0, 12, 0], [0, 0, 12, 0], [0, 0, 12, 0]]), (⟨-4, 2, 0, 2⟩, [[0, 8, 0, 0], [0, 8, 0, 0], [0, 8, 0, 0], [0, 8, 0, 0]]),
   (⟨-4, 3, -3, 4⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨-4, 4, -2, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨0, -1, -1, 2⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨0, -1, -2, 3⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨0, -1, 0, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨0, -1, 1, 0⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨0, -1, 1, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨0, -1, 2, -1⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]),
   (⟨0, -1, 2, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨0, -1, 3, -2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨0, -1, 3, 0⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨0, -2, 0, 2⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨0, -2, 1, 1⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨0, -2, 2, 0⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨0, -2, 3, -1⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨0, -2, 3, 3⟩, [[0, 7, 0, 0], [0, 7, 0, 0], [0, 7, 0, 0], [0, 7, 0, 0]]),
   (⟨0, -2, 4, 2⟩, [[0, 6, 0, 0], [0, 6, 0, 0], [0, 6, 0, 0], [0, 6, 0, 0]]), (⟨0, -2, 6, 0⟩, [[0, 1, 3, 0], [0, 2, 4, 0], [0, 2, 4, 0], [0, 2, 4, 0]]),
   (⟨0, -3, 2, 1⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨0, -3, 3, 0⟩, [[0, 2, 2, 0], [0, 2, 2, 0], [0, 2, 2, 0], [0, 2, 2, 0]]),
   (⟨0, 0, -1, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨0, 0, -2, 2⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨0, 0, 0, 0⟩, [[1, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨0, 0, 1, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨0, 0, 2, -2⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]), (⟨0, 1, -1, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨0, 1, -1, 0⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨0, 1, -2, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨0, 1, -2, 1⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨0, 1, -3, 0⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]),
   (⟨0, 1, -3, 2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨0, 1, 0, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨0, 1, 1, -2⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨0, 1, 2, -3⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨0, 2, -1, -1⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨0, 2, -2, 0⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨0, 2, -3, -3⟩, [[0, 0, 7, 0], [0, 0, 7, 0], [0, 0, 7, 0], [0, 0, 7, 0]]), (⟨0, 2, -3, 1⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨0, 2, -4, -2⟩, [[0, 0, 6, 0], [0, 0, 6, 0], [0, 0, 6, 0], [0, 0, 6, 0]]), (⟨0, 2, -6, 0⟩, [[0, 3, 1, 0], [0, 4, 2, 0], [0, 4, 2, 0], [0, 4, 2, 0]]),
   (⟨0, 2, 0, -2⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]), (⟨0, 3, -2, -1⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨0, 3, -3, 0⟩, [[0, 2, 2, 0], [0, 2, 2, 0], [0, 2, 2, 0], [0, 2, 2, 0]]), (⟨1, -1, -1, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, -1, -2, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, -1, -3, 3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, -1, 0, 0⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, -1, 1, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, -1, 2, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, -2, -1, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, -2, -2, 3⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]), (⟨1, -2, -3, 4⟩, [[0, 0, 5, 0], [0, 0, 5, 0], [0, 0, 5, 0], [0, 0, 5, 0]]),
   (⟨1, -2, 0, 1⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨1, -2, 0, 3⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]),
   (⟨1, -2, 1, 0⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨1, -2, 1, 2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨1, -2, 2, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, -2, 2, 1⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨1, -2, 3, -2⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]), (⟨1, -2, 3, 0⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]),
   (⟨1, -2, 4, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, -2, 5, -2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨1, -3, -1, 3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, -3, 0, 2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨1, -3, 1, 1⟩, [[0, 4, 0, 0], [0, 4, 0, 0], [0, 4, 0, 0], [0, 4, 0, 0]]), (⟨1, -3, 2, 0⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨1, -4, 0, 3⟩, [[0, 6, 0, 0], [0, 6, 0, 0], [0, 6, 0, 0], [0, 6, 0, 0]]), (⟨1, -4, 2, 1⟩, [[0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0]]),
   (⟨1, 0, -1, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, 0, -1, 0⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, 0, -2, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, 0, -2, 1⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]),
   (⟨1, 0, -3, 0⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨1, 0, -4, 1⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨1, 0, 0, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, 0, 1, -2⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]),
   (⟨1, 0, 3, -4⟩, [[0, 6, 0, 0], [0, 6, 0, 0], [0, 6, 0, 0], [0, 6, 0, 0]]), (⟨1, 1, -1, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, 1, -2, 0⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]), (⟨1, 1, 0, -2⟩, [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0]]),
   (⟨1, 1, 1, -3⟩, [[0, 4, 0, 0], [0, 4, 0, 0], [0, 4, 0, 0], [0, 4, 0, 0]]), (⟨1, 2, -1, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨1, 2, -2, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨1, 3, -2, -2⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]),
   (⟨1, 4, -3, -2⟩, [[0, 0, 5, 0], [0, 0, 5, 0], [0, 0, 5, 0], [0, 0, 5, 0]]), (⟨2, -1, -1, -2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨2, -1, -1, 0⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨2, -1, -2, -1⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨2, -1, -2, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨2, -1, -3, 2⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]),
   (⟨2, -1, 0, -1⟩, [[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 1, 0]]), (⟨2, -1, 1, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, -2, -1, 1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨2, -2, -2, 2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, -2, 0, 0⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]), (⟨2, -2, 1, -1⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, -2, 2, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨2, -2, 3, -3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, -3, -1, 2⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]), (⟨2, -3, -2, 3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, -3, -3, 4⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨2, -3, 0, 1⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨2, -3, 1, 0⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨2, -3, 1, 2⟩, [[0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0]]),
   (⟨2, -3, 2, 1⟩, [[0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0], [0, 9, 0, 0]]), (⟨2, -3, 3, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, -3, 3, 0⟩, [[0, 8, 0, 0], [0, 8, 0, 0], [0, 8, 0, 0], [0, 8, 0, 0]]), (⟨2, -4, -1, 3⟩, [[0, 5, 0, 0], [0, 5, 0, 0], [0, 5, 0, 0], [0, 5, 0, 0]]),
   (⟨2, -4, -2, 4⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨2, 0, -2, 0⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]),
   (⟨2, 0, 0, -2⟩, [[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 1, 1, 0]]), (⟨2, 0, 1, -3⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨2, 1, -1, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨2, 1, 0, -3⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]),
   (⟨2, 2, -1, -3⟩, [[0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0], [0, 2, 0, 0]]), (⟨2, 3, -2, -3⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨2, 4, -2, -4⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]), (⟨2, 4, -3, -3⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]),
   (⟨3, -1, 0, -2⟩, [[0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0], [0, 0, 3, 0]]), (⟨3, -2, -1, -2⟩, [[0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0], [0, 0, 9, 0]]),
   (⟨3, -2, 1, -2⟩, [[0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0], [0, 0, 2, 0]]), (⟨3, -3, 2, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨3, -4, 3, -2⟩, [[0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0], [0, 3, 0, 0]]), (⟨3, -4, 5, -2⟩, [[0, 12, 0, 0], [0, 12, 0, 0], [0, 12, 0, 0], [0, 12, 0, 0]]),
   (⟨4, -2, 0, -2⟩, [[0, 0, 8, 0], [0, 0, 8, 0], [0, 0, 8, 0], [0, 0, 8, 0]]), (⟨4, -3, 3, -4⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
   (⟨4, -4, 2, -2⟩, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])]
/-- Every row: four character blocks, each with Euler characteristic chi(O(k))/4 (free
action, holomorphic Lefschetz), hence total Euler characteristic chi(O(k)) = 2 e3 + 2 e1. -/
theorem tab_rows_ok : tab.all rowOK = true := by decide +kernel
theorem tab_covers_all_models : [m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, bcl].all (tabHas tab) = true := by decide +kernel

/-! ## 14. Downstairs spectra re-derived from the table, and the C2 matter rule -/

def F_bclpub : List Fld :=
  [⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 2⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 2⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 2⟩,
   ⟨0, 0, ⟨0, 0, 0, 1, 0⟩, 1⟩, ⟨0, 1, ⟨0, 0, 0, 1, 0⟩, 1⟩, ⟨0, 2, ⟨0, 0, 0, 1, 0⟩, 1⟩,
   ⟨2, 1, ⟨0, 1, 0, 1, 0⟩, 1⟩, ⟨3, 1, ⟨0, -1, 0, -1, 0⟩, 1⟩, ⟨2, 0, ⟨0, 1, 0, 0, 1⟩, 1⟩,
   ⟨2, 1, ⟨0, 1, 0, 0, 1⟩, 1⟩, ⟨2, 0, ⟨0, 0, 0, 1, 1⟩, 2⟩, ⟨2, 1, ⟨0, 0, 0, 1, 1⟩, 2⟩,
   ⟨4, 0, ⟨-1, 1, 0, 0, 0⟩, 3⟩, ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 5⟩, ⟨4, 0, ⟨0, 1, 0, 0, -1⟩, 3⟩,
   ⟨4, 0, ⟨-1, 0, 0, 1, 0⟩, 3⟩, ⟨4, 0, ⟨0, 0, -1, 1, 0⟩, 1⟩]
theorem proj_bclpub : fieldsOf tab bcl [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (0, 1) = F_bclpub ∧ c2Rule F_bclpub = true := by
  decide +kernel
def F_bclc0 : List Fld :=
  [⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 2⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 2⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 2⟩,
   ⟨0, 0, ⟨0, 0, 0, 1, 0⟩, 1⟩, ⟨0, 1, ⟨0, 0, 0, 1, 0⟩, 1⟩, ⟨0, 2, ⟨0, 0, 0, 1, 0⟩, 1⟩,
   ⟨2, 1, ⟨0, 1, 0, 1, 0⟩, 1⟩, ⟨3, 1, ⟨0, -1, 0, -1, 0⟩, 1⟩, ⟨2, 0, ⟨0, 1, 0, 0, 1⟩, 1⟩,
   ⟨2, 1, ⟨0, 1, 0, 0, 1⟩, 1⟩, ⟨2, 0, ⟨0, 0, 0, 1, 1⟩, 2⟩, ⟨2, 1, ⟨0, 0, 0, 1, 1⟩, 2⟩,
   ⟨4, 0, ⟨-1, 1, 0, 0, 0⟩, 3⟩, ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 5⟩, ⟨4, 0, ⟨0, 1, 0, 0, -1⟩, 3⟩,
   ⟨4, 0, ⟨-1, 0, 0, 1, 0⟩, 3⟩, ⟨4, 0, ⟨0, 0, -1, 1, 0⟩, 1⟩]
theorem proj_bclc0 : fieldsOf tab bcl [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_bclc0 ∧ c2Rule F_bclc0 = true := by
  decide +kernel
def F_m1c0 : List Fld :=
  [⟨0, 0, ⟨1, 0, 0, 0, 0⟩, 3⟩, ⟨0, 1, ⟨1, 0, 0, 0, 0⟩, 3⟩, ⟨0, 2, ⟨1, 0, 0, 0, 0⟩, 3⟩,
   ⟨2, 0, ⟨1, 1, 0, 0, 0⟩, 1⟩, ⟨2, 1, ⟨1, 1, 0, 0, 0⟩, 1⟩, ⟨2, 0, ⟨1, 0, 1, 0, 0⟩, 1⟩,
   ⟨2, 1, ⟨1, 0, 1, 0, 0⟩, 1⟩, ⟨2, 0, ⟨1, 0, 0, 0, 1⟩, 1⟩, ⟨2, 1, ⟨1, 0, 0, 0, 1⟩, 1⟩,
   ⟨2, 1, ⟨0, 1, 1, 0, 0⟩, 1⟩, ⟨3, 1, ⟨0, -1, -1, 0, 0⟩, 1⟩, ⟨4, 0, ⟨1, -1, 0, 0, 0⟩, 6⟩,
   ⟨4, 0, ⟨1, 0, -1, 0, 0⟩, 6⟩, ⟨4, 0, ⟨1, 0, 0, -1, 0⟩, 4⟩, ⟨4, 0, ⟨1, 0, 0, 0, -1⟩, 5⟩,
   ⟨4, 0, ⟨0, 1, 0, -1, 0⟩, 1⟩, ⟨4, 0, ⟨0, 0, 1, -1, 0⟩, 1⟩]
theorem proj_m1c0 : fieldsOf tab m1 [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_m1c0 ∧ c2Rule F_m1c0 = true := by
  decide +kernel
def F_m2c0 : List Fld :=
  [⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 1⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 1⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 1⟩,
   ⟨0, 0, ⟨0, 0, 0, 1, 0⟩, 2⟩, ⟨0, 1, ⟨0, 0, 0, 1, 0⟩, 2⟩, ⟨0, 2, ⟨0, 0, 0, 1, 0⟩, 2⟩,
   ⟨2, 0, ⟨1, 1, 0, 0, 0⟩, 2⟩, ⟨2, 1, ⟨1, 1, 0, 0, 0⟩, 2⟩, ⟨2, 0, ⟨1, 0, 0, 1, 0⟩, 1⟩,
   ⟨2, 1, ⟨1, 0, 0, 1, 0⟩, 1⟩, ⟨2, 1, ⟨0, 1, 0, 1, 0⟩, 1⟩, ⟨3, 1, ⟨0, -1, 0, -1, 0⟩, 1⟩,
   ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 1⟩, ⟨4, 0, ⟨0, 1, 0, 0, -1⟩, 3⟩, ⟨4, 0, ⟨-1, 0, 0, 1, 0⟩, 3⟩,
   ⟨4, 0, ⟨0, 0, -1, 1, 0⟩, 5⟩, ⟨4, 0, ⟨0, 0, 0, 1, -1⟩, 3⟩]
theorem proj_m2c0 : fieldsOf tab m2 [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_m2c0 ∧ c2Rule F_m2c0 = true := by
  decide +kernel
def F_m4c0 : List Fld :=
  [⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 3⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 3⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 3⟩,
   ⟨2, 0, ⟨0, 1, 1, 0, 0⟩, 3⟩, ⟨2, 1, ⟨0, 1, 1, 0, 0⟩, 3⟩, ⟨2, 1, ⟨0, 0, 0, 1, 1⟩, 1⟩,
   ⟨3, 1, ⟨0, 0, 0, -1, -1⟩, 1⟩, ⟨4, 0, ⟨1, 0, -1, 0, 0⟩, 1⟩, ⟨4, 0, ⟨-1, 1, 0, 0, 0⟩, 7⟩,
   ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 2⟩, ⟨4, 0, ⟨0, 1, 0, -1, 0⟩, 9⟩, ⟨4, 0, ⟨0, 1, 0, 0, -1⟩, 9⟩,
   ⟨4, 0, ⟨-1, 0, 0, 1, 0⟩, 3⟩, ⟨4, 0, ⟨-1, 0, 0, 0, 1⟩, 3⟩]
theorem proj_m4c0 : fieldsOf tab m4 [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_m4c0 ∧ c2Rule F_m4c0 = true := by
  decide +kernel
def F_m5c0 : List Fld :=
  [⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 3⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 3⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 3⟩,
   ⟨2, 1, ⟨1, 1, 0, 0, 0⟩, 1⟩, ⟨3, 1, ⟨-1, -1, 0, 0, 0⟩, 1⟩, ⟨2, 0, ⟨1, 0, 0, 0, 1⟩, 1⟩,
   ⟨2, 1, ⟨1, 0, 0, 0, 1⟩, 1⟩, ⟨2, 0, ⟨0, 1, 1, 0, 0⟩, 2⟩, ⟨2, 1, ⟨0, 1, 1, 0, 0⟩, 2⟩,
   ⟨4, 0, ⟨1, 0, -1, 0, 0⟩, 1⟩, ⟨4, 0, ⟨-1, 1, 0, 0, 0⟩, 6⟩, ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 3⟩,
   ⟨4, 0, ⟨0, 1, 0, -1, 0⟩, 9⟩, ⟨4, 0, ⟨0, 1, 0, 0, -1⟩, 8⟩, ⟨4, 0, ⟨-1, 0, 0, 1, 0⟩, 3⟩,
   ⟨4, 0, ⟨-1, 0, 0, 0, 1⟩, 3⟩]
theorem proj_m5c0 : fieldsOf tab m5 [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_m5c0 ∧ c2Rule F_m5c0 = true := by
  decide +kernel
def F_m7c0 : List Fld :=
  [⟨0, 0, ⟨1, 0, 0, 0, 0⟩, 1⟩, ⟨0, 1, ⟨1, 0, 0, 0, 0⟩, 1⟩, ⟨0, 2, ⟨1, 0, 0, 0, 0⟩, 1⟩,
   ⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 1⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 1⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 1⟩,
   ⟨0, 0, ⟨0, 0, 1, 0, 0⟩, 1⟩, ⟨0, 1, ⟨0, 0, 1, 0, 0⟩, 1⟩, ⟨0, 2, ⟨0, 0, 1, 0, 0⟩, 1⟩,
   ⟨2, 0, ⟨1, 0, 0, 1, 0⟩, 1⟩, ⟨2, 1, ⟨1, 0, 0, 1, 0⟩, 1⟩, ⟨2, 1, ⟨1, 0, 0, 0, 1⟩, 1⟩,
   ⟨3, 1, ⟨-1, 0, 0, 0, -1⟩, 1⟩, ⟨2, 0, ⟨0, 1, 0, 0, 1⟩, 1⟩, ⟨2, 1, ⟨0, 1, 0, 0, 1⟩, 1⟩,
   ⟨2, 0, ⟨0, 0, 0, 1, 1⟩, 1⟩, ⟨2, 1, ⟨0, 0, 0, 1, 1⟩, 1⟩, ⟨4, 0, ⟨1, -1, 0, 0, 0⟩, 3⟩,
   ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 3⟩, ⟨4, 0, ⟨0, 1, 0, -1, 0⟩, 3⟩, ⟨4, 0, ⟨0, 0, 1, -1, 0⟩, 1⟩,
   ⟨4, 0, ⟨0, 0, 1, 0, -1⟩, 4⟩]
theorem proj_m7c0 : fieldsOf tab m7 [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_m7c0 ∧ c2Rule F_m7c0 = true := by
  decide +kernel
def F_m8c0 : List Fld :=
  [⟨0, 0, ⟨0, 1, 0, 0, 0⟩, 3⟩, ⟨0, 1, ⟨0, 1, 0, 0, 0⟩, 3⟩, ⟨0, 2, ⟨0, 1, 0, 0, 0⟩, 3⟩,
   ⟨2, 0, ⟨1, 1, 0, 0, 0⟩, 3⟩, ⟨2, 1, ⟨1, 1, 0, 0, 0⟩, 3⟩, ⟨2, 1, ⟨0, 0, 1, 1, 0⟩, 1⟩,
   ⟨3, 1, ⟨0, 0, -1, -1, 0⟩, 1⟩, ⟨4, 0, ⟨1, -1, 0, 0, 0⟩, 2⟩, ⟨4, 0, ⟨-1, 1, 0, 0, 0⟩, 2⟩,
   ⟨4, 0, ⟨0, 1, -1, 0, 0⟩, 9⟩, ⟨4, 0, ⟨0, 1, 0, -1, 0⟩, 9⟩, ⟨4, 0, ⟨0, 1, 0, 0, -1⟩, 3⟩,
   ⟨4, 0, ⟨0, 0, 1, 0, -1⟩, 3⟩, ⟨4, 0, ⟨0, 0, 0, 1, -1⟩, 3⟩, ⟨4, 0, ⟨-1, 0, 0, 0, 1⟩, 3⟩]
theorem proj_m8c0 : fieldsOf tab m8 [(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)] (1, 0) = F_m8c0 ∧ c2Rule F_m8c0 = true := by
  decide +kernel

/-! ## 15. Operator verdicts from the EXACT lattice and the perturbative rule -/

def hdB : V5 := ⟨0, 1, 0, 1, 0⟩
def hd8 : V5 := ⟨0, 0, 1, 1, 0⟩
def vevsNA : List V5 := [⟨-1, 1, 0, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, ⟨0, 0, -1, 1, 0⟩]
def vevs8 : List V5 := [⟨0, 0, 1, 0, -1⟩, ⟨0, 0, 0, 1, -1⟩]
def vevsF : List V5 := [⟨-1, 1, 0, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, ⟨0, 1, -1, 0, 0⟩, ⟨0, 0, -1, 1, 0⟩]
def G_bcl0 : List V5 := gensOf bcl F_bclpub []
def G_bclNA : List V5 := gensOf bcl F_bclpub vevsNA
def G_bclF : List V5 := gensOf bcl F_bclpub vevsF
def G_m80 : List V5 := gensOf m8 F_m8c0 []
def G_m8tb : List V5 := gensOf m8 F_m8c0 vevs8
theorem gens_bcl0 : G_bcl0 = [⟨1, 1, 1, 1, 1⟩, ⟨-1, -1, 0, 1, 1⟩, ⟨0, -3, 1, 1, 1⟩, ⟨0, 2, -1, 0, -1⟩, ⟨1, 2, 0, -2, -1⟩, ⟨0, 0, 0, 0, 0⟩, ⟨0, 7, 0, 5, 3⟩] := by decide +kernel
theorem counts_bcl0 : (opQLd F_bclpub hdB).length = 8 ∧ (opLLe F_bclpub hdB).length = 4 ∧ (opUdd F_bclpub).length = 4 ∧ (opLHu F_bclpub hdB).length = 2 ∧ (opQQQL F_bclpub hdB).length = 6 ∧ (opUdue F_bclpub).length = 8 ∧ (opYu F_bclpub).length = 4 ∧ (opYd F_bclpub hdB).length = 4 ∧ (opMu F_bclpub hdB).length = 1 := by decide +kernel
theorem gens_bclNA : G_bclNA = [⟨1, 1, 1, 1, 1⟩, ⟨-1, -1, 0, 1, 1⟩, ⟨0, -3, 1, 1, 1⟩, ⟨0, 2, -1, 0, -1⟩, ⟨1, 2, 0, -2, -1⟩, ⟨0, 0, 0, 0, 0⟩, ⟨0, 7, 0, 5, 3⟩, ⟨-1, 1, 0, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, ⟨0, 0, -1, 1, 0⟩] := by decide +kernel
theorem counts_bclNA : (opQLd F_bclpub hdB).length = 8 ∧ (opLLe F_bclpub hdB).length = 4 ∧ (opUdd F_bclpub).length = 4 ∧ (opLHu F_bclpub hdB).length = 2 ∧ (opQQQL F_bclpub hdB).length = 6 ∧ (opUdue F_bclpub).length = 8 ∧ (opYu F_bclpub).length = 4 ∧ (opYd F_bclpub hdB).length = 4 ∧ (opMu F_bclpub hdB).length = 1 := by decide +kernel
theorem gens_bclF : G_bclF = [⟨1, 1, 1, 1, 1⟩, ⟨-1, -1, 0, 1, 1⟩, ⟨0, -3, 1, 1, 1⟩, ⟨0, 2, -1, 0, -1⟩, ⟨1, 2, 0, -2, -1⟩, ⟨0, 0, 0, 0, 0⟩, ⟨0, 7, 0, 5, 3⟩, ⟨-1, 1, 0, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, ⟨0, 1, -1, 0, 0⟩, ⟨0, 0, -1, 1, 0⟩] := by decide +kernel
theorem counts_bclF : (opQLd F_bclpub hdB).length = 8 ∧ (opLLe F_bclpub hdB).length = 4 ∧ (opUdd F_bclpub).length = 4 ∧ (opLHu F_bclpub hdB).length = 2 ∧ (opQQQL F_bclpub hdB).length = 6 ∧ (opUdue F_bclpub).length = 8 ∧ (opYu F_bclpub).length = 4 ∧ (opYd F_bclpub hdB).length = 4 ∧ (opMu F_bclpub hdB).length = 1 := by decide +kernel
theorem gens_m80 : G_m80 = [⟨1, 1, 1, 1, 1⟩, ⟨1, 1, 0, 0, -2⟩, ⟨0, -3, 1, 1, 1⟩, ⟨-1, 2, 0, 0, -1⟩, ⟨0, 0, -1, -1, 2⟩, ⟨0, 0, 0, 0, 0⟩, ⟨3, 12, 0, 0, 0⟩] := by decide +kernel
theorem counts_m80 : (opQLd F_m8c0 hd8).length = 1 ∧ (opLLe F_m8c0 hd8).length = 1 ∧ (opUdd F_m8c0).length = 1 ∧ (opLHu F_m8c0 hd8).length = 1 ∧ (opQQQL F_m8c0 hd8).length = 1 ∧ (opUdue F_m8c0).length = 1 ∧ (opYu F_m8c0).length = 1 ∧ (opYd F_m8c0 hd8).length = 1 ∧ (opMu F_m8c0 hd8).length = 1 := by decide +kernel
theorem gens_m8tb : G_m8tb = [⟨1, 1, 1, 1, 1⟩, ⟨1, 1, 0, 0, -2⟩, ⟨0, -3, 1, 1, 1⟩, ⟨-1, 2, 0, 0, -1⟩, ⟨0, 0, -1, -1, 2⟩, ⟨0, 0, 0, 0, 0⟩, ⟨3, 12, 0, 0, 0⟩, ⟨0, 0, 1, 0, -1⟩, ⟨0, 0, 0, 1, -1⟩] := by decide +kernel
theorem counts_m8tb : (opQLd F_m8c0 hd8).length = 1 ∧ (opLLe F_m8c0 hd8).length = 1 ∧ (opUdd F_m8c0).length = 1 ∧ (opLHu F_m8c0 hd8).length = 1 ∧ (opQQQL F_m8c0 hd8).length = 1 ∧ (opUdue F_m8c0).length = 1 ∧ (opYu F_m8c0).length = 1 ∧ (opYd F_m8c0 hd8).length = 1 ∧ (opMu F_m8c0 hd8).length = 1 := by decide +kernel
def cF_bcl0_QLd : List (Int × V5) := [(10, ⟨4, -1, -6, -1, 4⟩)]
def cF_bcl0_LLe : List (Int × V5) := [(10, ⟨4, -1, -6, -1, 4⟩)]
def cF_bcl0_udd : List (Int × V5) := [(10, ⟨4, -1, -6, -1, 4⟩)]
theorem chk_forbid_bcl0 : forbidAll G_bcl0 (opQLd F_bclpub hdB) cF_bcl0_QLd = true ∧ forbidAll G_bcl0 (opLLe F_bclpub hdB) cF_bcl0_LLe = true ∧ forbidAll G_bcl0 (opUdd F_bclpub) cF_bcl0_udd = true := by decide +kernel
theorem forbidden_bcl0 :
    (∀ q ∈ opQLd F_bclpub hdB, ¬ InL G_bcl0 q) ∧ (∀ q ∈ opLLe F_bclpub hdB, ¬ InL G_bcl0 q) ∧ (∀ q ∈ opUdd F_bclpub, ¬ InL G_bcl0 q) :=
  ⟨forbidAll_sound _ _ _ chk_forbid_bcl0.1, forbidAll_sound _ _ _ chk_forbid_bcl0.2.1, forbidAll_sound _ _ _ chk_forbid_bcl0.2.2⟩
def cF_m80_QLd : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m80_LLe : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m80_udd : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m80_Yu : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m80_Yd : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
theorem chk_forbid_m80 : forbidAll G_m80 (opQLd F_m8c0 hd8) cF_m80_QLd = true ∧ forbidAll G_m80 (opLLe F_m8c0 hd8) cF_m80_LLe = true ∧ forbidAll G_m80 (opUdd F_m8c0) cF_m80_udd = true ∧ forbidAll G_m80 (opYu F_m8c0) cF_m80_Yu = true ∧ forbidAll G_m80 (opYd F_m8c0 hd8) cF_m80_Yd = true := by decide +kernel
theorem forbidden_m80 :
    (∀ q ∈ opQLd F_m8c0 hd8, ¬ InL G_m80 q) ∧ (∀ q ∈ opLLe F_m8c0 hd8, ¬ InL G_m80 q) ∧ (∀ q ∈ opUdd F_m8c0, ¬ InL G_m80 q) ∧ (∀ q ∈ opYu F_m8c0, ¬ InL G_m80 q) ∧ (∀ q ∈ opYd F_m8c0 hd8, ¬ InL G_m80 q) :=
  ⟨forbidAll_sound _ _ _ chk_forbid_m80.1, forbidAll_sound _ _ _ chk_forbid_m80.2.1, forbidAll_sound _ _ _ chk_forbid_m80.2.2.1, forbidAll_sound _ _ _ chk_forbid_m80.2.2.2.1, forbidAll_sound _ _ _ chk_forbid_m80.2.2.2.2⟩
def cF_m8tb_QLd : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m8tb_LLe : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m8tb_udd : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m8tb_Yu : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
def cF_m8tb_Yd : List (Int × V5) := [(3, ⟨-1, 1, 0, 0, 0⟩)]
theorem chk_forbid_m8tb : forbidAll G_m8tb (opQLd F_m8c0 hd8) cF_m8tb_QLd = true ∧ forbidAll G_m8tb (opLLe F_m8c0 hd8) cF_m8tb_LLe = true ∧ forbidAll G_m8tb (opUdd F_m8c0) cF_m8tb_udd = true ∧ forbidAll G_m8tb (opYu F_m8c0) cF_m8tb_Yu = true ∧ forbidAll G_m8tb (opYd F_m8c0 hd8) cF_m8tb_Yd = true := by decide +kernel
theorem forbidden_m8tb :
    (∀ q ∈ opQLd F_m8c0 hd8, ¬ InL G_m8tb q) ∧ (∀ q ∈ opLLe F_m8c0 hd8, ¬ InL G_m8tb q) ∧ (∀ q ∈ opUdd F_m8c0, ¬ InL G_m8tb q) ∧ (∀ q ∈ opYu F_m8c0, ¬ InL G_m8tb q) ∧ (∀ q ∈ opYd F_m8c0 hd8, ¬ InL G_m8tb q) :=
  ⟨forbidAll_sound _ _ _ chk_forbid_m8tb.1, forbidAll_sound _ _ _ chk_forbid_m8tb.2.1, forbidAll_sound _ _ _ chk_forbid_m8tb.2.2.1, forbidAll_sound _ _ _ chk_forbid_m8tb.2.2.2.1, forbidAll_sound _ _ _ chk_forbid_m8tb.2.2.2.2⟩
def cA_bclNA_QLd : List (List Int) := [[1, 0, -5, -4, -2, 0, 0, -1, 0, 0], [1, 0, -4, -3, -2, 0, 0, -1, 0, 0],
   [1, 2, 0, 0, 1, 0, 0, 0, 0, 1], [1, 1, -1, 0, -1, 0, 0, -1, 0, 0]]
def cA_bclNA_LLe : List (List Int) := [[1, 2, 0, 0, 1, 0, 0, 0, 0, 1], [1, 1, -1, 0, -1, 0, 0, -1, 0, 0],
   [1, 0, -4, -3, -2, 0, 0, -1, 0, 0]]
def cA_bclNA_udd : List (List Int) := [[1, 2, 0, 0, 1, 0, 0, 0, 0, 1], [1, 0, -4, -3, -2, 0, 0, -1, 0, 0],
   [1, 1, -1, 0, -1, 0, 0, -1, 0, 0]]
def cA_bclNA_QQQL : List (List Int) := [[1, 0, -1, 0, -1, 0, 0, 0, 0, 0], [1, 0, 0, 1, -1, 0, 0, 0, 0, 0],
   [1, 0, -2, -1, -1, 0, 0, 0, 0, 0], [1, 0, -3, -2, -1, 0, 0, 0, 0, 0]]
def cA_bclNA_udue : List (List Int) := [[1, 0, -2, -1, -1, 0, 0, 0, 0, 0], [1, 0, -1, 0, -1, 0, 0, 0, 0, 0],
   [1, 0, 0, 1, -1, 0, 0, 0, 0, 0], [1, 0, -3, -2, -1, 0, 0, 0, 0, 0]]
def cP_bclNA_QLd : List V5 := [⟨-5, 10, -5, -5, 5⟩, ⟨-5, -5, -5, 10, 5⟩]
def cP_bclNA_LLe : List V5 := [⟨-5, 0, -5, 5, 5⟩]
def cP_bclNA_udd : List V5 := [⟨-5, 0, -5, 5, 5⟩]
def cP_bclNA_LHu : List V5 := [⟨-2, 3, -2, -2, 3⟩, ⟨-3, -3, 2, 2, 2⟩]
def cP_bclNA_QQQL : List V5 := [⟨-5, 5, -5, 5, 0⟩]
def cP_bclNA_udue : List V5 := [⟨-5, 10, -5, 0, 0⟩]
def cP_bclNA_Yd : List V5 := [⟨-5, 10, -5, 0, 0⟩]
theorem chk_allow_bclNA : allowAll G_bclNA (opQLd F_bclpub hdB) cA_bclNA_QLd = true ∧
    allowAll G_bclNA (opLLe F_bclpub hdB) cA_bclNA_LLe = true ∧
    allowAll G_bclNA (opUdd F_bclpub) cA_bclNA_udd = true ∧
    allowAll G_bclNA (opQQQL F_bclpub hdB) cA_bclNA_QQQL = true ∧
    allowAll G_bclNA (opUdue F_bclpub) cA_bclNA_udue = true := by decide +kernel
theorem chk_pert_bclNA : pertForbidAll vevsNA (opQLd F_bclpub hdB) cP_bclNA_QLd = true ∧
    pertForbidAll vevsNA (opLLe F_bclpub hdB) cP_bclNA_LLe = true ∧
    pertForbidAll vevsNA (opUdd F_bclpub) cP_bclNA_udd = true ∧
    pertForbidAll vevsNA (opLHu F_bclpub hdB) cP_bclNA_LHu = true ∧
    pertForbidAll vevsNA (opQQQL F_bclpub hdB) cP_bclNA_QQQL = true ∧
    pertForbidAll vevsNA (opUdue F_bclpub) cP_bclNA_udue = true ∧
    pertForbidAll vevsNA (opYd F_bclpub hdB) cP_bclNA_Yd = true := by decide +kernel
theorem allowed_exact_bclNA :
    (∀ q ∈ opQLd F_bclpub hdB, InL G_bclNA q) ∧ (∀ q ∈ opLLe F_bclpub hdB, InL G_bclNA q) ∧ (∀ q ∈ opUdd F_bclpub, InL G_bclNA q) ∧ (∀ q ∈ opQQQL F_bclpub hdB, InL G_bclNA q) ∧ (∀ q ∈ opUdue F_bclpub, InL G_bclNA q) :=
  ⟨allowAll_sound _ _ _ chk_allow_bclNA.1, allowAll_sound _ _ _ chk_allow_bclNA.2.1, allowAll_sound _ _ _ chk_allow_bclNA.2.2.1, allowAll_sound _ _ _ chk_allow_bclNA.2.2.2.1, allowAll_sound _ _ _ chk_allow_bclNA.2.2.2.2⟩
theorem pert_forbidden_bclNA :
    (∀ q ∈ opQLd F_bclpub hdB, ¬ PertAllowed vevsNA q) ∧ (∀ q ∈ opLLe F_bclpub hdB, ¬ PertAllowed vevsNA q) ∧ (∀ q ∈ opUdd F_bclpub, ¬ PertAllowed vevsNA q) ∧ (∀ q ∈ opLHu F_bclpub hdB, ¬ PertAllowed vevsNA q) ∧ (∀ q ∈ opQQQL F_bclpub hdB, ¬ PertAllowed vevsNA q) ∧ (∀ q ∈ opUdue F_bclpub, ¬ PertAllowed vevsNA q) ∧ (∀ q ∈ opYd F_bclpub hdB, ¬ PertAllowed vevsNA q) :=
  ⟨pertForbidAll_sound _ _ _ chk_pert_bclNA.1, pertForbidAll_sound _ _ _ chk_pert_bclNA.2.1, pertForbidAll_sound _ _ _ chk_pert_bclNA.2.2.1, pertForbidAll_sound _ _ _ chk_pert_bclNA.2.2.2.1, pertForbidAll_sound _ _ _ chk_pert_bclNA.2.2.2.2.1, pertForbidAll_sound _ _ _ chk_pert_bclNA.2.2.2.2.2.1, pertForbidAll_sound _ _ _ chk_pert_bclNA.2.2.2.2.2.2⟩
def yuAllowedNA : List (V5 × (Int × List Nat)) := [(⟨0, 0, 0, 0, 0⟩, (0, [0, 0, 0])), (⟨0, 0, 0, 0, 0⟩, (0, [0, 0, 0]))]
def yuForbNA : List V5 := [⟨0, 1, 0, -1, 0⟩, ⟨0, -1, 0, 1, 0⟩]
def cP_bclNA_YuF : List V5 := [⟨-2, 3, -2, -2, 3⟩, ⟨-3, -3, 2, 2, 2⟩]
theorem chk_yu_bclNA : (opYu F_bclpub).all (fun q => (yuAllowedNA.map (·.1)).contains q || yuForbNA.contains q) = true ∧
    (yuAllowedNA.map (·.1)).all (fun q => (opYu F_bclpub).contains q) = true ∧
    yuAllowedNA.all (fun p => checkPertAllow vevsNA p.1 p.2) = true ∧
    pertForbidAll vevsNA yuForbNA cP_bclNA_YuF = true := by decide +kernel
theorem yu_split_bclNA : (∀ p ∈ yuAllowedNA, PertAllowed vevsNA p.1) ∧ (∀ q ∈ yuForbNA, ¬ PertAllowed vevsNA q) := by
  refine ⟨fun p hp => pertAllow_sound vevsNA p.1 p.2 ?_, pertForbidAll_sound _ _ _ chk_yu_bclNA.2.2.2⟩
  have h := chk_yu_bclNA.2.2.1
  simp only [List.all_eq_true] at h
  exact h p hp
def cA_bclF_QLd : List Int := [1, -1, 0, -2, 0, 0, 0, 2, 0, 3, 0]
def cA_bclF_LLe : List Int := [1, 2, 0, 0, 1, 0, 0, 0, 0, 0, 1]
def cA_bclF_udd : List Int := [1, 2, 0, 0, 1, 0, 0, 0, 0, 0, 1]
def cP_bclF_QLd : List V5 := [⟨-5, 10, -5, -5, 5⟩, ⟨-5, -5, -5, 10, 5⟩]
def cP_bclF_LLe : List V5 := [⟨-5, 0, -5, 5, 5⟩]
def cP_bclF_udd : List V5 := [⟨-5, 0, -5, 5, 5⟩]
def cP_bclF_QQQL : List V5 := [⟨-5, 5, -5, 5, 0⟩]
def cP_bclF_udue : List V5 := [⟨-5, 10, -5, 0, 0⟩]
theorem chk_bclF : allowSome G_bclF (opQLd F_bclpub hdB) cA_bclF_QLd = true ∧
    allowSome G_bclF (opLLe F_bclpub hdB) cA_bclF_LLe = true ∧
    allowSome G_bclF (opUdd F_bclpub) cA_bclF_udd = true ∧
    pertForbidAll vevsF (opQLd F_bclpub hdB) cP_bclF_QLd = true ∧
    pertForbidAll vevsF (opLLe F_bclpub hdB) cP_bclF_LLe = true ∧
    pertForbidAll vevsF (opUdd F_bclpub) cP_bclF_udd = true ∧
    pertForbidAll vevsF (opQQQL F_bclpub hdB) cP_bclF_QQQL = true ∧
    pertForbidAll vevsF (opUdue F_bclpub) cP_bclF_udue = true := by decide +kernel
/-- Frozen BCL-NA vacuum P_BCL: tier A STOP (a QLd, an LLe and a udd instance lie in the EXACT
lattice) while every dimension-4 and dimension-5 instance is perturbatively forbidden. -/
theorem tierA_stop_bclF : (∃ q ∈ opQLd F_bclpub hdB, InL G_bclF q) ∧ (∃ q ∈ opLLe F_bclpub hdB, InL G_bclF q) ∧
    (∃ q ∈ opUdd F_bclpub, InL G_bclF q) :=
  ⟨allowSome_sound _ _ _ chk_bclF.1, allowSome_sound _ _ _ chk_bclF.2.1, allowSome_sound _ _ _ chk_bclF.2.2.1⟩
theorem pert_forbidden_bclF : (∀ q ∈ opQLd F_bclpub hdB, ¬ PertAllowed vevsF q) ∧
    (∀ q ∈ opLLe F_bclpub hdB, ¬ PertAllowed vevsF q) ∧ (∀ q ∈ opUdd F_bclpub, ¬ PertAllowed vevsF q) ∧
    (∀ q ∈ opQQQL F_bclpub hdB, ¬ PertAllowed vevsF q) ∧ (∀ q ∈ opUdue F_bclpub, ¬ PertAllowed vevsF q) :=
  ⟨pertForbidAll_sound _ _ _ chk_bclF.2.2.2.1, pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.1,
   pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.2.1, pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.2.2.1,
   pertForbidAll_sound _ _ _ chk_bclF.2.2.2.2.2.2.2⟩
/-- D-flatness of P_BCL at the same point t' = (6,3,9,2): all four VEV squares positive. -/
theorem dflat_bclF : vsum ((([131, 61, 1, 191] : List Int).zip vevsF).map fun p => V5.smul p.1 p.2) =
    V5.neg (Kvec bcl (kap ⟨6, 3, 9, 2⟩)) ∧ vevsF.all (fun v => (singletCharges F_bclpub).contains v) = true := by
  decide +kernel

/-! ## 16. Order of the discrete remnant Z^5 / Lambda (Z5 for BCL-NA, Z15 for m8 theta-broken) -/

def B_bclNA : List V5 := [⟨1, 0, 0, 0, 4⟩, ⟨0, 1, 0, 0, 4⟩, ⟨0, 0, 1, 0, 4⟩, ⟨0, 0, 0, 1, 4⟩, ⟨0, 0, 0, 0, 5⟩]
def cS1_bclNA : List (List Int) := [[1, 1, 1, 1, -3], [-1, -1, 0, 1, 1],
   [0, -3, 1, 1, 1], [0, 2, -1, 0, -1],
   [1, 2, 0, -2, -1], [0, 0, 0, 0, 0],
   [0, 7, 0, 5, -9], [-1, 1, 0, 0, 0],
   [-1, 0, 0, 1, 0], [0, 0, -1, 1, 0]]
def cS2_bclNA : List (List Int) := [[1, 0, -9, -8, -4, 0, 0, -4, 0, 0], [1, 8, -1, 0, 4, 0, 0, -3, 0, 0],
   [1, 0, -7, -7, -3, 0, 0, -2, 0, 0], [1, 5, 0, -2, 4, 0, 0, 0, 0, 3],
   [1, 0, -11, -10, -5, 0, 0, -4, 0, 0]]
theorem chk_index_bclNA : spanCheck G_bclNA B_bclNA cS1_bclNA = true ∧
    spanCheck B_bclNA G_bclNA cS2_bclNA = true ∧ det5 B_bclNA = 5 := by decide +kernel
/-- Lambda = span(B) with |det B| = 5: the remnant Z^5/Lambda has order 5
(squarefree, hence cyclic). -/
theorem index_bclNA : (∀ g ∈ G_bclNA, InL B_bclNA g) ∧ (∀ b ∈ B_bclNA, InL G_bclNA b) ∧ det5 B_bclNA = 5 :=
  ⟨spanCheck_sound _ _ _ chk_index_bclNA.1, spanCheck_sound _ _ _ chk_index_bclNA.2.1, chk_index_bclNA.2.2⟩
def B_bclF : List V5 := [⟨1, 0, 0, 0, 4⟩, ⟨0, 1, 0, 0, 4⟩, ⟨0, 0, 1, 0, 4⟩, ⟨0, 0, 0, 1, 4⟩, ⟨0, 0, 0, 0, 5⟩]
def cS1_bclF : List (List Int) := [[1, 1, 1, 1, -3], [-1, -1, 0, 1, 1],
   [0, -3, 1, 1, 1], [0, 2, -1, 0, -1],
   [1, 2, 0, -2, -1], [0, 0, 0, 0, 0],
   [0, 7, 0, 5, -9], [-1, 1, 0, 0, 0],
   [-1, 0, 0, 1, 0], [0, 1, -1, 0, 0],
   [0, 0, -1, 1, 0]]
def cS2_bclF : List (List Int) := [[1, 1, 0, -3, 1, 0, 0, 0, 0, 4, 0], [1, -1, 0, -4, 0, 0, 0, 2, 0, 5, 0],
   [1, -1, 0, -4, 0, 0, 0, 2, 0, 4, 0], [1, 0, -1, -4, 0, 0, 0, 0, 1, 4, 0],
   [1, -1, 0, -5, 0, 0, 0, 2, 0, 6, 0]]
theorem chk_index_bclF : spanCheck G_bclF B_bclF cS1_bclF = true ∧
    spanCheck B_bclF G_bclF cS2_bclF = true ∧ det5 B_bclF = 5 := by decide +kernel
/-- Lambda = span(B) with |det B| = 5: the remnant Z^5/Lambda has order 5
(squarefree, hence cyclic). -/
theorem index_bclF : (∀ g ∈ G_bclF, InL B_bclF g) ∧ (∀ b ∈ B_bclF, InL G_bclF b) ∧ det5 B_bclF = 5 :=
  ⟨spanCheck_sound _ _ _ chk_index_bclF.1, spanCheck_sound _ _ _ chk_index_bclF.2.1, chk_index_bclF.2.2⟩
def B_m8tb : List V5 := [⟨1, 1, 0, 0, 3⟩, ⟨0, 3, 0, 0, 2⟩, ⟨0, 0, 1, 0, 4⟩, ⟨0, 0, 0, 1, 4⟩, ⟨0, 0, 0, 0, 5⟩]
def cS1_m8tb : List (List Int) := [[1, 0, 1, 1, -2], [1, 0, 0, 0, -1],
   [0, -1, 1, 1, -1], [-1, 1, 0, 0, 0],
   [0, 0, -1, -1, 2], [0, 0, 0, 0, 0],
   [3, 3, 0, 0, -3], [0, 0, 1, 0, -1],
   [0, 0, 0, 1, -1]]
def cS2_m8tb : List (List Int) := [[1, 0, 0, 0, 1, 0, 0, 0, 0], [1, -1, -1, 0, 0, 0, 0, 0, 0],
   [1, -1, 0, 0, 1, 0, 0, 1, 0], [1, -1, 0, 0, 0, 0, 0, -1, 0],
   [1, -1, 0, 0, 1, 0, 0, 0, 0]]
theorem chk_index_m8tb : spanCheck G_m8tb B_m8tb cS1_m8tb = true ∧
    spanCheck B_m8tb G_m8tb cS2_m8tb = true ∧ det5 B_m8tb = 15 := by decide +kernel
/-- Lambda = span(B) with |det B| = 15: the remnant Z^5/Lambda has order 15
(squarefree, hence cyclic). -/
theorem index_m8tb : (∀ g ∈ G_m8tb, InL B_m8tb g) ∧ (∀ b ∈ B_m8tb, InL G_m8tb b) ∧ det5 B_m8tb = 15 :=
  ⟨spanCheck_sound _ _ _ chk_index_m8tb.1, spanCheck_sound _ _ _ chk_index_m8tb.2.1, chk_index_m8tb.2.2⟩

/-! ## 17. BCL-NA: U_X(1), B - L, matter parity and the D-flat point -/

theorem ux_bclNA : (instRows bcl).map (dot qX) = [5, 5, -5, -5, 0] ∧ dot qX (anomA F_bclpub) = 0 ∧
    vevsNA.map (dot qX) = [0, 0, 0] ∧ vevsNA.all (fun v => (singletCharges F_bclpub).contains v) = true ∧
    anom6 F_bclpub chX = [0, 0, 0, 0, 0, 0] ∧ anom6 F_bclpub chBL = [0, 0, 0, 0, 0, 0] ∧ nuC F_bclpub = 3 := by
  decide +kernel
def roleY : Nat → Int
  | 0 => 1 | 1 => -4 | 2 => 6 | 3 => 2 | 4 => -3 | 5 => 3 | 6 => -3 | _ => 0
/-- Frozen matter parities: Q, u, e, d, L odd; H_u, H_d and VEV'd singlets even. -/
def roleP (r : Nat) : Int := if r ≤ 4 then 1 else 0
def roleIn (fs : List Fld) (hd : V5) (vevs : List V5) (r : Nat) (q : V5) : Bool :=
  match r with
  | 0 => (ch (secQ fs)).contains q | 1 => (ch (secU fs)).contains q | 2 => (ch (secE fs)).contains q
  | 3 => (ch (secD fs)).contains q | 4 => (ch (secL fs hd)).contains q | 5 => (ch (secHu fs)).contains q
  | 6 => q == hd | _ => vevs.contains q
def mpWitnessOK (gens : List V5) (fs : List Fld) (hd : V5) (vevs : List V5) (w : List (Nat × V5 × Int))
    (cs : List Int) : Bool :=
  w.all (fun e => roleIn fs hd vevs e.1 e.2.1) &&
  lin cs gens == vsum (w.map fun e => V5.smul e.2.2 e.2.1) &&
  sumL (w.map fun e => e.2.2 * roleY e.1) == 0 &&
  sumL (w.map fun e => e.2.2 * roleP e.1) % 2 == 1
def mpW_bclNA : List (Nat × V5 × Int) := [(1, ⟨0, 1, 0, 0, 0⟩, -3), (0, ⟨0, 0, 0, 1, 0⟩, 4), (2, ⟨0, 0, 0, 1, 0⟩, -4), (3, ⟨0, 1, 0, 0, 1⟩, 4), (7, ⟨-1, 1, 0, 0, 0⟩, -1)]
def mpC_bclNA : List Int := [1, 0, -9, -8, -4, 0, 0, -4, 0, 0]
/-- A hypercharge-neutral monomial of SM fields and VEV'd singlets that lies in the EXACT lattice
but is odd under the frozen matter parity: matter parity is not an exact remnant of BCL-NA. -/
theorem matter_parity_broken_bclNA : mpWitnessOK G_bclNA F_bclpub hdB vevsNA mpW_bclNA mpC_bclNA = true := by
  decide +kernel
/-- t' = 3 (2, 1, 3, 2/3): slopes, positive VEV squares solving mu = - sum c q, and BCL cone (4.15). -/
theorem dflat_bclNA : slopes bcl ⟨6, 3, 9, 2⟩ = [192, -132, 192, -252, 0] ∧
    vsum ((([132, 60, 192] : List Int).zip vevsNA).map fun p => V5.smul p.1 p.2) = V5.neg ⟨192, -132, 192, -252, 0⟩ ∧
    dotK ⟨1, 1, -1, -1⟩ (kap ⟨6, 3, 9, 2⟩) = 0 ∧ 0 < dotK ⟨-1, 1, 0, 0⟩ (kap ⟨6, 3, 9, 2⟩) ∧
    0 < dotK ⟨1, 1, -2, 0⟩ (kap ⟨6, 3, 9, 2⟩) := by decide +kernel

/-! ## 18. BCL-V0: every D-flat theta-breaking vacuum allows QLd, LLe and udd exactly -/

def thetaB : V5 := ⟨4, -1, -6, -1, 4⟩
theorem thetaB_massless : G_bcl0.all (fun g => dot thetaB g == 0) = true := by decide +kernel
theorem thetaB_K (s : V4) : dot thetaB (Kvec bcl s) = 0 := by
  simp [dot, thetaB, Kvec, bcl, dotK]
  omega
def cPair_QLd : List (V5 × V5 × List Int) :=
  [(⟨0, 1, -1, 0, 0⟩, ⟨-1, 1, 0, 0, 0⟩, [1, 1, -2, -2, 0, 0, 0, 1, 0]),
   (⟨0, 1, -1, 0, 0⟩, ⟨0, 1, 0, 0, -1⟩, [1, 1, -2, -2, 0, 0, 0, 1, 0]),
   (⟨0, 1, -1, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, [1, 1, -2, -2, 0, 0, 0, 1, 0]),
   (⟨0, 0, -1, 1, 0⟩, ⟨-1, 1, 0, 0, 0⟩, [1, 0, -4, -4, -1, 0, 0, 1, 0]),
   (⟨0, 0, -1, 1, 0⟩, ⟨0, 1, 0, 0, -1⟩, [1, 3, 0, 1, 2, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨-1, 0, 0, 1, 0⟩, [1, 0, -4, -4, -1, 0, 0, 1, 0])]
theorem chk_pairs_QLd : pairCheck G_bcl0 (opQLd F_bclpub hdB)
    ((singletCharges F_bclpub).filter fun v => decide (0 < dot thetaB v))
    ((singletCharges F_bclpub).filter fun v => decide (dot thetaB v < 0)) cPair_QLd = true := by decide +kernel
/-- Any VEV set S of downstairs singlets (positive weights c) solving the D-terms sum c q = -K s for
some s and breaking theta allows a QLd instance in the EXACT lattice of the vacuum. -/
theorem theta_broken_QLd (S : List (V5 × Int)) (s : V4)
    (hS : ∀ p ∈ S, p.1 ∈ singletCharges F_bclpub ∧ 0 < p.2)
    (hD : vsum (S.map fun p => V5.smul p.2 p.1) = V5.neg (Kvec bcl s))
    (hb : ∃ p ∈ S, dot thetaB p.1 ≠ 0) :
    ∃ q ∈ opQLd F_bclpub hdB, InL (G_bcl0 ++ S.map Prod.fst) q :=
  theta_broken_allowed G_bcl0 (singletCharges F_bclpub) _ thetaB bcl thetaB_K cPair_QLd chk_pairs_QLd S s hS hD hb
def cPair_LLe : List (V5 × V5 × List Int) :=
  [(⟨0, 1, -1, 0, 0⟩, ⟨-1, 1, 0, 0, 0⟩, [1, 3, 0, 1, 1, 0, 0, 0, -1]),
   (⟨0, 1, -1, 0, 0⟩, ⟨0, 1, 0, 0, -1⟩, [1, 1, 0, 1, 0, 0, 0, 0, -1]),
   (⟨0, 1, -1, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, [1, 2, 0, 1, 0, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨-1, 1, 0, 0, 0⟩, [1, 3, 0, 1, 1, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨0, 1, 0, 0, -1⟩, [1, 1, 0, 1, 0, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨-1, 0, 0, 1, 0⟩, [1, 2, 0, 1, 0, 0, 0, 0, -1])]
theorem chk_pairs_LLe : pairCheck G_bcl0 (opLLe F_bclpub hdB)
    ((singletCharges F_bclpub).filter fun v => decide (0 < dot thetaB v))
    ((singletCharges F_bclpub).filter fun v => decide (dot thetaB v < 0)) cPair_LLe = true := by decide +kernel
/-- Any VEV set S of downstairs singlets (positive weights c) solving the D-terms sum c q = -K s for
some s and breaking theta allows a LLe instance in the EXACT lattice of the vacuum. -/
theorem theta_broken_LLe (S : List (V5 × Int)) (s : V4)
    (hS : ∀ p ∈ S, p.1 ∈ singletCharges F_bclpub ∧ 0 < p.2)
    (hD : vsum (S.map fun p => V5.smul p.2 p.1) = V5.neg (Kvec bcl s))
    (hb : ∃ p ∈ S, dot thetaB p.1 ≠ 0) :
    ∃ q ∈ opLLe F_bclpub hdB, InL (G_bcl0 ++ S.map Prod.fst) q :=
  theta_broken_allowed G_bcl0 (singletCharges F_bclpub) _ thetaB bcl thetaB_K cPair_LLe chk_pairs_LLe S s hS hD hb
def cPair_udd : List (V5 × V5 × List Int) :=
  [(⟨0, 1, -1, 0, 0⟩, ⟨-1, 1, 0, 0, 0⟩, [1, 3, 0, 1, 1, 0, 0, 0, -1]),
   (⟨0, 1, -1, 0, 0⟩, ⟨0, 1, 0, 0, -1⟩, [1, 1, 0, 1, 0, 0, 0, 0, -1]),
   (⟨0, 1, -1, 0, 0⟩, ⟨-1, 0, 0, 1, 0⟩, [1, 2, 0, 1, 0, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨-1, 1, 0, 0, 0⟩, [1, 3, 0, 1, 1, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨0, 1, 0, 0, -1⟩, [1, 1, 0, 1, 0, 0, 0, 0, -1]),
   (⟨0, 0, -1, 1, 0⟩, ⟨-1, 0, 0, 1, 0⟩, [1, 2, 0, 1, 0, 0, 0, 0, -1])]
theorem chk_pairs_udd : pairCheck G_bcl0 (opUdd F_bclpub)
    ((singletCharges F_bclpub).filter fun v => decide (0 < dot thetaB v))
    ((singletCharges F_bclpub).filter fun v => decide (dot thetaB v < 0)) cPair_udd = true := by decide +kernel
/-- Any VEV set S of downstairs singlets (positive weights c) solving the D-terms sum c q = -K s for
some s and breaking theta allows a udd instance in the EXACT lattice of the vacuum. -/
theorem theta_broken_udd (S : List (V5 × Int)) (s : V4)
    (hS : ∀ p ∈ S, p.1 ∈ singletCharges F_bclpub ∧ 0 < p.2)
    (hD : vsum (S.map fun p => V5.smul p.2 p.1) = V5.neg (Kvec bcl s))
    (hb : ∃ p ∈ S, dot thetaB p.1 ≠ 0) :
    ∃ q ∈ opUdd F_bclpub, InL (G_bcl0 ++ S.map Prod.fst) q :=
  theta_broken_allowed G_bcl0 (singletCharges F_bclpub) _ thetaB bcl thetaB_K cPair_udd chk_pairs_udd S s hS hD hb

/-! ## 19. m8: the theta-broken vacuum -/

def theta8 : V5 := ⟨0, 0, -1, 1, 0⟩
theorem m8_theta_broken_vacuum : G_m80.all (fun g => dot theta8 g == 0) = true ∧
    vevs8.all (fun v => dot theta8 v != 0) = true ∧
    vevs8.all (fun v => (singletCharges F_m8c0).contains v) = true ∧
    slopes m8 ⟨2, 2, 2, 1⟩ = [0, 0, -16, -16, 32] ∧
    vsum ((([16, 16] : List Int).zip vevs8).map fun p => V5.smul p.1 p.2) = V5.neg ⟨0, 0, -16, -16, 32⟩ := by
  decide +kernel

end TQ22B

#print axioms TQ22B.topo_m1
#print axioms TQ22B.topo_m2
#print axioms TQ22B.topo_m3
#print axioms TQ22B.topo_m4
#print axioms TQ22B.topo_m5
#print axioms TQ22B.topo_m6
#print axioms TQ22B.topo_m7
#print axioms TQ22B.topo_m8
#print axioms TQ22B.topo_m9
#print axioms TQ22B.topo_m10
#print axioms TQ22B.topo_bcl
#print axioms TQ22B.poly_m1
#print axioms TQ22B.poly_m2
#print axioms TQ22B.poly_m3
#print axioms TQ22B.poly_m6
#print axioms TQ22B.poly_m7
#print axioms TQ22B.poly_m8
#print axioms TQ22B.poly_m10
#print axioms TQ22B.poly_bcl
#print axioms TQ22B.m4_no_rational_point
#print axioms TQ22B.m4_algebraic_point
#print axioms TQ22B.m5_no_rational_point
#print axioms TQ22B.m5_algebraic_point
#print axioms TQ22B.m9_no_rational_point
#print axioms TQ22B.m9_algebraic_point
#print axioms TQ22B.tab_rows_ok
#print axioms TQ22B.tab_covers_all_models
#print axioms TQ22B.proj_bclpub
#print axioms TQ22B.proj_bclc0
#print axioms TQ22B.proj_m1c0
#print axioms TQ22B.proj_m2c0
#print axioms TQ22B.proj_m4c0
#print axioms TQ22B.proj_m5c0
#print axioms TQ22B.proj_m7c0
#print axioms TQ22B.proj_m8c0
#print axioms TQ22B.gens_bcl0
#print axioms TQ22B.counts_bcl0
#print axioms TQ22B.gens_bclNA
#print axioms TQ22B.counts_bclNA
#print axioms TQ22B.gens_bclF
#print axioms TQ22B.counts_bclF
#print axioms TQ22B.gens_m80
#print axioms TQ22B.counts_m80
#print axioms TQ22B.gens_m8tb
#print axioms TQ22B.counts_m8tb
#print axioms TQ22B.forbidden_bcl0
#print axioms TQ22B.forbidden_m80
#print axioms TQ22B.forbidden_m8tb
#print axioms TQ22B.allowed_exact_bclNA
#print axioms TQ22B.pert_forbidden_bclNA
#print axioms TQ22B.tierA_stop_bclF
#print axioms TQ22B.pert_forbidden_bclF
#print axioms TQ22B.dflat_bclF
#print axioms TQ22B.yu_split_bclNA
#print axioms TQ22B.index_bclNA
#print axioms TQ22B.index_bclF
#print axioms TQ22B.index_m8tb
#print axioms TQ22B.ux_bclNA
#print axioms TQ22B.matter_parity_broken_bclNA
#print axioms TQ22B.dflat_bclNA
#print axioms TQ22B.theta_broken_QLd
#print axioms TQ22B.theta_broken_LLe
#print axioms TQ22B.theta_broken_udd
#print axioms TQ22B.m8_theta_broken_vacuum
#print axioms TQ22B.cubicD_eq
#print axioms TQ22B.kap_eq
#print axioms TQ22B.kap_homog
#print axioms TQ22B.indL_hrr
#print axioms TQ22B.no_point_3311
#print axioms TQ22B.forbidAll_sound
#print axioms TQ22B.allowAll_sound
#print axioms TQ22B.pertForbidAll_sound
#print axioms TQ22B.theta_broken_allowed
#print axioms TQ22B.inL_mono
