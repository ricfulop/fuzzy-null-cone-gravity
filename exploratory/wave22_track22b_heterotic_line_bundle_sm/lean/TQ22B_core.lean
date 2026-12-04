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

end TQ22B
