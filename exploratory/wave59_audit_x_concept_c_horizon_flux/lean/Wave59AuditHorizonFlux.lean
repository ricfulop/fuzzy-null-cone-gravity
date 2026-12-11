namespace Wave59AuditHorizonFlux

/-- Axiom-free Grothendieck signed integer `p - n` representing all of `Z` with zero axioms. -/
structure SInt where
  p : Nat
  n : Nat

abbrev sZero : SInt := ⟨0, 0⟩
abbrev sOne : SInt := ⟨1, 0⟩
abbrev sNegOne : SInt := ⟨0, 1⟩
abbrev sOfNat (k : Nat) : SInt := ⟨k, 0⟩
abbrev sAdd (a b : SInt) : SInt := ⟨a.p + b.p, a.n + b.n⟩
abbrev sNeg (a : SInt) : SInt := ⟨a.n, a.p⟩
abbrev sSub (a b : SInt) : SInt := ⟨a.p + b.n, a.n + b.p⟩
abbrev sMul (a b : SInt) : SInt := ⟨a.p * b.p + a.n * b.n, a.p * b.n + a.n * b.p⟩
abbrev sEqv (a b : SInt) : Prop := a.p + b.n = b.p + a.n
abbrev sLe (a b : SInt) : Prop := a.p + b.n ≤ b.p + a.n
abbrev sLt (a b : SInt) : Prop := a.p + b.n < b.p + a.n

private theorem natAddMul (a b c : Nat) : (a + b) * c = a * c + b * c :=
  calc
    (a + b) * c = c * (a + b) := Nat.mul_comm (a + b) c
    _ = c * a + c * b := Nat.mul_add c a b
    _ = a * c + b * c := by rw [Nat.mul_comm c a, Nat.mul_comm c b]

private theorem natSwapMid (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) :=
  calc
    (a + b) + (c + d) = a + (b + (c + d)) := Nat.add_assoc a b (c + d)
    _ = a + (c + (b + d)) := by rw [Nat.add_left_comm b c d]
    _ = (a + c) + (b + d) := (Nat.add_assoc a c (b + d)).symm

private theorem natSquareIneqAux (x d : Nat) :
    x * (x + d) + (x + d) * x ≤ x * x + (x + d) * (x + d) := by
  have hL : x * (x + d) + (x + d) * x = (x * x + x * x) + (x * d + x * d) := by
    rw [Nat.mul_add x x d, natAddMul x d x, Nat.mul_comm d x, natSwapMid]
  have hR : x * x + (x + d) * (x + d) = ((x * x + x * x) + (x * d + x * d)) + d * d := by
    rw [natAddMul x d (x + d), Nat.mul_add x x d, Nat.mul_add d x d, Nat.mul_comm d x]
    rw [← Nat.add_assoc (x * x) (x * x + x * d), ← Nat.add_assoc (x * x) (x * x) (x * d)]
    rw [← Nat.add_assoc (x * x + x * x + x * d) (x * d) (d * d)]
    rw [Nat.add_assoc (x * x + x * x) (x * d) (x * d)]
  rw [hL, hR]
  exact Nat.le_add_right _ (d * d)

private theorem natMulAssoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rw [Nat.mul_zero, Nat.mul_zero, Nat.mul_zero]
  | succ k ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem natExistsAddOfLe {a b : Nat} (h : a ≤ b) : ∃ d, a + d = b := by
  induction h with
  | refl => exact ⟨0, Nat.add_zero a⟩
  | step _ ih =>
    cases ih with
    | intro d hd => exact ⟨d + 1, by rw [← Nat.add_assoc, hd]⟩

private theorem natSquareIneq (p n : Nat) : p * n + n * p ≤ p * p + n * n := by
  cases Nat.le_total p n with
  | inl h =>
    cases natExistsAddOfLe h with
    | intro d heq =>
      rw [← heq]
      exact natSquareIneqAux p d
  | inr h =>
    cases natExistsAddOfLe h with
    | intro d heq =>
      rw [← heq, Nat.add_comm ((n + d) * (n + d)) (n * n)]
      rw [Nat.add_comm ((n + d) * n) (n * (n + d))]
      exact natSquareIneqAux n d

private theorem natStrictProdAux (x y dx dy : Nat) :
    x * (y + (dy + 1)) + (x + (dx + 1)) * y < x * y + (x + (dx + 1)) * (y + (dy + 1)) := by
  have hL : x * (y + (dy + 1)) + (x + (dx + 1)) * y =
      x * y + (x * y + (x * (dy + 1) + (dx + 1) * y)) := by
    rw [Nat.mul_add x y (dy + 1), natAddMul x (dx + 1) y, natSwapMid]
    rw [Nat.add_assoc (x * y) (x * y) (x * (dy + 1) + (dx + 1) * y)]
  have hR : x * y + (x + (dx + 1)) * (y + (dy + 1)) =
      (x * y + (x * y + (x * (dy + 1) + (dx + 1) * y))) + (dx + 1) * (dy + 1) := by
    rw [natAddMul x (dx + 1) (y + (dy + 1)), Nat.mul_add x y (dy + 1), Nat.mul_add (dx + 1) y (dy + 1)]
    rw [Nat.add_assoc (x * y) (x * (dy + 1)) ((dx + 1) * y + (dx + 1) * (dy + 1))]
    rw [← Nat.add_assoc (x * (dy + 1)) ((dx + 1) * y) ((dx + 1) * (dy + 1))]
    rw [← Nat.add_assoc (x * y) (x * (dy + 1) + (dx + 1) * y) ((dx + 1) * (dy + 1))]
    rw [← Nat.add_assoc (x * y) (x * y + (x * (dy + 1) + (dx + 1) * y)) ((dx + 1) * (dy + 1))]
  rw [hL, hR]
  have hpos : 0 < (dx + 1) * (dy + 1) := Nat.mul_pos (Nat.succ_pos dx) (Nat.succ_pos dy)
  have hlt := Nat.add_lt_add_left hpos (x * y + (x * y + (x * (dy + 1) + (dx + 1) * y)))
  rw [Nat.add_zero] at hlt
  exact hlt

private theorem natNonnegProdAux (x y dx dy : Nat) :
    x * (y + dy) + (x + dx) * y ≤ x * y + (x + dx) * (y + dy) := by
  have hL : x * (y + dy) + (x + dx) * y = x * y + (x * y + (x * dy + dx * y)) := by
    rw [Nat.mul_add x y dy, natAddMul x dx y, natSwapMid]
    rw [Nat.add_assoc (x * y) (x * y) (x * dy + dx * y)]
  have hR : x * y + (x + dx) * (y + dy) = (x * y + (x * y + (x * dy + dx * y))) + dx * dy := by
    rw [natAddMul x dx (y + dy), Nat.mul_add x y dy, Nat.mul_add dx y dy]
    rw [Nat.add_assoc (x * y) (x * dy) (dx * y + dx * dy)]
    rw [← Nat.add_assoc (x * dy) (dx * y) (dx * dy)]
    rw [← Nat.add_assoc (x * y) (x * dy + dx * y) (dx * dy)]
    rw [← Nat.add_assoc (x * y) (x * y + (x * dy + dx * y)) (dx * dy)]
  rw [hL, hR]
  exact Nat.le_add_right _ (dx * dy)

private theorem sMulPosNeg {a b : SInt} (ha : sLt sZero a) (hb : sLt b sZero) :
    sLt (sMul a b) sZero := by
  change 0 + a.n < a.p + 0 at ha
  change b.p + 0 < 0 + b.n at hb
  rw [Nat.zero_add, Nat.add_zero] at ha
  rw [Nat.add_zero, Nat.zero_add] at hb
  cases natExistsAddOfLe ha with
  | intro da hda =>
    cases natExistsAddOfLe hb with
    | intro db hdb =>
      have hpa : a.n + (da + 1) = a.p := by
        rw [Nat.add_assoc a.n 1 da, Nat.add_comm 1 da] at hda
        exact hda
      have hnb : b.p + (db + 1) = b.n := by
        rw [Nat.add_assoc b.p 1 db, Nat.add_comm 1 db] at hdb
        exact hdb
      change (a.p * b.p + a.n * b.n) + 0 < 0 + (a.p * b.n + a.n * b.p)
      rw [Nat.add_zero, Nat.zero_add, ← hpa, ← hnb]
      rw [Nat.add_comm ((a.n + (da + 1)) * b.p)]
      rw [Nat.add_comm ((a.n + (da + 1)) * (b.p + (db + 1)))]
      exact natStrictProdAux a.n b.p da db

private theorem sMulNegPos {a b : SInt} (ha : sLt a sZero) (hb : sLt sZero b) :
    sLt (sMul a b) sZero := by
  have h := sMulPosNeg hb ha
  change (b.p * a.p + b.n * a.n) + 0 < 0 + (b.p * a.n + b.n * a.p) at h
  change (a.p * b.p + a.n * b.n) + 0 < 0 + (a.p * b.n + a.n * b.p)
  rw [Nat.mul_comm a.p b.p, Nat.mul_comm a.n b.n, Nat.mul_comm a.p b.n, Nat.mul_comm a.n b.p]
  rw [Nat.add_comm (b.n * a.p) (b.p * a.n)]
  exact h

private theorem sMulNegNeg {a b : SInt} (ha : sLt a sZero) (hb : sLt b sZero) :
    sLt sZero (sMul a b) := by
  have hna : sLt sZero (sNeg a) := by
    change a.p + 0 < 0 + a.n at ha
    change 0 + a.p < a.n + 0
    rw [Nat.add_zero, Nat.zero_add] at ha ⊢
    exact ha
  have h := sMulPosNeg hna hb
  change (a.n * b.p + a.p * b.n) + 0 < 0 + (a.n * b.n + a.p * b.p) at h
  change 0 + (a.p * b.n + a.n * b.p) < (a.p * b.p + a.n * b.n) + 0
  rw [Nat.add_zero, Nat.zero_add] at h ⊢
  rw [Nat.add_comm (a.p * b.n) (a.n * b.p), Nat.add_comm (a.p * b.p) (a.n * b.n)]
  exact h

private theorem sMulPosPos {a b : SInt} (ha : sLt sZero a) (hb : sLt sZero b) :
    sLt sZero (sMul a b) := by
  have hnb : sLt (sNeg b) sZero := by
    change 0 + b.n < b.p + 0 at hb
    change b.n + 0 < 0 + b.p
    rw [Nat.zero_add, Nat.add_zero] at hb ⊢
    exact hb
  have h := sMulPosNeg ha hnb
  change (a.p * b.n + a.n * b.p) + 0 < 0 + (a.p * b.p + a.n * b.n) at h
  change 0 + (a.p * b.n + a.n * b.p) < (a.p * b.p + a.n * b.n) + 0
  rw [Nat.add_zero, Nat.zero_add] at h ⊢
  exact h

private theorem sMulNonneg {a b : SInt} (ha : sLe sZero a) (hb : sLe sZero b) :
    sLe sZero (sMul a b) := by
  change 0 + a.n ≤ a.p + 0 at ha
  change 0 + b.n ≤ b.p + 0 at hb
  rw [Nat.zero_add, Nat.add_zero] at ha hb
  cases natExistsAddOfLe ha with
  | intro da hpa =>
    cases natExistsAddOfLe hb with
    | intro db hpb =>
      change 0 + (a.p * b.n + a.n * b.p) ≤ (a.p * b.p + a.n * b.n) + 0
      rw [Nat.zero_add, Nat.add_zero, ← hpa, ← hpb]
      rw [Nat.add_comm ((a.n + da) * b.n)]
      rw [Nat.add_comm ((a.n + da) * (b.n + db))]
      exact natNonnegProdAux a.n b.n da db

private theorem sMulComm (a b : SInt) : sMul a b = sMul b a := by
  change SInt.mk (a.p * b.p + a.n * b.n) (a.p * b.n + a.n * b.p) =
    SInt.mk (b.p * a.p + b.n * a.n) (b.p * a.n + b.n * a.p)
  rw [Nat.mul_comm a.p b.p, Nat.mul_comm a.n b.n, Nat.mul_comm a.p b.n, Nat.mul_comm a.n b.p]
  rw [Nat.add_comm (b.n * a.p) (b.p * a.n)]

private theorem sMulAdd (a b c : SInt) : sMul a (sAdd b c) = sAdd (sMul a b) (sMul a c) := by
  change SInt.mk (a.p * (b.p + c.p) + a.n * (b.n + c.n)) (a.p * (b.n + c.n) + a.n * (b.p + c.p)) =
    SInt.mk ((a.p * b.p + a.n * b.n) + (a.p * c.p + a.n * c.n))
            ((a.p * b.n + a.n * b.p) + (a.p * c.n + a.n * c.p))
  rw [Nat.mul_add a.p b.p c.p, Nat.mul_add a.n b.n c.n, natSwapMid (a.p * b.p) (a.p * c.p) (a.n * b.n) (a.n * c.n)]
  rw [Nat.mul_add a.p b.n c.n, Nat.mul_add a.n b.p c.p, natSwapMid (a.p * b.n) (a.p * c.n) (a.n * b.p) (a.n * c.p)]

private theorem sAddMul (a b c : SInt) : sMul (sAdd a b) c = sAdd (sMul a c) (sMul b c) := by
  rw [sMulComm (sAdd a b) c, sMulAdd, sMulComm c a, sMulComm c b]

private theorem sMulSub (a b c : SInt) : sMul a (sSub b c) = sSub (sMul a b) (sMul a c) := by
  change SInt.mk (a.p * (b.p + c.n) + a.n * (b.n + c.p)) (a.p * (b.n + c.p) + a.n * (b.p + c.n)) =
    SInt.mk ((a.p * b.p + a.n * b.n) + (a.p * c.n + a.n * c.p))
            ((a.p * b.n + a.n * b.p) + (a.p * c.p + a.n * c.n))
  rw [Nat.mul_add a.p b.p c.n, Nat.mul_add a.n b.n c.p, natSwapMid (a.p * b.p) (a.p * c.n) (a.n * b.n) (a.n * c.p)]
  rw [Nat.mul_add a.p b.n c.p, Nat.mul_add a.n b.p c.n, natSwapMid (a.p * b.n) (a.p * c.p) (a.n * b.p) (a.n * c.n)]

private theorem sSubMul (a b c : SInt) : sMul (sSub a b) c = sSub (sMul a c) (sMul b c) := by
  rw [sMulComm (sSub a b) c, sMulSub, sMulComm c a, sMulComm c b]

private theorem sMulAssoc (a b c : SInt) : sMul (sMul a b) c = sMul a (sMul b c) := by
  change SInt.mk
    ((a.p * b.p + a.n * b.n) * c.p + (a.p * b.n + a.n * b.p) * c.n)
    ((a.p * b.p + a.n * b.n) * c.n + (a.p * b.n + a.n * b.p) * c.p) =
    SInt.mk
    (a.p * (b.p * c.p + b.n * c.n) + a.n * (b.p * c.n + b.n * c.p))
    (a.p * (b.p * c.n + b.n * c.p) + a.n * (b.p * c.p + b.n * c.n))
  have hp : (a.p * b.p + a.n * b.n) * c.p + (a.p * b.n + a.n * b.p) * c.n =
      a.p * (b.p * c.p + b.n * c.n) + a.n * (b.p * c.n + b.n * c.p) := by
    rw [natAddMul, natAddMul, Nat.mul_add, Nat.mul_add]
    rw [natMulAssoc, natMulAssoc, natMulAssoc, natMulAssoc]
    rw [natSwapMid, Nat.add_comm (a.n * (b.n * c.p)) (a.n * (b.p * c.n))]
  have hn : (a.p * b.p + a.n * b.n) * c.n + (a.p * b.n + a.n * b.p) * c.p =
      a.p * (b.p * c.n + b.n * c.p) + a.n * (b.p * c.p + b.n * c.n) := by
    rw [natAddMul, natAddMul, Nat.mul_add, Nat.mul_add]
    rw [natMulAssoc, natMulAssoc, natMulAssoc, natMulAssoc]
    rw [natSwapMid, Nat.add_comm (a.n * (b.n * c.n)) (a.n * (b.p * c.p))]
  rw [hp, hn]

private theorem sMulOne (a : SInt) : sMul a sOne = a := by
  cases a with
  | mk p n =>
    change SInt.mk (p * 1 + n * 0) (p * 0 + n * 1) = SInt.mk p n
    rw [Nat.mul_one, Nat.mul_zero, Nat.mul_zero, Nat.mul_one, Nat.add_zero, Nat.zero_add]

private theorem sAddSubCancel (a b c : SInt) : sEqv (sAdd (sAdd a b) (sSub c b)) (sAdd a c) := by
  change ((a.p + b.p) + (c.p + b.n)) + (a.n + c.n) = (a.p + c.p) + ((a.n + b.n) + (c.n + b.p))
  rw [natSwapMid a.p b.p c.p b.n, natSwapMid a.n b.n c.n b.p]
  rw [Nat.add_right_comm (a.p + c.p) (b.p + b.n) (a.n + c.n)]
  rw [Nat.add_comm b.n b.p, Nat.add_assoc (a.p + c.p) (a.n + c.n) (b.p + b.n)]

private theorem sSubAddCancel (a b : SInt) : sEqv (sAdd (sSub a b) b) a := by
  change ((a.p + b.n) + b.p) + a.n = a.p + ((a.n + b.p) + b.n)
  rw [Nat.add_assoc a.p b.n b.p, Nat.add_assoc a.n b.p b.n]
  rw [Nat.add_right_comm a.p (b.n + b.p) a.n, Nat.add_comm b.p b.n]
  rw [Nat.add_assoc a.p a.n (b.n + b.p)]

private theorem sSubSameRight (a b c : SInt) : sEqv (sSub (sAdd a c) (sAdd b c)) (sSub a b) := by
  change ((a.p + c.p) + (b.n + c.n)) + (a.n + b.p) = (a.p + b.n) + ((a.n + c.n) + (b.p + c.p))
  rw [natSwapMid a.p c.p b.n c.n, natSwapMid a.n c.n b.p c.p]
  rw [Nat.add_right_comm (a.p + b.n) (c.p + c.n) (a.n + b.p)]
  rw [Nat.add_comm c.n c.p, Nat.add_assoc (a.p + b.n) (a.n + b.p) (c.p + c.n)]

theorem gslEquilibriumNonneg (q : SInt) :
    sLe sZero (sMul (sAdd sOne q) (sAdd sOne q)) := by
  change 0 + ((sAdd sOne q).p * (sAdd sOne q).n + (sAdd sOne q).n * (sAdd sOne q).p) ≤
    ((sAdd sOne q).p * (sAdd sOne q).p + (sAdd sOne q).n * (sAdd sOne q).n) + 0
  rw [Nat.zero_add, Nat.add_zero]
  exact natSquareIneq (sAdd sOne q).p (sAdd sOne q).n
-- witness: ⟨0, 2⟩

theorem gslScaledIdentity (x q tau : SInt) :
    sMul (sMul tau x) (sAdd tau q) = sMul tau (sAdd (sMul x tau) (sMul x q)) := by
  rw [sMulAssoc, sMulAdd]
-- witness: ⟨2, 0⟩ ⟨0, 1⟩ ⟨3, 0⟩

theorem gslColdInteriorViolation (x q tau : SInt) (hx : sLt sZero x) (hcold : sLt (sAdd tau q) sZero) :
    sLt (sMul x (sAdd tau q)) sZero := by
  exact sMulPosNeg hx hcold
-- witness: ⟨5, 0⟩ ⟨0, 6⟩ ⟨3, 0⟩ (by decide) (by decide)

theorem gslWarmInteriorPreserved (x q tau : SInt) (hx : sLe sZero x) (hwarm : sLe sZero (sAdd tau q)) :
    sLe sZero (sMul x (sAdd tau q)) := by
  exact sMulNonneg hx hwarm
-- witness: ⟨5, 0⟩ ⟨0, 5⟩ ⟨6, 0⟩ (Nat.zero_le 5) (Nat.le_succ 5)

theorem gslDeSitterBoundary (tau : SInt) :
    sEqv (sMul (sAdd sOne sNegOne) (sAdd tau sNegOne)) sZero := by
  change ((1 + 0) * (tau.p + 0) + (0 + 1) * (tau.n + 1)) + 0 =
    0 + ((1 + 0) * (tau.n + 1) + (0 + 1) * (tau.p + 0))
  rw [Nat.add_zero, Nat.zero_add, Nat.add_zero, Nat.add_zero, Nat.one_mul, Nat.one_mul]
  rw [Nat.zero_add, Nat.add_comm tau.p (tau.n + 1)]
-- witness: ⟨3, 0⟩

theorem gslMonotoneInTau (x q t1 t2 : SInt) (hx : sLe sZero x) (hle : sLe t1 t2) :
    sLe (sMul x (sAdd t1 q)) (sMul x (sAdd t2 q)) := by
  have hdiff : sLe sZero (sSub t2 t1) := by
    change t1.p + t2.n ≤ t2.p + t1.n at hle
    change 0 + (t2.n + t1.p) ≤ (t2.p + t1.n) + 0
    rw [Nat.zero_add, Nat.add_zero, Nat.add_comm t2.n t1.p]
    exact hle
  have hprod := sMulNonneg hx hdiff
  change 0 + (x.p * (t2.n + t1.p) + x.n * (t2.p + t1.n)) ≤
    (x.p * (t2.p + t1.n) + x.n * (t2.n + t1.p)) + 0 at hprod
  rw [Nat.zero_add, Nat.add_zero] at hprod
  change (x.p * (t1.p + q.p) + x.n * (t1.n + q.n)) + (x.p * (t2.n + q.n) + x.n * (t2.p + q.p)) ≤
    (x.p * (t2.p + q.p) + x.n * (t2.n + q.n)) + (x.p * (t1.n + q.n) + x.n * (t1.p + q.p))
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add]
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add]
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add] at hprod
  have hstep : (x.p * t1.p + x.p * t2.n) + (x.n * t1.n + x.n * t2.p) ≤
      (x.p * t2.p + x.p * t1.n) + (x.n * t2.n + x.n * t1.p) := by
    rw [Nat.add_comm (x.p * t2.n) (x.p * t1.p), Nat.add_comm (x.n * t2.p) (x.n * t1.n)] at hprod
    exact hprod
  have hadd := Nat.add_le_add_right hstep ((x.p * q.p + x.p * q.n) + (x.n * q.n + x.n * q.p))
  have hlhs : ((x.p * t1.p + x.p * q.p) + (x.n * t1.n + x.n * q.n)) +
      ((x.p * t2.n + x.p * q.n) + (x.n * t2.p + x.n * q.p)) =
      ((x.p * t1.p + x.p * t2.n) + (x.n * t1.n + x.n * t2.p)) +
      ((x.p * q.p + x.p * q.n) + (x.n * q.n + x.n * q.p)) := by
    rw [natSwapMid (x.p * t1.p) (x.p * q.p) (x.n * t1.n) (x.n * q.n)]
    rw [natSwapMid (x.p * t2.n) (x.p * q.n) (x.n * t2.p) (x.n * q.p)]
    rw [natSwapMid (x.p * t1.p + x.n * t1.n) (x.p * q.p + x.n * q.n)
        (x.p * t2.n + x.n * t2.p) (x.p * q.n + x.n * q.p)]
    rw [natSwapMid (x.p * t1.p) (x.n * t1.n) (x.p * t2.n) (x.n * t2.p)]
    rw [natSwapMid (x.p * q.p) (x.n * q.n) (x.p * q.n) (x.n * q.p)]
  have hrhs : ((x.p * t2.p + x.p * q.p) + (x.n * t2.n + x.n * q.n)) +
      ((x.p * t1.n + x.p * q.n) + (x.n * t1.p + x.n * q.p)) =
      ((x.p * t2.p + x.p * t1.n) + (x.n * t2.n + x.n * t1.p)) +
      ((x.p * q.p + x.p * q.n) + (x.n * q.n + x.n * q.p)) := by
    rw [natSwapMid (x.p * t2.p) (x.p * q.p) (x.n * t2.n) (x.n * q.n)]
    rw [natSwapMid (x.p * t1.n) (x.p * q.n) (x.n * t1.p) (x.n * q.p)]
    rw [natSwapMid (x.p * t2.p + x.n * t2.n) (x.p * q.p + x.n * q.n)
        (x.p * t1.n + x.n * t1.p) (x.p * q.n + x.n * q.p)]
    rw [natSwapMid (x.p * t2.p) (x.n * t2.n) (x.p * t1.n) (x.n * t1.p)]
    rw [natSwapMid (x.p * q.p) (x.n * q.n) (x.p * q.n) (x.n * q.p)]
  rw [hlhs, hrhs]
  exact hadd
-- witness: ⟨2, 0⟩ ⟨0, 3⟩ ⟨1, 0⟩ ⟨4, 0⟩ (Nat.zero_le 2) (Nat.le_succ_of_le (Nat.le_succ_of_le (Nat.le_succ 1)))

theorem c2pSpanEquivalence (x b0 b1 : SInt) :
    sEqv (sMul x (sAdd b0 (sMul b1 (sSub x sOne))))
         (sAdd (sMul (sSub b0 b1) x) (sMul b1 (sMul x x))) := by
  rw [sMulSub b1 x sOne, sMulOne b1, sMulAdd x b0, sMulSub x (sMul b1 x) b1]
  rw [sSubMul b0 b1 x, sMulComm x b0, sMulComm x b1]
  rw [← sMulAssoc x b1 x, sMulComm x b1, sMulAssoc b1 x x]
  let u := sMul b0 x
  let v := sMul b1 (sMul x x)
  let w := sMul b1 x
  change (u.p + (v.p + w.n)) + ((u.n + w.p) + v.n) = ((u.p + w.n) + v.p) + (u.n + (v.n + w.p))
  rw [← Nat.add_assoc u.p v.p w.n, Nat.add_right_comm u.p v.p w.n]
  rw [Nat.add_assoc u.n w.p v.n, Nat.add_comm w.p v.n]
-- witness: ⟨3, 0⟩ ⟨2, 0⟩ ⟨0, 5⟩

theorem c2pReducesToCI (x b : SInt) :
    sEqv (sMul x (sAdd b (sMul sZero (sSub x sOne)))) (sMul b x) := by
  have hz : sMul sZero (sSub x sOne) = sZero := by
    change SInt.mk (0 * (x.p + 0) + 0 * (x.n + 1)) (0 * (x.n + 1) + 0 * (x.p + 0)) = sZero
    rw [Nat.zero_mul, Nat.zero_mul, Nat.add_zero]
  have ha : sAdd b sZero = b := by
    cases b with
    | mk p n =>
      change SInt.mk (p + 0) (n + 0) = SInt.mk p n
      rw [Nat.add_zero, Nat.add_zero]
  rw [hz, ha, sMulComm x b]
-- witness: ⟨3, 0⟩ ⟨2, 0⟩

theorem c2pReducesToCII (x b : SInt) :
    sEqv (sMul x (sAdd b (sMul b (sSub x sOne)))) (sMul b (sMul x x)) := by
  rw [sMulSub b x sOne, sMulOne b, sMulAdd x b, sMulSub x (sMul b x) b]
  rw [← sMulAssoc x b x, sMulComm x b, sMulAssoc b x x]
  let u := sMul b x
  let v := sMul b (sMul x x)
  change (u.p + (v.p + u.n)) + v.n = v.p + (u.n + (v.n + u.p))
  rw [Nat.add_comm u.p (v.p + u.n), Nat.add_assoc v.p u.n u.p, Nat.add_assoc v.p (u.n + u.p) v.n]
  rw [Nat.add_assoc u.n u.p v.n, Nat.add_comm u.p v.n]
-- witness: ⟨3, 0⟩ ⟨2, 0⟩

theorem c2pReducesToCIII (x b : SInt) :
    sEqv (sMul x (sAdd sZero (sMul b (sSub x sOne)))) (sMul b (sMul x (sSub x sOne))) := by
  have hz : sAdd sZero (sMul b (sSub x sOne)) = sMul b (sSub x sOne) := by
    let t := sMul b (sSub x sOne)
    change SInt.mk (0 + t.p) (0 + t.n) = SInt.mk t.p t.n
    rw [Nat.zero_add, Nat.zero_add]
  rw [hz, ← sMulAssoc x b (sSub x sOne), sMulComm x b, sMulAssoc b x (sSub x sOne)]
-- witness: ⟨3, 0⟩ ⟨0, 2⟩

theorem c2pReducesToLCDM (x : SInt) :
    sEqv (sMul x (sAdd sZero (sMul sZero (sSub x sOne)))) sZero := by
  have hz1 : sMul sZero (sSub x sOne) = sZero := by
    change SInt.mk (0 * (x.p + 0) + 0 * (x.n + 1)) (0 * (x.n + 1) + 0 * (x.p + 0)) = sZero
    rw [Nat.zero_mul, Nat.zero_mul, Nat.add_zero]
  rw [hz1]
  change (x.p * 0 + x.n * 0) + 0 = 0 + (x.p * 0 + x.n * 0)
  rw [Nat.mul_zero, Nat.mul_zero, Nat.add_zero]
-- witness: ⟨4, 0⟩

theorem c3SignFlipDecelToAccel (x b qNeg qPos : SInt)
    (hx : sLt sZero x) (hb : sLt b sZero) (hqn : sLt qNeg sZero) (hqp : sLt sZero qPos) :
    sLt (sMul (sMul b x) qPos) sZero ∧ sLt sZero (sMul (sMul b x) qNeg) := by
  have hbx : sLt (sMul b x) sZero := sMulNegPos hb hx
  exact ⟨sMulNegPos hbx hqp, sMulNegNeg hbx hqn⟩
-- witness: ⟨2, 0⟩ ⟨0, 3⟩ ⟨0, 1⟩ ⟨1, 0⟩ (Nat.succ_pos 1) (Nat.succ_pos 2) (Nat.succ_pos 0) (Nat.succ_pos 0)

theorem c2pSwitchRoot (x b0 b1 q : SInt) (h : sEqv (sAdd b0 (sMul b1 q)) sZero) :
    sEqv (sMul x (sAdd b0 (sMul b1 q))) sZero := by
  change (sAdd b0 (sMul b1 q)).p + 0 = 0 + (sAdd b0 (sMul b1 q)).n at h
  rw [Nat.add_zero, Nat.zero_add] at h
  change (x.p * (sAdd b0 (sMul b1 q)).p + x.n * (sAdd b0 (sMul b1 q)).n) + 0 =
    0 + (x.p * (sAdd b0 (sMul b1 q)).n + x.n * (sAdd b0 (sMul b1 q)).p)
  rw [h, Nat.add_zero, Nat.zero_add]
-- witness: ⟨3, 0⟩ ⟨2, 0⟩ ⟨0, 1⟩ ⟨2, 0⟩ rfl

theorem darkSectorTotalConserved (drhoC drhoV j : SInt) :
    sEqv (sAdd (sAdd drhoC j) (sSub drhoV j)) (sAdd drhoC drhoV) := by
  exact sAddSubCancel drhoC j drhoV
-- witness: ⟨10, 0⟩ ⟨20, 0⟩ ⟨7, 0⟩

theorem matterGrowthFluxCancellation (rc rb dc db mc mb j : SInt) :
    sEqv (sAdd (sAdd (sMul (sAdd (sMul ⟨0, 3⟩ rc) j) dc) (sSub (sMul rc mc) (sMul j dc)))
               (sAdd (sMul (sMul ⟨0, 3⟩ rb) db) (sMul rb mb)))
         (sAdd (sMul ⟨0, 3⟩ (sAdd (sMul rc dc) (sMul rb db)))
               (sAdd (sMul rc mc) (sMul rb mb))) := by
  rw [sAddMul (sMul ⟨0, 3⟩ rc) j dc]
  rw [sMulAssoc ⟨0, 3⟩ rc dc, sMulAssoc ⟨0, 3⟩ rb db]
  rw [sMulAdd ⟨0, 3⟩ (sMul rc dc) (sMul rb db)]
  let a := sMul ⟨0, 3⟩ (sMul rc dc)
  let b := sMul j dc
  let c := sMul rc mc
  let d := sMul ⟨0, 3⟩ (sMul rb db)
  let e := sMul rb mb
  change (((a.p + b.p) + (c.p + b.n)) + (d.p + e.p)) + ((a.n + d.n) + (c.n + e.n)) =
    ((a.p + d.p) + (c.p + e.p)) + (((a.n + b.n) + (c.n + b.p)) + (d.n + e.n))
  have hL : (((a.p + b.p) + (c.p + b.n)) + (d.p + e.p)) + ((a.n + d.n) + (c.n + e.n)) =
      (((a.p + c.p) + (d.p + e.p)) + ((a.n + c.n) + (d.n + e.n))) + (b.p + b.n) := by
    rw [natSwapMid a.p b.p c.p b.n]
    rw [Nat.add_right_comm (a.p + c.p) (b.p + b.n) (d.p + e.p)]
    rw [Nat.add_right_comm ((a.p + c.p) + (d.p + e.p)) (b.p + b.n) ((a.n + d.n) + (c.n + e.n))]
    rw [natSwapMid a.n d.n c.n e.n]
  have hR : ((a.p + d.p) + (c.p + e.p)) + (((a.n + b.n) + (c.n + b.p)) + (d.n + e.n)) =
      (((a.p + c.p) + (d.p + e.p)) + ((a.n + c.n) + (d.n + e.n))) + (b.p + b.n) := by
    rw [natSwapMid a.p d.p c.p e.p]
    rw [natSwapMid a.n b.n c.n b.p]
    rw [Nat.add_right_comm (a.n + c.n) (b.n + b.p) (d.n + e.n)]
    rw [← Nat.add_assoc ((a.p + c.p) + (d.p + e.p)) ((a.n + c.n) + (d.n + e.n)) (b.n + b.p)]
    rw [Nat.add_comm b.n b.p]
  rw [hL, hR]
-- witness: ⟨5, 0⟩ ⟨2, 0⟩ ⟨3, 0⟩ ⟨4, 0⟩ ⟨6, 0⟩ ⟨7, 0⟩ ⟨11, 0⟩

theorem gaugePhiInvariantShift (etaS uc : SInt) :
    sEqv (sAdd (sSub etaS uc) uc) etaS := by
  exact sSubAddCancel etaS uc
-- witness: ⟨9, 0⟩ ⟨4, 0⟩

theorem gaugeTotalDensityShift (drhoS drhoBG uc : SInt) :
    sEqv (sSub (sAdd drhoS (sMul drhoBG uc)) (sMul drhoBG uc)) drhoS := by
  let t := sMul drhoBG uc
  change ((drhoS.p + t.p) + t.n) + drhoS.n = drhoS.p + ((drhoS.n + t.n) + t.p)
  rw [Nat.add_assoc drhoS.p t.p t.n, Nat.add_assoc drhoS.n t.n t.p]
  rw [Nat.add_right_comm drhoS.p (t.p + t.n) drhoS.n, Nat.add_comm t.n t.p]
  rw [Nat.add_assoc drhoS.p drhoS.n (t.p + t.n)]
-- witness: ⟨12, 0⟩ ⟨0, 3⟩ ⟨5, 0⟩

theorem restFrameVacuumZero (j uc : SInt) :
    sEqv (sAdd (sMul (sNeg j) uc) (sMul j uc)) sZero := by
  change ((j.n * uc.p + j.p * uc.n) + (j.p * uc.p + j.n * uc.n)) + 0 =
    0 + ((j.n * uc.n + j.p * uc.p) + (j.p * uc.n + j.n * uc.p))
  rw [Nat.add_zero, Nat.zero_add]
  rw [Nat.add_comm (j.n * uc.p + j.p * uc.n) (j.p * uc.p + j.n * uc.n)]
  rw [Nat.add_comm (j.n * uc.p) (j.p * uc.n), Nat.add_comm (j.n * uc.n) (j.p * uc.p)]
-- witness: ⟨7, 0⟩ ⟨3, 0⟩

theorem constantGNormalization (f0 : Int) (h : f0 = 1) :
    f0 * f0 - 1 = 0 := by
  rw [h]
  rfl
-- witness: (1 : Int) rfl

theorem doomDiscriminantPositive (wNum wDen : SInt)
    (h : sLt (sMul (sOfNat 2) (sMul wDen wDen)) (sMul (sOfNat 3) (sMul wNum wNum))) :
    sLt sZero (sSub (sMul (sOfNat 3) (sMul wNum wNum)) (sMul (sOfNat 2) (sMul wDen wDen))) := by
  let a := sMul (sOfNat 2) (sMul wDen wDen)
  let b := sMul (sOfNat 3) (sMul wNum wNum)
  change a.p + b.n < b.p + a.n at h
  change 0 + (b.n + a.p) < (b.p + a.n) + 0
  rw [Nat.zero_add, Nat.add_zero, Nat.add_comm b.n a.p]
  exact h
-- witness: ⟨0, 99⟩ ⟨100, 0⟩ (by decide)

theorem doomFactorNumeratorSign (wNum wDen : SInt)
    (h : sLt (sAdd (sMul (sOfNat 3) wNum) (sMul (sOfNat 2) wDen)) sZero) :
    sLt sZero (sNeg (sAdd (sMul (sOfNat 3) wNum) (sMul (sOfNat 2) wDen))) := by
  let t := sAdd (sMul (sOfNat 3) wNum) (sMul (sOfNat 2) wDen)
  change t.p + 0 < 0 + t.n at h
  change 0 + t.p < t.n + 0
  rw [Nat.add_zero, Nat.zero_add] at h ⊢
  exact h
-- witness: ⟨0, 99⟩ ⟨100, 0⟩ (by decide)

theorem neutrinoSlipNonzero (fNu psi : SInt) (hf : sLt sZero fNu) (hp : sLt sZero psi) :
    sLt (sMul (sOfNat 5) psi) (sMul (sAdd (sOfNat 5) (sMul (sOfNat 2) fNu)) psi) := by
  rw [sAddMul (sOfNat 5) (sMul (sOfNat 2) fNu) psi]
  have h2 : sLt sZero (sOfNat 2) := Nat.succ_pos 1
  have h2f : sLt sZero (sMul (sOfNat 2) fNu) := sMulPosPos h2 hf
  have hprod : sLt sZero (sMul (sMul (sOfNat 2) fNu) psi) := sMulPosPos h2f hp
  let u := sMul (sOfNat 5) psi
  let v := sMul (sMul (sOfNat 2) fNu) psi
  change 0 + v.n < v.p + 0 at hprod
  rw [Nat.zero_add, Nat.add_zero] at hprod
  change u.p + (u.n + v.n) < (u.p + v.p) + u.n
  rw [← Nat.add_assoc u.p u.n v.n, Nat.add_right_comm u.p v.p u.n]
  exact Nat.add_lt_add_left hprod (u.p + u.n)
-- witness: ⟨41, 0⟩ ⟨10, 0⟩ (Nat.succ_pos 40) (Nat.succ_pos 9)

theorem equalDofBicMatchesChi2 (c1 c2 k logN : SInt) :
    sEqv (sSub (sAdd c1 (sMul k logN)) (sAdd c2 (sMul k logN))) (sSub c1 c2) := by
  exact sSubSameRight c1 c2 (sMul k logN)
-- witness: ⟨1660, 0⟩ ⟨1651, 0⟩ ⟨7, 0⟩ ⟨752, 0⟩

theorem equalDofAicMatchesChi2 (c1 c2 k : SInt) :
    sEqv (sSub (sAdd c1 (sMul (sOfNat 2) k)) (sAdd c2 (sMul (sOfNat 2) k))) (sSub c1 c2) := by
  exact sSubSameRight c1 c2 (sMul (sOfNat 2) k)
-- witness: ⟨1660, 0⟩ ⟨1651, 0⟩ ⟨7, 0⟩

theorem extraParamBicPenaltyDelta (c1 c2 k logN : SInt) :
    sEqv (sSub (sAdd c1 (sMul (sAdd k sOne) logN)) (sAdd c2 (sMul k logN)))
         (sAdd (sSub c1 c2) logN) := by
  rw [sAddMul k sOne logN, sMulComm sOne logN, sMulOne logN]
  let pen := sMul k logN
  change ((c1.p + (pen.p + logN.p)) + (c2.n + pen.n)) + ((c1.n + c2.p) + logN.n) =
    ((c1.p + c2.n) + logN.p) + ((c1.n + (pen.n + logN.n)) + (c2.p + pen.p))
  rw [← Nat.add_assoc c1.p pen.p logN.p, ← Nat.add_assoc c1.n pen.n logN.n]
  rw [Nat.add_right_comm c1.p pen.p logN.p, Nat.add_right_comm c1.n pen.n logN.n]
  rw [natSwapMid (c1.p + logN.p) pen.p c2.n pen.n]
  rw [natSwapMid (c1.n + logN.n) pen.n c2.p pen.p]
  rw [Nat.add_right_comm ((c1.p + logN.p) + c2.n) (pen.p + pen.n) ((c1.n + c2.p) + logN.n)]
  rw [Nat.add_right_comm c1.p logN.p c2.n, Nat.add_right_comm c1.n logN.n c2.p]
  rw [Nat.add_comm pen.n pen.p]
  rw [Nat.add_assoc ((c1.p + c2.n) + logN.p) ((c1.n + c2.p) + logN.n) (pen.p + pen.n)]
-- witness: ⟨1663, 0⟩ ⟨1667, 0⟩ ⟨5, 0⟩ ⟨752, 0⟩

theorem unboxedLowerBoundImproves (cUnboxed cBoxed : SInt) (h : sLe cUnboxed cBoxed) :
    sLe (sSub cUnboxed cBoxed) sZero := by
  change cUnboxed.p + cBoxed.n ≤ cBoxed.p + cUnboxed.n at h
  change (cUnboxed.p + cBoxed.n) + 0 ≤ 0 + (cUnboxed.n + cBoxed.p)
  rw [Nat.add_zero, Nat.zero_add, Nat.add_comm cUnboxed.n cBoxed.p]
  exact h
-- witness: ⟨1660, 0⟩ ⟨1665, 0⟩ (by decide)

theorem tamperConservation (total rej byp : Nat) (h : rej + byp = total) :
    rej ≤ total ∧ byp ≤ total := by
  rw [← h]
  exact ⟨Nat.le_add_right rej byp, Nat.le_add_left byp rej⟩
-- witness: 37 20 17 rfl

theorem zeroBudgetInvariant (a b c d e : Nat)
    (ha : a = 0) (hb : b = 0) (hc : c = 0) (hd : d = 0) (he : e = 0) :
    a + b + c + d + e = 0 := by
  rw [ha, hb, hc, hd, he]
-- witness: 0 0 0 0 0 rfl rfl rfl rfl rfl

end Wave59AuditHorizonFlux
