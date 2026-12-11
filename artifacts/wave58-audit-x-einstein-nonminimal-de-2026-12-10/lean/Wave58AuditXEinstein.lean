namespace Wave58AuditXEinstein

private theorem mulAddRight (a b c : Nat) : (a + b) * c = a * c + b * c :=
  calc
    (a + b) * c = c * (a + b) := Nat.mul_comm (a + b) c
    _ = c * a + c * b := Nat.mul_add c a b
    _ = a * c + b * c := by rw [Nat.mul_comm c a, Nat.mul_comm c b]

private theorem addSubRight (a b : Nat) : a + b - b = a := by
  induction b with
  | zero => rfl
  | succ n ih =>
    change (a + n + 1) - (n + 1) = a
    rw [Nat.succ_sub_succ]
    exact ih

private theorem subPos : ∀ a b : Nat, a < b → 0 < b - a := by
  intro a
  induction a with
  | zero =>
    intro b h
    exact h
  | succ a ih =>
    intro b h
    cases b with
    | zero => exact False.elim (Nat.not_lt_zero _ h)
    | succ b =>
      rw [Nat.succ_sub_succ]
      exact ih b (Nat.lt_of_succ_lt_succ h)

private theorem mulAssocNat (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ n ih =>
    change (a * b) * n + a * b = a * (b * n + b)
    rw [ih, Nat.mul_add]

private theorem mulPosPos (a b : Nat) (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  cases a with
  | zero => exact False.elim (Nat.lt_irrefl 0 ha)
  | succ m =>
    cases b with
    | zero => exact False.elim (Nat.lt_irrefl 0 hb)
    | succ n =>
      change 0 < (m + 1) * n + (m + 1)
      exact Nat.lt_of_lt_of_le (Nat.succ_pos m) (Nat.le_add_left (m + 1) ((m + 1) * n))

private theorem subAddCancel : ∀ a b : Nat, b ≤ a → (a - b) + b = a := by
  intro a b
  induction b generalizing a with
  | zero =>
    intro _
    rfl
  | succ b ih =>
    intro h
    cases a with
    | zero => exact False.elim (Nat.not_succ_le_zero b h)
    | succ a =>
      rw [Nat.succ_sub_succ]
      change ((a - b) + b) + 1 = a + 1
      exact congrArg Nat.succ (ih a (Nat.le_of_succ_le_succ h))

private theorem leOfAddLeAddRight (a b c : Nat) (h : a + c ≤ b + c) : a ≤ b := by
  induction c with
  | zero => exact h
  | succ n ih => exact ih (Nat.le_of_succ_le_succ h)

private theorem twoMulSubTwoMul : ∀ m k : Nat, k ≤ m → (2 * m + 1) - 2 * k = 2 * (m - k) + 1 := by
  intro m k h
  induction k generalizing m with
  | zero => rfl
  | succ k ih =>
    cases m with
    | zero => exact False.elim (Nat.not_succ_le_zero k h)
    | succ m =>
      have hkm : k ≤ m := Nat.le_of_succ_le_succ h
      have h1 : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by
        rw [Nat.mul_succ, Nat.add_assoc, Nat.add_comm 2 1, ← Nat.add_assoc]
      have h2 : 2 * (k + 1) = 2 * k + 2 := Nat.mul_succ 2 k
      rw [h1, h2, Nat.succ_sub_succ, Nat.succ_sub_succ, Nat.succ_sub_succ]
      exact ih m hkm

private theorem evenNeOdd : ∀ k n : Nat, 2 * k ≠ 2 * n + 1 := by
  intro k
  induction k with
  | zero =>
    intro n h
    exact Nat.noConfusion h
  | succ k ih =>
    intro n h
    cases n with
    | zero =>
      have h1 : 2 * k + 2 = 1 := h
      exact Nat.noConfusion (Nat.succ.inj h1)
    | succ n =>
      have h1 : 2 * k + 2 = (2 * n + 1) + 2 := by
        rw [Nat.mul_succ] at h
        rw [Nat.mul_succ, Nat.add_assoc, Nat.add_comm 2 1, ← Nat.add_assoc] at h
        exact h
      exact ih n (Nat.succ.inj (Nat.succ.inj h1))

theorem horndeskiQsStrictPos (F q : Nat) (hF : 0 < F) :
    0 < 2 * F + 3 * q := by
  have h2F : 0 < 2 * F := mulPosPos 2 F (Nat.succ_pos 1) hF
  exact Nat.lt_of_lt_of_le h2F (Nat.le_add_right (2 * F) (3 * q))
-- witness: 2 3 (Nat.succ_pos 1)

theorem einsteinKineticMargin (F q : Nat) :
    F ≤ 2 * F + 3 * q := by
  have hF2 : F ≤ 2 * F := by
    rw [Nat.mul_comm 2 F, Nat.mul_succ, Nat.mul_one]
    exact Nat.le_add_right F F
  exact Nat.le_trans hF2 (Nat.le_add_right (2 * F) (3 * q))
-- witness: 2 3

theorem conformalLensingIdentity (F q : Nat) :
    ((F + 2 * q) + (F + q)) * (2 * F + 4 * q) = (2 * F + 3 * q) * (2 * (F + 2 * q)) := by
  have hL : (F + 2 * q) + (F + q) = 2 * F + 3 * q := by
    calc
      (F + 2 * q) + (F + q) = ((F + 2 * q) + F) + q := (Nat.add_assoc (F + 2 * q) F q).symm
      _ = (F + (F + 2 * q)) + q := by rw [Nat.add_comm (F + 2 * q) F]
      _ = ((F + F) + 2 * q) + q := by rw [← Nat.add_assoc F F (2 * q)]
      _ = (F + F) + (2 * q + q) := Nat.add_assoc (F + F) (2 * q) q
      _ = 2 * F + 3 * q := by
        rw [Nat.mul_comm 2 F, Nat.mul_succ, Nat.mul_one]
        rw [Nat.mul_comm 2 q, Nat.mul_comm 3 q, Nat.mul_succ q 2]
  have hR : 2 * F + 4 * q = 2 * (F + 2 * q) := by
    rw [Nat.mul_add 2 F (2 * q), ← mulAssocNat 2 2 q]
  rw [hL, hR]
-- witness: 2 3

theorem ppnSlipComplement (F q : Nat) :
    (F + q) + q = F + 2 * q := by
  rw [Nat.mul_comm 2 q, Nat.mul_succ, Nat.mul_one, Nat.add_assoc]
-- witness: 2 3

theorem geffExceedsGtensor (F q : Nat) (hq : 0 < q) :
    2 * F + 3 * q < 2 * F + 4 * q := by
  have h : 2 * F + 4 * q = (2 * F + 3 * q) + q := by
    rw [Nat.mul_comm 3 q, Nat.mul_comm 4 q, Nat.mul_succ q 3, Nat.add_assoc]
  rw [h]
  exact Nat.lt_add_of_pos_right hq
-- witness: 2 3 (Nat.succ_pos 2)

theorem friedmannF0Rescaling (F0 E2 Fz m r v : Nat) (h : Fz * E2 = m + r + v) :
    Fz * (F0 * E2) = F0 * m + F0 * r + F0 * v := by
  calc
    Fz * (F0 * E2) = (Fz * F0) * E2 := (mulAssocNat Fz F0 E2).symm
    _ = (F0 * Fz) * E2 := by rw [Nat.mul_comm Fz F0]
    _ = F0 * (Fz * E2) := mulAssocNat F0 Fz E2
    _ = F0 * (m + r + v) := congrArg (F0 * ·) h
    _ = F0 * (m + r) + F0 * v := Nat.mul_add F0 (m + r) v
    _ = F0 * m + F0 * r + F0 * v := by rw [Nat.mul_add F0 m r]
-- witness: 2 5 3 4 5 6 rfl

theorem apparentPhantomCrossing (F0 E2 X m r : Nat) (h : 3 * m + 4 * r < 2 * F0 * E2 * X) :
    0 < 2 * F0 * E2 * X - (3 * m + 4 * r) := by
  exact subPos (3 * m + 4 * r) (2 * F0 * E2 * X) h
-- witness: 2 3 4 1 1 (Nat.lt_of_lt_of_le (Nat.lt_succ_self 7) (Nat.le_add_right 8 40))

theorem rdRatioScaleInvariance (dm rd scale : Nat) :
    (scale * dm) * rd = dm * (scale * rd) := by
  calc
    (scale * dm) * rd = scale * (dm * rd) := mulAssocNat scale dm rd
    _ = (dm * rd) * scale := Nat.mul_comm scale (dm * rd)
    _ = dm * (rd * scale) := mulAssocNat dm rd scale
    _ = dm * (scale * rd) := by rw [Nat.mul_comm rd scale]
-- witness: 2 3 5

theorem rdInflationStrictMonotone (rd num den : Nat) (hrd : 0 < rd) (h : den < num) :
    rd * den < rd * num := by
  have hd : 0 < num - den := subPos den num h
  have hsum : den + (num - den) = num := by
    have hle : den ≤ num := Nat.le_of_lt h
    rw [Nat.add_comm]
    exact subAddCancel num den hle
  calc
    rd * den < rd * den + rd * (num - den) := Nat.lt_add_of_pos_right (mulPosPos rd (num - den) hrd hd)
    _ = rd * (den + (num - den)) := (Nat.mul_add rd den (num - den)).symm
    _ = rd * num := congrArg (rd * ·) hsum
-- witness: 3 5 4 (Nat.succ_pos 2) (Nat.lt_succ_self 4)

theorem cassiniMarginPositive (F q : Nat) (h : q * 1000000 < 23 * (F + 2 * q)) :
    0 < 23 * (F + 2 * q) - q * 1000000 := by
  exact subPos (q * 1000000) (23 * (F + 2 * q)) h
-- witness: 100000 1 (Nat.lt_of_lt_of_le (Nat.lt_succ_self 1000000) (Nat.le_add_right 1000001 1300045))

theorem bbnUpperWindow (g0 gbbn d : Nat) (heq : 10 * gbbn = 10 * g0 + d) (hd : d ≤ g0) :
    10 * gbbn ≤ 11 * g0 := by
  rw [heq]
  have h11 : 11 * g0 = 10 * g0 + g0 := by
    rw [Nat.mul_comm 11 g0, Nat.mul_succ g0 10, Nat.mul_comm g0 10]
  rw [h11]
  exact Nat.add_le_add_left hd (10 * g0)
-- witness: 100 105 50 rfl (Nat.le_add_right 50 50)

theorem bbnLowerWindow (g0 gbbn d : Nat) (heq : 10 * gbbn + d = 10 * g0) (hd : d ≤ g0) :
    9 * g0 ≤ 10 * gbbn := by
  have h10 : 9 * g0 + g0 = 10 * g0 := by
    rw [Nat.mul_comm 9 g0, Nat.mul_comm 10 g0, Nat.mul_succ g0 9]
  have hle : 9 * g0 + d ≤ 10 * gbbn + d := by
    rw [heq, ← h10]
    exact Nat.add_le_add_left hd (9 * g0)
  exact leOfAddLeAddRight (9 * g0) (10 * gbbn) d hle
-- witness: 100 95 50 rfl (Nat.le_add_right 50 50)

theorem expBransDickeQsPos (F b : Nat) (hF : 0 < F) :
    0 < F * (2 + 3 * b * b) := by
  have h2 : 0 < 2 + 3 * b * b := Nat.lt_of_lt_of_le (Nat.succ_pos 1) (Nat.le_add_right 2 (3 * b * b))
  exact mulPosPos F (2 + 3 * b * b) hF h2
-- witness: 2 3 (Nat.succ_pos 1)

theorem linearSunCurvaturePos (m2 : Nat) (hm : 0 < m2) :
    105 * (2 * m2) < 105 * (2 * m2) + 17 * m2 * m2 := by
  have h1 : 0 < 17 * m2 := mulPosPos 17 m2 (Nat.succ_pos 16) hm
  have h2 : 0 < 17 * m2 * m2 := mulPosPos (17 * m2) m2 h1 hm
  exact Nat.lt_add_of_pos_right h2
-- witness: 2 (Nat.succ_pos 1)

theorem s3CommutingPairDecomp (n1 n2 n3 : Nat) :
    6 * n1 + 3 * n2 + 2 * n3 = 2 * (3 * n1 + n3) + 3 * n2 := by
  calc
    6 * n1 + 3 * n2 + 2 * n3 = 6 * n1 + (3 * n2 + 2 * n3) := Nat.add_assoc (6 * n1) (3 * n2) (2 * n3)
    _ = 6 * n1 + (2 * n3 + 3 * n2) := by rw [Nat.add_comm (3 * n2) (2 * n3)]
    _ = (6 * n1 + 2 * n3) + 3 * n2 := (Nat.add_assoc (6 * n1) (2 * n3) (3 * n2)).symm
    _ = (2 * (3 * n1) + 2 * n3) + 3 * n2 := by rw [← mulAssocNat 2 3 n1]
    _ = 2 * (3 * n1 + n3) + 3 * n2 := by rw [← Nat.mul_add 2 (3 * n1) n3]
-- witness: 1 2 3

theorem spinFourReflectionEvenPairs (k : Nat) :
    (4 * k) * (4 * k + 1) = 4 * (k * (4 * k + 1)) := by
  exact mulAssocNat 4 k (4 * k + 1)
-- witness: 2

theorem spinTwoReflectionOddHalf (k : Nat) :
    (4 * k + 2) * (4 * k + 3) = 2 * (2 * (4 * k * k + 5 * k + 1) + 1) := by
  calc
    (4 * k + 2) * (4 * k + 3)
      = (4 * k) * (4 * k + 3) + 2 * (4 * k + 3) := mulAddRight (4 * k) 2 (4 * k + 3)
    _ = ((4 * k) * (4 * k) + (4 * k) * 3) + (2 * (4 * k) + 6) := by
        rw [Nat.mul_add (4 * k) (4 * k) 3, Nat.mul_add 2 (4 * k) 3]
    _ = (16 * k * k + 12 * k) + (8 * k + 6) := by
        have h1 : (4 * k) * (4 * k) = 16 * k * k := by
          calc
            (4 * k) * (4 * k) = 4 * (k * (4 * k)) := mulAssocNat 4 k (4 * k)
            _ = 4 * ((k * 4) * k) := by rw [← mulAssocNat k 4 k]
            _ = 4 * ((4 * k) * k) := by rw [Nat.mul_comm k 4]
            _ = 4 * (4 * (k * k)) := by rw [mulAssocNat 4 k k]
            _ = (4 * 4) * (k * k) := (mulAssocNat 4 4 (k * k)).symm
            _ = 16 * k * k := (mulAssocNat 16 k k).symm
        have h2 : (4 * k) * 3 = 12 * k := by
          rw [Nat.mul_comm (4 * k) 3, ← mulAssocNat 3 4 k]
        have h3 : 2 * (4 * k) = 8 * k := (mulAssocNat 2 4 k).symm
        rw [h1, h2, h3]
    _ = 16 * k * k + 20 * k + 6 := by
        calc
          (16 * k * k + 12 * k) + (8 * k + 6)
            = ((16 * k * k + 12 * k) + 8 * k) + 6 := (Nat.add_assoc (16 * k * k + 12 * k) (8 * k) 6).symm
          _ = (16 * k * k + (12 * k + 8 * k)) + 6 := by rw [Nat.add_assoc (16 * k * k) (12 * k) (8 * k)]
          _ = 16 * k * k + 20 * k + 6 := by rw [← mulAddRight 12 8 k]
    _ = 2 * (2 * (4 * k * k + 5 * k + 1) + 1) := by
        rw [Nat.mul_add 2 (2 * (4 * k * k + 5 * k + 1)) 1]
        rw [← mulAssocNat 2 2 (4 * k * k + 5 * k + 1)]
        rw [Nat.mul_add 4 (4 * k * k + 5 * k) 1, Nat.mul_add 4 (4 * k * k) (5 * k)]
        rw [← mulAssocNat 4 (4 * k) k, ← mulAssocNat 4 4 k]
        rw [← mulAssocNat 4 5 k, Nat.add_assoc (16 * k * k + 20 * k) 4 2]
-- witness: 2

theorem s3OddBosonLift (u v m : Nat) (h : u + (2 * v + 1) = 3 * (2 * m + 1)) :
    2 * u + 2 * (2 * v + 1) = 6 * (2 * m + 1) := by
  calc
    2 * u + 2 * (2 * v + 1) = 2 * (u + (2 * v + 1)) := (Nat.mul_add 2 u (2 * v + 1)).symm
    _ = 2 * (3 * (2 * m + 1)) := congrArg (2 * ·) h
    _ = 6 * (2 * m + 1) := (mulAssocNat 2 3 (2 * m + 1)).symm
-- witness: 6 1 1 rfl

theorem s3EvenFermionLift (a b k : Nat) (h : a + 2 * b = 3 * k) :
    4 * a + 2 * (4 * b) = 6 * (2 * k) := by
  calc
    4 * a + 2 * (4 * b) = 4 * a + 4 * (2 * b) := by
      rw [← mulAssocNat 2 4 b, ← mulAssocNat 4 2 b]
    _ = 4 * (a + 2 * b) := (Nat.mul_add 4 a (2 * b)).symm
    _ = 4 * (3 * k) := congrArg (4 * ·) h
    _ = (4 * 3) * k := (mulAssocNat 4 3 k).symm
    _ = (6 * 2) * k := rfl
    _ = 6 * (2 * k) := mulAssocNat 6 2 k
-- witness: 1 1 1 rfl

theorem oddMinusEvenIsOdd (m k : Nat) (h : k ≤ m) :
    (2 * m + 1) - 2 * k = 2 * (m - k) + 1 := by
  exact twoMulSubTwoMul m k h
-- witness: 5 2 (Nat.le_add_right 2 3)

theorem exactTwistedGapThreshold (r2 : Nat) (h : 27 < r2) :
    21 < r2 := by
  exact Nat.lt_trans (Nat.lt_of_lt_of_le (Nat.lt_succ_self 21) (Nat.le_add_right 22 5)) h
-- witness: 64 (Nat.lt_of_lt_of_le (Nat.lt_succ_self 27) (Nat.le_add_right 28 36))

theorem z2LevelMatchingMod8 (a b : Nat) :
    4 * (2 * a + 1) + 4 * (2 * b) = 8 * (a + b) + 4 := by
  calc
    4 * (2 * a + 1) + 4 * (2 * b) = (8 * a + 4) + 8 * b := by
      rw [Nat.mul_add 4 (2 * a) 1, ← mulAssocNat 4 2 a, ← mulAssocNat 4 2 b]
    _ = (8 * a + 8 * b) + 4 := by
      rw [Nat.add_assoc (8 * a) 4 (8 * b), Nat.add_comm 4 (8 * b), ← Nat.add_assoc (8 * a) (8 * b) 4]
    _ = 8 * (a + b) + 4 := by rw [← Nat.mul_add 8 a b]
-- witness: 2 3

theorem z3LevelMatchingDiv (p q k : Nat) (h : 4 * p + q = 6 * k + 4) :
    (4 * p + q) - 4 = 6 * k := by
  rw [h, addSubRight]
-- witness: 1 6 1 rfl

theorem gaugeVectorTraceComplement (k : Nat) (h : 3 * k ≤ 16) :
    (16 - 3 * k) + 3 * k = 16 := by
  exact subAddCancel 16 (3 * k) h
-- witness: 2 (Nat.le_add_right 6 10)

theorem positiveSpectrumMissesMinus129 (nb nf : Nat) (h : nf < nb) :
    129 < (nb - nf) + 129 := by
  have hd : 0 < nb - nf := subPos nf nb h
  exact Nat.lt_add_of_pos_left hd
-- witness: 669 320 (Nat.lt_of_lt_of_le (Nat.lt_succ_self 320) (Nat.le_add_right 321 348))

theorem evenMagnitudeNever129 (k : Nat) :
    2 * k ≠ 129 := by
  exact evenNeOdd k 64
-- witness: 82

theorem tamperBypassBreaksTotal (rej acc tot : Nat) (hsum : rej + acc = tot) (hacc : 0 < acc) :
    rej < tot := by
  rw [← hsum]
  exact Nat.lt_add_of_pos_right hacc
-- witness: 26 5 31 rfl (Nat.succ_pos 4)

theorem cplGapStrictObstruction (chiModel chiCpl gap : Nat) (heq : chiCpl + gap = chiModel) (hgap : 0 < gap) :
    chiCpl < chiModel := by
  rw [← heq]
  exact Nat.lt_add_of_pos_right hgap
-- witness: 1647 1645 2 rfl (Nat.succ_pos 1)

end Wave58AuditXEinstein
