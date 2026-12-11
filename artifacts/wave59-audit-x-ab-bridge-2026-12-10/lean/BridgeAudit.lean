namespace BridgeAudit

private theorem cancel_offset (r w d : Nat) (h : r + d = w + d) : r = w := by
  induction d with
  | zero => exact h
  | succ d ih => exact ih (Nat.succ.inj h)

theorem clock_shift_origin (r w d : Nat) : r + d = w + d ↔ r = w := by
  exact ⟨cancel_offset r w d, fun h => congrArg (fun n => n + d) h⟩


theorem halfline_membership (r w extra : Nat) (h : w + extra = r) : w ≤ r := by
  exact h ▸ Nat.le_add_right w extra


theorem shifted_cancel (r w d y : Nat) (h : r + w + d = y + d) : r + w = y := by
  exact cancel_offset (r + w) y d h


theorem opposite_shift_inverse {T : Type} (x : T) (f g fi gi : T → T)
    (hf : ∀ p, fi (f p) = p) (hg : ∀ p, gi (g p) = p) :
    fi (gi (g (f x))) = x := by
  rw [hg, hf]


theorem support_stays_above_wall (r wall x y : Nat) (h : wall ≤ r) :
    wall ≤ r + x + y := by
  exact Nat.le_trans (Nat.le_trans h (Nat.le_add_right r x)) (Nat.le_add_right (r + x) y)

theorem support_stays_below_wall (r wall x y : Nat) (h : r < wall) :
    r - x - y < wall := by
  exact Nat.lt_of_le_of_lt (Nat.le_trans (Nat.sub_le (r - x) y) (Nat.sub_le r x)) h

theorem shift_order_independent (r x y : Nat) : r + x + y = r + y + x := by
  rw [Nat.add_assoc, Nat.add_comm x y, ← Nat.add_assoc]

theorem intermediate_wall_asymmetry (r wall a b : Nat)
    (ha : r + a < wall) (hb : wall ≤ r + b) : a < b := by
  exact Nat.lt_of_add_lt_add_left (Nat.lt_of_lt_of_le ha hb)

theorem cutoff_advance_removes_channel (r q k : Nat) (hr : r < k)
    (hq : k ≤ r + q) : 0 < q := by
  exact Nat.lt_of_add_lt_add_left (show r + 0 < r + q from Nat.lt_of_lt_of_le hr hq)


theorem doubled_wall_label (j j₀ r : Nat) (h : r < 2 * (j - j₀)) :
    ¬ 2 * (j - j₀) ≤ r := by
  exact fun hw => Nat.lt_irrefl r (Nat.lt_of_lt_of_le h hw)


theorem finite_budget_split (floor curve bound : Nat)
    (hf : floor ≤ bound) (hc : curve ≤ bound) : floor + curve ≤ 2 * bound := by
  rw [Nat.two_mul]
  exact Nat.add_le_add hf hc

theorem left_shift_adds_delay (base shift : Nat) (hs : 0 < shift) :
    base < base + shift := by
  exact Nat.lt_add_of_pos_right hs

theorem compression_and_dark_bound (el dark shift limit : Nat)
    (he : 0 < el) (hd : dark + shift < limit) : 0 < (el, dark + shift).1 ∧
    (el, dark + shift).2 < limit := by
  exact ⟨he, hd⟩


theorem matched_rotation_cancels {T : Type} (q : T) (a transport undo : T → T)
    (h : ∀ v, undo (transport v) = v) : undo (transport (a q)) = a q := by
  exact h (a q)


theorem zero_rotation_unchanged (q a : Nat) : q + (a - a) = q := by
  rw [Nat.sub_self, Nat.add_zero]

theorem one_sided_vs_two_sided (q a b : Nat) :
    q + a - b ≤ q + a := by
  exact Nat.sub_le (q + a) b

theorem compression_ignores_dark_shift (el dark shift : Nat) :
    (el, dark + shift).1 = el := by
  rfl

theorem compression_does_not_certify_dark (el d limit : Nat) (he : el > 0) (hd : d < limit) :
    (el, d).1 > 0 ∧ (el, d).2 < limit := by
  exact ⟨he, hd⟩

theorem discrete_crossing_twice (s reflected twice total : Nat)
    (h : s + reflected = total) (h' : reflected + twice = total) : twice = s := by
  apply cancel_offset twice s reflected
  exact (Nat.add_comm twice reflected).trans (h'.trans h.symm)


theorem strip_midpoint_width (q threshold excess : Nat) (h₀ : q = threshold + excess)
    (h : q < 2 * threshold) : excess < threshold := by
  rw [Nat.two_mul, h₀] at h
  exact Nat.lt_of_add_lt_add_left h


theorem regge_transfer_reduces_bound (q umax : Nat) (hq : 0 < q) (hu : 0 < umax) :
    2 * umax - 2 * q < 2 * umax := by
  exact Nat.sub_lt (Nat.mul_pos (Nat.zero_lt_succ 1) hu) (Nat.mul_pos (Nat.zero_lt_succ 1) hq)

theorem spectrum_middle_intersection (floor x ceiling : Nat)
    (hl : floor < x) (hu : x < ceiling) : floor + 1 < ceiling := by
  exact Nat.lt_of_le_of_lt hl hu

theorem cavity_cost_doubles (p q : Nat) (hp : p < q) : 2*p < 2*q := by
  exact Nat.mul_lt_mul_of_pos_left hp (Nat.zero_lt_succ 1)

theorem regulator_pair_has_distinct_labels (q : Nat) : (q, q + 1).1 ≠ (q, q + 1).2 := by
  exact Nat.ne_of_lt (Nat.lt_succ_self q)

end BridgeAudit
