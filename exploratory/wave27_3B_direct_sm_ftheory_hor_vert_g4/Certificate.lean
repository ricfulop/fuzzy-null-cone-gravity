/- Arithmetic and phase-charge consequences of the reduced W27-3B data.
   The geometric embedding, matrix extraction and EFT assumptions are external. -/

theorem squared_saturation_index_keeps_79 (index : Int)
    (hsquare : ∃ detSat : Int, index * index * detSat = 8190720)
    (hindex : 79 ∣ index) : False := by
  obtain ⟨k, hk⟩ := hindex
  obtain ⟨d, hd⟩ := hsquare
  rw [hk] at hd
  have hdiv : (79 * 79 : Int) ∣ 8190720 := by
    refine ⟨k * k * d, ?_⟩
    rw [← hd]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  have hno : ¬ ((79 * 79 : Int) ∣ 8190720) := by decide
  exact hno hdiv

theorem doubled_class_keeps_395 :
    (9480 : Int) % 2 = 0 ∧ (9480 / 2 : Int) % 395 = 0 := by decide

theorem wu_primary_residues :
    ((8 * 79 + 32 * 5 : Int) % 790 = 2) ∧
    ((2 * 395 - 2 : Int) % 790 = 788) := by decide

theorem half_integral_charge_cannot_cancel_residue (k n : Int) :
    8 * 13429 - 395 * k ≠ 8 * 395 * n := by omega

theorem self_dual_charge_window (qNum n : Int)
    (hEq : qNum + 395 * n = 13429) (hQ : 0 ≤ qNum) (hN : 0 ≤ n) :
    n ≤ 33 ∧ 394 ≤ qNum ∧ qNum ≤ 13429 ∧ qNum % 395 = 394 := by
  refine ⟨by omega, by omega, by omega, ?_⟩
  have hmod := congrArg (fun z : Int => z % 395) hEq
  change (qNum + 395 * n) % 395 = 13429 % 395 at hmod
  rwa [Int.add_mul_emod_self_left] at hmod

theorem nef_sum_one_colour (n2 n3 : Int) (h : 0 < n2 + n3) :
    2 * (4 - 2 - 2) - n2 - n3 < 0 := by omega

theorem nef_sum_two_colour (n2 n3 : Int) (h2 : 0 < n2) (h3 : 0 < n3) :
    2 * (4 - 2 - 2) - n2 - 2 * n3 < 0 := by omega

def phasePair (i j : Nat) (_bulk small1 small2 : Int) : Int :=
  (if i = 1 then small1 else if i = 2 then small2 else 0) -
  (if j = 1 then small1 else if j = 2 then small2 else 0)

theorem bulk_shift_in_phase_pairs (i j : Nat) (bulk shift small1 small2 : Int) :
    phasePair i j (bulk + shift) small1 small2 =
    phasePair i j bulk small1 small2 := Eq.refl _

theorem exceptional_charge_rank_defect_two :
    (2 : Nat) - 1 = 1 := by decide

theorem exceptional_charge_rank_defect_three :
    (3 : Nat) - 2 = 1 := by decide
