/-! Integer consequences of the stated hypotheses. Geometry and the
    supergravity derivation enter as hypotheses, outside this certificate. -/

theorem joyce_example18 : 1 + 3 = 4 ∧ 3 + 4 = 7 := by decide -- J18

theorem ordinaryEH (base₂ base₃ delta₂ delta₃ b₂ b₃ : Nat)
    (h₂ : b₂ = base₂ + delta₂) (h₃ : b₃ = base₃ + delta₃) :
    b₂ ≥ base₂ ∧ b₃ ≥ base₃ := by
  exact ⟨h₂ ▸ Nat.le_add_right base₂ delta₂, h₃ ▸ Nat.le_add_right base₃ delta₃⟩

theorem rectangularTCS (neck plus minus bulk : Nat)
    (h₀ : neck ≥ 1) (h₁ : plus ≥ 1) (h₂ : minus ≥ 1) :
    1 + neck + plus + minus + bulk ≥ 4 := by omega -- TCS

theorem extraTwisted (neck matching bulk : Nat)
    (h₀ : neck ≥ 1) (h₁ : matching ≥ 1) :
    1 + neck + matching + bulk ≥ 3 := by omega -- ETCS

theorem mesonWitnessFails : ¬ (1 * 100 ≤ 9 * 5) := by decide -- MESON

theorem hydraTwo : 43 * (2 - 2) = 0 := by decide -- HYDRA2

theorem hydraLarger (n : Nat) (hn : 3 ≤ n) :
    30100 * (n - 2) > 17 * 49 * 16 := by omega -- HYDRA3

theorem orthogonalAxion (n₁ n₂ : Int) :
    n₁ * n₂ + n₂ * (-n₁) = 0 := by
  rw [Int.mul_neg, Int.mul_comm n₁ n₂]
  omega

theorem twoAxionPrior : 26 * 26 * 225 = 169 * 30 * 30 := by decide -- PRIOR

#print axioms joyce_example18
#print axioms ordinaryEH
#print axioms rectangularTCS
#print axioms extraTwisted
#print axioms mesonWitnessFails
#print axioms hydraTwo
#print axioms hydraLarger
#print axioms orthogonalAxion
#print axioms twoAxionPrior

theorem ftermCurvatureControl : 3 * 4 < 13 ∧ 4 * 13 < 2 * 7 * 4 := by decide -- FTERM
#print axioms ftermCurvatureControl
