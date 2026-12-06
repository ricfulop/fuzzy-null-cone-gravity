import Init

def colorDim (n : Nat) := n^2 - 1
def fermionDim (n : Nat) := 16 * colorDim n
def ward (n : Nat) := 18 * colorDim n
def gramRankCeiling (n : Nat) := min 10 (colorDim n)

theorem fermion_sizes : fermionDim 2 = 48 ∧ fermionDim 3 = 128 ∧ fermionDim 4 = 240 := by decide

theorem ward_targets : ward 2 = 54 ∧ ward 3 = 144 ∧ ward 4 = 270 := by decide

theorem ward_count (n : Nat) : 10 * colorDim n + 8 * colorDim n = ward n := by
  unfold ward
  omega

theorem gram_rank_bound (n r : Nat) (h1 : r ≤ 10) (h2 : r ≤ colorDim n) :
    r ≤ gramRankCeiling n := by
  exact Nat.le_min.mpr ⟨h1, h2⟩

theorem gram_rank_ceilings : gramRankCeiling 2 = 3 ∧ gramRankCeiling 3 = 8 ∧
    gramRankCeiling 4 = 10 := by decide

theorem independent_caps_sum : 720 + 7200 + 900 + 2700 + 9000 + 9000 = 29520 := by decide

theorem hard_cap_controller (t : Nat) (h : t ≤ 28680) : t + 120 ≤ 28800 := by omega

theorem chunk_buffer : 1550 < 30 * 60 := by decide

#print axioms fermion_sizes
#print axioms ward_targets
#print axioms ward_count
#print axioms gram_rank_bound
#print axioms gram_rank_ceilings
#print axioms independent_caps_sum
#print axioms hard_cap_controller
#print axioms chunk_buffer
