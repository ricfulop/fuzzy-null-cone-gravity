import Init

namespace X24A

def flux (m k : List Int) : Int := -(List.zipWith (· * ·) m k).sum

def charge (h11 h21 q : Int) : Int := (2 + h11 + h21 - q) / 2

theorem dk751 :
    flux [4,4,0,-3,2,0,-2] [-4,-4,-3,2,-3,3,3] = 50 ∧ charge 51 7 50 = 5 := by decide

theorem dk5113 :
    flux [0,2,4,11,-8] [8,-15,11,-2,13] = 112 ∧ charge 113 5 112 = 4 := by decide

theorem mmns :
    flux [20,4,8,-18,-20] [-5,-1,0,1,-1] = 102 ∧ charge 93 5 102 = -1 := by decide

def mass (d : Int) := d * (d - 3)

theorem dgkt : [11,10,6,5,3,2].map mass = [88,70,18,10,0,-2] := by decide

theorem cfi_physical_flat :
    List.zipWith (fun (x y : Int) => 3 * (x-y)) [0,2,0,-2] [0,2,-2,0]
       = ([0,0,3,-3] : List Int).map (fun x => 2*x) ∧
    (0*0-3*2 : Int) ≠ 0 ∧ (4-2-1 : Nat) = 1 := by decide

theorem bf : ([11,10,6,5,3,2] : List Int).all (fun d => decide (4 * mass d ≥ -9)) = true := by decide

private theorem square_nonnegative (x : Int) : 0 ≤ x*x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hx' : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos hx' hx'

theorem gaussian (c d : Int) (h : c ≠ 0 ∨ d ≠ 0) : 1 ≤ c*c+d*d := by
  have hc := square_nonnegative c
  have hd := square_nonnegative d
  rcases h with h | h
  · have hn := Int.mul_ne_zero h h
    omega
  · have hn := Int.mul_ne_zero h h
    omega

theorem eisenstein (c d : Int) (h : c ≠ 0 ∨ d ≠ 0) : 1 ≤ c*c-c*d+d*d := by
  have hs := gaussian c d h
  have ht := square_nonnegative (c - d)
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm d c] at ht
  omega

theorem non_unimodular_lg : 2 * 16 = 32 ∧ 32 ≤ (40 : Nat) ∧ 4 * 9 = 36 ∧ 36 ≤ (40 : Nat) := by decide

def seedSlots : List (Nat × Nat) := [(113,5),(51,7),(81,5),(214,4),(93,5),(93,5),(150,8)]

theorem seeds : seedSlots.length = 7 ∧
    (seedSlots.filter fun (a,b) => a ≤ 120 && b ≤ 8).length = 5 ∧
    seedSlots.length + 200 = 207 := by decide

theorem disjoint_rank (n r : Nat) (hn : 1 ≤ n) (hr : r ≤ n)
    (h : n - 1 ≤ n - r) : r ≤ 1 := by omega

#print axioms dk751
#print axioms dk5113
#print axioms mmns
#print axioms dgkt
#print axioms cfi_physical_flat
#print axioms bf
#print axioms gaussian
#print axioms eisenstein
#print axioms non_unimodular_lg
#print axioms seeds
#print axioms disjoint_rank

end X24A
