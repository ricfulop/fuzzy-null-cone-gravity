import Init

theorem graph_obstruction :
    (157199 * 3 + 2893680 : Int) % 1157472 = 1050333 ∧
    (1050333 : Int) ≠ 0 := by decide

theorem split_obstruction :
    ((20483 : Int) - 96456) = -75973 ∧
    (-75973 : Int) % 96456 ≠ 0 := by decide

theorem family_congruence (n k : Int)
    (h : 157199*n + 2893680 = 1157472*k) :
    n = 578736 + 1157472*(287183*k - 39003*n - 717958) := by omega

theorem family_lower_bound (n k : Int)
    (positive : 0 < n) (h : 157199*n + 2893680 = 1157472*k) :
    578736 ≤ n := by
  have congruence := family_congruence n k h
  omega

theorem family_attains :
    (157199*578736 + 2893680 : Int) = 1157472*78602 := by decide

theorem tadpole_arithmetic :
    (840 : Int) = 35*24 ∧ 35*128608 - 654253 = 3847027 ∧
    (3847027 : Int) % 128608 ≠ 0 := by decide

theorem budget_bound :
    (654253*7*7 : Int) ≤ 35*1157472 ∧
    (35*1157472 : Int) < 654253*8*8 := by decide

#print axioms graph_obstruction
#print axioms split_obstruction
#print axioms family_congruence
#print axioms family_lower_bound
#print axioms family_attains
#print axioms tadpole_arithmetic
#print axioms budget_bound
