import Init

def dot (a b : List Int) : Int := (List.zipWith (· * ·) a b).sum

def minor (rows : List (List Int)) (col : Nat) : List (List Int) :=
  rows.map (fun row => (row.take col) ++ (row.drop (col + 1)))

def det : Nat → List (List Int) → Int
  | 0, _ => 1
  | _, [] => 0
  | n+1, row :: rest =>
    (row.zipIdx.map (fun (v,j) => (if j % 2 == 0 then v else -v) * det n (minor rest j))).sum

def charge (m k : List Int) : Int := -(dot m k) / 2

theorem tadpole_orome_AdS : (34 + 166 : Nat) = 4 * 50 := by decide
#print axioms tadpole_orome_AdS

theorem tadpole_orome_dS : (34 + 166 : Nat) = 4 * 50 := by decide
#print axioms tadpole_orome_dS

theorem tadpole_aule_AdS : (40 + 160 : Nat) = 4 * 50 := by decide
#print axioms tadpole_aule_AdS

theorem tadpole_aule_dS : (40 + 160 : Nat) = 4 * 50 := by decide
#print axioms tadpole_aule_dS

def m_orome : List Int := [16, 12, (-10), (-30), (-14)]
def k_orome : List Int := [(-4), 4, 1, 3, (-1)]
def pNum_orome : List Int := [0, 1, 1, 0, 5]
theorem charge_orome : charge m_orome k_orome = 51 := by decide
#print axioms charge_orome

theorem flat_orome : dot k_orome pNum_orome = 0 := by decide
#print axioms flat_orome

def m_aule : List Int := [20, 4, 8, (-18), (-20)]
def k_aule : List Int := [(-5), (-1), 0, 1, (-1)]
def pNum_aule : List Int := [0, 1, 2, 1, 0]
theorem charge_aule : charge m_aule k_aule = 51 := by decide
#print axioms charge_aule

theorem flat_aule : dot k_aule pNum_aule = 0 := by decide
#print axioms flat_aule

def m_dkmmr : List Int := [0, 2, 4, 11, (-8)]
def k_dkmmr : List Int := [8, (-15), 11, (-2), 13]
def pNum_dkmmr : List Int := [14, 30, 101, 302, (-13)]
theorem charge_dkmmr : charge m_dkmmr k_dkmmr = 56 := by decide
#print axioms charge_dkmmr

theorem flat_dkmmr : dot k_dkmmr pNum_dkmmr = 0 := by decide
#print axioms flat_dkmmr

def m_orome_survivor : List Int := [4, 4, (-4), (-10), (-4)]
def k_orome_survivor : List Int := [(-2), 3, 2, 2, (-1)]
def pNum_orome_survivor : List Int := [0, 2, (-1), (-1), 2]
theorem charge_orome_survivor : charge m_orome_survivor k_orome_survivor = 10 := by decide
#print axioms charge_orome_survivor

theorem flat_orome_survivor : dot k_orome_survivor pNum_orome_survivor = 0 := by decide
#print axioms flat_orome_survivor

def m_aule_survivor : List Int := [4, 2, 2, (-16), (-4)]
def k_aule_survivor : List Int := [(-1), (-3), (-2), 1, (-2)]
def pNum_aule_survivor : List Int := [0, 4, (-3), 0, (-3)]
theorem charge_aule_survivor : charge m_aule_survivor k_aule_survivor = 11 := by decide
#print axioms charge_aule_survivor

theorem flat_aule_survivor : dot k_aule_survivor pNum_aule_survivor = 0 := by decide
#print axioms flat_aule_survivor

def minor_AdS_82 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 0], [(-1), 1, (-1), 0], [(-1), 0, 0, (-1)]]
theorem gram_nonzero_AdS_82 : det 4 minor_AdS_82 = (-4) := by decide
#print axioms gram_nonzero_AdS_82

def coef_AdS_82 : List (List Int) := [[(-4), 0, 0, 0], [0, (-4), 0, 0], [0, 0, (-4), 0], [0, 0, 0, (-4)], [0, (-4), (-4), 4], [2, 4, 2, 2], [2, 4, 6, (-2)]]
def rows_AdS_82 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 0], [(-1), 1, (-1), 0], [(-1), 0, 0, (-1)], [(-1), 0, 0, 1], [(-1), 1, 0, 1], [(-1), 0, 1, 0]]
theorem gram_upper_AdS_82 : (coef_AdS_82.map (fun a => rows_AdS_82.map (dot a))) = ([[(-24), 4, 4, 4, 4, 4, 4], [4, 4, (-4), 0, 0, (-4), 0], [4, (-4), 4, 0, 0, 0, (-4)], [4, 0, 0, 4, (-4), (-4), 0], [4, 0, 0, (-4), 4, 0, (-4)], [4, (-4), 0, (-4), 0, 4, 0], [4, 0, (-4), 0, (-4), 0, 4]] : List (List Int)) := by decide
#print axioms gram_upper_AdS_82

theorem local_pair_rank_AdS_82 : (4+2 : Nat) / 2 < 4 := by decide
#print axioms local_pair_rank_AdS_82

theorem compact_rank_AdS_82 : (88+4 : Nat) < 93 := by decide
#print axioms compact_rank_AdS_82

def minor_AdS_86 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 1], [(-1), 1, (-1), 0], [(-1), 1, 0, (-1)]]
theorem gram_nonzero_AdS_86 : det 4 minor_AdS_86 = (-1) := by decide
#print axioms gram_nonzero_AdS_86

def coef_AdS_86 : List (List Int) := [[(-1), 0, 0, 0], [0, (-1), 0, 0], [0, 0, (-1), 0], [0, 0, 0, (-1)], [(-1), (-3), (-2), (-2)], [1, 2, 2, 1], [1, 2, 1, 2]]
def rows_AdS_86 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 1], [(-1), 1, (-1), 0], [(-1), 1, 0, (-1)], [(-1), 0, 0, 0], [(-1), 0, 1, 0], [(-1), 0, 0, 1]]
theorem gram_upper_AdS_86 : (coef_AdS_86.map (fun a => rows_AdS_86.map (dot a))) = ([[(-6), 1, 1, 1, 1, 1, 1], [1, 1, (-1), (-1), 0, 0, 0], [1, (-1), 1, 0, 0, (-1), 0], [1, (-1), 0, 1, 0, 0, (-1)], [1, 0, 0, 0, 1, (-1), (-1)], [1, 0, (-1), 0, (-1), 1, 0], [1, 0, 0, (-1), (-1), 0, 1]] : List (List Int)) := by decide
#print axioms gram_upper_AdS_86

theorem local_pair_rank_AdS_86 : (4+2 : Nat) / 2 < 4 := by decide
#print axioms local_pair_rank_AdS_86

theorem compact_rank_AdS_86 : (88+4 : Nat) < 93 := by decide
#print axioms compact_rank_AdS_86

def minor_AdS_87 : List (List Int) := [[7, (-2), (-1)], [(-2), 0, 0], [(-1), 0, (-1)]]
theorem gram_nonzero_AdS_87 : det 3 minor_AdS_87 = (4) := by decide
#print axioms gram_nonzero_AdS_87

def coef_AdS_87 : List (List Int) := [[4, 0, 0], [0, 4, 0], [0, 0, 4], [0, 4, (-4)], [(-2), (-4), (-2)], [(-2), (-4), 2]]
def rows_AdS_87 : List (List Int) := [[7, (-2), (-1)], [(-2), 0, 0], [(-1), 0, (-1)], [(-1), 0, 1], [(-1), 1, 1], [(-2), 1, 0]]
theorem gram_upper_AdS_87 : (coef_AdS_87.map (fun a => rows_AdS_87.map (dot a))) = ([[28, (-8), (-4), (-4), (-4), (-8)], [(-8), 0, 0, 0, 4, 4], [(-4), 0, (-4), 4, 4, 0], [(-4), 0, 4, (-4), 0, 4], [(-4), 4, 4, 0, (-4), 0], [(-8), 4, 0, 4, 0, 0]] : List (List Int)) := by decide
#print axioms gram_upper_AdS_87

theorem local_pair_rank_AdS_87 : (3+2 : Nat) / 2 < 3 := by decide
#print axioms local_pair_rank_AdS_87

theorem compact_rank_AdS_87 : (88+3 : Nat) < 93 := by decide
#print axioms compact_rank_AdS_87

def minor_dS_82 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 0], [(-1), 1, (-1), 0], [(-1), 0, 0, (-1)]]
theorem gram_nonzero_dS_82 : det 4 minor_dS_82 = (-4) := by decide
#print axioms gram_nonzero_dS_82

def coef_dS_82 : List (List Int) := [[(-4), 0, 0, 0], [0, (-4), 0, 0], [0, 0, (-4), 0], [0, 0, 0, (-4)], [0, (-4), (-4), 4], [2, 4, 2, 2], [2, 4, 6, (-2)]]
def rows_dS_82 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 0], [(-1), 1, (-1), 0], [(-1), 0, 0, (-1)], [(-1), 0, 0, 1], [(-1), 1, 0, 1], [(-1), 0, 1, 0]]
theorem gram_upper_dS_82 : (coef_dS_82.map (fun a => rows_dS_82.map (dot a))) = ([[(-24), 4, 4, 4, 4, 4, 4], [4, 4, (-4), 0, 0, (-4), 0], [4, (-4), 4, 0, 0, 0, (-4)], [4, 0, 0, 4, (-4), (-4), 0], [4, 0, 0, (-4), 4, 0, (-4)], [4, (-4), 0, (-4), 0, 4, 0], [4, 0, (-4), 0, (-4), 0, 4]] : List (List Int)) := by decide
#print axioms gram_upper_dS_82

theorem local_pair_rank_dS_82 : (4+2 : Nat) / 2 < 4 := by decide
#print axioms local_pair_rank_dS_82

theorem compact_rank_dS_82 : (88+4 : Nat) < 93 := by decide
#print axioms compact_rank_dS_82

def minor_dS_86 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 1], [(-1), 1, (-1), 0], [(-1), 1, 0, (-1)]]
theorem gram_nonzero_dS_86 : det 4 minor_dS_86 = (-1) := by decide
#print axioms gram_nonzero_dS_86

def coef_dS_86 : List (List Int) := [[(-1), 0, 0, 0], [0, (-1), 0, 0], [0, 0, (-1), 0], [0, 0, 0, (-1)], [(-1), (-3), (-2), (-2)], [1, 2, 2, 1], [1, 2, 1, 2]]
def rows_dS_86 : List (List Int) := [[6, (-1), (-1), (-1)], [(-1), (-1), 1, 1], [(-1), 1, (-1), 0], [(-1), 1, 0, (-1)], [(-1), 0, 0, 0], [(-1), 0, 1, 0], [(-1), 0, 0, 1]]
theorem gram_upper_dS_86 : (coef_dS_86.map (fun a => rows_dS_86.map (dot a))) = ([[(-6), 1, 1, 1, 1, 1, 1], [1, 1, (-1), (-1), 0, 0, 0], [1, (-1), 1, 0, 0, (-1), 0], [1, (-1), 0, 1, 0, 0, (-1)], [1, 0, 0, 0, 1, (-1), (-1)], [1, 0, (-1), 0, (-1), 1, 0], [1, 0, 0, (-1), (-1), 0, 1]] : List (List Int)) := by decide
#print axioms gram_upper_dS_86

theorem local_pair_rank_dS_86 : (4+2 : Nat) / 2 < 4 := by decide
#print axioms local_pair_rank_dS_86

theorem compact_rank_dS_86 : (88+4 : Nat) < 93 := by decide
#print axioms compact_rank_dS_86

def minor_dS_87 : List (List Int) := [[7, (-2), (-1)], [(-2), 0, 0], [(-1), 0, (-1)]]
theorem gram_nonzero_dS_87 : det 3 minor_dS_87 = (4) := by decide
#print axioms gram_nonzero_dS_87

def coef_dS_87 : List (List Int) := [[4, 0, 0], [0, 4, 0], [0, 0, 4], [0, 4, (-4)], [(-2), (-4), (-2)], [(-2), (-4), 2]]
def rows_dS_87 : List (List Int) := [[7, (-2), (-1)], [(-2), 0, 0], [(-1), 0, (-1)], [(-1), 0, 1], [(-1), 1, 1], [(-2), 1, 0]]
theorem gram_upper_dS_87 : (coef_dS_87.map (fun a => rows_dS_87.map (dot a))) = ([[28, (-8), (-4), (-4), (-4), (-8)], [(-8), 0, 0, 0, 4, 4], [(-4), 0, (-4), 4, 4, 0], [(-4), 0, 4, (-4), 0, 4], [(-4), 4, 4, 0, (-4), 0], [(-8), 4, 0, 4, 0, 0]] : List (List Int)) := by decide
#print axioms gram_upper_dS_87

theorem local_pair_rank_dS_87 : (3+2 : Nat) / 2 < 3 := by decide
#print axioms local_pair_rank_dS_87

theorem compact_rank_dS_87 : (88+3 : Nat) < 93 := by decide
#print axioms compact_rank_dS_87
