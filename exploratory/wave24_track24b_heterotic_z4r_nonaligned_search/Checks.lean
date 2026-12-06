import Init

def dot (a b : List Int) : Int :=
  (a.zip b).foldl (fun s p => s + p.1 * p.2) 0

def separator : List Int := [0, 0, 0, 1, 0, 0, 1, 0, 1]
def initial : List (List Int) := [[0, 1, 0, 0, 0, 0, 0, 0, 0], [0, -1, 0, 0, 0, 0, 0, 0, 0], [0, 1, -2, 0, 0, 0, 0, 0, 0], [0, -1, 2, 0, 0, 0, 0, 0, 0], [-2, 1, 0, 1, 2, 0, 0, 0, -1], [-3, 1, 2, 1, 2, 0, 0, 0, -1], [1, -1, -1, 0, 1, -1, -1, 0, 1], [0, -1, -1, 0, 1, -2, 1, 0, 1], [-2, 1, -1, 1, 2, 0, 0, 0, -1], [-2, 1, -1, 1, 2, 0, 0, 0, -1], [-3, 1, 1, 1, 2, 0, 0, 0, -1], [-3, 1, 1, 1, 2, 0, 0, 0, -1], [1, -1, -1, 0, 0, 0, 0, 0, 0], [1, -1, -1, 0, 0, 0, 0, 0, 0], [0, -1, -1, 0, 0, -1, 2, 0, 0], [0, -1, -1, 0, 0, -1, 2, 0, 0], [3, -1, 0, -1, -1, -1, -1, 0, 2], [3, -1, 0, -1, -1, -1, -1, 0, 2], [-3, 1, 2, 1, 1, 1, 1, 0, -2], [-3, 1, 2, 1, 1, 1, 1, 0, -2], [3, -1, 0, -1, -2, 0, 0, 0, 1], [3, -1, -1, -1, -2, 0, 0, 0, 1], [3, -1, -1, -1, -2, 0, 0, 0, 1], [0, 0, -3, 0, 1, 2, -1, 0, 1], [2, -1, 1, -1, -3, 1, 1, 0, 0], [4, -1, -3, -1, -1, -1, -1, 0, 2], [0, 0, -2, 0, 0, 0, 0, 2, 0], [4, -1, -3, -1, -1, -1, -1, 0, 2], [4, -1, -3, -1, -1, -1, -1, 0, 2], [8, -2, -4, -2, -2, -2, -2, -2, 4], [4, -1, -3, -1, -1, -1, -1, 0, 2], [2, -1, 1, -1, -3, 1, 1, 0, 0], [4, -1, -3, -1, -1, -1, -1, 0, 2], [8, -2, -4, -2, -2, -2, -2, -2, 4], [4, -1, -3, -1, -1, -1, -1, 0, 2], [4, -1, -3, -1, -1, -1, -1, 0, 2], [0, 0, -2, 0, 0, 0, 0, 2, 0], [4, -1, -3, -1, -1, -1, -1, 0, 2]]
def target : List Int := [-120, 36, 60, 36, 60, 12, 12, 0, -48]
def targetValue : Int := 0

theorem farkas_data :
    (initial.all (fun r => decide (0 ≤ dot r separator))) = true ∧
    dot target separator = targetValue ∧ targetValue ≤ 0 := by decide

def numerator : List Int := [0, 0, 0, 0, 0, 0, 2, 0, 1]
def character : List Int := [0, 1, 0, 0, 0, 0, 0, 0, 0]
def geometric : Int := 0
def modulus : Int := 4

theorem neutral_phase :
    (dot numerator character + geometric) % modulus = 0 := by decide

def edges : List (Nat × Nat) := [(0, 1), (1, 0), (1, 2), (1, 3), (1, 4), (1, 5), (2, 1), (3, 1), (4, 0), (4, 2), (4, 3), (4, 4), (4, 5), (5, 0), (5, 2), (5, 3), (5, 4), (5, 5)]
def left : List Nat := [1, 4, 5]
def right : List Nat := [1]
def bound : Nat := 4

theorem higgs_cover :
    edges.all (fun p => left.contains p.1 || right.contains p.2) = true ∧
    left.length + right.length = bound := by decide

def witnessPowers : List Int := [5, 1, 3, 1, 1, 3, 9, 1, 1, 77, 1, 1, 1, 1, 1, 1, 1, 5, 18, 1, 1, 1, 1, 1, 1, 1, 1]
def witnessChargeColumns : List (List Int) := [[0, 0, 0, 0, -2, -1, 0, 1, 0, -3, -3, 1, 1, 0, 0, 3, 4, 9, 2, 7, 7, -1, -1, 4, 4, 4, 4], [1, -1, 1, -1, 1, 0, 0, -1, -1, 1, 1, -1, -1, -1, -1, -1, -1, -3, -1, -2, -2, 0, 0, -1, -1, -1, -1], [0, 0, -2, 2, 0, 0, 0, -1, -1, 1, 1, -1, -1, -1, -1, 0, 0, -2, 1, -2, -2, 0, 0, -3, -3, -3, -3], [0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, -1, -1, -3, -1, -2, -2, 0, 0, -1, -1, -1, -1], [0, 0, 0, 0, 2, 0, 0, 1, 1, 2, 2, 0, 0, 0, 0, -2, -2, -6, -3, -3, -3, -1, -1, -1, -1, -1, -1], [0, 0, 0, 0, 0, 1, 2, -1, -2, 0, 0, 0, 0, -1, -1, -2, -1, -3, 1, -1, -1, 1, 1, -1, -1, -1, -1], [0, 0, 0, 0, 0, 1, -1, -1, 1, 0, 0, 0, 0, 2, 2, 1, -1, 0, 1, -1, -1, 1, 1, -1, -1, -1, -1], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -2, 2, 2, 0, 0, 0, 0], [0, 0, 0, 0, -1, 0, 0, 1, 1, -1, -1, 0, 0, 0, 0, 1, 1, 3, 0, 3, 3, -1, -1, 2, 2, 2, 2]]

theorem witness_fi :
    (witnessPowers.all (fun p => decide (0 < p))) = true ∧
    witnessChargeColumns.map (fun q => dot q witnessPowers) = target := by decide

def matterChargeRows : List (List Int) := [[1, 0, 0, 0, -1, 0, 0, 0, 0], [1, 0, 0, 0, -1, 0, 0, 0, 0], [1, 0, -1, 0, -1, 0, 0, 0, 0], [0, 0, 0, -1, 1, 0, 0, 0, 0], [0, 0, 0, -1, 1, 0, 0, 0, 0], [0, 0, -1, -1, 1, 0, 0, 0, 0], [-1, 0, 0, 1, 1, 0, 0, 0, 0], [-1, 0, 0, 1, 1, 0, 0, 0, 0], [-1, 0, -1, 1, 1, 0, 0, 0, 0], [-2, 0, 0, 0, 3, 0, 0, 0, 0], [-2, 0, 0, 0, 3, 0, 0, 0, 0], [-2, 0, -1, 0, 3, 0, 0, 0, 0], [2, 0, 0, 1, -3, 0, 0, 0, 0], [2, 0, 0, 1, -3, 0, 0, 0, 0], [2, 0, -1, 1, -3, 0, 0, 0, 0], [-1, 0, 2, 1, 0, 0, 0, 0, 0], [1, 0, -2, -1, 0, 0, 0, 0, 0]]
def parityLift : List Int := [0, 0, 1, 2, 1, 0, 0, 0, 0]
def matterPhase : List Int := [3, 3, 0, 3, 3, 0, 3, 3, 0, 3, 3, 0, 3, 3, 0, 0, 0]
def matterWanted : List Int := [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0, 0]
def parityDen : Int := 4

theorem witness_matter_parity :
    ((matterChargeRows.map (fun q => dot q parityLift)).zipWith
       (fun a b => (a + b) % parityDen) matterPhase) = matterWanted := by decide

def dressingResiduals : List (List Int) := [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 8, 8, 2, 0, 4, 10, 4], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 2, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 2, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 8, 8, 2, 0, 4, 10, 4], [0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 2, 4, 2, 0, 2, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 2, 4, 2, 0, 2, 0]]
def dressingModuli : List Int := [0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 4, 2, 2, 2, 2, 2, 2]

theorem witness_dressing_charges :
    dressingResiduals.length = 8 ∧ dressingResiduals.all (fun row =>
      (row.zip dressingModuli).all (fun p =>
        if p.2 = 0 then p.1 == 0 else p.1 % p.2 == 0)) = true := by decide

#print axioms witness_fi
#print axioms witness_matter_parity
#print axioms witness_dressing_charges
#print axioms farkas_data
#print axioms neutral_phase
#print axioms higgs_cover
