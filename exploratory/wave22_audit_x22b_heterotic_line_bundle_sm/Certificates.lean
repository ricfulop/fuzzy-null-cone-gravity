import Init

namespace X22B

def dot (a b : List Int) : Int :=
  ((a.zip b).map fun (x,y) => x*y).sum

def indexLine : List Int → Int
  | [a,b,c,d] => 2 * (a+b+c+d + a*b*c+a*b*d+a*c*d+b*c*d)
  | _ => 0

def ch2Pair : List Int → Int
  | [a,b,c] => 2*(a*b + a*c + b*c)
  | _ => 0

def index (v : List (List Int)) : Int :=
  (v.map indexLine).sum

def gap (v : List (List Int)) : List Int :=
  [0,1,2,3].map fun i => 24 + (v.map fun k => ch2Pair (k.eraseIdx i)).sum

def sumColumns (v : List (List Int)) : List Int :=
  [0,1,2,3].map fun i => (v.map (·[i]!)).sum

def bcl : List (List Int) :=
  [[-1,0,0,1],[-1,-3,2,2],[0,1,-1,0],[1,1,0,-2],[1,1,-1,-1]]

def m2 : List (List Int) :=
  [[1,-1,-1,1],[1,-2,0,1],[0,0,-1,1],[-1,2,2,-3],[-1,1,0,0]]

def m8 : List (List Int) :=
  [[1,0,-1,0],[1,-3,2,0],[0,1,0,-1],[0,1,0,-1],[-2,1,-1,2]]

theorem threeIndices : [index bcl, index m2, index m8] = [-12,-12,-12] := by decide

theorem firstChern : ([bcl,m2,m8].map sumColumns) = [[0,0,0,0],[0,0,0,0],[0,0,0,0]] := by decide

theorem c2Differences : [gap bcl,gap m2,gap m8] = [[0,16,4,12],[0,12,4,16],[6,18,6,6]] := by decide

-- An explicit index-N sublattice gives an upper bound on the order.
-- A surjective residue map killing every generator gives the matching lower bound.
def det : Nat → List (List Int) → Int
  | 0, _ => 1
  | _+1, [] => 0
  | n+1, row::rest =>
    ((row.zipIdx).map fun (x,i) =>
      (if i % 2 == 0 then x else -x) * det n (rest.map (·.eraseIdx i))).sum

def monadRows : List (List Int) :=
  [[1,1,1,1,1],[-1,-1,0,1,1],[0,-3,1,1,1],[0,2,-1,0,-1],[1,2,0,-2,-1],
   [0,0,0,0,0],[0,7,0,5,3],[-1,1,0,0,0],[-1,0,0,1,0],[0,0,-1,1,0]]

def m8Rows : List (List Int) :=
  [[1,1,1,1,1],[1,1,0,0,-2],[0,-3,1,1,1],[-1,2,0,0,-1],[0,0,-1,-1,2],
   [0,0,0,0,0],[3,12,0,0,0],[0,0,1,0,-1],[0,0,0,1,-1]]

def rankWitness (rs : List (List Int)) : Int :=
  det 5 ([0,1,2,3,7].map (fun i => rs[i]!))

def m8Residues : List Int := [4,14,9,9,9]
def bclResidues : List Int := [4,4,4,4,4]

theorem bclIndexWitness : rankWitness monadRows = -5 := by decide

theorem m8IndexWitness : rankWitness m8Rows = 15 := by decide

theorem bclResidueWitness : (monadRows.all (fun r => dot r bclResidues % 5 == 0)) = true ∧
    dot [4,0,0,0,0] bclResidues % 5 = 1 := by decide

theorem m8ResidueWitness : (m8Rows.all (fun r => dot r m8Residues % 15 == 0)) = true ∧
    dot [4,0,0,0,0] m8Residues % 15 = 1 := by decide

theorem m8TrilinearAndYukawa :
  ([[2,3,0,0,0],[2,3,0,0,0],[2,3,0,0,0],[0,2,-1,-1,0],[1,2,1,1,0]].map
    (fun q => dot q m8Residues % 15)) = [5,5,5,10,5] := by decide

theorem m8Bilinear : dot [1,1,-1,-1,0] m8Residues % 15 = 0 := by decide

theorem parityWitness : dot [1,0,0,0,4] bclResidues % 5 = 0 ∧
    (4 + 8 - 24 + 12 : Int) = 0 ∧ (4 + 4 - 4 - 3 : Int) % 2 = 1 := by decide

theorem uxInstantonSteps :
    ((monadRows.drop 1 |>.take 5).map (dot [-1,-1,-1,-1,4])) = [5,5,-5,-5,0] := by decide

#print axioms threeIndices
#print axioms firstChern
#print axioms c2Differences
#print axioms bclIndexWitness
#print axioms m8IndexWitness
#print axioms bclResidueWitness
#print axioms m8ResidueWitness
#print axioms m8TrilinearAndYukawa
#print axioms m8Bilinear
#print axioms parityWitness
#print axioms uxInstantonSteps

end X22B
