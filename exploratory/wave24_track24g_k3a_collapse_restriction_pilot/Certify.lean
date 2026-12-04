import Init

namespace Wave24G

def det2 (a b c d : Int) : Int := a * d - b * c

theorem rankOnePairing (a b c d : Int) :
    det2 (a*c) (a*d) (b*c) (b*d) = 0 := by
  unfold det2
  have rearranged : a * c * (b * d) = a * d * (b * c) := by ac_rfl
  rw [rearranged, Int.sub_self]

theorem disjointStencil (h r k n : Nat) (rankNullity : k+r=h)
    (requireAllButOne : h ≤ n+1) (independentDisjoint : n ≤ k) : r ≤ 1 := by
  omega

theorem dP0Pairings : ([1, -3, 0, 0] : List Int).map (fun a => a * (-3)) =
    [-3, 9, 0, 0] := by decide

def dot (a b : List Int) : Int := (a.zipWith (· * ·) b).foldl (· + ·) 0

theorem dP0Wall :
    ([[0,1,0,0], [0,0,1,0], [0,0,0,1], [1,0,0,-3], [1,0,-3,0], [1,-3,0,0]] :
      List (List Int)).map (dot [6,2,2,1]) = [2,2,1,3,0,0] := by decide

theorem dkCharge : dot [0,2,4,11,-8] [8,-15,11,-2,13] = -112 ∧
    (113+5+2 : Int) / 2 - 56 = 4 := by decide

theorem auleCharge : dot [20,4,8,-18,-20] [-5,-1,0,1,-1] = -102 ∧
    (93+5+2 : Int) / 2 - 51 = -1 := by decide

theorem DKMarkedRestrictionMinor : det2 (-2) 0 0 (-2) = 4 := by decide

theorem DKFlatDirection :
    ([[140,0,33,-12,57], [0,2,7,-8,7], [33,7,0,2,0], [-12,-8,2,0,2], [57,7,0,2,8]] :
       List (List Int)).map (dot [14,30,101,302,-13]) =
          ([8,-15,11,-2,13] : List Int).map (· * 116) ∧
    dot [14,30,101,302,-13] [8,-15,11,-2,13] = 0 := by decide

#print axioms rankOnePairing
#print axioms disjointStencil
#print axioms dP0Pairings
#print axioms dP0Wall
#print axioms dkCharge
#print axioms auleCharge
#print axioms DKMarkedRestrictionMinor
#print axioms DKFlatDirection

end Wave24G
