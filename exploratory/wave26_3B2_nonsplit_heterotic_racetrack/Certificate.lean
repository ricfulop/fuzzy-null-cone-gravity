import Init

namespace Wave26

def dot (a b : List Int) : Int := (a.zipWith (· * ·) b).sum

def visible : List Int := [24, 8, 20, 12]
def hidden : List Int := [0, 12, 0, 12]
def branes : List Int := [0, 1, 1, 0]
def h : List Int := [2, 1, 1, 0, 0, 0, 0, 0]
def k : List Int := [1, 0, -1, 0]
def ell : List Int := [1, 1, -1, -1]
def e34 : List Int := [1, 2, -1, -2]

theorem embedding_index : dot h h = 6 ∧ h.sum = 4 ∧ k.sum = 0 := by decide

theorem bianchi :
    (visible.zipWith (· + ·) hidden).zipWith (fun x n => x + 4*n) branes =
      [24, 24, 24, 24] := by decide

theorem wall_normal : e34.zipWith (· + ·) k = ell.map (2 * ·) := by decide

theorem forced_wall (a b c d : Int) (hv : a+b-c-d = 0) (hh : a-c = 0) :
    a+2*b-c-2*d = 0 := by omega

theorem no_stable_intersection (a b c d : Int)
    (hv : a+b-c-d = 0) (hh : a-c = 0) (hn : a+2*b-c-2*d < 0) :
    False := by omega

def xCharge : List Int := [-1, -1, -1, -1, 4]
def theta : List Int := [-4, 1, 6, 1, -4]
def oddExtension : List Int := [0, 1, 0, 0, -1]
def monadCharges : List (List Int) :=
  [[-1, 1, 0, 0, 0], [-1, 0, 0, 1, 0], [0, 0, -1, 1, 0]]

theorem higgs_theta :
    monadCharges.map (dot theta) = [5, 5, -5] ∧ monadCharges.map (dot xCharge) = [0, 0, 0] :=
  by decide

theorem odd_vev : dot xCharge oddExtension = -5 := by decide

theorem allowed_bilinear :
    (oddExtension.zipWith (· + ·) [0, 0, 0, 1, 1]).zipWith (· + ·) [0, -1, 0, -1, 0] =
      [0, 0, 0, 0, 0] := by decide

theorem relative_phase_budget (gauged phaseRank : Nat)
    (hg : gauged ≤ 2) (hp : phaseRank ≤ 1) :
    2 ≤ 5 - gauged - phaseRank := by omega

theorem flux_phase_budget (gauged phaseRank : Nat)
    (hg : gauged ≤ 2) (hp : phaseRank ≤ 2) :
    1 ≤ 5 - gauged - phaseRank := by omega

-- Common-phase cancellation for each Hermitian contraction.
theorem phase_bilinear (u v a b c d : Int) :
    (u*a - v*b)*(u*c - v*d) + (v*a + u*b)*(v*c + u*d) =
      (u*u + v*v)*(a*c + b*d) := by
  grind

theorem phase_skew (u v a b c d : Int) :
    (u*a - v*b)*(v*c + u*d) - (v*a + u*b)*(u*c - v*d) =
      (u*u + v*v)*(a*d - b*c) := by
  grind

-- Shift independence on the full potential implies vanishing mixed
-- differences against every other coordinate.
theorem exact_shift_null {X A : Type} (V : X → A → Int)
    (hs : ∀ (x : X) (a b : A), V x a = V x b)
    (x y : X) (a b : A) : V y b - V x b - (V y a - V x a) = 0 := by
  rw [hs y b a, hs x b a]
  omega

end Wave26
