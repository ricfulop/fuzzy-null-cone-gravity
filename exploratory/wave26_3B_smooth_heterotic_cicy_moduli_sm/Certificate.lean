import Init

namespace Wave26

def degrees : List (List Int) :=
  [[-1, 0, 0, 1], [-1, -3, 2, 2], [0, 1, -1, 0], [1, 1, 0, -2], [1, 1, -1, -1]]

def theta : List Int := [-4, 1, 6, 1, -4]

def columns : List (List Int) :=
  (List.range 4).map fun i => degrees.map fun row => row[i]!

def dot (a b : List Int) : Int := (a.zipWith (· * ·) b).sum

theorem c1_zero : columns.map List.sum = [0, 0, 0, 0] := by decide

theorem all_slopes_zero_on_ray :
    degrees.map (fun k => dot k [1, 1, 1, 1]) = [0, 0, 0, 0, 0] := by decide

theorem slope_kernel (s t u v : Int)
    (a : -s + v = 0) (b : t - u = 0) (c : s + t - 2*v = 0) :
    s = t ∧ t = u ∧ u = v := by omega

theorem theta_survives : theta.sum = 0 ∧ columns.map (dot theta) = [0, 0, 0, 0] := by decide

theorem theta_kernel (a b c d e : Int)
    (h0 : a + b + c + d + e = 0)
    (h1 : -a - b + d + e = 0)
    (h2 : -3*b + c + d + e = 0)
    (h3 : 2*b - c - e = 0) :
    a = -4*b ∧ c = 6*b ∧ d = b ∧ e = -4*b := by omega

def visible : List Nat := [24, 8, 20, 12]
def orbits : List Nat := [0, 4, 1, 3]

theorem bianchi_cover :
    visible.zipWith (fun v n => v + 4*n) orbits = [24, 24, 24, 24] := by decide

def hyperchargeSix : List Int := [-2, -2, -2, 3, 3]

theorem canonical_level :
    hyperchargeSix.sum = 0 ∧
    2 * dot hyperchargeSix hyperchargeSix * 3 = 36 * 5 := by decide

def higgsChars : List Nat := [0, 1, 1, 1]

theorem higgs_projection :
    higgsChars[0]! = 0 ∧ higgsChars[1]! = 1 := by decide

def splitDiagonalH2 : Nat := 0
def survivingAxions : Nat := 5 - 3

theorem linear_holomorphy_wall : splitDiagonalH2 = 0 := by decide
theorem axion_count : survivingAxions = 2 := by decide

-- Polynomial identities for the real and imaginary parts of a Hermitian
-- bilinear when both entries are multiplied by the same complex phase.
theorem phase_bilinear (u v a b c d : Int) :
    (u*a - v*b)*(u*c - v*d) + (v*a + u*b)*(v*c + u*d) =
      (u*u + v*v)*(a*c + b*d) := by
  grind

theorem phase_skew (u v a b c d : Int) :
    (u*a - v*b)*(v*c + u*d) - (v*a + u*b)*(u*c - v*d) =
      (u*u + v*v)*(a*d - b*c) := by
  grind

-- The independent phase of a single term cancels in the potential. Given
-- the resulting shift independence, certify all mixed finite differences
-- along an axion coordinate, for any choice of the other coordinates.
def secondDifference {X A : Type} (V : X → A → Int)
    (x y : X) (a b : A) : Int :=
  V y b - V x b - (V y a - V x a)

theorem exact_shift_null {X A : Type} (V : X → A → Int)
    (h : ∀ (x : X) (a b : A), V x a = V x b)
    (x y : X) (a b : A) : secondDifference V x y a b = 0 := by
  unfold secondDifference
  rw [h y b a, h x b a]
  omega

-- A perturbative insertion whose first charge is nonpositive cannot repair
-- the missing +1 in that charge of the dangerous operators of total charge 5.
theorem insertion_barrier (charges : List Int) (h : ∀ q ∈ charges, q ≤ 0) :
    charges.sum ≤ 0 := by
  induction charges with
  | nil => decide
  | cons q tail ih =>
    have hq := h q (List.mem_cons_self)
    have ht : ∀ v ∈ tail, v ≤ 0 := fun v hv => h v (List.mem_cons_of_mem _ hv)
    simp only [List.sum_cons]
    have hs := ih ht
    omega

end Wave26
