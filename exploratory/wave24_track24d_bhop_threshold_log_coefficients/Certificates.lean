import Init

abbrev Phase := Int × Int

def plus (a b : Phase) : Phase := ((a.1 + b.1) % 3, (a.2 + b.2) % 3)
def times (n : Int) (a : Phase) : Phase := ((n * a.1) % 3, (n * a.2) % 3)
def colour : Phase := (2,2)
def weak : Phase := (0,2)
def xy := plus colour (times (-1) weak)
def xpy := plus colour weak
def u3 := times 2 colour
def wr := times 2 weak

theorem vector_phases : [xy,xpy,u3,wr] = [(2,0),(2,1),(1,1),(0,1)] := by decide +kernel
theorem conjugate_phases :
    [times (-1) xy, times (-1) xpy, times (-1) u3, times (-1) wr]
    = [(1,0),(1,2),(2,2),(0,2)] := by decide +kernel

def index (d3 d2 : Nat) (y : Rat) : Rat × Rat × Rat :=
  ((3/5) * (d3 : Rat) * (d2 : Rat) * y*y, if d2 = 2 then (d3 : Rat)/2 else 0,
    if d3 = 3 then (d2 : Rat)/2 else 0)

def indexSum (a b : Rat × Rat × Rat) : Rat × Rat × Rat :=
  (a.1+b.1,a.2.1+b.2.1,a.2.2+b.2.2)

def vectorT : Rat × Rat × Rat :=
  let total := indexSum (indexSum (index 3 2 (5/6)) (index 3 2 (1/6)))
                    (indexSum (index 3 1 (2/3)) (index 1 1 1))
  indexSum total total

theorem broken_indices : vectorT = (8,6,5) := by decide +kernel
theorem broken_count : 2*(3*2+3*2+3+1) = 32 := by decide +kernel

-- Two nontrivial complex eigenvalues give tangent determinant 3^2.
def surfaceTrace : Rat := 3/9
def baseTrace : Rat := 2/3

def scalarC (groupOrder nontrivialPhaseCount : Nat) (fixedTrace : Rat) : Rat :=
  1 - (3/2) * (nontrivialPhaseCount : Rat) * fixedTrace / (groupOrder : Rat)

theorem scalar_base : scalarC 3 2 baseTrace = 1/3 := by decide +kernel
theorem scalar_surface : scalarC 9 6 surfaceTrace = 2/3 := by decide +kernel
theorem scalar_free : scalarC 9 6 0 = 1 := by decide +kernel

def volumeDegrees : List (List Nat) := [[2,1,0],[1,2,0],[1,1,1]]
def rayPower (ray : List Nat) : Nat :=
  (volumeDegrees.map (fun row => (row.zip ray).foldl (fun a (b,c) => a + b*c) 0)).foldl max 0

theorem adjoint_ray_coefficients :
    ([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,0,1],[0,1,1],[1,1,1]] : List (List Nat)).map
      (fun ray => (rayPower ray : Rat)/3) = [2/3,2/3,1/3,1,2/3,2/3,1] := by decide +kernel

theorem common_column :
    ((-6 + 42/5 - 24/5 - 18/5 : Rat), (3+3-3+0 : Rat)) = (-6,3) := by decide +kernel

def yv (a b : Rat) := -a + (2/5)*b
def splittingSupport : Rat :=
  let contributions : List Rat :=
    [2/5,-1/5,0,0,-1/5,4/5,4/5,0,0]
  let sumAbs := fun (xs : List Rat) => (xs.map (fun s => if s < 0 then -s else s)).foldl (·+·) 0
  let families := contributions.take 5
  (288/125) * (3 * sumAbs families + sumAbs (contributions.drop 5))

theorem projected_contributions :
    [yv (-7/15) (-1/6), yv (4/15) (1/6), yv (1/15) (1/6), yv (-1/15) (-1/6),
     yv (1/5) 0, yv 0 2, yv (-4/3) (-4/3), yv (-4/15) (-2/3), yv (-1/15) (-1/6)]
    = [2/5,-1/5,0,0,-1/5,4/5,4/5,0,0] := by decide +kernel

theorem projected_vectors :
    [yv (-6) 3, yv (42/5) 3, yv (-24/5) (-3), yv (-18/5) 0, yv (1/5) (1/2)]
    = [36/5,-36/5,18/5,18/5,0] := by decide +kernel

theorem split_support : splittingSupport = 1152/125 := by decide +kernel

theorem tetra_bound (xy t₁ t₂ nuisance : Rat)
    (target₁ : t₁ ≤ -5977/125) (target₂ : t₂ ≥ 10931/1000)
    (maxSupport : nuisance ≤ 1152/125)
    (projection : (36/5)*xy + nuisance = -t₁ + (2/5)*t₂) :
    xy ≥ 107431/18000 := by grind

theorem tetra_no_split (t₁ t₂ triplets : Rat)
    (ht₁ : t₁ ≤ -5977/125) (ht₂ : t₂ ≤ 583/40)
    (hnonneg : 0 ≤ triplets)
    (projection : (6/5)*triplets = t₁ + 2*t₂) : False := by grind

theorem uniform_screen (xy xp u w t nuisance : Rat)
    (bounds : xy ≤ 241/100 ∧ u ≤ 241/100 ∧ w ≤ 241/100 ∧ 0 ≤ xp)
    (domain : 89/2 ≤ t)
    (maxSupport : nuisance ≤ 1152/125)
    (projection : (36/5)*xy - (36/5)*xp + (18/5)*u + (18/5)*w + nuisance
      = t) : False := by grind

#print axioms vector_phases
#print axioms conjugate_phases
#print axioms broken_indices
#print axioms broken_count
#print axioms scalar_base
#print axioms scalar_surface
#print axioms scalar_free
#print axioms projected_contributions
#print axioms projected_vectors
#print axioms split_support
#print axioms tetra_bound
#print axioms tetra_no_split
#print axioms uniform_screen

#print axioms adjoint_ray_coefficients
#print axioms common_column
