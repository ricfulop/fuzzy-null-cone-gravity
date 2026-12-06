/-
Pure-Init Lean 4.36.0 audit certificates for Wave 25 X-C1-P5a (4d8a012 + e925f64).
Kernel-verified algebraic, toric-fan, Chow homogeneity, and tadpole parity proofs.
-/

def v3 (x y z : Int) : Int × Int × Int := (x, y, z)

def det3 (a b c : Int × Int × Int) : Int :=
  a.1 * (b.2.1 * c.2.2 - b.2.2 * c.2.1) -
  a.2.1 * (b.1 * c.2.2 - b.2.2 * c.1) +
  a.2.2 * (b.1 * c.2.1 - b.2.1 * c.1)

-- 10 rays indexed 0..9: 0=e0, 1=e1, 2=e2, 3=e3, 4=e4, 5=inf, 6=u, 7=v, 8=w, 9=s
def tauRay : Nat -> Int × Int × Int
  | 0 => (0, 0, 1)
  | 1 => (-1, -1, 1)
  | 2 => (-1, 0, 1)
  | 3 => (0, 2, 1)
  | 4 => (0, 1, 1)
  | 5 => (0, 0, -1)
  | 6 => (1, 0, 0)
  | 7 => (-1, -2, 0)
  | 8 => (0, 1, 0)
  | _ => (0, -1, 0)

def tauCones : List (Nat × Nat × Nat) :=
  [ (0, 1, 2), (0, 1, 9), (0, 2, 4), (0, 4, 6),
    (0, 9, 6), (1, 2, 7), (1, 9, 7), (2, 3, 4),
    (2, 3, 8), (2, 7, 8), (3, 4, 6), (3, 6, 8),
    (5, 9, 6), (5, 9, 7), (5, 6, 8), (5, 7, 8) ]

def absInt (x : Int) : Int := if x < 0 then -x else x

def allConesUnimodular : Bool :=
  tauCones.all fun (a, b, c) => absInt (det3 (tauRay a) (tauRay b) (tauRay c)) == 1

def orientForPair (x y opp : Nat) : Int :=
  if x < y then det3 (tauRay x) (tauRay y) (tauRay opp)
  else det3 (tauRay y) (tauRay x) (tauRay opp)

def wallOwners (x y : Nat) : List Int :=
  tauCones.foldr (fun (a, b, c) acc =>
    if (a == x && b == y) || (a == y && b == x) then orientForPair a b c :: acc
    else if (b == x && c == y) || (b == y && c == x) then orientForPair b c a :: acc
    else if (a == x && c == y) || (a == y && c == x) then orientForPair a c b :: acc
    else acc) []

def allWallsOriented : Bool :=
  let pairs : List (Nat × Nat) := Id.run do
    let mut ps : List (Nat × Nat) := []
    for i in List.range 10 do
      for j in List.range 10 do
        if i < j then
          let ows := wallOwners i j
          if !ows.isEmpty then ps := (i, j) :: ps
    return ps
  pairs.length == 24 && pairs.all fun (i, j) =>
    match wallOwners i j with
    | [o1, o2] => o1 * o2 == -1
    | _ => false

theorem base_c2_and_hrr_24 :
    let c2H : Int := 6 + 3
    let c2S : Int := 0 + 2
    let c2G : Int := 4 * 3 - 2 * 2
    let chiB : Int := 4 + 2 + 2
    c2H = 9 ∧ c2S = 2 ∧ c2G = 8 ∧ chiB = 8 ∧
    (4 * c2H - 2 * c2S - 1 * c2G = 24) ∧
    (5 - 3 = c2S) ∧
    (4 + (-2) - (-6) = c2G) ∧
    (4 + (-1) - 4 = c2H - c2S - c2G) := by
  decide

theorem fan_16_cones_unimodular :
    tauCones.length = 16 ∧ allConesUnimodular = true := by
  decide

theorem fan_24_walls_oriented_and_euler_2 :
    allWallsOriented = true ∧ (10 - 24 + 16 : Int) = 2 := by
  decide

-- Monomial class helper in reduced (e0,e1,e2,e3,e4,s,v) + (H,S,G) coordinates:
-- D_u = v + e1 + e2 + (-3,2,1), D_w = 2v + s + e1 - 2e3 - e4 + (1,0,0), D_inf = e0+e1+e2+e3+e4 + (0,-1,0)
structure ReducedClass where
  e0 : Int
  e1 : Int
  e2 : Int
  e3 : Int
  e4 : Int
  s : Int
  v : Int
  h : Int
  sb : Int
  g : Int
  deriving DecidableEq

def monClass (ke0 ke1 ke2 ke3 ke4 kinf ku kv kw ks kh ksb kg : Int) : ReducedClass :=
  { e0 := ke0 + kinf
    e1 := ke1 + ku + kw + kinf
    e2 := ke2 + ku + kinf
    e3 := ke3 - 2 * kw + kinf
    e4 := ke4 - kw + kinf
    s := ks + kw
    v := kv + ku + 2 * kw
    h := kh - 3 * ku + kw
    sb := ksb + 2 * ku - kinf
    g := kg + ku }

theorem tau41_monomial_homogeneity_and_pi_c2 :
    let target : ReducedClass := { e0 := 2, e1 := 4, e2 := 3, e3 := 0, e4 := 1, s := 2, v := 4, h := 2, sb := -2, g := 0 }
    monClass 0 0 1 2 1 2 0 0 2 0 0 0 0 = target ∧
    monClass 1 0 0 1 1 1 2 0 1 1 7 (-5) (-2) = target ∧
    monClass 0 0 0 0 0 2 1 1 1 1 4 (-2) (-1) = target ∧
    monClass 0 1 1 0 0 2 0 2 1 1 1 0 0 = target ∧
    monClass 3 1 0 1 2 (-1) 4 0 0 2 14 (-11) (-4) = target ∧
    monClass 2 1 0 0 1 0 3 1 0 2 11 (-8) (-3) = target ∧
    monClass 2 2 1 0 1 0 2 2 0 2 8 (-6) (-2) = target ∧
    monClass 2 3 2 0 1 0 1 3 0 2 5 (-4) (-1) = target ∧
    monClass 2 4 3 0 1 0 0 4 0 2 2 (-2) 0 = target ∧
    (12 * 4 = (48 : Int) ∧ 12 * (-2) = (-24 : Int) ∧ 12 * (-1) = (-12 : Int)) := by
  decide

theorem cartan_block_exact_scaling :
    let s2Kbar : Int := 0 - 2 * 1 - 0
    s2Kbar = -2 ∧
    (-s2Kbar * 2 = (4 : Int)) ∧
    (-s2Kbar * (-1) = (-2 : Int)) := by
  decide

theorem chi_3294_forces_half_integer_flux :
    (3294 % 6 : Int) = 0 ∧
    (3294 * 4 : Int) = 24 * 549 ∧
    ∀ m : Int, (549 - 2 * m) % 4 ≠ 0 := by
  refine ⟨by decide, by decide, ?_⟩
  intro m
  omega

#print axioms base_c2_and_hrr_24
#print axioms fan_16_cones_unimodular
#print axioms fan_24_walls_oriented_and_euler_2
#print axioms tau41_monomial_homogeneity_and_pi_c2
#print axioms cartan_block_exact_scaling
#print axioms chi_3294_forces_half_integer_flux
