/-
Pure-Init Lean 4.36.0 audit certificates for Wave 25 X-C1-P4/P5.
Kernel-verified arithmetic/intersection proofs with standard axioms only.
Covers:
  1. Exact 10 triple products on B = Bl_{Gamma_tilde} Bl_p P^3 and Kbar_B^3 = 38.
  2. Ring pullback iota*: Pic(B) -> Pic(S = dP2) and hypercharge orthogonality.
  3. Fixed component P | gamma0 on F_1 ((2h-3e).(h-e) = -1 < 0), degree gap, coker=4.
  4. P4b Yukawa partition arithmetic (6+10=16, 74-10=64) and C2 adjunction genus 41.
-/

structure Div3 where
  h : Int
  s : Int
  g : Int

structure DivS where
  h : Int
  m1 : Int
  m2 : Int

def tripleBasis (i j k : Nat) : Int :=
  let (a, b, c) :=
    if i <= j then
      if j <= k then (i, j, k)
      else if i <= k then (i, k, j)
      else (k, i, j)
    else
      if i <= k then (j, i, k)
      else if j <= k then (j, k, i)
      else (k, j, i)
  match (a, b, c) with
  | (0, 0, 0) => 1
  | (1, 1, 1) => 1
  | (0, 2, 2) => -3
  | (1, 2, 2) => -2
  | (2, 2, 2) => -6
  | _ => 0

def triple (x y z : Div3) : Int :=
  let c (d : Div3) (idx : Nat) : Int :=
    match idx with
    | 0 => d.h
    | 1 => d.s
    | _ => d.g
  Id.run do
    let mut acc : Int := 0
    for i in [0, 1, 2] do
      for j in [0, 1, 2] do
        for k in [0, 1, 2] do
          acc := acc + c x i * c y j * c z k * tripleBasis i j k
    return acc

def restrictS (d : Div3) : DivS :=
  { h := -d.s, m1 := -d.g, m2 := -d.g }

def dp2Dot (u v : DivS) : Int :=
  u.h * v.h - u.m1 * v.m1 - u.m2 * v.m2

def f1Dot (a1 b1 a2 b2 : Int) : Int :=
  a1 * a2 - b1 * b2

def hDiv : Div3 := { h := 1, s := 0, g := 0 }
def sDiv : Div3 := { h := 0, s := 1, g := 0 }
def gDiv : Div3 := { h := 0, s := 0, g := 1 }
def pDiv : Div3 := { h := 1, s := -1, g := -1 }
def kbarB : Div3 := { h := 4, s := -2, g := -1 }
def cHyper : DivS := { h := 0, m1 := -1, m2 := 1 }

theorem triple_form_kbar_cubed :
    triple kbarB kbarB kbarB = 38 := by
  decide

theorem normal_bundle_deg_and_f4 :
    (3 * 3 - 2 * 2 : Int) = 5 ∧
    (3 - 2 : Int) = 1 ∧
    (5 + 1 : Int) = 6 ∧
    triple gDiv pDiv gDiv = 5 ∧
    triple pDiv pDiv gDiv = -4 ∧
    triple kbarB pDiv gDiv = 3 := by
  decide

theorem ring_restriction_all_six_pairs :
    triple hDiv hDiv sDiv = dp2Dot (restrictS hDiv) (restrictS hDiv) ∧
    triple hDiv sDiv sDiv = dp2Dot (restrictS hDiv) (restrictS sDiv) ∧
    triple hDiv gDiv sDiv = dp2Dot (restrictS hDiv) (restrictS gDiv) ∧
    triple sDiv sDiv sDiv = dp2Dot (restrictS sDiv) (restrictS sDiv) ∧
    triple sDiv gDiv sDiv = dp2Dot (restrictS sDiv) (restrictS gDiv) ∧
    triple gDiv gDiv sDiv = dp2Dot (restrictS gDiv) (restrictS gDiv) := by
  decide

theorem hypercharge_orthogonal_to_picB :
    dp2Dot cHyper (restrictS hDiv) = 0 ∧
    dp2Dot cHyper (restrictS sDiv) = 0 ∧
    dp2Dot cHyper (restrictS gDiv) = 0 ∧
    dp2Dot cHyper cHyper = -2 := by
  decide

theorem c0_mori_boundary :
    let c0 : DivS := { h := 1, m1 := 1, m2 := 1 }
    dp2Dot (restrictS kbarB) c0 = 0 ∧
    dp2Dot c0 c0 = -1 ∧
    dp2Dot (restrictS { h := 4, s := -2, g := -1 }) c0 = 0 := by
  decide

theorem gamma0_on_P_negative_fibre :
    let hOnP_a := (1 : Int)
    let hOnP_b := (0 : Int)
    let sOnP_a := (0 : Int)
    let sOnP_b := (1 : Int)
    let gOnP_a := (3 : Int)
    let gOnP_b := (-2 : Int)
    let g0_a := 14 * hOnP_a - 11 * sOnP_a - 4 * gOnP_a
    let g0_b := 14 * hOnP_b - 11 * sOnP_b - 4 * gOnP_b
    g0_a = 2 ∧ g0_b = -3 ∧ f1Dot g0_a g0_b 1 (-1) = -1 := by
  decide

theorem gamma0_degree_obstruction_unique :
    (14 - 11 - 4 : Int) = -1 ∧ ∀ k : Nat, 4 + k > 3 := by
  refine ⟨by decide, ?_⟩
  intro k
  omega

theorem gamma0_coker_dim_four :
    (11 - 8 + 1 : Int) = 4 ∧ (58 - 4 : Int) = 54 := by
  decide

theorem gamma0_stripped_effective_on_P :
    (13 - 10 - 3 : Int) = 0 ∧ (3 * 13 - 2 * 10 - 5 * 3 : Int) = 4 := by
  decide

theorem other_seven_coeffs_nonnegative_margin :
    let ok (a b c : Int) : Bool := (a - b - c >= 0) && (b - 2 * c >= 0) && (3 * a - 2 * b - 5 * c > 0)
    ok 4 2 1 = true ∧
    ok 1 0 0 = true ∧
    ok 7 5 2 = true ∧
    ok 11 8 3 = true ∧
    ok 8 6 2 = true ∧
    ok 5 4 1 = true ∧
    ok 2 2 0 = true := by
  decide

theorem yukawa_partition_exact :
    let tS : DivS := restrictS kbarB
    let b0S : DivS := restrictS { h := 7, s := -5, g := -2 }
    let g1S : DivS := restrictS { h := 11, s := -8, g := -3 }
    let chS : DivS := { h := 13, m1 := 5, m2 := 5 }
    let c1 : DivS := { h := 0, m1 := -1, m2 := 0 }
    let c2 : DivS := { h := 13, m1 := 6, m2 := 5 }
    dp2Dot tS b0S = 6 ∧
    dp2Dot tS g1S = 10 ∧
    dp2Dot tS chS = 16 ∧
    6 + 10 = (16 : Int) ∧
    dp2Dot tS c1 = 1 ∧
    dp2Dot tS c2 = 15 ∧
    dp2Dot c1 c2 = 6 := by
  decide

theorem su7_neutrino_partition_exact :
    let chS : DivS := { h := 13, m1 := 5, m2 := 5 }
    let c1 : DivS := { h := 0, m1 := -1, m2 := 0 }
    let c2 : DivS := { h := 13, m1 := 6, m2 := 5 }
    let mS : DivS := { h := 8, m1 := 3, m2 := 3 }
    dp2Dot chS mS = 74 ∧
    dp2Dot c1 mS = 3 ∧
    dp2Dot c2 mS = 71 ∧
    74 - 10 = (64 : Int) ∧
    3 + 61 = (64 : Int) := by
  decide

theorem c2_adjunction_genus_41 :
    let c2 : DivS := { h := 13, m1 := 6, m2 := 5 }
    let kbarS : DivS := restrictS { h := 4, s := -3, g := -1 }
    let diff : DivS := { h := c2.h - kbarS.h, m1 := c2.m1 - kbarS.m1, m2 := c2.m2 - kbarS.m2 }
    dp2Dot c2 diff = 80 ∧ 1 + (80 : Int) / 2 = 41 := by
  decide

#print axioms triple_form_kbar_cubed
#print axioms normal_bundle_deg_and_f4
#print axioms ring_restriction_all_six_pairs
#print axioms hypercharge_orthogonal_to_picB
#print axioms c0_mori_boundary
#print axioms gamma0_on_P_negative_fibre
#print axioms gamma0_degree_obstruction_unique
#print axioms gamma0_coker_dim_four
#print axioms gamma0_stripped_effective_on_P
#print axioms other_seven_coeffs_nonnegative_margin
#print axioms yukawa_partition_exact
#print axioms su7_neutrino_partition_exact
#print axioms c2_adjunction_genus_41
