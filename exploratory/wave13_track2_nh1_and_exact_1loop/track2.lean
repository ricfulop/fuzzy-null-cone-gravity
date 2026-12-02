import Init

namespace Track2

structure Cycle where
  x : Int × Int
  y : Int × Int
  z : Int × Int
  deriving DecidableEq

def reflect (c : Cycle) : Cycle :=
  ⟨(c.x.1, -c.x.2), (c.y.1, -c.y.2), (c.z.1, -c.z.2)⟩

def det (u v : Int × Int) : Int := u.1*v.2-u.2*v.1

def localDet (a b : Cycle) : List Int := [det a.x b.x, det a.y b.y, det a.z b.z]

def bulkIndex (a b : Cycle) : Int := (localDet a b).foldl (· * ·) 1

def signedFamilies (a b : Cycle) (normalization : Int) : Int :=
  bulkIndex a b / normalization + bulkIndex a (reflect b) / normalization

theorem rectangular_image_sum_even (a b : Cycle) : signedFamilies a b 1 % 2 = 0 := by
  have flip (u v : Int × Int) : det u (v.1, -v.2) % 2 = det u v % 2 := by
    simp only [det, Int.mul_neg]
    omega
  simp only [signedFamilies, bulkIndex, localDet, reflect, List.foldl, Int.one_mul, Int.ediv_one]
  rw [Int.add_emod, Int.mul_emod (det a.x (b.x.1,-b.x.2) * det a.y (b.y.1,-b.y.2)),
    Int.mul_emod (det a.x (b.x.1,-b.x.2)) (det a.y (b.y.1,-b.y.2)), flip, flip, flip]
  rw [Int.mul_emod (det a.x b.x * det a.y b.y),
    Int.mul_emod (det a.x b.x) (det a.y b.y)]
  omega

theorem calibrated_third_determinant (p q n l n' l' : Int)
    (h : p ≠ 0 ∨ q ≠ 0)
    (h₁ : p*l + q*n = 0) (h₂ : p*l' + q*n' = 0) :
    n*l' - l*n' = 0 := by
  have hp : p*(n*l' - l*n') = 0 := by
    have hidentity : p*(n*l' - l*n') = n*(p*l' + q*n') - n'*(p*l + q*n) := by
      simp only [Int.mul_sub, Int.mul_add]
      have hA : p*(n*l') = n*(p*l') := by ac_rfl
      have hB : p*(l*n') = n'*(p*l) := by ac_rfl
      have hC : n*(q*n') = n'*(q*n) := by ac_rfl
      omega
    simp [hidentity, h₁, h₂]
  have hq : q*(n*l' - l*n') = 0 := by
    have hidentity : q*(n*l' - l*n') = l'*(p*l + q*n) - l*(p*l' + q*n') := by
      simp only [Int.mul_sub, Int.mul_add]
      have hA : q*(n*l') = l'*(q*n) := by ac_rfl
      have hB : q*(l*n') = l*(q*n') := by ac_rfl
      have hC : l'*(p*l) = l*(p*l') := by ac_rfl
      omega
    simp [hidentity, h₁, h₂]
  rcases h with hn | hn
  · exact (Int.mul_eq_zero.mp hp).resolve_left hn
  · exact (Int.mul_eq_zero.mp hq).resolve_left hn

theorem reflect_twice (c : Cycle) : reflect (reflect c) = c := by
  rcases c with ⟨⟨a,b⟩,⟨d,e⟩,⟨f,g⟩⟩
  simp [reflect]

def sector (delta : List Int) : Nat :=
  let nonzero := delta.filter (· != 0)
  if nonzero.length ≥ 2 then (nonzero.map Int.natAbs).foldl (· * ·) 1 else 0

private theorem positive_product (ds : List Int) (k : Nat) (hk : 0 < k) :
    0 < ((ds.filter (· != 0)).map Int.natAbs).foldl (· * ·) k := by
  induction ds generalizing k with
  | nil => simpa using hk
  | cons d ds ih =>
    by_cases h : d = 0
    · simpa [h] using ih k hk
    · simp [h]
      exact ih (k*d.natAbs) (Nat.mul_pos hk (Int.natAbs_pos.mpr h))

/-- Common phase and primitivity identify oriented homology in a sector
with two parallel tori. The two implications state that geometric input. -/
theorem coincident_bulk_count_ge_two (a b c : Cycle) (step : Int)
    (hL : signedFamilies a b step = 3) (hR : signedFamilies a c step = -3)
    (hbc : ((localDet b c).filter (· != 0)).length < 2 → b = c)
    (hbcp : ((localDet b (reflect c)).filter (· != 0)).length < 2 → b = reflect c) :
    2 ≤ sector (localDet b c) + sector (localDet b (reflect c)) := by
  have hb : 2 ≤ ((localDet b c).filter (· != 0)).length := by
    by_cases h : 2 ≤ ((localDet b c).filter (· != 0)).length
    · exact h
    · rw [hbc (by omega)] at hL
      omega
  have hbp : 2 ≤ ((localDet b (reflect c)).filter (· != 0)).length := by
    by_cases h : 2 ≤ ((localDet b (reflect c)).filter (· != 0)).length
    · exact h
    · rw [hbcp (by omega)] at hL
      simp only [signedFamilies, reflect_twice] at hL hR
      omega
  have h1 : 0 < sector (localDet b c) := by
    simp only [sector, ge_iff_le, hb, ite_true]
    exact positive_product _ _ (by decide)
  have h2 : 0 < sector (localDet b (reflect c)) := by
    simp only [sector, ge_iff_le, hbp, ite_true]
    exact positive_product _ _ (by decide)
  omega

def rr (c : Cycle) : List Int :=
  let (n1,l1) := c.x
  let (n2,l2) := c.y
  let (n3,l3) := c.z
  [n1*n2*n3, -n1*l2*l3, -l1*n2*l3, -l1*l2*n3]

def k (c : Cycle) : List Int :=
  let (n1,l1) := c.x
  let (n2,l2) := c.y
  let (n3,l3) := c.z
  [l1*l2*l3, l1*n2*n3, n1*l2*n3, n1*n2*l3]

private def a : Cycle := ⟨(1,-1),(-1,1),(1,-1)⟩
private def b : Cycle := ⟨(0,1),(-2,1),(-1,1)⟩
private def c : Cycle := ⟨(-1,0),(5,2),(-1,1)⟩
private def p0 : Cycle := ⟨(1,0),(1,0),(2,0)⟩
private def p1 : Cycle := ⟨(1,0),(0,1),(0,-2)⟩
private def p2 : Cycle := ⟨(0,1),(1,0),(0,-2)⟩
private def p3 : Cycle := ⟨(0,1),(0,-1),(2,0)⟩
private def model2 : List (Int × Cycle) := [(4,a),(2,b),(2,c),(1,p0),(1,p3)]

def weighted (f : Cycle → List Int) (xs : List (Int × Cycle)) : List Int :=
  xs.foldl (fun acc (m,v) => List.zipWith (· + ·) acc ((f v).map (m * ·))) [0,0,0,0]

def dot (xs ys : List Int) : Int := (List.zipWith (· * ·) xs ys).foldl (· + ·) 0

def index001 (a b : Cycle) : Int := bulkIndex a b / 2

theorem model2_tadpoles : weighted rr model2 = [8,8,8,8] := by decide

theorem model2_mod2_probes :
    ([p0,p1,p2,p3].map fun p =>
      ((model2.map fun (n,v) => n * index001 v p).foldl (· + ·) 0) % 2)
      = [0,0,0,0] := by decide

theorem model2_common_calibration :
    model2.all (fun (_,v) => decide (dot (k v) [-14,7,5,2] = 0 ∧
      0 < dot (rr v) [5,10,14,35])) = true := by decide

theorem model2_families_and_split_higgs :
    [index001 a b,index001 a (reflect b),index001 a c,index001 a (reflect c),
     index001 b c,index001 b (reflect c)] = [0,3,0,-3,0,-1] ∧
    localDet b c = [1,-9,0] ∧ localDet b (reflect c) = [1,-1,2] := by decide

theorem model2_no_surviving_cubic_charge :
    (1 + (-1) : Int) = 0 ∧ (-1 + (-1) : Int) ≠ 0 := by decide

theorem z4z2_two_higgs_witness :
    (8+2*8+2*(4+0),8+2*8+2*(0+4),2*1) = ((32,32,2) : Nat × Nat × Nat) := by decide

theorem z4z2_two_weak_stacks_floor (tiltPower higgs : Nat)
    (hr : 24 + tiltPower*4 = 32)
    (hh : higgs = tiltPower ∨ higgs = 3*tiltPower) : 2 ≤ higgs := by
  rcases hh with h | h <;> omega

theorem even_probe_contribution (rank multiplicity : Int) :
    (2*rank*multiplicity) % 2 = 0 := by
  rw [Int.mul_assoc, Int.mul_emod]
  simp

def z12Count (charge : Nat) : Nat :=
  ([0,1].filter fun v => (v+charge)%12 == 0).length

theorem heterotic_z12_doublet_triplet_projection :
    (z12Count (3*4), z12Count (10*4)) = (1,0) := by decide

def fact : Nat → Nat
  | 0 => 1
  | n+1 => (n+1) * fact n

abbrev Ratio := Nat × Nat

def times (a b : Ratio) : Ratio := (a.1*b.1,a.2*b.2)
def plus (a b : Ratio) : Ratio := (a.1*b.2+b.1*a.2,a.2*b.2)
def eqRatio (a b : Ratio) : Prop := a.1*b.2 = b.1*a.2 ∧ 0 < a.2 ∧ 0 < b.2
instance (a b : Ratio) : Decidable (eqRatio a b) := inferInstanceAs (Decidable (_ ∧ _ ∧ _))

def beta (a b : Nat) : Ratio := (fact (a-1)*fact (b-1),fact (a+b-1))

/-- The normalization includes the identical-particle factor for a real scalar. -/
def trace (m : Nat) : Ratio := times (beta (3+m) (3-m)) (1, if m = 0 then 8 else 4)

theorem forward_trace_normalizations :
    eqRatio (trace 0) (1,240) ∧ eqRatio (trace 1) (1,80) ∧ eqRatio (trace 2) (1,20) := by decide

def weightedTrace (s f v : Nat) : Ratio :=
  plus (plus (times (s,1) (trace 0)) (times (f,1) (trace 1))) (times (v,1) (trace 2))

theorem sm_mssm_forward_traces :
    eqRatio (weightedTrace 4 45 12) (283,240) ∧
    eqRatio (weightedTrace 98 61 12) (85,48) := by decide

def w4 (m : Nat) : Ratio :=
  let norm := (fact 8, fact (4+m)*fact (4-m))
  let moment := plus (beta (5+m) (4-m)) (beta (4+m) (5-m))
  times (times (times norm moment) moment) (1, if m = 0 then 8 else 4)

theorem j4_trace_normalizations :
    eqRatio (w4 0) (1,2240) ∧ eqRatio (w4 1) (2,1575) ∧
    eqRatio (w4 2) (1,252) ∧ eqRatio (w4 3) (2,49) := by decide

theorem z6_AAA_exceptional_pullback (sa sc sb : Int) :
    (2*(sa+sc))*sb = 0 ↔ (sa+sc) = 0 ∨ sb = 0 := by
  rw [Int.mul_assoc]
  constructor
  · intro h
    exact Int.mul_eq_zero.mp ((Int.mul_eq_zero.mp h).resolve_left (by decide))
  · intro h
    rcases h with h | h <;> simp [h]

theorem z6_invariant_probe_parity (ia iad ib id idd ic : Int)
    (ha : iad = -ia) (hd : idd = -id) (hc : ic = -ic)
    (heven : ia + id = iad + idd) :
    (3*ia + 2*ib + id + ic) % 2 = 0 := by omega

theorem z6_single_charge_sector_rank (ab abImage coupled : Nat)
    (h : (ab,abImage) = (1,2) ∨ (ab,abImage) = (2,1))
    (supports : coupled ≤ ab ∨ coupled ≤ abImage) : coupled ≤ 2 := by
  rcases h with h | h <;> simp_all <;> omega

theorem z6_AAA_flux_witness :
    [2-24/12,3-108/36,6-108/18,-2+2*3/3,2+2*(-3)/3,-1+3/3,1+(-3)/3]
      = ([0,0,0,0,0,0,0] : List Int) := by decide

theorem all_plus_state_cancellation :
    (2+98+2*12-2*61-2 : Int) = 0 ∧ (2+4+2*12-2*45 : Int) = -60 := by decide

end Track2

#print axioms Track2.rectangular_image_sum_even
#print axioms Track2.calibrated_third_determinant
#print axioms Track2.coincident_bulk_count_ge_two
#print axioms Track2.model2_tadpoles
#print axioms Track2.model2_mod2_probes
#print axioms Track2.model2_common_calibration
#print axioms Track2.model2_families_and_split_higgs
#print axioms Track2.model2_no_surviving_cubic_charge
#print axioms Track2.z4z2_two_higgs_witness
#print axioms Track2.even_probe_contribution
#print axioms Track2.heterotic_z12_doublet_triplet_projection
#print axioms Track2.forward_trace_normalizations
#print axioms Track2.sm_mssm_forward_traces
#print axioms Track2.j4_trace_normalizations
#print axioms Track2.all_plus_state_cancellation
#print axioms Track2.z6_AAA_exceptional_pullback
#print axioms Track2.z4z2_two_weak_stacks_floor
#print axioms Track2.z6_AAA_flux_witness
#print axioms Track2.z6_invariant_probe_parity
#print axioms Track2.z6_single_charge_sector_rank
