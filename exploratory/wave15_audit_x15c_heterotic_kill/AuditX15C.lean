import Init

/-!
# Audit X15C: finite Z12 character arithmetic for the heterotic (3,4,4) branch

Pure `Init`, `decide` only.  Conventions (see report.md):
* characters are push-forward characters of g, zeta = exp(2 pi i / 12);
* the Euler characters are S8 = {0,2,3,4,6,8,9,10}; a branch keeps A = S8 minus {n1, n2};
* det V_raw has character 6 - sum A (6 = sign of the 12-cycle of line bundles);
* V = V_raw (x) chi_t with 5 t + det = 0 mod 12;
* raw H^1(wedge^2 G*) is the kernel of C^18 -> S^2(W_A*).  On the character-chi block the
  domain has dimension 2 (chi even: the 12-orbit and 6-orbit sums) or 1 (chi odd), and the
  equation for an Euler pair (n, m), n <= m, n + m + chi = 0 mod 12, has coefficients
  (omega^{-n} + omega^{-m}, (-1)^n + (-1)^m) with omega = zeta^4 (common factors removed);
  ranks are computed exactly in Z[omega] through 2x2 minors;
* Wilson characters on the 5: triplet -2k, doublet 3k; on the 10: k, 8k, 6k; a class of
  character c pairs with Wilson character w iff c + w = 0 mod 12.
-/

set_option warningAsError true

namespace AuditX15C

/-- Eisenstein integer `re + om * omega`, `omega^2 = -1 - omega`. -/
structure Eis where
  re : Int
  om : Int
deriving DecidableEq, Repr

def Eis.add (x y : Eis) : Eis := ⟨x.re + y.re, x.om + y.om⟩
def Eis.smul (k : Int) (x : Eis) : Eis := ⟨k * x.re, k * x.om⟩
def Eis.isZero (x : Eis) : Bool := x.re == 0 && x.om == 0

/-- `omega^n`. -/
def omPow (n : Nat) : Eis :=
  if n % 3 == 0 then ⟨1, 0⟩ else if n % 3 == 1 then ⟨0, 1⟩ else ⟨-1, -1⟩

/-- `omega^{-n} = omega^{2n}`. -/
def omInv (n : Nat) : Eis := omPow (2 * n)

def sgn (n : Nat) : Int := if n % 2 == 0 then 1 else -1

def S8 : List Nat := [0, 2, 3, 4, 6, 8, 9, 10]

def retained (n1 n2 : Nat) : List Nat := S8.filter (fun n => n != n1 && n != n2)

def A34 : List Nat := retained 3 4

/-- Character of det V_raw. -/
def detRaw (A : List Nat) : Nat := Int.toNat ((6 - (A.sum : Int)) % 12)

def twists (A : List Nat) : List Nat :=
  (List.range 12).filter (fun t => (detRaw A + 5 * t) % 12 == 0)

def twistOf (A : List Nat) : Nat := (twists A).headD 0

/-- Euler pairs feeding the character-chi block. -/
def pairsFor (A : List Nat) (chi : Nat) : List (Nat × Nat) :=
  A.flatMap (fun n => (A.filter (fun m => n ≤ m && (chi + n + m) % 12 == 0)).map (fun m => (n, m)))

def rowOf (p : Nat × Nat) : Eis × Int := (Eis.add (omInv p.1) (omInv p.2), sgn p.1 + sgn p.2)

def minor (r s : Eis × Int) : Eis := Eis.add (Eis.smul s.2 r.1) (Eis.smul (-r.2) s.1)

def domDim (chi : Nat) : Nat := if chi % 2 == 0 then 2 else 1

def rankBlock (chi : Nat) (rows : List (Eis × Int)) : Nat :=
  if chi % 2 == 1 then
    (if rows.any (fun r => !r.1.isZero) then 1 else 0)
  else if rows.all (fun r => r.1.isZero && r.2 == 0) then 0
  else if rows.any (fun r => rows.any (fun s => !(minor r s).isZero)) then 2
  else 1

def kernelDim (A : List Nat) (chi : Nat) : Nat :=
  domDim chi - rankBlock chi ((pairsFor A chi).map rowOf)

def rawKernel (A : List Nat) : List Nat :=
  (List.range 12).flatMap (fun chi => List.replicate (kernelDim A chi) chi)

def blockRanks (A : List Nat) : List Nat :=
  (List.range 12).map (fun chi => rankBlock chi ((pairsFor A chi).map rowOf))

/-- Twisted characters of H^1(wedge^2 V*): consistent rule (shift -2t) and the paper's (+2t). -/
def dualConsistent (A : List Nat) : List Nat :=
  (rawKernel A).map (fun c => (c + 24 - 2 * twistOf A) % 12)

def dualPaper (A : List Nat) : List Nat :=
  (rawKernel A).map (fun c => (c + 2 * twistOf A) % 12)

def tenExtras (A : List Nat) : List Nat := A.map (fun c => (c + twistOf A) % 12)

def countInv (chars : List Nat) (w : Nat) : Nat :=
  (chars.filter (fun c => (c + w) % 12 == 0)).length

/-- The opposite pairing convention, `c = w`. -/
def countSame (chars : List Nat) (w : Nat) : Nat :=
  (chars.filter (fun c => c % 12 == w % 12)).length

def wTriplet (k : Nat) : Nat := (24 - 2 * (k % 12)) % 12
def wDoublet (k : Nat) : Nat := (3 * k) % 12

def exotic10 (A : List Nat) (k : Nat) : Nat :=
  countInv (tenExtras A) (k % 12) + countInv (tenExtras A) ((8 * k) % 12)
    + countInv (tenExtras A) ((6 * k) % 12)

/-- (number of H_u, number of colour triplets) in the 5 sector. -/
def fiveSector (dual : List Nat) (k : Nat) : Nat × Nat :=
  (countInv dual (wDoublet k), countInv dual (wTriplet k))

def isMSSM (dual : List Nat) (A : List Nat) (k : Nat) : Bool :=
  exotic10 A k == 0 && (fiveSector dual k).1 == 1 && (fiveSector dual k).2 == 0

def branches : List (Nat × Nat) :=
  S8.flatMap (fun a => (S8.filter (fun b => a < b)).map (fun b => (a, b)))

def scan (rule : List Nat → List Nat) : List (Nat × Nat × Nat) :=
  branches.flatMap (fun p =>
    ((List.range 12).filter (fun k => 0 < k &&
        isMSSM (rule (retained p.1 p.2)) (retained p.1 p.2) k)).map (fun k => (p.1, p.2, k)))

def tenClean : List (Nat × Nat × Nat) :=
  branches.flatMap (fun p =>
    ((List.range 12).filter (fun k => 0 < k && exotic10 (retained p.1 p.2) k == 0)).map
      (fun k => (p.1, p.2, k)))

/-! ## Determinant character and twist -/

theorem det_character_34 : A34 = [0, 2, 6, 8, 9, 10] ∧ detRaw A34 = 7 := by decide

theorem twist_unique_34 : twists A34 = [1] := by decide

/-- For every one of the 28 branches the twist exists, is unique and equals 7 (n1 + n2). -/
theorem twist_unique_all :
    branches.all (fun p => twists (retained p.1 p.2) == [(7 * (p.1 + p.2)) % 12]) = true := by
  decide

/-- The other sign, chi_{-1}, leaves det V nontrivial (character 2). -/
theorem wrong_sign_twist_not_SU5 : (detRaw A34 + 5 * 11) % 12 = 2 := by decide

/-! ## Raw kernel and the two twist choices -/

theorem raw_block_ranks_34 : blockRanks A34 = [2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 0] := by decide

theorem raw_kernel_34 : rawKernel A34 = [10, 11] := by decide

theorem dual_consistent_34 : dualConsistent A34 = [8, 9] := by decide

theorem dual_paper_34 : dualPaper A34 = [0, 1] := by decide

theorem ten_extras_34 : tenExtras A34 = [1, 3, 7, 9, 10, 11] := by decide

/-! ## Survivor sets: (H_u, triplet) for the two Wilson classes of the paper -/

theorem survivors_consistent :
    fiveSector (dualConsistent A34) 4 = (0, 1) ∧ fiveSector (dualConsistent A34) 8 = (0, 0) := by
  decide

theorem survivors_paper :
    fiveSector (dualPaper A34) 4 = (1, 0) ∧ fiveSector (dualPaper A34) 8 = (1, 0) := by
  decide

theorem no_exotic_tens_34 : exotic10 A34 4 = 0 ∧ exotic10 A34 8 = 0 := by decide

/-- Under the consistent twist neither pairing convention gives a Higgs doublet for k = 4, 8. -/
theorem no_higgs_either_pairing :
    countInv (dualConsistent A34) (wDoublet 4) = 0 ∧ countInv (dualConsistent A34) (wDoublet 8) = 0 ∧
    countSame (dualConsistent A34) (wDoublet 4) = 0 ∧ countSame (dualConsistent A34) (wDoublet 8) = 0 := by
  decide

/-! ## Net index and anomaly sums (both choices give net 3 per SM representation) -/

/-- Net chiral numbers (Q, u^c, e^c, d^c, L) from total counts. -/
def netContent (dc t lh hu : Int) : List Int := [3, 3, 3, dc - t, lh - hu]

/-- Anomaly sums with hypercharges (1, -4, 6, 2, -3) in the paper's normalization:
    grav^2 Y, Y^3, SU3^2 Y, SU2^2 Y, SU3^3. -/
def anomalySums (net : List Int) : List Int :=
  match net with
  | [q, u, e, d, l] =>
      [q * 6 * 1 + u * 3 * (-4) + e * 6 + d * 3 * 2 + l * 2 * (-3),
       q * 6 * 1 + u * 3 * (-64) + e * 216 + d * 3 * 8 + l * 2 * (-27),
       q * 2 * 1 + u * (-4) + d * 2,
       q * 3 * 1 + l * (-3),
       q * 2 - u - d]
  | _ => []

theorem anomaly_free_consistent :
    netContent 4 1 3 0 = [3, 3, 3, 3, 3] ∧ anomalySums (netContent 4 1 3 0) = [0, 0, 0, 0, 0] := by
  decide

theorem anomaly_free_paper :
    netContent 3 0 4 1 = [3, 3, 3, 3, 3] ∧ anomalySums (netContent 3 0 4 1) = [0, 0, 0, 0, 0] := by
  decide

/-- The top-Yukawa character sum Q u^c H_u for the paper's states at k = 4 is 0 mod 12. -/
theorem top_yukawa_character_allowed_paper :
    ((12 - 4) + (12 - 32 % 12) + (12 - (3 * 4) % 12)) % 12 = 0 := by decide

/-! ## Full family scan: 28 branches x 11 Wilson classes -/

theorem ten_sector_43 : tenClean.length = 43 := by decide

theorem paper_rule_reproduces_published_table :
    scan dualPaper = [(3, 4, 4), (3, 4, 8), (3, 8, 4), (3, 8, 8), (4, 9, 4), (4, 9, 8),
                      (8, 9, 4), (8, 9, 8)] := by
  decide

theorem consistent_rule_has_no_mssm : scan dualConsistent = [] := by decide

/-! ## Published models, Higgs-bearing neighbours and the opposite pairing convention -/

def published : List (Nat × Nat × Nat) :=
  [(3, 4, 4), (3, 4, 8), (3, 8, 4), (3, 8, 8), (4, 9, 4), (4, 9, 8), (8, 9, 4), (8, 9, 8)]

def fiveOf (m : Nat × Nat × Nat) : Nat × Nat :=
  fiveSector (dualConsistent (retained m.1 m.2.1)) m.2.2

/-- Under the consistent rule every published model has no Higgs doublet; four keep a triplet pair. -/
theorem published_under_consistent :
    published.map fiveOf = [(0, 1), (0, 0), (0, 0), (0, 1), (0, 1), (0, 0), (0, 0), (0, 1)] := by
  decide

/-- The only ten-clean models with a Higgs pair also carry a colour-triplet pair (no MSSM). -/
theorem higgs_bearing_consistent :
    tenClean.filter (fun m => 0 < (fiveOf m).1) = [(2, 8, 6), (4, 10, 6)] ∧
    (tenClean.filter (fun m => 0 < (fiveOf m).1)).map fiveOf = [(1, 1), (1, 1)] := by
  decide

def exotic10Same (A : List Nat) (k : Nat) : Nat :=
  countSame (tenExtras A) (k % 12) + countSame (tenExtras A) ((8 * k) % 12)
    + countSame (tenExtras A) ((6 * k) % 12)

def isMSSMSame (dual : List Nat) (A : List Nat) (k : Nat) : Bool :=
  exotic10Same A k == 0 && countSame dual (wDoublet k) == 1 && countSame dual (wTriplet k) == 0

def scanSame (rule : List Nat → List Nat) : List (Nat × Nat × Nat) :=
  branches.flatMap (fun p =>
    ((List.range 12).filter (fun k => 0 < k &&
        isMSSMSame (rule (retained p.1 p.2)) (retained p.1 p.2) k)).map (fun k => (p.1, p.2, k)))

/-- With the opposite pairing convention (c = w in every sector) there is still no MSSM model. -/
theorem consistent_rule_no_mssm_opposite_pairing : scanSame dualConsistent = [] := by decide

end AuditX15C

#print axioms AuditX15C.det_character_34
#print axioms AuditX15C.twist_unique_34
#print axioms AuditX15C.twist_unique_all
#print axioms AuditX15C.wrong_sign_twist_not_SU5
#print axioms AuditX15C.raw_block_ranks_34
#print axioms AuditX15C.raw_kernel_34
#print axioms AuditX15C.dual_consistent_34
#print axioms AuditX15C.dual_paper_34
#print axioms AuditX15C.ten_extras_34
#print axioms AuditX15C.survivors_consistent
#print axioms AuditX15C.survivors_paper
#print axioms AuditX15C.no_exotic_tens_34
#print axioms AuditX15C.no_higgs_either_pairing
#print axioms AuditX15C.anomaly_free_consistent
#print axioms AuditX15C.anomaly_free_paper
#print axioms AuditX15C.top_yukawa_character_allowed_paper
#print axioms AuditX15C.ten_sector_43
#print axioms AuditX15C.paper_rule_reproduces_published_table
#print axioms AuditX15C.consistent_rule_has_no_mssm
#print axioms AuditX15C.published_under_consistent
#print axioms AuditX15C.higgs_bearing_consistent
#print axioms AuditX15C.consistent_rule_no_mssm_opposite_pairing
