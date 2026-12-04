import Init

namespace Prereg21F

inductive Verdict where
  | derived | conditional | notDerivable | unresolved
  deriving DecidableEq

def adjudicate (nativeChain scopedCertificate namedAdditionalChain : Bool) : Verdict :=
  match nativeChain, scopedCertificate, namedAdditionalChain with
  | true, false, _ => .derived
  | false, true, _ => .notDerivable
  | false, false, true => .conditional
  | _, _, _ => .unresolved

def eligible (verdict : Verdict) : Bool :=
  match verdict with
  | .derived | .conditional => true
  | _ => false

def atFamilyThreshold (numerator denominator : Nat) : Prop :=
  0 < denominator ∧ 10000 * numerator ≤ 27 * denominator

theorem activation :
    eligible .derived = true ∧ eligible .conditional = true ∧
    eligible .notDerivable = false ∧ eligible .unresolved = false := by decide

theorem scopedCertificateRule (additional : Bool) :
    adjudicate false true additional = .notDerivable := by rfl

theorem thresholdEdge :
    atFamilyThreshold 27 10000 ∧ ¬ atFamilyThreshold 28 10000 ∧
    ¬ atFamilyThreshold 0 0 := by unfold atFamilyThreshold; decide

end Prereg21F

#print axioms Prereg21F.activation
#print axioms Prereg21F.scopedCertificateRule
#print axioms Prereg21F.thresholdEdge
