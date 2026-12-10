/- Concrete, executable reference predicates for the audit. -/
namespace IndependentSchemaAudit

inductive JsonKind where
  | integer | real | truth
  deriving DecidableEq

def integerField (kind : JsonKind) : Bool := decide (kind = .integer)
def numericField (kind : JsonKind) : Bool := decide (kind = .integer ∨ kind = .real)
def keysExact (actual expected : List (List Nat)) : Bool :=
  decide (actual.length = expected.length) &&
  actual.all (fun k => expected.contains k) &&
  expected.all (fun k => actual.contains k)
def binds (record figure upstream : Nat) : Bool :=
  decide (record = figure ∧ figure = upstream)
def mutationBinds (source original trial : String) (trialHolds : Bool) : Bool :=
  decide (source = original ∧ original ≠ trial) && !trialHolds
def pinBinds (headOK contentOK namesOK : Bool) : Bool :=
  headOK && contentOK && namesOK
def headPartition (exact advanced total : Nat) : Bool := decide (exact + advanced = total)
def pairs (config rotations reported : Nat) : Bool := decide (config * rotations = reported ∧ reported = 512)
def intDomain (value lower upper : Int) : Bool := decide (lower ≤ value ∧ value ≤ upper)
def openDomain (value lower upper : Int) : Bool := decide (lower < value ∧ value < upper)

theorem lexical_integer_kind : integerField .integer = true := by decide
theorem boolean_not_a_number : !numericField .truth = true := by decide
theorem real_not_an_integer : !integerField .real = true := by decide
theorem real_numeric_kind : numericField .real = true := by decide
theorem duplicate_displaces_other_key : !(keysExact [[97], [97]] [[97], [98]]) = true := by decide
theorem unicode_key_differs : !(keysExact [[115, 99, 1086, 112, 101]] [[115, 99, 111, 112, 101]]) = true := by decide
theorem trailing_space_key_differs : !(keysExact [[110, 97, 109, 101, 32]] [[110, 97, 109, 101]]) = true := by decide
theorem leading_space_key_differs : !(keysExact [[32, 110, 97, 109, 101]] [[110, 97, 109, 101]]) = true := by decide
theorem key_order_irrelevant : keysExact [[98], [97]] [[97], [98]] = true := by decide
theorem record_figure_disagreement : !(binds 198 197 197) = true := by decide
theorem figure_upstream_disagreement : !(binds 197 197 198) = true := by decide
theorem three_way_agreement : binds 197 197 197 = true := by decide
theorem forged_original_rejected : !(mutationBinds "1 < 2" "1 < 3" "2 < 1" false) = true := by decide
theorem true_mutant_rejected_as_evidence : !(mutationBinds "1 < 2" "1 < 2" "1 < 3" true) = true := by decide
theorem genuine_semantic_kill : mutationBinds "1 < 2" "1 < 2" "2 < 1" false = true := by decide
theorem head_alone_insufficient : !(pinBinds true false true) = true := by decide
theorem altered_theorem_names_rejected : !(pinBinds true true false) = true := by decide
theorem digest_alone_insufficient : !(pinBinds false true true) = true := by decide
theorem exact_pin_partition : headPartition 7 5 12 = true := by decide
theorem geometry_pair_product : pairs 4 128 512 = true := by decide
theorem nonnegative_endpoint : intDomain 0 0 2 = true := by decide
theorem upper_closed_endpoint : intDomain 2 0 2 = true := by decide
theorem slope_upper_excluded : !(openDomain 2000 0 2000) = true := by decide
theorem slope_lower_excluded : !(openDomain 0 0 2000) = true := by decide

end IndependentSchemaAudit
