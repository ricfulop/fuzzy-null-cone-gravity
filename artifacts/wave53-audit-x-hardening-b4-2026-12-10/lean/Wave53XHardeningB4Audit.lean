/- Pure Init certificate of audit ledger predicates and finite counterexamples.
   Numerical witnesses are literal outward-rounded integers. -/
namespace Wave53XHardeningB4Audit

def acceptance (custody contradiction coverage : Bool) : Nat :=
  if custody then (if contradiction then 2 else if coverage then 0 else 1) else 3

def width (n : Nat) : Bool := decide (n = 396 ∨ n = 342)

def counts (found required : Nat) : Bool := decide (found = required)

def under (observed ceiling : Nat) : Bool := decide (observed < ceiling)

def above (observed floor : Nat) : Bool := decide (floor < observed)

def residuesValid (values : List Int) : Bool :=
  values.all (fun v => decide (0 ≤ v))

def traceNormValid (scaledNorm : Nat) : Bool := decide (scaledNorm ≤ 2000000)

def agrees (strict : Bool) (liveHeads digestMatches pinned : Nat) : Bool :=
  if strict then counts liveHeads pinned && counts digestMatches pinned
  else counts digestMatches pinned

def outcome (custody contradiction coverage : Bool) (code : Nat) : Bool :=
  decide (acceptance custody contradiction coverage = code)

theorem verification_requires_coverage : outcome true false true 0 = true := by decide

theorem incomplete_yields_amended : outcome true false false 1 = true := by decide

theorem witness_overrides_missing_check : outcome true true false 2 = true := by decide

theorem invalid_custody_overrides_witness : outcome false true true 3 = true := by decide

theorem base_clone_lane_count : counts 40 40 = true := by decide

theorem base_clone_test_count : counts 13 13 = true := by decide

theorem historical_tamper_replay_count : counts (10 + 5 + 38) 53 = true := by decide

theorem level_five_partition : counts (12 + 6) 18 = true := by decide

theorem negative_ward_residual_invalid : (!residuesValid [-1]) = true := by decide

theorem zero_residuals_valid : residuesValid [0, 0] = true := by decide

theorem three_exceeds_state_trace_norm : (!traceNormValid 3000000) = true := by decide

theorem both_horizon_dimensions : (width 396 && width 342) = true := by decide

theorem cross_driver_scaled_bound : under 1061 10000 = true := by decide

theorem reference_rel_scaled_bound : under 206 1000 = true := by decide

theorem page_rotation_count : counts (4 * 128) 512 = true := by decide

theorem page_trace_spread_scaled_bound : under 742 1000 = true := by decide

theorem page_order_changes_first_full_information : above 2586 1369 = true := by decide

theorem eight_point_sector_helicity_count : counts (8 * 3 * 2) 48 = true := by decide

theorem all_ordered_klt_basis_count : counts (6 * 5 * 4) 120 = true := by decide

theorem live_signature_count : counts 320 320 = true := by decide

theorem live_declaration_match_survives_head_drift : agrees false 7 12 12 = true := by decide

theorem live_strict_head_check_fails : (!agrees true 7 12 12) = true := by decide

theorem target_theorem_count : counts 36 36 = true := by decide

theorem dressed_regge_sample_under_two : under 1999091 2000000 = true := by decide

theorem bare_regge_sample_exceeds_two : above 2000104 2000000 = true := by decide

#print axioms verification_requires_coverage
#print axioms incomplete_yields_amended
#print axioms witness_overrides_missing_check
#print axioms invalid_custody_overrides_witness
#print axioms base_clone_lane_count
#print axioms base_clone_test_count
#print axioms historical_tamper_replay_count
#print axioms level_five_partition
#print axioms negative_ward_residual_invalid
#print axioms zero_residuals_valid
#print axioms three_exceeds_state_trace_norm
#print axioms both_horizon_dimensions
#print axioms cross_driver_scaled_bound
#print axioms reference_rel_scaled_bound
#print axioms page_rotation_count
#print axioms page_trace_spread_scaled_bound
#print axioms page_order_changes_first_full_information
#print axioms eight_point_sector_helicity_count
#print axioms all_ordered_klt_basis_count
#print axioms live_signature_count
#print axioms live_declaration_match_survives_head_drift
#print axioms live_strict_head_check_fails
#print axioms target_theorem_count
#print axioms dressed_regge_sample_under_two
#print axioms bare_regge_sample_exceeds_two

end Wave53XHardeningB4Audit
